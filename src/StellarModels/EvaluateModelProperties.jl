using Jems.DualSupport: get_local_dual, get_00_dual, get_p1_dual

@inline function eval_mixed_p1_property_log!(prop_00, prop_p1, dm_00, dm_p1, mixed_prop)
    val00 = get_00_dual(prop_00)
    valp1 = get_p1_dual(prop_p1)
    valmixed_dual = exp((dm_p1 * log(val00) + dm_00 * log(valp1)) / (dm_00 + dm_p1))
    update_dual_data_mixed_p1!(mixed_prop, valmixed_dual)
end

@inline function eval_mixed_p1_property!(prop_00, prop_p1, dm_00, dm_p1, mixed_prop)
    val00 = get_00_dual(prop_00)
    valp1 = get_p1_dual(prop_p1)
    valmixed_dual = (dm_p1 * val00 + dm_00 * valp1) / (dm_00 + dm_p1)
    update_dual_data_mixed_p1!(mixed_prop, valmixed_dual)
end

@generated function update_struct_dual_data_local(obj::T1,obj_dual::T2) where{T1,T2}
    names = fieldnames(T1)
    lines::Vector{Expr} = [:(update_dual_data_local!(obj.$name, obj_dual.$name)) for name in names]
    return quote
        $(lines...)
    end
end

@generated function update_struct_dual_data_mixed_p1(obj::T1,obj_dual::T2) where{T1,T2}
    names = fieldnames(T1)
    lines::Vector{Expr} = [:(update_dual_data_mixed_p1!(obj.$name, obj_dual.$name)) for name in names]
    return quote
        $(lines...)
    end
end

"""
    function evaluate_model_properties!(sm::StellarModel, props::StellarModelProperties)

Evaluates the stellar model properties `props` from the `ind_vars` array. The goal is to save the 'state' of the
StellarModel so we can easily get properties like rates, eos, opacity values, and retrace if a retry is called.
This does _not_ update the mesh/ind_vars arrays.
"""
function evaluate_model_properties!(sm::StellarModel, props::StellarModelProperties)
    lnT_i = sm.vari[:lnT]
    lnρ_i = sm.vari[:lnρ]
    lnr_i = sm.vari[:lnr]
    L_i = sm.vari[:lum]

    Threads.@threads for i = 1:(props.nz)
        # update independent variables
        update_dual_data_value!(props.lnT[i], props.ind_vars[(i-1)*(sm.nvars)+lnT_i])
        update_dual_data_value!(props.lnρ[i], props.ind_vars[(i-1)*(sm.nvars)+lnρ_i])
        update_dual_data_value!(props.lnr[i], props.ind_vars[(i-1)*(sm.nvars)+lnr_i])
        update_dual_data_value!(props.L[i], props.ind_vars[(i-1)*(sm.nvars)+L_i])
        for j in 1:sm.network.nspecies
            update_dual_data_value!(props.xa[i,j],
                            props.ind_vars[(i-1)*(sm.nvars)+(sm.nvars - sm.network.nspecies + j)])
            props.xa_dual[i,j] = get_local_dual(props.xa[i,j])
        end

        lnT = get_local_dual(props.lnT[i])
        lnρ = get_local_dual(props.lnρ[i])
        xa = @view props.xa_dual[i, :]

        # evaluate EOS
        set_EOS_resultsTρ!(sm.eos, props.eos_res_dual[i], lnT, lnρ, xa, sm.network.species_names)
        update_struct_dual_data_local(props.eos_res[i], props.eos_res_dual[i])

        # evaluate opacity
        κ_dual = get_opacity_resultsTρ(sm.opacity, lnT, lnρ, xa, sm.network.species_names)
        update_dual_data_local!(props.κ[i], κ_dual)

        # evaluate rates
        rates = @view props.rates_dual[i, :]
        set_rates_for_network!(rates, sm.network, exp(lnT), exp(lnρ), xa)
        for j in eachindex(rates)
            update_dual_data_local!(props.rates[i, j], rates[j])
        end

        # compute eps_nuc
        props.ϵ_nuc[i] = 0.0
        for j in eachindex(rates)
            props.ϵ_nuc[i] += rates[j].value * sm.network.reactions[j].Qvalue
        end
    end

    # do face values next
    Threads.@threads for i = 1:(props.nz - 1)
        eval_mixed_p1_property_log!(props.κ[i], props.κ[i + 1], props.dm[i], props.dm[i+1], props.κ_face[i])
        eval_mixed_p1_property!(props.eos_res[i].lnP, props.eos_res[i+1].lnP, props.dm[i], props.dm[i+1], props.lnP_face[i])
        eval_mixed_p1_property!(props.eos_res[i].lnρ, props.eos_res[i+1].lnρ, props.dm[i], props.dm[i+1], props.lnρ_face[i])
        eval_mixed_p1_property!(props.eos_res[i].lnT, props.eos_res[i+1].lnT, props.dm[i], props.dm[i+1], props.lnT_face[i])
        eval_mixed_p1_property!(props.eos_res[i].∇ₐ, props.eos_res[i+1].∇ₐ, props.dm[i], props.dm[i+1], props.∇ₐ_face[i])
        eval_mixed_p1_property!(props.eos_res[i].δ, props.eos_res[i+1].δ, props.dm[i], props.dm[i+1], props.δ_face[i])
        eval_mixed_p1_property!(props.eos_res[i].cₚ, props.eos_res[i+1].cₚ, props.dm[i], props.dm[i+1], props.cₚ_face[i])

        κ_face_dual = get_00_dual(props.κ_face[i])
        ρ_face_dual = exp(get_00_dual(props.lnρ_face[i]))
        T_face_dual = exp(get_00_dual(props.lnT_face[i]))
        P_face_dual = exp(get_00_dual(props.lnP_face[i]))
        ∇ₐ_face_dual = get_00_dual(props.∇ₐ_face[i])
        δ_face_dual = get_00_dual(props.δ_face[i])
        cₚ_face_dual = get_00_dual(props.cₚ_face[i])

        L₀_dual = get_00_dual(props.L[i]) * LSUN
        r_dual = exp(get_00_dual(props.lnr[i]))

        set_turb_results!(sm.turbulence, props.turb_res_dual[i],
                    κ_face_dual, L₀_dual, ρ_face_dual, P_face_dual, T_face_dual, r_dual,
                    δ_face_dual, cₚ_face_dual, ∇ₐ_face_dual, props.m[i])
        update_struct_dual_data_mixed_p1(props.turb_res[i], props.turb_res_dual[i])
        
        if sm.opt.physics.freeze_D_turb_during_step
            D_turb = sm.start_step_props.turb_res_dual[i].D_turb.value # explicit D_turb
        else 
            D_turb = props.turb_res_dual[i].D_turb # implicit D_turb 
        end 
        flux_term_dual = (4π*r_dual^2*ρ_face_dual)^2*D_turb/
                            (0.5*(props.dm[i]+props.dm[i+1]))
        update_dual_data_mixed_p1!(props.flux_term[i], flux_term_dual)

        if get_value(props.turb_res[i].∇) < get_value(props.turb_res[i].∇ᵣ)
            props.mixing_type[i] = :convection
        else
            props.mixing_type[i] = :no_mixing
        end
    end
    evaluate_model_properties_extra(sm, props, props.extra)
end



"""
    function evaluate_one_zone_properties!(oz, props::OneZoneProperties)

Evaluates the one zone model properties `props` from the `ind_vars` array. The goal is to save the 'state' of the
OneZone so we can easily get properties like rates, eos, opacity values, and retrace if a retry is called.
This does _not_ update the mesh/ind_vars arrays.
"""
function evaluate_model_properties!(oz::OneZone, props::OneZoneProperties)
    # update independent variables
    for j = 1:(oz.network.nspecies)
        update_dual_data_value!(props.xa[j], props.ind_vars[oz.nvars - oz.network.nspecies + j])
        props.xa_dual[j] = get_local_dual(props.xa[j])
    end

    # evaluate rates
    set_rates_for_network!(props.rates_dual, oz.network, props.T, props.ρ, props.xa_dual)
    for j in eachindex(props.rates_dual)
        update_dual_data_local!(props.rates[j], props.rates_dual[j])
    end

    props.ϵ_nuc = 0.0
    for j in eachindex(props.rates_dual)
        props.ϵ_nuc += props.rates_dual[j].value * oz.network.reactions[j].Qvalue
    end
    evaluate_model_properties_extra(oz, props, props.extra)
end

"""
    function copy_mesh!(m, props_in, props_out)

Copies over the mesh quantities, i.e., `nz`, `m`, `dm`, and `ind_vars` from `props_in` into `props_out`.
"""
function copy_mesh_properties!(m, props_out, props_in)
    props_out.nz = props_in.nz
    Threads.@threads for i = 1:(props_in.nz)
        if has_mesh(m)
            props_out.m[i] = props_in.m[i]
            props_out.dm[i] = props_in.dm[i]
        end
        for j = 1:(m.nvars)
            props_out.ind_vars[(i - 1) * m.nvars + j] = props_in.ind_vars[(i - 1) * m.nvars + j]
        end
    end
end

function copy_scalar_properties!(props_out::TP, props_in::TP) where {TP<:AbstractModelProperties}
    props_out.time = props_in.time
    props_out.dt = props_in.dt
    props_out.dt_next = props_in.dt_next
    props_out.model_number = props_in.model_number
    props_out.mstar = props_in.mstar
end

function copy_scalar_properties!(props_out::OneZoneProperties, props_in::OneZoneProperties)
    props_out.time = props_in.time
    props_out.dt = props_in.dt
    props_out.dt_next = props_in.dt_next
    props_out.model_number = props_in.model_number
    props_out.T = props_in.T
    props_out.ρ = props_in.ρ
end