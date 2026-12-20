abstract type AbstractModelExtra end
struct NullModelExtra<:AbstractModelExtra end

function hydro_vars(extra::AbstractModelExtra)
    return [:lnρ, :lnT, :lnr, :lum]
end

function hydro_vars_scaling(extra::AbstractModelExtra)
    return [:log, :log, :log, :maxval]
end

function remesh_splitting(extra::AbstractModelExtra, sm, i, dm_m1, dm_00, dm_p1, var_m1, var_00, var_p1, varnew_low, varnew_up)
    StellarModels.split_lnr_lnρ(sm, i, dm_m1, dm_00, dm_p1, var_m1, var_00, var_p1, varnew_low, varnew_up)
    StellarModels.split_lum(sm, i, dm_m1, dm_00, dm_p1, var_m1, var_00, var_p1, varnew_low, varnew_up)
    StellarModels.split_lnT(sm, i, dm_m1, dm_00, dm_p1, var_m1, var_00, var_p1, varnew_low, varnew_up)
    StellarModels.split_xa(sm, i, dm_m1, dm_00, dm_p1, var_m1, var_00, var_p1, varnew_low, varnew_up)
end

function build_properties(extra::AbstractModelExtra, nvars, nz, nextra, network, vari, number_type, internal_dual_tag, properties_extra_type)
    StellarModelProperties(nvars, nz, nextra,
                                   length(network.reactions), network.nspecies, vari, number_type, internal_dual_tag, properties_extra_type)
end

# Use ThomasSolverData by default
function build_solver_data(extra::AbstractModelExtra, nvars, nz, nextra, use_static_arrays, number_type, internal_dual_tag)
    return ThomasSolverData(nvars, nz, nextra, use_static_arrays, number_type, internal_dual_tag)
end

function extra_check_termination_condition(m::AbstractModel, extra::AbstractModelExtra)
    return (reason="", stop=false)
end

function extra_get_dt_next(m::AbstractModel, extra::AbstractModelExtra)
    return floatmax() # this will be above any other suggested dt
end

abstract type AbstractPropertiesExtra end
struct NullPropertiesExtra<:AbstractPropertiesExtra end

function evaluate_model_properties_extra(m, props, props_extra::NullPropertiesExtra)
end

function evaluate_model_properties_extra(m, props, props_extra::AbstractPropertiesExtra)
    # This method must be implemented by the user for a specific subtype
    throw(MethodError(evaluate_model_properties_extra, (m, props, props_extra)))
end

function NullPropertiesExtra(nvars, nz, nextra, nrates, nspecies, vari, TN, internal_tag)
    return NullPropertiesExtra()
end