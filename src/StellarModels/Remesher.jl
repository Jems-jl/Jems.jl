"""
    remesher!

Acts on sm.start_step_props using info from sm.prv_step_props to decide whether to merge/split cells
"""
const X_INITIAL = Ref{Float64}()
function remesher!(sm::StellarModel)

    psp = sm.prv_step_props
    ssp = sm.start_step_props

    iH = sm.network.xa_index[:H1]
    X_center = get_value(psp.xa[1, iH])

    MS_started = X_center < X_INITIAL[] - 0.005

    D_FLOOR = 1e-5
    b_D = 2.0
    DM_MIN = 5e-4 * MSUN

    do_split = fill(false, psp.nz)

    for i in 1:psp.nz-1

        # Pressure criterion
        a_P = abs(
            log10(get_value(psp.eos_res[i].P)) -
            log10(get_value(psp.eos_res[i+1].P))
        )

        b_P = sm.opt.remesh.delta_log10P_split

        # Opacity criterion
        if psp.model_number < 200
            a_ρ = 0.0
            b_ρ = 1000.0
        else
            a_ρ = abs(
                log10(get_value(psp.κ[i])) -
                log10(get_value(psp.κ[i+1]))
            )
            b_ρ = 0.1
        end

        # Turbulent diffusion criterion
        if MS_started

            D_i = max(get_value(psp.D_turb[i]), D_FLOOR)
            D_ip1 = max(get_value(psp.D_turb[i+1]), D_FLOOR)

            a_D = abs(log10(D_i) - log10(D_ip1))

        else
            a_D = 0.0
        end

        # Select the larger cell
        k_split = psp.dm[i] > psp.dm[i+1] ? i : i+1

        if a_P > b_P || a_ρ > b_ρ

            do_split[k_split] = true

        elseif MS_started && a_D > b_D

            if psp.dm[k_split] >= 2 * DM_MIN
                do_split[k_split] = true
            end

        end
    end

    extra_cells = sum(do_split)

    @show psp.model_number MS_started psp.nz extra_cells
    # if allocated space is not enough, we need to reallocate everything
    if psp.nz + extra_cells > length(psp.dm)
        adjust_props_size!(sm, psp.nz + extra_cells, sm.nextra)
        # need to reassign psp and ssp since they point to the preallocated ones
        psp = sm.prv_step_props
        ssp = sm.start_step_props
        # have the garbage collector do its job right away
        GC.gc()
    end
    for i=psp.nz:-1:1
        if !do_split[i]
            # move everything upwards by extra_cells
            for j in 1:sm.nvars
                ssp.ind_vars[(i+extra_cells-1)*sm.nvars+j] = psp.ind_vars[(i-1)*sm.nvars+j]
            end
            ssp.m[i+extra_cells] = psp.m[i]
            ssp.dm[i+extra_cells] = psp.dm[i]
        else
            # split the cell and lower extra_cells by 1
            # get old values first
            dm_00 = psp.dm[i]
            var_00 = view(psp.ind_vars, ((i-1)*sm.nvars + 1):((i-1)*sm.nvars + sm.nvars))
            if i > 1
                dm_m1 = psp.dm[i-1]
                var_m1 = view(psp.ind_vars, ((i-2)*sm.nvars + 1):((i-2)*sm.nvars + sm.nvars))
            else
                dm_m1 = NaN
                var_m1 = []
            end
            if i < psp.nz
                dm_p1 = psp.dm[i+1]
                var_p1 = view(psp.ind_vars, ((i)*sm.nvars + 1):((i)*sm.nvars + sm.nvars))
            else
                dm_p1 = NaN
                var_p1 = []
            end
            # views on the new values
            varnew_low = view(ssp.ind_vars,
                              ((i+extra_cells-2)*sm.nvars+1):((i+extra_cells-2)*sm.nvars+sm.nvars))
            varnew_up = view(ssp.ind_vars,
                              ((i+extra_cells-1)*sm.nvars+1):((i+extra_cells-1)*sm.nvars+sm.nvars))
            # populate the new values based on the old ones
            remesh_splitting(sm.equation_set, sm, i, dm_m1, dm_00, dm_p1, var_m1, var_00, var_p1, varnew_low, varnew_up)

            ssp.m[i+extra_cells] = psp.m[i]
            ssp.m[i+extra_cells-1] = psp.m[i]-0.5*psp.dm[i]
            ssp.dm[i+extra_cells] = 0.5*psp.dm[i]
            ssp.dm[i+extra_cells-1] = 0.5*psp.dm[i]

            extra_cells -= 1
        end
    end
    
    if (extra_cells != 0)
        throw(AssertionError("extra_cells is not zero: $(extra_cells), cell splitting has gone wrong"))
    end

    ssp.nz = psp.nz + sum(do_split)  # set the new nz

    # we then do cell merging
    # TODO

end

function split_lnr_lnρ(sm, i, dm_m1, dm_00, dm_p1, var_m1, var_00, var_p1, varnew_low, varnew_up)

    lnρ_old = var_00[sm.vari[:lnρ]]  # we keep the same density on both new cells
    lnr_old = var_00[sm.vari[:lnr]]

    # radius of the lower cell is computed with the continuity equation
    # for i=1 we use the r=0 boundary condition as radius
    if i == 1
        r_face_below = 0
    else
        r_face_below = exp(var_m1[sm.vari[:lnr]])
    end
    r_low = (0.5*dm_00*3/(4π*exp(lnρ_old)) + r_face_below^3)^(1/3)

    varnew_low[sm.vari[:lnρ]] = lnρ_old
    varnew_low[sm.vari[:lnr]] = log(r_low)

    varnew_up[sm.vari[:lnρ]] = lnρ_old
    varnew_up[sm.vari[:lnr]] = lnr_old
end

function split_lum(sm, i, dm_m1, dm_00, dm_p1, var_m1, var_00, var_p1, varnew_low, varnew_up)
    # for the center face, we use the surface boundary condition L=0
    if i==1
        L_face_below = 0
    else
        L_face_below = var_m1[sm.vari[:lum]]
    end
    L_above = var_00[sm.vari[:lum]]

    varnew_low[sm.vari[:lum]] = 0.5*(L_face_below + L_above)
    varnew_up[sm.vari[:lum]] = L_above
end

function split_lnT(sm, i, dm_m1, dm_00, dm_p1, var_m1, var_00, var_p1, varnew_low, varnew_up)
    if i==1
        lnT_low = var_00[sm.vari[:lnT]]  # Central cell remains at the center
        lnT_cell_above = var_p1[sm.vari[:lnT]]

        mnew_up = 0.75*dm_00  # mass from the core
        mcell_above = dm_00 + 0.5*dm_p1

        lnT_up = lnT_low + (lnT_cell_above - lnT_low)*mnew_up/mcell_above
    elseif i==sm.prv_step_props.nz
        lnT_up = var_00[sm.vari[:lnT]]  # Surface remians at same temperature
        lnT_cell_below = var_m1[sm.vari[:lnT]]

        mnew_low = 0.5*dm_m1 + 0.25*dm_00  # mass of new lower cell from center of lower cell
        mup = 0.5*dm_m1 + dm_00 # mass of the surface from center of lower cell

        lnT_low = lnT_cell_below + (lnT_up - lnT_cell_below)*mnew_low/mup
    else
        lnT_cell_above = var_p1[sm.vari[:lnT]]
        lnT_cell_below = var_m1[sm.vari[:lnT]]
        lnT_old = var_00[sm.vari[:lnT]]

        mnew_low = 0.5*dm_m1+0.25*dm_00  # mass at cell center of new lower cell, from center of cell below
        mold = 0.5*dm_m1+0.5*dm_00  # old mass at cell center, from center of cell below
        lnT_low = lnT_cell_below + (lnT_old - lnT_cell_below)*mnew_low/mold

        mnew_up = 0.25*dm_00  # mass from center of cell before splitting
        mcell_above = 0.5*dm_00+0.5*dm_p1
        lnT_up = lnT_old + (lnT_cell_above - lnT_old)*mnew_up/mcell_above
    end
    varnew_low[sm.vari[:lnT]] = lnT_low
    varnew_up[sm.vari[:lnT]] = lnT_up
end

function split_xa(sm, i, dm_m1, dm_00, dm_p1, var_m1, var_00, var_p1, varnew_low, varnew_up)
    # use same composition on both cells to preserve species
    for i in 1:sm.network.nspecies
        varnew_low[sm.nvars+1-i] = var_00[sm.nvars+1-i]
        varnew_up[sm.nvars+1-i] = var_00[sm.nvars+1-i]
    end
end


"""
    adjust_props_size(sm, new_nz::Int, nextra::Int)

Returns a new StellarModelProperties object with an adjusted size. Copies over the following from the currect active
properties:

  - nz
  - dt
  - time
  - ind_vars
  - mstar
  - m
  - dm
"""
function adjust_props_size!(sm::StellarModel, new_nz::Int, nextra::Int)
    # verify that new size can contain old sm
    if sm.prv_step_props.nz > new_nz + nextra
        throw(ArgumentError("Can't fit model of size nz=$(sm.prv_step_props.nz) using new_nz=$(new_nz) and nextra=$(nextra)."))
    end

    # Get the type of number being used
    number_type = eltype(sm.props.ind_vars)
    # get dual tag
    # parameters[2] of typeof(sm.props) contains the Dual type used Internally
    # With that, parameters[1] of a ForwardDiff.Dual will give the Tag
    internal_tag = typeof(sm.props).parameters[2].parameters[1]

    # new properties object
    adj_props = build_properties_for_equation_set(sm.equation_set, sm.nvars, new_nz, nextra, sm.network,
                                       sm.vari, number_type, internal_tag)
    # backup scalar quantities
    StellarModels.copy_scalar_properties!(adj_props, sm.start_step_props)
    # copy the mesh quantities (other properties are updated later)
    StellarModels.copy_mesh_properties!(sm, adj_props, sm.start_step_props)
    sm.start_step_props = adj_props

    # also the props used later need new size:
    adj_props = build_properties_for_equation_set(sm.equation_set, sm.nvars, new_nz, nextra, sm.network,
                                       sm.vari, number_type, internal_tag)
    StellarModels.copy_scalar_properties!(adj_props, sm.props)
    StellarModels.copy_mesh_properties!(sm, adj_props, sm.props)
    sm.props = adj_props

    # prv_step_props is also reallocated to be sure all have the same size
    adj_props = build_properties_for_equation_set(sm.equation_set, sm.nvars, new_nz, nextra, sm.network,
                                       sm.vari, number_type, internal_tag)
    StellarModels.copy_scalar_properties!(adj_props, sm.prv_step_props)
    StellarModels.copy_mesh_properties!(sm, adj_props, sm.prv_step_props)
    sm.prv_step_props = adj_props

    # also the solver needs new arrays!
    sm.solver_data = build_solver_data_for_equation_set(sm.equation_set, sm.nvars, new_nz, nextra,
                                sm.solver_data.use_static_arrays, number_type, internal_tag)
end
