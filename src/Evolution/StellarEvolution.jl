"""
    get_dt_next(sm)

Compute the next stellar timestep from changes in surface radius, temperature,
and central hydrogen abundance, subject to the configured timestep growth and
reduction limits.
"""
function get_dt_next(sm::StellarModel)
    dt_next = sm.props.dt

    radius = exp(get_value(sm.props.lnr[sm.props.nz]))
    old_radius = exp(get_value(sm.prv_step_props.lnr[sm.prv_step_props.nz]))
    delta_radius = abs(radius - old_radius) / radius

    temperature = exp(get_value(sm.props.lnT[sm.props.nz]))
    old_temperature = exp(get_value(sm.prv_step_props.lnT[sm.prv_step_props.nz]))
    delta_temperature = abs(temperature - old_temperature) / temperature

    hydrogen = get_value(sm.props.xa[1, sm.network.xa_index[:H1]])
    old_hydrogen = get_value(sm.prv_step_props.xa[1, sm.network.xa_index[:H1]])
    delta_hydrogen = abs(hydrogen - old_hydrogen)

    dt_radius = dt_next * sm.opt.timestep.delta_R_limit / delta_radius
    dt_temperature = dt_next * sm.opt.timestep.delta_Tc_limit / delta_temperature
    dt_hydrogen = dt_next * sm.opt.timestep.delta_Xc_limit / delta_hydrogen
    minimum_dt = dt_next * sm.opt.timestep.dt_max_decrease
    proposed_dt = min(sm.opt.timestep.dt_max_increase * dt_next,
                      dt_radius, dt_temperature, dt_hydrogen)
    return max(proposed_dt, minimum_dt)
end

"""
    compute_starting_model_properties!(m, evolver=DefaultEvolver())

Evaluate the initial stellar model and populate the property buffers used to
start the first evolutionary step.
"""
function compute_starting_model_properties!(m::AbstractModel,
                        evolver::DefaultEvolver=DefaultEvolver())
    hook_before_evaluate_stellar_model_properties!(m, m.props, evolver)
    StellarModels.evaluate_stellar_model_properties!(m, m.props)
    hook_after_evaluate_stellar_model_properties!(m, m.props, evolver)
    StellarModels.cycle_props!(m)
    StellarModels.copy_scalar_properties!(m.start_step_props, m.prv_step_props)
    StellarModels.copy_mesh_properties!(m, m.start_step_props, m.prv_step_props)
    hook_before_evaluate_stellar_model_properties!(m, m.start_step_props, evolver)
    StellarModels.evaluate_stellar_model_properties!(m, m.start_step_props)
    hook_after_evaluate_stellar_model_properties!(m, m.start_step_props, evolver)
    StellarModels.copy_scalar_properties!(m.props, m.start_step_props)
    StellarModels.copy_mesh_properties!(m, m.props, m.start_step_props)
end

"""
    prepare_step!(model, evolver)

Prepare a trial step from the last accepted model. For a `StellarModel`, this
also selects the remeshed or original-mesh retry path.
"""
function prepare_step!(m::AbstractModel, evolver::DefaultEvolver)
    if evolver.starting_new_step
        evolver.base_timestep = m.props.dt_next
        if evolver.skip_remesh_steps_remaining > 0
            evolver.use_remeshing = false
            evolver.skip_remesh_steps_remaining -= 1
        else
            evolver.use_remeshing = m.opt.remesh.do_remesh
        end
        evolver.timestep_retry_count = 0
        evolver.starting_new_step = false
    end
    StellarModels.cycle_props!(m)

    if m.opt.remesh.do_remesh && evolver.use_remeshing
        StellarModels.remesher!(m)
    else
        StellarModels.copy_mesh_properties!(m, m.start_step_props,
                                            m.prv_step_props)
    end

    StellarModels.copy_scalar_properties!(m.start_step_props, m.prv_step_props)
    hook_before_evaluate_stellar_model_properties!(m, m.start_step_props, evolver)
    StellarModels.evaluate_stellar_model_properties!(m, m.start_step_props)
    hook_after_evaluate_stellar_model_properties!(m, m.start_step_props, evolver)
    m.start_step_props.dt = m.prv_step_props.dt_next
    StellarModels.copy_scalar_properties!(m.props, m.start_step_props)
    StellarModels.copy_mesh_properties!(m, m.props, m.start_step_props)
end

"""
    accept_step!(model, evolver, plotter)

Accept a converged trial, advance its age and model number, write output, and
update `plotter`.
"""
function accept_step!(m::AbstractModel, evolver::DefaultEvolver, plotter)
    evolver.timestep_retry_count = 0
    evolver.starting_new_step = true
    m.props.time += m.props.dt
    m.props.model_number += 1

    hook_before_evaluate_stellar_model_properties!(m, m.props, evolver)
    StellarModels.evaluate_stellar_model_properties!(m, m.props)
    hook_after_evaluate_stellar_model_properties!(m, m.props, evolver)
    StellarModels.write_data(m, eltype(m.props.ind_vars))
    StellarModels.write_terminal_info(m)
    update_plotter!(plotter, m)
end

"""
    retry_step!(model, evolver, result)

Restore a failed trial and select the next recovery attempt. Returns `true`
when another attempt should be made and `false` when retries are exhausted.
"""
function retry_step!(m::AbstractModel, evolver::DefaultEvolver, ::NamedTuple)
    StellarModels.uncycle_props!(m)

    if evolver.timestep_retry_count < evolver.max_timestep_retries
        evolver.timestep_retry_count += 1
        m.props.dt_next *= m.opt.timestep.dt_retry_decrease
        mesh = evolver.use_remeshing ? "remeshed" : "original"
        println("Retrying $mesh mesh with timestep retry " *
                "$(evolver.timestep_retry_count)/$(evolver.max_timestep_retries)")
        return true
    end

    if evolver.use_remeshing
        evolver.use_remeshing = false
        evolver.timestep_retry_count = 0
        evolver.skip_remesh_steps_remaining = evolver.skip_remesh_steps
        m.props.dt_next = evolver.base_timestep
        println("Remeshed attempts exhausted; retrying the original mesh " *
                "with the base timestep")
        if evolver.skip_remesh_steps > 0
            println("Remeshing will remain disabled for the next " *
                    "$(evolver.skip_remesh_steps) accepted steps")
        end
        return true
    end

    return false
end



"""
    do_evolution_loop!(m; plotter=Plotting.NullPlotter(),
                       max_retries_in_a_row=10,
                       evolver=DefaultEvolver())

Evolve `m` until a built-in or user-defined termination condition is reached,
or until the nonlinear solver exhausts its recovery attempts.
"""
function do_evolution_loop!(m::StellarModel;
                            plotter::TPLOTTER=Plotting.NullPlotter(),
                            max_retries_in_a_row=10,
                            evolver=DefaultEvolver(
                                max_timestep_retries=max_retries_in_a_row,
                            )) where {TPLOTTER<:AbstractPlotter}
    evolver.timestep_retry_count = 0
    evolver.base_timestep = 0.0
    evolver.use_remeshing = m.opt.remesh.do_remesh
    evolver.starting_new_step = true
    evolver.skip_remesh_steps_remaining = 0
    StellarModels.create_output_files!(m, eltype(m.props.ind_vars))
    compute_starting_model_properties!(m, evolver)

    trial_active = false
    try
        while true
            trial_active = true
            prepare_step!(m, evolver)
            result = solve_step!(evolver.solver, m, evolver)

            if !result.converged
                retrying = retry_step!(m, evolver, result)
                trial_active = false
                retrying && continue
                println("Terminating evolution: ", result.reason)
                break
            end

            trial_active = false
            accept_step!(m, evolver, plotter)

            # Check termination conditions.
            if m.props.model_number > m.opt.termination.max_model_number
                StellarModels.write_terminal_info(m; now=true)
                println("Reached maximum model number")
                break
            end
            if exp(get_value(m.props.lnT[1])) > m.opt.termination.max_center_T
                StellarModels.write_terminal_info(m; now=true)
                println("Reached maximum central temperature")
                break
            end
            if get_value(m.props.xa[1, m.network.xa_index[:H1]]) < m.opt.termination.min_center_X
                StellarModels.write_terminal_info(m; now=true)
                println("Reached minimum central hydrogen abundance")
                break
            end

            # User-provided termination hooks run after the regular checks.
            hook_reason = hook_termination_condition(m, evolver)

            if hook_reason !== nothing
                StellarModels.write_terminal_info(m; now=true)
                println("Terminating evolution: ", hook_reason)
                break
            end

            m.props.dt_next = get_dt_next(m)
            hook_dt_next = hook_get_dt_next(m, evolver)
            hook_dt_next !== nothing && (m.props.dt_next = hook_dt_next)
        end
    finally
        trial_active && StellarModels.uncycle_props!(m)
        StellarModels.shut_down_IO!(m)
    end
    return nothing
end
