"""
    compute_starting_model_properties!(m::AbstractModel)

Evaluate the initial stellar model and populate the property buffers used to
start the first evolutionary step.
"""
function compute_starting_model_properties!(m::AbstractModel)
    if StellarModels.has_mesh(m)
        StellarModels.evaluate_model_properties!(m, m.props)
        StellarModels.cycle_props!(m)
        StellarModels.copy_scalar_properties!(m.start_step_props, m.prv_step_props)
        StellarModels.copy_mesh_properties!(m, m.start_step_props, m.prv_step_props)
        StellarModels.evaluate_model_properties!(m, m.start_step_props)
        StellarModels.copy_scalar_properties!(m.props, m.start_step_props)
        StellarModels.copy_mesh_properties!(m, m.props, m.start_step_props)
    else
        StellarModels.evaluate_model_properties!(m, m.props)
        StellarModels.cycle_props!(m)
        StellarModels.copy_scalar_properties!(m.props, m.prv_step_props)
        # copy_mesh_properties! will take care of copying the vector with the independent variables
        # even when the model formally has no mesh
        StellarModels.copy_mesh_properties!(m, m.props, m.prv_step_props)
        StellarModels.evaluate_model_properties!(m, m.props)
    end
end

"""
    prepare_step!(model, evolver)

Prepare a trial step from the last accepted model. For a `StellarModel`, this
also selects the remeshed or original-mesh retry path.
"""
function prepare_step!(m::AbstractModel, evolver::DefaultEvolver)
    if evolver.starting_new_step
        evolver.base_timestep = m.props.dt_next
        if StellarModels.has_mesh(m)
            if evolver.skip_remesh_steps_remaining > 0
                evolver.use_remeshing = false
                evolver.skip_remesh_steps_remaining -= 1
            else
                evolver.use_remeshing = m.opt.remesh.do_remesh
            end
        end
        evolver.timestep_retry_count = 0
        evolver.starting_new_step = false
    end
    StellarModels.cycle_props!(m)
    @show get_value(m.prv_step_props.xa[m.network.xa_index[:H1]])

    if StellarModels.has_mesh(m)
        if m.opt.remesh.do_remesh && evolver.use_remeshing
            StellarModels.remesher!(m)
        else
            StellarModels.copy_mesh_properties!(m, m.start_step_props,
                                                m.prv_step_props)
        end
        StellarModels.copy_scalar_properties!(m.start_step_props, m.prv_step_props)
        StellarModels.evaluate_model_properties!(m, m.start_step_props)
        m.start_step_props.dt = m.prv_step_props.dt_next
        StellarModels.copy_scalar_properties!(m.props, m.start_step_props)
        StellarModels.copy_mesh_properties!(m, m.props, m.start_step_props)
    else
        StellarModels.copy_scalar_properties!(m.props, m.prv_step_props)
        StellarModels.copy_mesh_properties!(m, m.props, m.prv_step_props)
        m.props.dt = m.prv_step_props.dt_next
    end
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

    StellarModels.evaluate_model_properties!(m, m.props)
    StellarModels.write_data(m, eltype(m.props.ind_vars))
    StellarModels.write_terminal_info(m)
    update_plotter!(plotter, m)
end

"""
    retry_step!(model, evolver, result)

Restore a failed trial and select the next recovery attempt. Returns `true`
when another attempt should be made and `false` when retries are exhausted.
"""
function retry_step!(m::AbstractModel, evolver::DefaultEvolver)
    StellarModels.uncycle_props!(m)

    if evolver.timestep_retry_count < evolver.max_timestep_retries
        evolver.timestep_retry_count += 1
        m.props.dt_next *= m.opt.timestep.dt_retry_decrease
        if StellarModels.has_mesh(m)
            mesh = evolver.use_remeshing ? "remeshed" : "original"
            println("Retrying $mesh mesh with timestep retry " *
                    "$(evolver.timestep_retry_count)/$(evolver.max_timestep_retries)")
        end
        return true
    end

    if StellarModels.has_mesh(m) && evolver.use_remeshing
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
function do_evolution_loop!(m::AbstractModel;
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
    compute_starting_model_properties!(m)

    trial_active = false
    try
        while true
            trial_active = true
            prepare_step!(m, evolver)
            result = solve_step!(m, evolver.solver)

            if !result.converged
                retrying = retry_step!(m, evolver)
                trial_active = false
                retrying && continue
                println("Terminating evolution: ", result.reason)
                break
            end

            trial_active = false
            accept_step!(m, evolver, plotter)

            terminate = StellarModels.check_termination_condition(m)
            if terminate[:stop]
                println(terminate[:reason])
                break
            end

            m.props.dt_next = StellarModels.get_dt_next(m)
        end
    finally
        trial_active && StellarModels.uncycle_props!(m)
        StellarModels.shut_down_IO!(m)
    end
    return nothing
end
