"""
    AbstractNonlinearSolver

Abstract struct for nonlinear solver strategies used to solve one evolutionary step.
"""
abstract type AbstractNonlinearSolver end

"""
    NewtonSolver

Standard Newton solver with correction limiting.
"""
struct NewtonSolver <: AbstractNonlinearSolver end


"""
    solve_step!(solver, model)

Solve one implicit evolutionary step. Returns a named tuple containing
`converged`, `reason`, and `iterations`. Model-specific methods are selected by
multiple dispatch.
"""
function solve_step!(m::AbstractModel, ::NewtonSolver)
    # step loop
    m.solver_data.newton_iters = 0
    max_steps = m.props.model_number == 0 ?
        m.opt.solver.newton_max_iter_first_step :
        m.opt.solver.newton_max_iter
    corr = @view m.solver_data.solver_corr[1:m.nvars*m.props.nz]
    equs = @view m.solver_data.eqs_numbers[1:m.nvars*m.props.nz]
    
    # evaluate the equations for the first step
    try 
        StellarModels.evaluate_model_properties!(m, m.props)
        eval_jacobian_eqs!(m)  # heavy lifting happens here!]
    catch e
        e isa InterruptException && rethrow()
        println("Error while evaluating initial equations")
        showerror(stdout,e)
        println()
        return (converged=false, reason=:initial_evaluation_error, iterations=0)
    end 

    for i = 1:max_steps
      
        try
            block_tridiagonal_solver!(m, m.solver_data)  # here as well

            (abs_max_corr, i_corr) = findmax(abs, corr)
            signed_max_corr = corr[i_corr]
            corr_nz = div(i_corr - 1, m.nvars) + 1
            corr_equ = mod1(i_corr, m.nvars)
            rel_corr = abs_max_corr/eps(m.props.ind_vars[i_corr])

            # scale correction
            if m.props.model_number == 0
                correction_limit = m.opt.solver.initial_model_scale_max_correction
            else
                correction_limit = m.opt.solver.scale_max_correction
            end
            correction_multiplier = 1.0
            for j in 1:m.nvars
                sub_corr = @view m.solver_data.solver_corr[j:m.nvars:(m.nvars*(m.props.nz-1)+j)]
                max_sub_corr = maximum(abs, sub_corr)
                # default to treating variable scaling as unity when doing OneZone
                if !StellarModels.has_mesh(m) || m.var_scaling[j] == :log || m.var_scaling[j] == :unity
                    correction_multiplier = min(correction_multiplier,
                                                    correction_limit/max_sub_corr)
                elseif m.var_scaling[j] == :maxval
                    sub_ind_vars = @view m.props.ind_vars[j:m.nvars:(m.nvars*(m.props.nz-1)+j)]
                    max_var_value = maximum(abs, sub_ind_vars)
                    correction_multiplier = min(correction_multiplier,
                                                    max_var_value*correction_limit/max_sub_corr)
                end
            end

            if correction_multiplier < 1.0
                corr .*= correction_multiplier
            end

            # apply correction!
            m.props.ind_vars[1:m.nvars*m.props.nz] .+= corr[1:m.nvars*m.props.nz]
            m.solver_data.newton_iters = i

            # evaluate the equations after correction and get residuals
            StellarModels.evaluate_model_properties!(m, m.props)
            eval_jacobian_eqs!(m)  # heavy lifting happens here!

            (max_res, i_res) = findmax(abs, equs)
            res_nz = div(i_res - 1, m.nvars) + 1
            res_equ =mod1(i_res, m.nvars)

            #reporting
            if m.opt.solver.report_solver_progress &&
                i % m.opt.solver.solver_progress_iter == 0
                @show m.props.model_number, i, rel_corr, signed_max_corr, corr_nz, corr_equ, max_res, res_nz, res_equ
            end
            #check if tolerances are satisfied
            if rel_corr < m.opt.solver.relative_correction_tolerance &&
                    max_res < m.opt.solver.maximum_residual_tolerance
                if m.props.model_number == 0
                    println("Found first model")
                end
                return (converged=true, reason=:converged, iterations=i)
            end
        catch e
            e isa InterruptException && rethrow()
            println("Error during Newton iteration $i")
            showerror(stdout, e)
            println()
            return (converged=false, reason=:evaluation_error, iterations=i)
        end
    end
    return (converged=false, reason=:iteration_limit,
            iterations=max_steps)
end
