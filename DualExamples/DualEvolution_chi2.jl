#=
# DualEvol.jl

This notebook provides a simple example of evolving a star with dual numbers. The dual numbers are used to compute the
derivative of the luminosity with respect to the mass of the star.
=#
using Revise
using LaTeXStrings
using BenchmarkTools
using ForwardDiff
using Interpolations
using Jems.Chem
using Jems.Constants
using Jems.EOS
using Jems.Opacity
using Jems.NuclearNetworks
using Jems.Turbulence
using Jems.StellarModels
using Jems.Evolution
using Jems.Plotting
using Jems.DualSupport

##
#= Now we define the dual numbers we'll be using.
We need to use two different types of duals, one for derivatives with respect to initial parameters, and one that JEMS
uses internally. We need to specify the internal dual type here expicitly, because we need to register both dual types
with the ForwardDiff package in order to for it to know the ordering of derivatives.
Finally, we the external type is:
    ForwardDiff.Dual{external_tag, Float64, 2}
where the tag is a symbol that we register with ForwardDiff, and the number of partials is 2, one for the initial mass,
and one of the initial hydrogen fraction X.
=#
external_tag = ForwardDiff.Tag{:external, nothing}
ForwardDiff.tagcount(external_tag)  # register tag
internal_tag = ForwardDiff.Tag{:internal, nothing}
ForwardDiff.tagcount(internal_tag)
external_number_type = ForwardDiff.Dual{external_tag, Float64, 1}

##
# set up the basic properties of the model
net = NuclearNetwork([:H1, :He4, :C12, :N14, :O16], [(:kipp_rates, :kipp_pp), (:kipp_rates, :kipp_cno)])
nz = 1000
nextra = 100
eos_table = EOSTableCollector("MESA_data/eosFreeEOS_data", include_radiation = true)
low_T_collection = OpacityTableCollector("MESA_data/kap_data", "lowT_fa05_gs98") 
high_T_collection = OpacityTableCollector("MESA_data/kap_data","oplib_agss09") 
opacity = CompositeOpacity(low_T_collection, high_T_collection, 3.8, 4.2)
turbulence = Turbulence.BasicMLT(1.5)

function chi_square(logT, logL)
    # arbitrary values to fit
    return sqrt((logT-4.110)^2 + (logL - 1.06)^2)
end

# setup options for run
open("example_options.toml", "w") do file
    write(file,
        """
        [remesh]
        do_remesh = true

        [solver]
        newton_max_iter_first_step = 1000
        initial_model_scale_max_correction = 0.2
        newton_max_iter = 20
        scale_max_correction = 0.05
        solver_progress_iter = 100
        relative_correction_tolerance = 1e12
        maximum_residual_tolerance = 1e-2
        use_preconditioning = true

        [timestep]
        dt_max_increase = 2.0
        delta_R_limit = 0.01
        delta_Tc_limit = 0.01
        delta_Xc_limit = 0.005

        [termination]
        max_model_number = 50000
        min_center_X = 0.01

        [io]
        profile_interval = 50
        terminal_header_interval = 100
        terminal_info_interval = 100
        history_values = ["age", "dt", "model_number", "star_mass", "R_surf", "L_surf", "T_surf",
                                    "P_surf", "rho_surf", "X_surf", "Y_surf", "T_center", "P_center", "rho_center",
                                    "X_center", "Y_center"]

        """)
end

##
using GLMakie
GLMakie.activate!()
set_theme!(Plotting.basic_theme())
##
# Starting guess
new_logM = 0.2
solve_min_Xc = true  # run this twice with false and true to get files for plot comparing methods
if solve_min_Xc
    println("Solving for minimum Xc")
    solve_iters_done = 0
else
    non_solve_iters_done = 0
    println("Ignoring minimum Xc, just sampling grid")
end
niter_max = 6

# run loop
for i in 1:niter_max
    println("##################################################")
    println("Computing iteration $i")
    println("##################################################")

    sm = StellarModel(StellarModels.DefaultStellarEquationSet(), nz, nextra, net, eos_table, opacity, turbulence; number_type=external_number_type, internal_dual_tag=internal_tag);
    f = Figure(size=(1400,750))
    plots = [Plotting.HRPlot(f[1,1]),
            Plotting.TRhoProfile(f[1,2]),
            Plotting.KippenLine(f[2,1], xaxis=:time, time_units=:Gyr),
            Plotting.AbundancePlot(f[2,2],net,log_yscale=true, ymin=1e-3),
            Plotting.HistoryPlot(f[1,3], sm, x_name="age", y_name="X_center", othery_name="Y_center", link_yaxes=true),
            Plotting.ProfilePlot(f[2,3], sm, x_name="mass", y_name="log10_rho", othery_name="log10_T")]
    plotter = Plotting.Plotter(fig=f,plots=plots)
    n = 3
    logM_dual = ForwardDiff.Dual{external_tag}(new_logM, 1.0)  # we use the derivative to log(M) in units of Msun
    mass_dual = 10.0^logM_dual*MSUN
    X = 0.7154
    StellarModels.n_polytrope_initial_condition!(n, sm, nz, X, 0.0142, 0.0, Chem.abundance_lists[:ASG_09], mass_dual,
                                                10 * RSUN; initial_dt=10 * SECYEAR)
    Evolution.compute_starting_model_properties!(sm)  # populate the stellar model with the initial condition

    #cleanup files
    StellarModels.set_options!(sm.opt, "./example_options.toml")

    # be sure things are cleaned up
    if solve_min_Xc
        solve_iters_done += 1
        rm("history_iter$(i).hdf5", force=true)
    else
        non_solve_iters_done += 1
        rm("history_iter_alt$(i).hdf5", force=true)
    end
    rm("history.hdf5", force=true)
    rm(sm.opt.io.hdf5_profile_filename; force=true)

    ## run model
    @time Evolution.do_evolution_loop!(sm, plotter=plotter);

    if solve_min_Xc
        mv(sm.opt.io.hdf5_history_filename, "history_iter$(i).hdf5")
    else
        mv(sm.opt.io.hdf5_history_filename, "history_iter_alt$(i).hdf5")
    end

    if solve_min_Xc
        history = StellarModels.get_history_dataframe_from_hdf5("history_iter$(i).hdf5");
        M_derivatives = StellarModels.get_ith_partial_history_dataframe_from_hdf5("history_iter$(i).hdf5", 1);
    else
        history = StellarModels.get_history_dataframe_from_hdf5("history_iter_alt$(i).hdf5");
        M_derivatives = StellarModels.get_ith_partial_history_dataframe_from_hdf5("history_iter_alt$(i).hdf5", 1);
    end

    ##
    #filter for main sequence and get cubic interpolant for chi_square
    Xc = history[!, "X_center"]
    logT_duals = log10.(ForwardDiff.Dual{external_tag}.(history[!, "T_surf"], M_derivatives[!, "T_surf"]));
    logL_duals = log10.(ForwardDiff.Dual{external_tag}.(history[!, "L_surf"], M_derivatives[!, "L_surf"]));
    Xc_duals = ForwardDiff.Dual{external_tag}.(history[!, "X_center"], M_derivatives[!, "X_center"]);
    filter = Xc .< 0.71 .&& Xc .> 0.01
    Xc_duals = Xc_duals[filter]
    logT_duals = logT_duals[filter]
    logL_duals = logL_duals[filter]
    itp_logT = interpolate(reverse(Xc_duals), reverse(logT_duals), SteffenMonotonicInterpolation());
    itp_logL = interpolate(reverse(Xc_duals), reverse(logL_duals), SteffenMonotonicInterpolation());

    # sample the interpolant very finely in Xc, lowest value is used as an initial guess below
    # when very close to a solution, chi has a very drastic change in derivative in a very narrow range of Xc
    # there are smarter way to do this for sure
    Xc_sample = LinRange(0.02,0.7,1000)
    chisq_sample = [chi_square(itp_logT(Xc), itp_logL(Xc)) for Xc in Xc_sample]
    min_i = argmin(chisq_sample)
    min_chisq = chisq_sample[min_i]
    @show min_chisq

    if min_chisq.value < 1e-2
        println("Minimum found, stopping iteration")
        break
    end

    # set new mass
    if min_i == 1 || min_i == length(Xc_sample) || !(solve_min_Xc)
        # minimum at the edge, use partials as is
        new_logM = logM_dual.value - min_chisq.value/min_chisq.partials[1]
        println("Minimum reached at edge or ignoring correction")
    else
        println("Locating zero of chi")
        # find actual location of minimum by locating the zero of the derivative
        # evaluate interpolant with dual numbers to get derivatives, use finite difference on
        # the derivative to do a Newton solve
        guess_Xc_min = ForwardDiff.Dual{internal_tag}(
            ForwardDiff.Dual{external_tag}(Xc_sample[min_i], 0.0), 1.0
            )
        epsilon = 1e-10
        for k in 1:5
            diff = (chi_square(itp_logT(guess_Xc_min), itp_logL(guess_Xc_min))).partials[1]
            diff_eps = (chi_square(itp_logT(guess_Xc_min+epsilon), itp_logL(guess_Xc_min+epsilon))).partials[1]
            guess_Xc_min = guess_Xc_min - diff.value*(epsilon/(diff_eps-diff))
            min_chisq = chi_square(itp_logT(guess_Xc_min.value), itp_logL(guess_Xc_min.value))
            @show min_chisq, k
        end
        new_logM = logM_dual.value - min_chisq.value/min_chisq.partials[1]
    end
    @show new_logM
end

##
using GLMakie, LaTeXStrings
set_theme!(Plotting.basic_theme())
f = Figure();
ax = Axis(f[1, 1]; xlabel=L"\log_{10}(T_\text{eff}/[K])", ylabel=L"\log_{10}(L/L_\odot)", xreversed=true)
ax_inset = Axis(f[1, 1],
    width=Relative(0.6),
    height=Relative(0.3),
    halign=0.3,
    valign=0.6)
stationary_minimum_colors = cgrad(:blues, 5)
sampled_minimum_colors = cgrad(:reds, 4)
for i in 1:solve_iters_done
    history = StellarModels.get_history_dataframe_from_hdf5("history_iter$(i).hdf5");
    # main sequence filter:
    filter = history[!, "X_center"] .< 0.71 .&& history[!, "X_center"] .> 0.01
    history = history[filter, :]
    lines!(ax, log10.(history[!, "T_surf"]), log10.(history[!, "L_surf"]), color=stationary_minimum_colors[i])
    lines!(ax_inset, log10.(history[!, "T_surf"]), log10.(history[!, "L_surf"]), color=stationary_minimum_colors[i])
end
for i in 1:non_solve_iters_done
    #below plots results ignoring 
    history = StellarModels.get_history_dataframe_from_hdf5("history_iter_alt$(i).hdf5");
    filter = history[!, "X_center"] .< 0.71 .&& history[!, "X_center"] .> 0.01
    history = history[filter, :]
    lines!(ax, log10.(history[!, "T_surf"]), log10.(history[!, "L_surf"]), color=sampled_minimum_colors[i], linestyle=:dash)
    lines!(ax_inset, log10.(history[!, "T_surf"]), log10.(history[!, "L_surf"]), color=sampled_minimum_colors[i], linestyle=:dash)
end

scatter!(ax,[4.11],[1.06], markersize=20, color=:tomato)
errorbars!(ax, [4.11], [1.06], [0.01], color=:tomato)
errorbars!(ax, [4.11], [1.06], [0.01], color=:tomato, direction=:x)
scatter!(ax_inset,[4.11],[1.06], markersize=20, color=:tomato)
errorbars!(ax_inset, [4.11], [1.06], [0.01], color=:tomato)
errorbars!(ax_inset, [4.11], [1.06], [0.01], color=:tomato, direction=:x)
axislegend(ax,
    [LineElement(color=stationary_minimum_colors[end]), LineElement(color=sampled_minimum_colors[end])],
    ["Stationary-point minimum", "Grid-sampled minimum"])
xlims!(ax_inset, 4.13, 4.09)
ylims!(ax_inset, 1.04, 1.08)
save("HR_minization.png", f)
f
