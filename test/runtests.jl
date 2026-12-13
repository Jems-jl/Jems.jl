using Jems
using Jems.Interpolations
using Jems.StellarModels
using ForwardDiff
using HDF5
using Test

mutable struct DualHistoryTestModel{P} <: StellarModels.AbstractModel
    opt::StellarModels.Options
    history_file::HDF5.File
    profiles_file::HDF5.File
    props::P
    history_output_units::Dict{String,String}
    history_output_functions::Dict{String,Function}
end

@testset "Jems.jl" begin
    @testset "Bilinear Interpolation" begin
        grid_x = [0.0, 1.0, 2.0]
        grid_y = [0.0, 1.0]
        data = reshape([1.0, 2.0, 3.0, 4.0, 5.0, 6.0], (1, 3, 2))
        
        interp = build_bilinear_interpolator(grid_x, grid_y, data)
        
        i, j, u, v = get_data_position(grid_x, grid_y, 0.5, 0.3)
        result = evaluate_interp(interp, i, j, u, v)
        
        @test result ≈ 2.4 rtol=1e-2
    end
    
    @testset "Bicubic Interpolation" begin

        grid_x = [0.0, 1.0, 2.0, 3.0, 4.0]
        grid_y = [0.0, 1.0, 2.0, 3.0]
        
       
        data = zeros(1, 5, 4)
        for i in 1:5
            for j in 1:4
                data[1, i, j] = (grid_x[i]^2 + grid_y[j]^2)
            end
        end
        
        interp = build_bicubic_interpolator(grid_x, grid_y, data)
        
        i, j, u, v = get_data_position(grid_x, grid_y, 1.5, 1.5)
        result = evaluate_interp(interp, i, j, u, v)
        
        @test result ≈ 4.5 rtol=1e-1  
    end

    @testset "Dual history output" begin
        tag = ForwardDiff.Tag{:history_test,Nothing}
        dual_type = ForwardDiff.Dual{tag,Float64,1}

        mktempdir() do dir
            options = StellarModels.Options()
            options.io.hdf5_history_filename = joinpath(dir, "history.hdf5")
            options.io.hdf5_profile_filename = joinpath(dir, "profiles.hdf5")
            options.io.history_values = ["value"]
            options.io.profile_values = String[]
            options.io.profile_interval = 0
            value = ForwardDiff.Dual{tag}(2.5, 0.75)
            model = DualHistoryTestModel(
                options,
                HDF5.File(-1, ""),
                HDF5.File(-1, ""),
                (model_number=1,),
                Dict("value" => "unitless"),
                Dict{String,Function}("value" => (_ -> value)),
            )

            StellarModels.create_output_files!(model, dual_type)
            StellarModels.write_data(model, dual_type)

            h5open(options.io.hdf5_history_filename, "r") do file
                @test file["history"][:, :] == reshape([2.5], 1, 1)
                @test file["history_partial_1"][:, :] == reshape([0.75], 1, 1)
            end
        end

        @testset "Plot primal values" begin
            tag = ForwardDiff.Tag{:plot_test,Nothing}
            dual = ForwardDiff.Dual{tag}(2.5, 0.75)
            @test Jems.Plotting._plot_primal(dual) == 2.5
            @test Jems.Plotting._plot_primal(2.5) == 2.5
            @test Jems.Plotting._plot_primal.([dual, dual]) == [2.5, 2.5]

            nested_tag = ForwardDiff.Tag{:nested_plot_test,Nothing}
            nested_dual = ForwardDiff.Dual{nested_tag}(dual, 1.0)
            @test Jems.Plotting._plot_primal(nested_dual) == 2.5
        end
    end
end
