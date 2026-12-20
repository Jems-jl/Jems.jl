using HDF5
using DataFrames
using Printf

export add_history_option, add_profile_option,
       history_output_units, history_output_functions, history_output_labels,
       profile_output_units, profile_output_functions, profile_output_labels

function add_history_option!(m, name, unit, func; label::Union{LaTeXStrings.LaTeXString, String}="")
    if haskey(m.history_output_units, name)
        throw(ArgumentError("Key $name is already part of the history output options"))
    end
    m.history_output_units[name] = unit
    m.history_output_functions[name] = func
    if label == ""
        m.history_output_labels[name] = name
    else
        m.history_output_labels[name] = label
    end
end

function setup_model_history_functions!(sm::StellarModel)
    # general properties
    add_history_option!(sm, "age", "year", sm -> sm.props.time / SECYEAR, label=L"\text{age}\,[\text{yr}]")
    add_history_option!(sm, "dt", "year", sm -> sm.props.dt / SECYEAR, label=L"\Delta t\,[\text{yr}]")
    add_history_option!(sm, "model_number", "unitless", sm -> sm.props.model_number, label=L"\text{Model Number}")
    add_history_option!(sm, "star_mass", "Msun", sm -> sm.props.mstar / MSUN, label=L"\text{Mass}\,[M_\odot]")

    # surface properties
    add_history_option!(sm, "R_surf", "Rsun", sm -> exp(get_value(sm.props.lnr[sm.props.nz])) / RSUN, label=L"R_\text{surf}\,[R_\odot]")
    add_history_option!(sm, "L_surf", "Lsun", sm -> get_value(sm.props.L[sm.props.nz]), label=L"\text{surf}\,[L_\odot]")
    add_history_option!(sm, "T_surf", "K", sm -> exp(get_value(sm.props.lnT[sm.props.nz])), label=L"T_\text{surf}\,[\text{K}]")
    add_history_option!(sm, "rho_surf", "g*cm^-3", sm -> exp(get_value(sm.props.lnρ[sm.props.nz])), label=L"\rho_\text{surf}\,[\text{g\,cm^{-3}}]")
    add_history_option!(sm, "P_surf", "dyne", sm -> exp(get_value(sm.props.eos_res[sm.props.nz].P)), label=L"P_\text{surf}\,[\text{dyne}]")
    add_history_option!(sm, "X_surf", "unitless", sm -> get_value(sm.props.xa[sm.props.nz, sm.network.xa_index[:H1]]), label=L"X_\text{surf}")
    add_history_option!(sm, "Y_surf", "unitless", sm -> get_value(sm.props.xa[sm.props.nz, sm.network.xa_index[:He4]]), label=L"Y_\text{surf}")

    # central properties
    add_history_option!(sm, "T_center", "K", sm -> exp(get_value(sm.props.lnT[1])), label=L"T_\text{c}\,[\text{K}]")
    add_history_option!(sm, "rho_center", "g*cm^-3", sm -> exp(get_value(sm.props.lnρ[1])), label=L"\rho_\text{c}\,[\text{g\,cm^{-3}}]")
    add_history_option!(sm, "P_center", "dyne", sm -> get_value(sm.props.eos_res[1].P), label=L"P_\text{c}\,[\text{dyne}]")
    add_history_option!(sm, "X_center", "unitless", sm -> get_value(sm.props.xa[1, sm.network.xa_index[:H1]]), label=L"X_\text{c}")
    add_history_option!(sm, "Y_center", "unitless", sm -> get_value(sm.props.xa[1, sm.network.xa_index[:He4]]), label=L"Y_\text{c}")

    # add species
    for j in eachindex(sm.network.species_names)
        species = sm.network.species_names[j]
        add_history_option!(sm, String(species)*"_center", "unitless",
            sm -> get_value(sm.props.xa[1,sm.network.xa_index[species]]), label="$(String(species))_\\text{c}")
        add_history_option!(sm, String(species)*"_surf", "unitless",
            sm -> get_value(sm.props.xa[sm.props.nz,sm.network.xa_index[species]]), label="$(String(species))_\\text{s}")
    end
end


function setup_model_history_functions!(oz::OneZone)
    # general properties
    add_history_option!(oz, "age", "year", oz -> oz.props.time / SECYEAR, label=L"\text{Age}\,[\text{yr}]")
    add_history_option!(oz, "dt", "year", oz -> oz.props.dt / SECYEAR, label=L"\Delta t\,[\text{yr}]")
    add_history_option!(oz, "model_number", "unitless", oz -> oz.props.model_number, label="\text{Model Number}")

    add_history_option!(oz, "T", "K", oz -> oz.props.T, label=L"T\,[\text{K}]")
    add_history_option!(oz, "rho", "g*cm^-3", oz -> oz.props.ρ, label=L"\rho\,[\text{g\,cm^{-3}}]")
    for j in eachindex(oz.network.species_names)
        species = oz.network.species_names[j]
        add_history_option!(oz, String(species), "unitless", oz -> get_value(oz.props.xa[oz.network.xa_index[species]]))
    end
end

function add_profile_option!(m, name, unit, func; label::Union{LaTeXStrings.LaTeXString, String}="")
    if haskey(m.profile_output_units, name)
        throw(ArgumentError("Key $name is already part of the history output options"))
    end
    m.profile_output_units[name] = unit
    m.profile_output_functions[name] = func
    if label == ""
        m.profile_output_labels[name] = name
    else
        m.profile_output_labels[name] = label
    end
end

function setup_model_profile_functions!(sm::StellarModel)
    # general properties
    add_profile_option!(sm, "zone", "unitless", (sm, k) -> k, label=L"\text{Zone}")
    add_profile_option!(sm, "mass", "Msun", (sm, k) -> sm.props.m[k] / MSUN, label=L"\text{Mass}\,[M_\odot]")
    add_profile_option!(sm, "dm", "Msun", (sm, k) -> sm.props.dm[k] / MSUN, label=L"\Delta m\,[M_\odot]")

    # thermodynamic properties
    add_profile_option!(sm, "log10_r", "log10(Rsun)", (sm, k) -> get_value(sm.props.lnr[k]) * log10(ℯ) - log10(RSUN), label=L"\log_{10}(r/R_\odot)")
    add_profile_option!(sm, "log10_P", "log10(dyne)", (sm, k) -> log10(get_value(sm.props.eos_res[k].P)), label=L"\log_{10}(P/[\text{dyne}])")
    add_profile_option!(sm, "log10_T", "log10(K)", (sm, k) -> get_value(sm.props.lnT[k]) * log10(ℯ), label=L"\log_{10}(T/[\text{K}])")
    add_profile_option!(sm, "log10_rho", "log10_(g*cm^-3)", (sm, k) -> get_value(sm.props.lnρ[k]) * log10(ℯ), label=L"\log_{10}(\rho/[\text{g\,cm^{-3}}])")
    add_profile_option!(sm, "luminosity", "Lsun", (sm, k) -> get_value(sm.props.L[k]), label=L"L/L_\odot")

    # abundances
    add_profile_option!(sm, "X", "unitless", (sm, k) -> get_value(sm.props.xa[k, sm.network.xa_index[:H1]]), label=L"X")
    add_profile_option!(sm, "Y", "unitless", (sm, k) -> get_value(sm.props.xa[k, sm.network.xa_index[:He4]]), label=L"Y")

    # temperature gradients
    add_profile_option!(sm, "nabla_a_face", "unitless", (sm, k) -> get_value(sm.props.∇ₐ_face[k]), label=L"\nabla_\text{a,face}")
    add_profile_option!(sm, "nabla_r_face", "unitless", (sm, k) -> get_value(sm.props.turb_res[k].∇ᵣ), label=L"\nabla_\text{r,face}")
    add_profile_option!(sm, "nabla_face", "unitless", (sm, k) -> get_value(sm.props.turb_res[k].∇), label=L"\nabla_\text{face}")
    add_profile_option!(sm, "D_face", "cm^2*s^{-1}", (sm, k) -> get_value(sm.props.turb_res[k].D_turb), label=L"D_\text{face}\,[\text{cm^2\,s^{-1}}]")
end
# StellarModel has profile information
function has_profiles(sm::StellarModel)
    return true
end
# One zone does not have profile info
function has_profiles(oz::OneZone)
    return false
end

function init_IO(m::AbstractModel)
    setup_model_history_functions!(m)
    if has_profiles(m)
        setup_model_profile_functions!(m)
    end
end

"""
    create_output_files(sm::StellarModel)

Creates output files for history and profile data
"""
function create_output_files!(m::AbstractModel, ::Type{TNUMBER}=Float64) where {TNUMBER}
    if m.output_files_created && m.props.model_number != 0
        # preserve the already created files
        # it is assumed that when model_number == 0 we always need to create the files again
        return
    end

    # remove any matching files if present
    rm(m.opt.io.hdf5_history_filename; force=true)
    if has_profiles(m)
        rm(m.opt.io.hdf5_profile_filename; force=true)
    end

    # Create history file
    mkpath(dirname(m.opt.io.hdf5_history_filename))
    m.history_file = h5open(m.opt.io.hdf5_history_filename, "w")
    data_cols = m.opt.io.history_values
    ncols = length(data_cols)

    # verify validity of column names
    for i in eachindex(data_cols)
        if data_cols[i] ∉ keys(m.history_output_functions)
            throw(ArgumentError("Invalid name for history data column, :$(data_cols[i])"))
        end
    end

    # Create history dataset in HDF5 file
    # Dataset is created with size (0, ncols), we will add rows by using the HDF5.set_extent_dims function
    # the (-1, ncols) is used to define the maximum extent of the dataset, -1 indicates that it is unbound
    # in number of rows. The chunk size is used for compression. Smaller chunk sizes will result in worse
    # compression but faster writes.
    # The compression level can be anywhere between 0 and 9, 0 being no compression 9 being the highest.
    # Compression is lossless.

    history = create_dataset(m.history_file, "history", Float64, ((0, ncols), (-1, ncols)),
                             chunk=(m.opt.io.hdf5_history_chunk_size, ncols),
                             compress=m.opt.io.hdf5_history_compression_level)

    # next up, include the units for all quantities. No need to recheck columns.
    attrs(history)["column_units"] = [m.history_output_units[data_cols[i]] for i in eachindex(data_cols)]
    # Finally, place column names
    attrs(history)["column_names"] = [data_cols[i] for i in eachindex(data_cols)]
    
    if TNUMBER <: ForwardDiff.Dual
        number_of_partials = TNUMBER.parameters[3]
        dual_histories = [create_dataset(m.history_file, "history_partial_$i", Float64, ((0, ncols), (-1, ncols)),
                                         chunk=(m.opt.io.hdf5_history_chunk_size, ncols),
                                         compress=m.opt.io.hdf5_history_compression_level)
                          for i = 1:number_of_partials]
        for dual_history in dual_histories
            attrs(dual_history)["column_units"] = [m.history_output_units[data_cols[i]] for i in eachindex(data_cols)]
            attrs(dual_history)["column_names"] = [data_cols[i] for i in eachindex(data_cols)]
        end
    end

    if (!m.opt.io.hdf5_history_keep_open)
        close(m.history_file)
    end

    if !has_profiles(m)
        m.output_files_created = true
        return
    end
    
    # Create profile file
    mkpath(dirname(m.opt.io.hdf5_profile_filename))
    m.profiles_file = h5open(m.opt.io.hdf5_profile_filename, "w")
    data_cols = m.opt.io.profile_values
    # verify validity of column names
    for i in eachindex(data_cols)
        if data_cols[i] ∉ keys(m.profile_output_functions)
            throw(ArgumentError("Invalid name for profile data column, :$(data_cols[i])"))
        end
    end
    if (!m.opt.io.hdf5_profile_keep_open)
        close(m.profiles_file)
    end

    m.output_files_created = true
end

function shut_down_IO!(m)
    if (m.opt.io.hdf5_history_keep_open)
        close(m.history_file)
    end
    if has_profiles(m)
        if (m.opt.io.hdf5_profile_keep_open)
            close(m.profiles_file)
        end
    end
end

"""
    write_data(sm::StellarModel)

Saves data (history/profile) for the current model, as required by the settings in `sm.opt.io`.
"""
function write_data(m::AbstractModel, ::Type{TNUMBER}=Float64) where {TNUMBER}
    # do history
    if (m.opt.io.history_interval > 0)
        file_exists = isfile(m.opt.io.hdf5_history_filename)
        if !file_exists
            throw(ErrorException("History file does not exist at $(m.opt.io.hdf5_history_filename)"))
        end
        if (m.props.model_number % m.opt.io.history_interval == 0)
            if (!m.opt.io.hdf5_history_keep_open)
                m.history_file = h5open(m.opt.io.hdf5_history_filename, "r+")
            end
            data_cols = m.opt.io.history_values
            ncols = length(data_cols)

            # after being sure the header is there,...
            history = m.history_file["history"]
            HDF5.set_extent_dims(history, (size(history)[1] + 1, ncols))
            if TNUMBER <: ForwardDiff.Dual
                dual_histories = [m.history_file["history_partial_$i"] for i = 1:TNUMBER.parameters[3]]
                for dual_history in dual_histories
                    HDF5.set_extent_dims(dual_history, (size(dual_history)[1] + 1, ncols))
                end
            end
            # ...print the data
            for i in eachindex(data_cols)
                this_value = m.history_output_functions[data_cols[i]](m)
                if this_value isa ForwardDiff.Dual
                    history[end, i] = this_value.value
                elseif this_value isa Number  # some properties might be plain numbers
                    history[end, i] = this_value
                else
                    throw(ArgumentError("History output function for column $(data_cols[i]) does not return a Number or ForwardDiff.Dual"))
                end
                if TNUMBER <: ForwardDiff.Dual
                    if this_value isa ForwardDiff.Dual
                        for (k, dual_history) in enumerate(dual_histories)
                            dual_history[end, i] = m.history_output_functions[data_cols[i]](m).partials[k]
                        end
                    elseif this_value isa Number
                        for (k, dual_history) in enumerate(dual_histories)
                            dual_history[end, i] = NaN  # if the value is not a dual, partials are not defined
                        end
                    else
                    end
                end
            end
            if (!m.opt.io.hdf5_history_keep_open)
                close(m.history_file)
            end
        end
    end

    if !has_profiles(m)
        return
    end

    # do profile
    if (m.opt.io.profile_interval > 0)
        file_exists = isfile(m.opt.io.hdf5_profile_filename)
        if !file_exists  # create file if it doesn't exist yet
            throw(ErrorException("Profile file does not exist at $(m.opt.io.hdf5_profile_filename)"))
        end
        if (m.props.model_number % m.opt.io.profile_interval == 0)
            if (!m.opt.io.hdf5_profile_keep_open)
                m.profiles_file = h5open(m.opt.io.hdf5_profile_filename, "r+")
            end
            data_cols = m.opt.io.profile_values
            ncols = length(data_cols)
            # Save current profile
            profile = create_dataset(m.profiles_file,
                                     "$(lpad(m.props.model_number,m.opt.io.hdf5_profile_dataset_name_zero_padding,"0"))",
                                     Float64, ((m.props.nz, ncols), (m.props.nz, ncols));
                                     chunk=(m.opt.io.hdf5_profile_chunk_size, ncols),
                                     compress=m.opt.io.hdf5_profile_compression_level)

            # next up, include the units for all quantities. No need to recheck columns.
            attrs(profile)["column_units"] = [m.profile_output_units[data_cols[i]] for i in eachindex(data_cols)]
            # Place column names
            attrs(profile)["column_names"] = [data_cols[i] for i in eachindex(data_cols)]


           
            if !(TNUMBER <: ForwardDiff.Dual)
                # store data
                for i in eachindex(data_cols), k = 1:(m.props.nz)
                    profile[k, i] = m.profile_output_functions[data_cols[i]](m, k)
                end
            else
                for i in eachindex(data_cols), k = 1:(m.props.nz)
                    # storing the actual profile data, not yet the partials
                    this_value = m.profile_output_functions[data_cols[i]](m, k)
                    if this_value isa ForwardDiff.Dual
                        profile[k, i] = this_value.value
                    elseif this_value isa Number
                        profile[k, i] = this_value
                    else
                        throw(ArgumentError("Profile output function for column $(colname) does not return a Number or ForwardDiff.Dual"))
                    end
                end
                number_of_partials = TNUMBER.parameters[3]
                for partial_index in 1:number_of_partials # loop over all input parameters
                    # create a new profile dual_profile for the (partial_index)th partial
                    dual_profile = create_dataset(m.profiles_file,
                        "$(lpad(m.props.model_number,m.opt.io.hdf5_profile_dataset_name_zero_padding,"0"))_partial_$partial_index",
                        Float64, ((m.props.nz, ncols), (m.props.nz, ncols));
                        chunk=(m.opt.io.hdf5_profile_chunk_size, ncols),
                        compress=m.opt.io.hdf5_profile_compression_level)
                    # next up, include the units for all quantities. No need to recheck columns.
                    attrs(dual_profile)["column_units"] = [m.profile_output_units[data_cols[i]] for i in eachindex(data_cols)]
                    # Place column names
                    attrs(dual_profile)["column_names"] = [data_cols[i] for i in eachindex(data_cols)]
                    # loop over all columns and all zones to store data
                    for i in eachindex(data_cols), k = 1:(m.props.nz)
                        #storing the partial derivatives with respect to the (partial_index)th input parameter
                        this_value = m.profile_output_functions[data_cols[i]](m, k)
                        if this_value isa ForwardDiff.Dual
                            dual_profile[k, i] = this_value.partials[partial_index]
                        elseif this_value isa Number
                            dual_profile[k, i] = NaN  # if the value is not a dual, partials are not defined
                        end
                    end
                end
            end
            if (!m.opt.io.hdf5_profile_keep_open)
                close(m.profiles_file)
            end
        end
    end
end

function write_terminal_info(sm::StellarModel; now::Bool=false)
    print_header = sm.props.model_number == 1 || sm.props.model_number % sm.opt.io.terminal_header_interval == 0 || now
    print_step_info = sm.props.model_number == 1 || sm.props.model_number % sm.opt.io.terminal_info_interval == 0 || now
    if !(print_header || print_step_info)
        return
    end

    if print_header
        header = """
            model     logdt      logL   logTeff     logPs     logρs    H_cntr     iters
            mass       age      logR     logTc     logPc     logρc   He_cntr     zones
        -------------------------------------------------------------------------------
        """
        print(header)
    end
    if print_step_info
        width = 9
        decimals = 4
        floatstr = "%#$width.$decimals" * "g "
        intstr = "%$width" * "i "
        linefmt = Printf.Format(intstr * floatstr^6 * intstr * "\n")
        Printf.format(stdout, linefmt,
                      sm.props.model_number,
                      log10(sm.props.dt / SECYEAR),
                      log10(get_value(sm.props.L[sm.props.nz])),
                      log10(ℯ) * get_value(sm.props.lnT[sm.props.nz]),
                      log10(get_value(sm.props.eos_res[sm.props.nz].P)),
                      log10(ℯ) * get_value(sm.props.lnρ[sm.props.nz]),
                      get_value(sm.props.xa[1, sm.network.xa_index[:H1]]),
                      sm.solver_data.newton_iters)
        linefmt = Printf.Format(floatstr^7 * intstr * "\n")
        Printf.format(stdout, linefmt,
                      sm.props.mstar / MSUN,
                      sm.props.time / SECYEAR,
                      log10(ℯ) * get_value(sm.props.lnr[sm.props.nz]) - log10(RSUN),
                      log10(ℯ) * get_value(sm.props.lnT[1]),
                      log10(get_value(sm.props.eos_res[1].P)),
                      log10(ℯ) * get_value(sm.props.lnρ[1]),
                      get_value(sm.props.xa[1, sm.network.xa_index[:He4]]),
                      sm.props.nz)
        println()
    end
end

function write_terminal_info(oz::OneZone; now::Bool=false)
    print_header = oz.props.model_number == 1 || oz.props.model_number % oz.opt.io.terminal_header_interval == 0 || now
    print_step_info = oz.props.model_number == 1 || oz.props.model_number % oz.opt.io.terminal_info_interval == 0 || now
    if !(print_header || print_step_info)
        return
    end

    width = 9

    if print_header
        header = """
            model     logdt       age      logT      logρ     iters
        """

        for (j, species) in enumerate(oz.network.species_names)
            if j % 6 != 1
                speciesstr = lpad(String(species), width+1)
            else
                speciesstr = lpad(String(species), width)
            end
            header *= speciesstr
            if j == oz.network.nspecies || j % 6 == 0
                header *= "\n"
            end
        end

        header *= """
        -----------------------------------------------------------
        """
        print(header)
    end
    if print_step_info
        decimals = 4
        floatstr = "%#$width.$decimals" * "g "
        intstr = "%$width" * "i "

        lines = oz.network.nspecies ÷ 6 + 1
        lastline = oz.network.nspecies % 6
        if lastline == 0
            linefmts = Vector{Printf.Format}(undef, lines)
        else
            linefmts = Vector{Printf.Format}(undef, lines + 1)
        end
        linefmts[1] = Printf.Format(intstr * floatstr^4 * intstr * "\n")

        j = oz.network.nspecies
        i = 2
        while j > 6
            linefmts[i] = Printf.Format(floatstr^6 * "\n")
            j -= 6
            i += 1
        end
        linefmts[end] = Printf.Format(floatstr^j * "\n")

        Printf.format(stdout, linefmts[1],
                      oz.props.model_number,
                      log10(oz.props.dt / SECYEAR),
                      oz.props.time / SECYEAR,
                      log10(oz.props.T),
                      log10(oz.props.ρ),
                      oz.solver_data.newton_iters)
        j = oz.network.nspecies
        i = 1
        while j > 6
            Printf.format(stdout, linefmts[i + 1], (get_value.(oz.props.xa[((i - 1) * 6 + 1):(6i)]))...)
            i += 1
            j -= 6
        end
        Printf.format(stdout, linefmts[end], (get_value.(oz.props.xa[((i - 1) * 6 + 1):end]))...)
        println()
    end
end

"""
    get_history_dataframe_from_hdf5(hdf5_filename)

Returns a DataFrame object built from an hdf5 file, named `hdf5_filename`.
"""
function get_history_dataframe_from_hdf5(hdf5_filename)
    h5open(hdf5_filename) do history_file
        return DataFrame(history_file["history"][:, :], attrs(history_file["history"])["column_names"])
    end
end

"""
    get_ith_partial_history_dataframe_from_hdf5(hdf5_filename, i)

Returns a DataFrame object built from the ith partial of an hdf5 file, named `hdf5_filename`.
"""
function get_ith_partial_history_dataframe_from_hdf5(hdf5_filename, i::Int)
    h5open(hdf5_filename) do history_file
        all_names = keys(history_file)
        if filter(name -> contains(name, "partial_$(i)"), all_names) == []
            throw(ArgumentError("No partial history found for partial index $(i)"))
        end
        return DataFrame(history_file["history_partial_$(i)"][:, :], attrs(history_file["history_partial_$(i)"])["column_names"])
    end
end

"""
    get_profile_names_from_hdf5(hdf5_filename)

Returns the column names of the profile data contained in the hdf5 file `hdf5_filename`.
"""
function get_profile_names_from_hdf5(hdf5_filename)
    h5open(hdf5_filename) do profiles_file
        all_names = keys(profiles_file)
        profile_names = filter(name -> !contains(name, "partial"), all_names)
        return profile_names
    end
end

"""
    get_ith_partial_profile_names_from_hdf5(hdf5_filename, i)

Returns the column names of the ith partial of profile data contained in the hdf5 file `hdf5_filename`.
"""
function get_ith_partial_profile_names_from_hdf5(hdf5_filename, i::Int)
    h5open(hdf5_filename) do profiles_file
        all_names = keys(profiles_file)
        if filter(name -> contains(name, "partial_$(i)"), all_names) == []
            throw(ArgumentError("No partial profile found for partial index $(i)"))
        end
        return filter(name -> contains(name, "partial_$(i)"), all_names)
    end
end


"""
    get_profile_dataframe_from_hdf5(hdf5_filename, profile_name)

Returns a DataFrame object built from an hdf5 file, named `hdf5_filename`, considering the column named `profile_name`
"""
function get_profile_dataframe_from_hdf5(hdf5_filename, profile_name)
    h5open(hdf5_filename) do profiles_file
        return DataFrame(profiles_file[profile_name][:, :], attrs(profiles_file[profile_name])["column_names"])
    end
end
