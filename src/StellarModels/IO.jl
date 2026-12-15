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
const α_Λ_FACTOR = Ref{Float64}(2.0)
const α_s_FACTOR = Ref{Float64}()
# Always return the same five quantities, even if the diagnostic is undefined.
invalid_overshoot() = (NaN, NaN, NaN, NaN, NaN, NaN, NaN)


# ============================================================
# 1. Temperature gradient from the TDC formulation
# ============================================================

function calculate_nabla_tdc(sm::StellarModel, k::Int)

    L = get_00_dual(sm.props.L[k]) * LSUN
    γ = get_00_dual(sm.props.gamma_turb[k])

    # TDC variable: u = |sinh(gamma)|, omega = u^2
    u = abs(sinh(γ))

    m = sm.props.m[k]
    r = exp(get_00_dual(sm.props.lnr[k]))

    if k == sm.props.nz

        P = get_00_dual(sm.props.eos_res[k].P)
        ρ = get_00_dual(sm.props.eos_res[k].ρ)
        T = get_00_dual(sm.props.eos_res[k].T)
        κ = get_00_dual(sm.props.κ[k])
        cₚ = get_00_dual(sm.props.eos_res[k].cₚ)
        ∇ₐ = get_00_dual(sm.props.eos_res[k].∇ₐ)

    else

        P = exp(get_00_dual(sm.props.lnP_face[k]))
        ρ = exp(get_00_dual(sm.props.lnρ_face[k]))
        T = exp(get_00_dual(sm.props.lnT_face[k]))
        κ = get_00_dual(sm.props.κ_face[k])
        cₚ = get_00_dual(sm.props.cₚ_face[k])
        ∇ₐ = get_00_dual(sm.props.∇ₐ_face[k])

    end

    g = CGRAV * m / r^2
    Hₚ = P / (ρ * g)

    Λ = 1 / (1 / (α_Λ_FACTOR[] * Hₚ) + 1 / r)

    k_rad = 16 * SIGMA_SB * T^3 / (3 * κ * ρ)

    α₂ = ρ * cₚ * α_s_FACTOR[] * Λ * u

    ∇ᵣ = 3 * κ * L * P / (16π * CRAD * CLIGHT * CGRAV * m * T^4)

    return ∇ₐ + (∇ᵣ - ∇ₐ) / (1 + α₂/k_rad)

end

function get_nabla_tdc(sm::StellarModel, k::Int)
    nabla = calculate_nabla_tdc(sm, k)

    return nabla isa ForwardDiff.Dual ?
        ForwardDiff.value(nabla) : nabla
end


# ============================================================
# 2. Turbulent diffusion coefficient
#
# D = Lambda/3 * sqrt(2*omega)
# omega = sinh(gamma)^2
# ============================================================

function get_D_turb(sm::StellarModel, k::Int)

    r = exp(get_value(sm.props.lnr[k]))
    P = exp(get_value(sm.props.lnP_face[k]))
    ρ = exp(get_value(sm.props.lnρ_face[k]))
    γ = get_value(sm.props.gamma_turb[k])
    m = sm.props.m[k]

    if !all(isfinite, (r, P, ρ, γ, m)) ||
       r <= 0 || P <= 0 || ρ <= 0 || m <= 0
        return NaN
    end

    g = CGRAV * m / r^2
    Hₚ = P / (ρ * g)

    Λ = 1 / (1 / (α_Λ_FACTOR[] * Hₚ) + 1 / r)

    u = abs(sinh(γ))

    D = (sqrt(2)/3) * Λ * u

    return isfinite(D) ? D : NaN

end


# ============================================================
# 3. Turbulent mixing length
# ============================================================

function get_lambda_turb(sm::StellarModel, k::Int)

    r = exp(get_value(sm.props.lnr[k]))
    P = exp(get_value(sm.props.lnP_face[k]))
    ρ = exp(get_value(sm.props.lnρ_face[k]))
    m = sm.props.m[k]

    if !all(isfinite, (r, P, ρ, m)) ||
       r <= 0 || P <= 0 || ρ <= 0 || m <= 0
        return NaN
    end

    g = CGRAV * m / r^2
    Hₚ = P / (ρ * g)

    Λ = 1 / (1 / (α_Λ_FACTOR[] * Hₚ) + 1 / r)

    return isfinite(Λ) ? Λ : NaN

end


# ============================================================
# 4. Interpolate the Schwarzschild boundary
#
# i_conv = last convective point
# i_rad  = first radiative point
# ============================================================

function interpolate_boundary_live(sm::StellarModel, i_rad::Int)

    i_conv = i_rad - 1

    logr_conv = get_value(sm.props.lnr[i_conv])
    logr_rad  = get_value(sm.props.lnr[i_rad])

    logP_conv = get_value(sm.props.lnP_face[i_conv])
    logP_rad  = get_value(sm.props.lnP_face[i_rad])

    logρ_conv = get_value(sm.props.lnρ_face[i_conv])
    logρ_rad  = get_value(sm.props.lnρ_face[i_rad])

    m_conv = sm.props.m[i_conv]
    m_rad  = sm.props.m[i_rad]

    d_conv = get_value(sm.props.turb_res[i_conv].∇ᵣ) -
             get_value(sm.props.∇ₐ_face[i_conv])

    d_rad = get_value(sm.props.turb_res[i_rad].∇ᵣ) -
            get_value(sm.props.∇ₐ_face[i_rad])

    values = (
        logr_conv, logr_rad,
        logP_conv, logP_rad,
        logρ_conv, logρ_rad,
        m_conv, m_rad,
        d_conv, d_rad
    )

    all(isfinite, values) || return nothing

    # The two points must bracket the convective-to-radiative transition.
    (d_conv > 0 && d_rad <= 0) || return nothing

    # Fractional position where nabla_rad - nabla_ad = 0.
    f = -d_conv / (d_rad - d_conv)

    isfinite(f) && 0 <= f <= 1 || return nothing

    logr_sch = logr_conv + f * (logr_rad - logr_conv)
    logP_sch = logP_conv + f * (logP_rad - logP_conv)
    logρ_sch = logρ_conv + f * (logρ_rad - logρ_conv)
    m_sch = m_conv + f * (m_rad - m_conv)

    return logr_sch, logP_sch, logρ_sch, m_sch

end


# ============================================================
# 5. Interpolate where D_turb crosses the chosen threshold
# ============================================================

function interpolate_ov_boundary(sm::StellarModel, i_ov::Int, threshold::Float64)

    i_left = i_ov - 1

    D_left = get_D_turb(sm, i_left)
    D_right = get_D_turb(sm, i_ov)

    logr_left = get_value(sm.props.lnr[i_left])
    logr_right = get_value(sm.props.lnr[i_ov])

    if !all(isfinite, (D_left, D_right, logr_left, logr_right))
        return nothing
    end

    # Require an actual threshold crossing.
    if !(D_left >= threshold && 0 <= D_right < threshold)
        return nothing
    end

    if D_right > 0

        # Logarithmic interpolation when both coefficients are positive.
        f = (log(threshold) - log(D_left)) /
            (log(D_right) - log(D_left))

    else

        # If D_right == 0, log(D_right) is undefined.
        # Use linear interpolation in D instead.
        f = (threshold - D_left) / (D_right - D_left)

    end

    if !isfinite(f) || !(0 <= f <= 1)
        return nothing
    end

    return logr_left + f * (logr_right - logr_left)

end


# ============================================================
# 6. Calculate overshoot extent
#
# Returns:
# 1. alpha_overshoot = distance / H_P
# 2. Schwarzschild radius
# 3. H_P at Schwarzschild boundary
# 4. Overshoot radius
# 5. Overshoot distance in cm
# ============================================================

function calculate_overshoot_length(sm::StellarModel)

    OVERSHOOT_THRESHOLD = 1e5

    nz_interior = sm.props.nz - 1

    # --------------------------------------------------------
    # Find the Schwarzschild boundary
    # --------------------------------------------------------

    i_Sch = nothing

    for k in 2:nz_interior

        d_conv = get_value(sm.props.turb_res[k-1].∇ᵣ) -
                 get_value(sm.props.∇ₐ_face[k-1])

        d_rad = get_value(sm.props.turb_res[k].∇ᵣ) -
                get_value(sm.props.∇ₐ_face[k])

        if isfinite(d_conv) && isfinite(d_rad) &&
           d_conv > 0 && d_rad <= 0

            i_Sch = k
            break

        end

    end

    isnothing(i_Sch) && return invalid_overshoot()

    # --------------------------------------------------------
    # Interpolate the Schwarzschild boundary
    # --------------------------------------------------------

    boundary = interpolate_boundary_live(sm, i_Sch)

    isnothing(boundary) && return invalid_overshoot()

    logr_sch, logP_sch, logρ_sch, m_sch = boundary

    if !all(isfinite, (logr_sch, logP_sch, logρ_sch, m_sch)) ||
       m_sch <= 0
        return invalid_overshoot()
    end

    r_sch = exp(logr_sch)

    # Pressure scale height at the Schwarzschild boundary
    HP_Sch = exp(logP_sch - logρ_sch) * r_sch^2 / (CGRAV * m_sch)

    if !isfinite(r_sch) || r_sch <= 0 ||
       !isfinite(HP_Sch) || HP_Sch <= 0
        return invalid_overshoot()
    end

    # --------------------------------------------------------
    # Find the first outward D_turb threshold crossing
    # --------------------------------------------------------

    i_ov = nothing

    for k in i_Sch:nz_interior

        D_left = get_D_turb(sm, k-1)
        D_right = get_D_turb(sm, k)

        if !isfinite(D_left) || !isfinite(D_right)
            return invalid_overshoot()
        end

        if D_left >= OVERSHOOT_THRESHOLD &&
           D_right < OVERSHOOT_THRESHOLD

            i_ov = k
            break

        end

    end

    # No resolved threshold crossing.
    isnothing(i_ov) && return invalid_overshoot()

    # --------------------------------------------------------
    # Calculate overshoot distance
    # --------------------------------------------------------

    logr_ov = interpolate_ov_boundary(sm, i_ov, OVERSHOOT_THRESHOLD)

    isnothing(logr_ov) && return invalid_overshoot()

    r_overshoot = exp(logr_ov)

    isfinite(r_overshoot) || return invalid_overshoot()

    # Interpolate mass at the overshooting boundary
    i_left = i_ov - 1
    logr_left = get_value(sm.props.lnr[i_left])
    logr_right = get_value(sm.props.lnr[i_ov])
    m_left = sm.props.m[i_left]
    m_right = sm.props.m[i_ov]
    
    # Fractional position of r_overshoot between the two grid points
    f_ov = (logr_ov - logr_left) / (logr_right - logr_left)
    m_overshoot = m_left + f_ov * (m_right - m_left)

    # Count only the outward extent beyond the Schwarzschild boundary.
    overshooting_distance_cm = max(0.0, r_overshoot - r_sch)

    alpha_overshoot = overshooting_distance_cm / HP_Sch

    return (
        alpha_overshoot,
        r_sch,
        HP_Sch,
        r_overshoot,
        overshooting_distance_cm, 
        m_sch / MSUN,
        m_overshoot / MSUN
    )

end


# ============================================================
# 7. Effective temperature
# ============================================================

function get_T_eff(sm::StellarModel)

    i_surf = sm.props.nz

    L_surf = get_value(sm.props.L[i_surf]) * LSUN
    r_surf = exp(get_value(sm.props.lnr[i_surf]))

    if !isfinite(L_surf) || !isfinite(r_surf) ||
       L_surf <= 0 || r_surf <= 0
        return NaN
    end

    return (L_surf / (4π * r_surf^2 * SIGMA_SB))^0.25

end
function get_helium_core_mass(sm::StellarModel; X_threshold=0.01)
    iH = sm.network.xa_index[:H1]
    nz = sm.props.nz

    Xc = get_value(sm.props.xa[1, iH])
    Xc >= X_threshold && return NaN

    k_hi = nothing
    for k in 2:nz
        if get_value(sm.props.xa[k, iH]) >= X_threshold
            k_hi = k
            break
        end
    end

    isnothing(k_hi) && return sm.props.mstar / MSUN

    k_lo = k_hi - 1

    X_lo = get_value(sm.props.xa[k_lo, iH])
    X_hi = get_value(sm.props.xa[k_hi, iH])
    m_lo = sm.props.m[k_lo]
    m_hi = sm.props.m[k_hi]

    f = (X_threshold - X_lo) / (X_hi - X_lo)
    return (m_lo + f * (m_hi - m_lo)) / MSUN
end


function get_Hp_local(sm::StellarModel, k::Int)
    r = exp(get_value(sm.props.lnr[k]))
    m = sm.props.m[k]

    if k == sm.props.nz
        P = get_value(sm.props.eos_res[k].P)
        rho = get_value(sm.props.eos_res[k].ρ)
    else
        P = exp(get_value(sm.props.lnP_face[k]))
        rho = exp(get_value(sm.props.lnρ_face[k]))
    end

    g = CGRAV * m / r^2
    return P / (rho * g)
end

const C_d = Ref{Float64}()
const γ_r = Ref{Float64}()
const EXCESS_FACTOR = Ref{Float64}()
function gammaTurb_arcsin_res(sm::StellarModel, k::Int)
    γ_face_00 = abs(get_00_dual(sm.props.gamma_turb[k]))
    ω_face_00 = (sinh(γ_face_00))^2
    dm_cell_00 = sm.props.dm[k]
    m_cell_00 = sm.props.m[k]
    # variables defined at face which are same in all cases
    r_face_00 = exp(get_00_dual(sm.props.lnr[k]))
    L_face_00  = get_00_dual(sm.props.L[k]) * LSUN

    if k == 1 
        κ_inner_face_00  = get_00_dual(sm.props.κ[k])
        P_inner_face_00 = get_00_dual(sm.props.eos_res[k].P)
        ρ_inner_face_00 = get_00_dual(sm.props.eos_res[k].ρ)
        T_inner_face_00 = get_00_dual(sm.props.eos_res[k].T)
        ∇ₐ_inner_face_00 = get_00_dual(sm.props.eos_res[k].∇ₐ)
        cₚ_inner_face_00 = get_00_dual(sm.props.eos_res[k].cₚ)

        # cell centre values of the upper cell (p1)
        κ_cc_p1  = get_p1_dual(sm.props.κ[k+1])
        P_cc_p1 = get_p1_dual(sm.props.eos_res[k+1].P)
        ρ_cc_p1 = get_p1_dual(sm.props.eos_res[k+1].ρ)
        T_cc_p1 = get_p1_dual(sm.props.eos_res[k+1].T)
        ∇ₐ_cc_p1 = get_p1_dual(sm.props.eos_res[k+1].∇ₐ)
        cₚ_cc_p1 = get_p1_dual(sm.props.eos_res[k+1].cₚ)

        # thermodynamic variables at face (00 cell)
        κ_face_00 = κ_inner_face_00 + (κ_cc_p1 - κ_inner_face_00)*(m_cell_00/(sm.props.dm[k] + 0.5* sm.props.dm[k+1]))
        P_face_00 = P_inner_face_00 + (P_cc_p1 - P_inner_face_00)*(m_cell_00/(sm.props.dm[k] + 0.5* sm.props.dm[k+1]))
        ρ_face_00 = ρ_inner_face_00 + (ρ_cc_p1 - ρ_inner_face_00)*(m_cell_00/(sm.props.dm[k] + 0.5* sm.props.dm[k+1]))
        T_face_00 = T_inner_face_00 + (T_cc_p1 - T_inner_face_00)*(m_cell_00/(sm.props.dm[k] + 0.5* sm.props.dm[k+1]))
        cₚ_face_00 = cₚ_inner_face_00 + (cₚ_cc_p1 - cₚ_inner_face_00)*(m_cell_00/(sm.props.dm[k] + 0.5* sm.props.dm[k+1]))
        ∇ₐ_face_00 = ∇ₐ_inner_face_00 + (∇ₐ_cc_p1 - ∇ₐ_inner_face_00)*(m_cell_00/(sm.props.dm[k] + 0.5* sm.props.dm[k+1]))

        # mixing term 
        F_00 = get_value(sm.props.turb_flux_cc[k])
        mixing_term = (F_00/  (0.5*sm.props.dm[k]+0.5*sm.props.dm[k+1]))

    elseif k == sm.props.nz 

        # thermodynamic variables at face (00 cell)
        P_face_00  = get_00_dual(sm.props.eos_res[k].P)
        ρ_face_00  = get_00_dual(sm.props.eos_res[k].ρ)
        T_face_00  = get_00_dual(sm.props.eos_res[k].T)
        κ_face_00  = get_00_dual(sm.props.κ[k]) 
        ∇ₐ_face_00 = get_00_dual(sm.props.eos_res[k].∇ₐ)
        cₚ_face_00 = get_00_dual(sm.props.eos_res[k].cₚ)

        # mixing term 
        F_m1 = get_value(sm.props.turb_flux_cc[k-1])
        mixing_term = -(F_m1/  (0.5*sm.props.dm[k])) 
    else 
        # thermodynamic variables at face (00 cell )
        P_face_00 = exp(get_00_dual(sm.props.lnP_face[k]))
        ρ_face_00 = exp(get_00_dual(sm.props.lnρ_face[k]))
        T_face_00 = exp(get_00_dual(sm.props.lnT_face[k]))
        κ_face_00 = get_00_dual(sm.props.κ_face[k])
        ∇ₐ_face_00 = get_00_dual(sm.props.∇ₐ_face[k])
        cₚ_face_00 = get_00_dual(sm.props.cₚ_face[k])

        #mixing term 
        F_m1 = get_value(sm.props.turb_flux_cc[k-1])
        F_00 = get_value(sm.props.turb_flux_cc[k])
        mixing_term = ((F_00 - F_m1)/  (0.5*sm.props.dm[k] + 0.5*sm.props.dm[k+1]))
    end 

    # variables derived from primary variables at face (00 cell)
    Hₚ_face_00 = P_face_00 / (ρ_face_00 * m_cell_00 * CGRAV / r_face_00^2)
    Λ_face_00 = 1 / (1 / (α_Λ_FACTOR[]*Hₚ_face_00) + 1 / r_face_00)
    ∇ᵣ_face_00 = (3 * κ_face_00 * L_face_00 * P_face_00) / (16π * CRAD * CLIGHT * CGRAV * m_cell_00 * T_face_00^4)
    τᵣ_face_00 = (cₚ_face_00 * κ_face_00 * ρ_face_00^2 * Λ_face_00^2) / (4 * (γ_r[])^2 * SIGMA_SB * T_face_00^3)
    c_s_face_00 = sqrt(P_face_00 / ρ_face_00)
    k_rad_face_00 = (16 * SIGMA_SB * T_face_00^3) / (3 * κ_face_00 * ρ_face_00)
    α₂_face_00 = ρ_face_00 * cₚ_face_00 * α_s_FACTOR[] * Λ_face_00 * abs(sinh(γ_face_00))
    α₁_face_00 = ∇ₐ_face_00 * T_face_00 * Λ_face_00 * α_s_FACTOR[] * cₚ_face_00 / Hₚ_face_00^2
    SA_face_00 = (∇ᵣ_face_00 - ∇ₐ_face_00) * (1 + α₂_face_00 / k_rad_face_00)^(-1)

    # Terms for calculating the residual 
    #omega_var_term = ((γ_face_00- abs(get_value(sm.start_step_props.gamma_turb[k]))) / sm.props.dt) * 2*sinh(γ_face_00)*cosh(γ_face_00)
    gamma_old = abs(get_value(sm.start_step_props.gamma_turb[k]))

    omega_var_term = (sinh(γ_face_00)^2- sinh(gamma_old)^2) / sm.props.dt
    source_term = α₁_face_00 * SA_face_00 * abs(sinh(γ_face_00))
    turb_dissipation_term = C_d[] * (abs(sinh(γ_face_00)))^3 / Λ_face_00
    rad_dissipation_term = ω_face_00 / τᵣ_face_00
    excess_term = C_d[] * (c_s_face_00 * EXCESS_FACTOR[])^3 / Λ_face_00



    return ForwardDiff.value(omega_var_term), ForwardDiff.value(turb_dissipation_term), ForwardDiff.value(rad_dissipation_term), ForwardDiff.value(source_term), ForwardDiff.value(mixing_term), ForwardDiff.value(excess_term)
    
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


    add_history_option!(sm, "alpha_overshoot", "H_p", sm ->calculate_overshoot_length(sm)[1], label=L"\text{Alpha_ov}\,[\alpha_{ov}]")
    add_history_option!(sm, "Sch_radius", "Rsun", sm ->calculate_overshoot_length(sm)[2], label=L"\text{Alpha_ov}\,[\alpha_{ov}]")
    add_history_option!(sm, "pressure_scale_height", "unitless", sm ->calculate_overshoot_length(sm)[3], label=L"\text{Alpha_ov}\,[\alpha_{ov}]")
    add_history_option!(sm, "ov_radius", "unitless", sm ->calculate_overshoot_length(sm)[4], label=L"\text{Alpha_ov}\,[\alpha_{ov}]")
    add_history_option!(sm, "ov_distance", "unitless", sm ->calculate_overshoot_length(sm)[5], label=L"\text{Alpha_ov}\,[\alpha_{ov}]")
    add_history_option!(sm, "T_eff", "unitless", sm ->get_T_eff(sm), label=L"\text{Alpha_ov}\,[\alpha_{ov}]")

    add_history_option!(sm, "M_Sch", "Msun", sm ->calculate_overshoot_length(sm)[6], label=L"M_\text{Sch}\,[M_\odot]")
    add_history_option!(sm, "M_mix", "Msun", sm ->calculate_overshoot_length(sm)[7], label=L"M_\text{mix}\,[M_\odot]")
    add_history_option!(sm,"M_He","Msun",sm -> get_helium_core_mass(sm; X_threshold=0.01),label=L"M_{\mathrm{He}}")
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
    add_profile_option!(sm, "turb_energy", "cm^2/s^2",(sm, k) -> sinh(get_value(sm.props.gamma_turb[k]))^2)
    add_profile_option!(sm, "velocity_turb", "cm/s",(sm, k) -> sqrt(2) * abs(sinh(get_value(sm.props.gamma_turb[k]))))
    add_profile_option!(sm, "nabla_tdc", "unitless", get_nabla_tdc)
    add_profile_option!(sm, "D_face_kuhfuss", "unitless", (sm, k) -> get_value(sm.props.D_turb[k]))
    add_profile_option!(sm, "Hp_local", "cm", get_Hp_local)
    add_profile_option!(sm, "Lambda_local", "cm", (sm, k) -> (
        Hp = get_Hp_local(sm, k);
        r = exp(get_value(sm.props.lnr[k]));
        1 / (1 / (α_Λ_FACTOR[] * Hp) + 1 / r)))
    # Geometric limiter
    add_profile_option!(sm, "limiter_ratio", "unitless", (sm, k) ->
        α_Λ_FACTOR[] * get_Hp_local(sm, k) / exp(get_value(sm.props.lnr[k])))

    # Compare reconstructed turbulent diffusivity against D_face from the solver
    add_profile_option!(sm, "D_reconstructed", "cm^2/s", (sm, k) ->k == sm.props.nz ? NaN : get_D_turb(sm, k))
    add_profile_option!(sm,"omega_var_term", "unitless", (sm,k) -> gammaTurb_arcsin_res(sm,k)[1], label="\nabla_\text{r,face}")
    add_profile_option!(sm,"turb_dissipation_term", "unitless", (sm,k) -> gammaTurb_arcsin_res(sm,k)[2], label="\nabla_\text{r,face}")
    add_profile_option!(sm,"rad_dissipation_term", "unitless", (sm,k) -> gammaTurb_arcsin_res(sm,k)[3], label="\nabla_\text{r,face}")
    add_profile_option!(sm,"source_term", "unitless", (sm,k) -> gammaTurb_arcsin_res(sm,k)[4], label="\nabla_\text{r,face}")
    add_profile_option!(sm,"mixing_term", "unitless", (sm,k) -> gammaTurb_arcsin_res(sm,k)[5], label="\nabla_\text{r,face}")
    add_profile_option!(sm,"excess_term", "unitless", (sm,k) -> gammaTurb_arcsin_res(sm,k)[6], label="\nabla_\text{r,face}")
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
    history = create_dataset(m.history_file, "history", TNUMBER, ((0, ncols), (-1, ncols)),
                             chunk=(m.opt.io.hdf5_history_chunk_size, ncols),
                             compress=m.opt.io.hdf5_history_compression_level)

    # next up, include the units for all quantities. No need to recheck columns.
    attrs(history)["column_units"] = [m.history_output_units[data_cols[i]] for i in eachindex(data_cols)]
    # Finally, place column names
    attrs(history)["column_names"] = [data_cols[i] for i in eachindex(data_cols)]
    
    if TNUMBER <: ForwardDiff.Dual
        number_of_partials = TNUMBER.parameters[3]
        dual_histories = [create_dataset(m.history_file, "history_partial_$i", TNUMBER, ((0, ncols), (-1, ncols)),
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
                if TNUMBER != Float64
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
function get_ith_partial_history_dataframe_from_hdf5(hdf5_filename, i::UInt)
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
function get_ith_partial_profile_names_from_hdf5(hdf5_filename, i::UInt)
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
