using ForwardDiff
using Jems.Turbulence

@kwdef mutable struct StellarModelProperties{TN,TLocalDual,TFullDual,TDualData, TPExtra} <: AbstractModelProperties
    # scalar quantities
    dt::TN  # Timestep of the current evolutionary step (s)
    dt_next::TN
    time::TN  # Age of the model (s)
    model_number::Int
    mstar::TN  # Total model mass (g)

    # array of the values of the independent variables, everything should be reconstructable from this (mesh dependent)
    ind_vars::Vector{TN}
    nz::Int
    m::Vector{TN}
    dm::Vector{TN}

    eos_res_dual::Vector{EOSResults{TLocalDual}}
    eos_res::Vector{EOSResults{TDualData}}

    # independent variables (duals constructed from the ind_vars array)
    # represents a staggered mesh: T, ρ and abundances are defined in the center of each cell, L and r on the outer face
    lnT::Vector{TDualData}  # [K]
    lnρ::Vector{TDualData}  # [g cm^-3]
    lnr::Vector{TDualData}  # [cm]
    L::Vector{TDualData}    # Lsun
    xa::Matrix{TDualData}   # dim-less
    xa_dual::Matrix{TLocalDual}      # only the cell duals wrt itself

    # opacity (cell centered)
    κ::Vector{TDualData}  # cm^2 g^-1

    # rates (cell centered)
    rates::Matrix{TDualData}  # g^-1 s^-1
    rates_dual::Matrix{TLocalDual}     # only cell duals wrt itself

    # face values
    lnP_face::Vector{TDualData}  # [dyne]
    lnT_face::Vector{TDualData}  # [K]
    lnρ_face::Vector{TDualData}  # [g cm^-3]
    κ_face::Vector{TDualData}    # cm^2 g^-1
    ∇ₐ_face::Vector{TDualData}   # dim-less
    ∇ᵣ_face::Vector{TDualData}   # dim-less
    δ_face::Vector{TDualData}   # dim-less
    cₚ_face::Vector{TDualData}   # erg K^-1 g^-1

    # turbulence (i.e. convection, face valued)
    turb_res_dual::Vector{TurbResults{TFullDual}}
    turb_res::Vector{TurbResults{TDualData}}

    # flux term for mixing equations (4πr^2ρ)^2 D / dm
    flux_term::Vector{TDualData}

    ϵ_nuc::Vector{TN}

    mixing_type::Vector{Symbol}

    extra::TPExtra
end

function StellarModelProperties(nvars::Int, nz::Int, nextra::Int, nrates::Int, nspecies::Int, vari::Dict{Symbol,Int},
                                ::Type{TN}, ::Type{internal_tag}, ::Type{TPExtra}) where {TN<:Real,internal_tag<:ForwardDiff.Tag, TPExtra<:AbstractPropertiesExtra}

    # define the types
    DDTYPE = DualData{nvars + 1,3 * nvars + 1,TN,internal_tag}  # full dual arrays
    TDL = typeof(ForwardDiff.Dual{internal_tag}(zero(TN), (zeros(TN, nvars))...))  # only the local duals
    TDF = typeof(ForwardDiff.Dual{internal_tag}(zero(TN), (zeros(TN, 3 * nvars))...))  # only the full duals

    # create the vector containing the independent variables
    ind_vars = zeros(TN, nvars * (nz + nextra))

    # result containers
    eos_res_dual = [EOSResults{TDL}() for i = 1:(nz + nextra)]
    eos_res = [EOSResults{DDTYPE}() for i = 1:(nz + nextra)]

    turb_res_dual = [TurbResults{TDF}() for i = 1:(nz + nextra)]
    turb_res = [TurbResults{DDTYPE}() for i = 1:(nz + nextra)]

    # unpacked ind_vars
    lnT = [DualData(nvars, TN, internal_tag; is_ind_var=true, ind_var_i=vari[:lnT]) for i in 1:(nz+nextra)]
    lnρ = [DualData(nvars, TN, internal_tag; is_ind_var=true, ind_var_i=vari[:lnρ]) for i in 1:(nz+nextra)]
    lnr = [DualData(nvars, TN, internal_tag; is_ind_var=true, ind_var_i=vari[:lnr]) for i in 1:(nz+nextra)]
    L = [DualData(nvars, TN, internal_tag; is_ind_var=true, ind_var_i=vari[:lum]) for i in 1:(nz+nextra)]
    xa = Matrix{DDTYPE}(undef,nz+nextra, nspecies)
    for k in 1:(nz+nextra)
        for i in 1:nspecies
            xa[k,i] = DualData(nvars, TN, internal_tag;
                        is_ind_var=true, ind_var_i=nvars-nspecies+i) # nvars-nspecies in here is the number of non-composition variables being solved
        end
    end

    xa_dual = zeros(TDL, nz + nextra, nspecies)
    rates_dual = zeros(TDL, nz + nextra, nrates)

    # mesh
    m = zeros(TN, nz + nextra)
    dm = zeros(TN, nz + nextra)

    # for some reason using zeros just creates a bunch of instances of the same object
    # so we just initialize a vector of undef
    lnP_face = Vector{DDTYPE}(undef, nz+nextra)#zeros(DDTYPE, nz+nextra)
    lnρ_face = Vector{DDTYPE}(undef, nz+nextra)#zeros(DDTYPE, nz+nextra)
    lnT_face = Vector{DDTYPE}(undef, nz+nextra)#zeros(DDTYPE, nz+nextra)
    κ_face = Vector{DDTYPE}(undef, nz+nextra)#zeros(DDTYPE, nz+nextra)
    ∇ₐ_face = Vector{DDTYPE}(undef, nz+nextra)#zeros(DDTYPE, nz+nextra)
    ∇ᵣ_face = Vector{DDTYPE}(undef, nz+nextra)#zeros(DDTYPE, nz+nextra)
    δ_face = Vector{DDTYPE}(undef, nz+nextra)#zeros(DDTYPE, nz+nextra)
    cₚ_face = Vector{DDTYPE}(undef, nz+nextra)#zeros(DDTYPE, nz+nextra)
    κ = Vector{DDTYPE}(undef, nz+nextra)  # zeros(DDTYPE, nz+nextra)
    flux_term = Vector{DDTYPE}(undef, nz+nextra)#zeros(DDTYPE, nz+nextra)
    mixing_type::Vector{Symbol} = repeat([:no_mixing], nz+nextra)
    for k in 1:(nz+nextra)
        lnP_face[k] = DualData(nvars, TN, internal_tag)
        lnρ_face[k] = DualData(nvars, TN, internal_tag)
        lnT_face[k] = DualData(nvars, TN, internal_tag)
        κ_face[k] = DualData(nvars, TN, internal_tag)
        ∇ₐ_face[k] = DualData(nvars, TN, internal_tag)
        ∇ᵣ_face[k] = DualData(nvars, TN, internal_tag)
        δ_face[k] = DualData(nvars, TN, internal_tag)
        cₚ_face[k] = DualData(nvars, TN, internal_tag)
        κ[k] = DualData(nvars, TN, internal_tag)
        flux_term[k] = DualData(nvars, TN, internal_tag)
    end

    rates_dual = zeros(TDL, nz + nextra, nrates)
    rates = Matrix{DDTYPE}(undef, nz + nextra, nrates)
    for k = 1:(nz + nextra)
        for i = 1:nrates
            rates[k, i] = DualData(nvars, TN, internal_tag)
        end
    end

    extra = TPExtra(nvars, nz, nextra, nrates, nspecies, vari, TN, internal_tag)

    return StellarModelProperties(; ind_vars=ind_vars, model_number=zero(Int),
                                  nz=nz, m=m, dm=dm, mstar=zero(TN),
                                  dt=zero(TN), dt_next=zero(TN), time=zero(TN),
                                  eos_res_dual=eos_res_dual,
                                  eos_res=eos_res,
                                  turb_res_dual=turb_res_dual,
                                  turb_res=turb_res,
                                  flux_term=flux_term,
                                  lnT=lnT,
                                  lnρ=lnρ,
                                  lnr=lnr,
                                  L=L,
                                  xa=xa,
                                  xa_dual=xa_dual,
                                  lnP_face=lnP_face,
                                  lnρ_face=lnρ_face,
                                  lnT_face=lnT_face,
                                  κ_face=κ_face,
                                  ∇ₐ_face=∇ₐ_face,
                                  ∇ᵣ_face=∇ᵣ_face,
                                  δ_face=δ_face,
                                  cₚ_face=cₚ_face,
                                  κ=κ,
                                  rates=rates,
                                  ϵ_nuc=zeros(TN, nz + nextra),
                                  rates_dual=rates_dual,
                                  mixing_type=mixing_type,
                                  extra=extra)
end

@kwdef mutable struct OneZoneProperties{TN,TDual,TDualData,TPExtra} <: AbstractModelProperties
    # scalar quantities
    dt::TN  # Timestep of the current evolutionary step (s)
    dt_next::TN
    time::TN  # Age of the model (s)
    model_number::Int
    nz = 1  # duh; however  solver needs to know what nz is
    mstar = 0

    # T and ρ for the zone
    T::TN
    ρ::TN

    # array of the values of the independent variables, everything should be reconstructable from this (mesh dependent)
    ind_vars::Vector{TN}

    # independent variables (duals constructed from the ind_vars array)
    xa::Vector{TDualData}   # dim-less
    xa_dual::Vector{TDual}      # only the cell duals wrt itself

    # rates
    rates::Vector{TDualData}  # g^-1 s^-1
    rates_dual::Vector{TDual}     # only cell duals wrt itself

    ϵ_nuc::TN

    extra::TPExtra
end

function OneZoneProperties(nvars::Int, nrates::Int, nspecies::Int,
                            ::Type{TN}, ::Type{internal_tag}, ::Type{TPExtra}) where {TN<:Real, internal_tag<:ForwardDiff.Tag, TPExtra<:AbstractPropertiesExtra}
    # define the types
    DDTYPE = DualData{nvars + 1,3 * nvars + 1,TN, internal_tag}  # full dual arrays
    TDL = typeof(ForwardDiff.Dual{internal_tag}(zero(TN), (zeros(TN, nvars))...))  # only the local duals

    # create the vector containing the independent variables
    ind_vars = zeros(TN, nvars)

    xa_dual = zeros(TDL, nvars)
    xa = Vector{DDTYPE}(undef, nspecies)
    for j = 1:nspecies
        xa[j] = DualData(nvars, TN, internal_tag; is_ind_var=true, ind_var_i=nvars - nspecies + j)
    end
    rates_dual = zeros(TDL, nrates)
    rates = Vector{DDTYPE}(undef, nrates)
    for k = 1:nrates
        rates[k] = DualData(nvars, TN, internal_tag)
    end

    extra = TPExtra(nvars, 1, 0, nrates, nspecies, Dict(), TN, internal_tag)

    return OneZoneProperties(; ind_vars=ind_vars, model_number=zero(Int), dt=zero(TN), dt_next=zero(TN), time=zero(TN),
                             xa=xa, xa_dual=xa_dual, rates=rates, rates_dual=rates_dual, T=zero(TN), ρ=zero(TN),
                             ϵ_nuc=zero(TN),extra=extra)
end