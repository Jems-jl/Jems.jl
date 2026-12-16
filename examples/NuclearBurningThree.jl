# In this code we will implement the three methode to make an estimation of the ionisation fraction to reduce speed

using BenchmarkTools 
using Jems.Chem # Chemical tabels for chemical compositions
using Jems.Constants # Msun etc
using Jems.EOS
using Jems.Opacity
using Jems.NuclearNetworks # nuclear networks and reaction speed like pp and cno cycli
using Jems.Turbulence # Mixing length theory 
using Jems.StellarModels # Datastructure of star, grid, initialising ...
using Jems.Evolution # differntial equations and jacobian
using Jems.Plotting # visualize

##
#=
### Model creation

We start by creating the stellar model. In this example we consider a model with 6 independent variables, two of which
correspond to composition. The independent variables here are $\ln(ρ)$, $\ln(T)$, $\ln(r)$, the luminosity $L$ and the
mass fractions of Hydrogen and Helium.

The Evolution module has pre-defined equations corresponding to these variables, which we provide here. For now, only a
simple (fully ionized) ideal gas law EOS is available. Similarly, only a simple simple electron scattering opacity equal
to $\kappa=0.2(1+X)\;[\text{cm^2\;g^{-1}}]$ is available.
=#

##

##

struct MyEOS <: EOS.AbstractEOS
end

# ------------------------------------------------------------------------
# Saha helper functions

function K(T, pres_gas, χ, u_div)
    "Calculation of the Saha equation for two states"
    return (u_div * 2 / pres_gas) * (((2 * pi * ME)^(3 / 2)) / (PLANCK_H^3)) *
           (K_BOLTZ * T)^(5 / 2) * exp(-χ / (K_BOLTZ * T))
end

function ionization(temp, pres_gas, u_div, χ)
    "Calculation of the zero points of the Saha equation"
    K_el = K(temp, pres_gas, χ, u_div)
    return sqrt(K_el / (1 + K_el))
end

# ------------------------------------------------------------------------
# Composition and mean molecular weight

function get_XY(xa::AbstractVector{TT}, species::Vector{Symbol}) where {TT<:Real}
    idx_H = findfirst(==(:H1), species)
    idx_He = findfirst(==(:He4), species)

    X = xa[idx_H]
    Y = xa[idx_He]

    return X, Y
end

function ion_frac(μ, T)
    "Calculate mean molecular weight from ionization fractions"
    eV = 1.602176634e-19 # Joules
    erg = ev * Constants.EV_TO_ERG # eV to erg 
    χ_H   = 13.598 * erg
    χ_He0 = 24.587 * erg
    χ_He1 = 54.418 * erg

    pres_gas = CGAS * T * ρ / μ

    #x_HII    = ionization(T, pres_gas, 1 / 2, χ_H)
    #ion_HeI  = ionization(T, pres_gas, 2, χ_He0)
    #ion_HeII = ionization(T, pres_gas, 1 / 2, χ_He1)

    # Tree structure to avoid negative fractions
    #x_HI    = 1 - x_HII
    #x_HeI   = 1 - ion_HeI
    #x_HeII  = ion_HeI * (1 - ion_HeII)
    #x_HeIII = ion_HeI * ion_HeII

    #E = (X * x_HII + (1 / 4) * Y * (x_HeII + 2 * x_HeIII)) * μ_0
    #μ = μ_0 / (1 + E)

    return 
end

function mean_mol(X,com = "first")
    if X = X 
        μ =

    elseif X = Y & com = "first" # The first of the two state system of HeI and HeII
        μ = 
        
    elseif X = Y & com = "second" # The second of the two state system of HeII and HeIII
        μ = 

    end
end

    

# ------------------------------------------------------------------------
# EOS evaluation for (lnT, lnρ)

function EOS.set_EOS_resultsTρ!(eos::MyEOS, r::EOSResults{TT}, lnT::TT, lnρ::TT,
                                xa::AbstractVector{TT}, species::Vector{Symbol}) where {TT<:Real}
    # See section 13.2 of Kipp
    X, Y = get_XY(xa, species)
    μ_0 = 1 / (X + Y / 4) # Mean molecular weight per nucleus (no free electrons)

    T = exp(lnT)
    ρ = exp(lnρ)

    μ_X = mean_mol(X)
    μ_Y1 = mean_mol(Y, com = "first")
    μ_Y2 = mean_mol(Y, com = "second")

    r.lnT = lnT
    r.lnρ = lnρ
    r.T = T
    r.ρ = ρ

    r.Prad = 0 # Radiation pressure

    r.P = CGAS * r.T * r.ρ / r.μ + r.Prad
    r.lnP = log(r.P)

    # TODO: Thermodynamical differantiations changing because of not costant μ 
    r.β = 1 - r.Prad / r.P # Gas pressure fraction
    r.α = 1 / r.β
    r.δ = (4 - 3 * r.β) / r.β
    r.χ_ρ = r.β
    r.χ_T = 4 - 3 * r.β
    r.u = CGAS * r.T / r.μ * (3 / 2 + 3 * (1 - r.β) / r.β)
    r.cₚ = CGAS / r.μ * (3 / 2 + 3 * (4 + r.β) * (1 - r.β) * r.α^2 + r.δ * r.α)
    r.∇ₐ = CGAS * r.δ / (r.β * r.μ * r.cₚ)
    r.Γ₁ = 1 / (r.α - r.δ * r.∇ₐ)
end

# ------------------------------------------------------------------------
##
res = EOS.EOSResults{Float64}()
eos = MyEOS()
EOS.set_EOS_resultsTρ!(eos, res, log(10^6), log(1e-4),[0.5,0.5], [:H1,:He4])


##

net = NuclearNetwork([:H1, :He4, :C12, :N14, :O16], [(:kipp_rates, :kipp_pp), (:kipp_rates, :kipp_cno)])
nz = 1000 # amount of cell in the radial/mass direction
nextra = 100 # extra places to write extra variables away
#eos = EOS.IdealEOS(true) # using an idealgas equation of state
eos = MyEOS()
opacity = Opacity.SimpleElectronScatteringOpacity()
turbulence = Turbulence.BasicMLT(1.0)
sm = StellarModel(StellarModels.DefaultStellarEquationSet(), nz, nextra, net, eos, opacity, turbulence);

##
#=
### Initialize StellarModel and evaluate equations and jacobian

We do not have a working initial condition yet. We require pressure, temperature profiles. One simple available initial
condition is that of an n=1 polytrope. This sets the pressure and density and computes the temperature from the EOS. The
luminosity is initialized by assuming pure radiative transport for the temperature gradient produced by the polytrope.
Information of the model at its present and following step are required at the beginning, the function
`compute_starting_model_properties!` takes care of setting this up.
=#
n = 3
StellarModels.n_polytrope_initial_condition!(n, sm, nz, 0.7154, 0.0142, 0.0, Chem.abundance_lists[:ASG_09], MSUN,
                                             100 * RSUN; initial_dt=10 * SECYEAR)
Evolution.compute_starting_model_properties!(sm) # compites the derivatives so we can evaluate the next step

