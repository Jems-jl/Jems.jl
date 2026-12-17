export get_opacity_resultsTρ

struct SimpleElectronScatteringOpacity <: AbstractOpacity end

"""
    get_opacity_resultsTP(opacity::SimpleElectronScatteringOpacity, lnT::TT, lnP::TT, xa::Vector{<:TT},
                            species::Vector{Symbol})::TT where {TT<:Real}

Evaluates the opacity of the current mixture with mass fractions `xa`, species symbols `species` (both these should be
of length `nspecies`), the natural log of temperature and pressure `lnT`, `lnP`, and the opacity law `opacity`.
"""
function get_opacity_resultsTρ(opacity::SimpleAnalyticalOpacity, lnT::TT, lnρ::TT,
                               xa::AbstractVector{<:TT}, species::Vector{Symbol})::TT where {TT<:Real}
    ρ = exp(lnρ)
    T = exp(lnT)
    iH1 = findfirst(==(:H1), species)
    iHe4 = findfirst(==(:He4), species)
    X = xa[iH1]
    Y = xa[iHe4]
    Z = 1-X-Y
    κ_es = 0.2 * (1 + X)
 
    # free-free and bound-free from Novotny 1973 (Introduction to Stellar Atmospheres and Interiors)
    g_ff = 1.0
    κ_ff = 3.68e22 * g_ff * (X+Y) * (1.0 + X) * ρ * T^(-3.5) # 3.58 of Novotny
    t_guillotine = max(1.0, 2.82 * (ρ * (1 + X))^0.2) # page 469 of Novotny
    κ_bf = (4.34e25 / t_guillotine) * Z * (1 + X) * ρ * T^(-3.5) # 3.59 of Novotny
    # H minus opacity from Hansen, Kawaler & Trimble 2004 (Stellar Interiors)
    κ_Hm = 2.5e-31 * (Z / 0.02) * sqrt(ρ) * T^9

    # Blend Hminus with bound-free and free-free in a way that prevents blowup
    return κ_es + 1.0 / (1.0 / κ_Hm + 1.0 / (κ_bf + κ_ff))
end
