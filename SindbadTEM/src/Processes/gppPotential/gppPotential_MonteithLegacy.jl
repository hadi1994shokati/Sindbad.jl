export gppPotential_MonteithLegacy

#! format: off
@bounds @describe @units @timescale @with_kw struct gppPotential_MonteithLegacy{T1,T2} <: gppPotential
    εmax::T1 = 1.0 | (0.632, 3.2) | "Maximum Radiation Use Efficiency" | "gC/MJ" | ""
    s_c::T2 = 0.0 | (-0.5, 0.5) | "two-sided drought-legacy sensitivity of the light-use efficiency: εmax × (1 + s_c · legacy_g); 0 = identical to gppPotential_Monteith (design 26, direction D1)" | "fraction" | ""
end
#! format: on

function compute(params::gppPotential_MonteithLegacy, forcing, land, helpers)
    ## unpack parameters and forcing
    @unpack_gppPotential_MonteithLegacy params
    @unpack_nt f_PAR ⇐ forcing

    ## unpack land variables
    @unpack_nt begin
        legacy_g ⇐ land.diagnostics
        o_one ⇐ land.constants
    end

    ## potential GPP with the legacy factor on the efficiency (s_c = 0 → factor exactly 1)
    gpp_potential = εmax * f_PAR * (o_one + s_c * legacy_g)

    ## pack land variables
    @pack_nt gpp_potential ⇒ land.diagnostics
    return land
end

purpose(::Type{gppPotential_MonteithLegacy}) = "Potential GPP of Monteith (εmax × PAR) multiplied by a two-sided drought-legacy factor (1 + s_c · legacy_g) driven by the event-triggered legacy state of gppSoilW_Stocker2020Legacy."

@doc """
$(getModelDocString(gppPotential_MonteithLegacy))

---

# Extended help

*Design (DifferentiableHybridModel design 26, direction D1)*
 - `gpp_potential = εmax · f_PAR · (1 + s_c · legacy_g)`, `legacy_g` from `gppSoilW_Stocker2020Legacy` (previous day's value in the standard order).
 - `s_c` ∈ [−0.5, 0.5], two-sided (damage or compensation after droughts); `s_c = 0` reproduces `gppPotential_Monteith` bit for bit.

*Versions*
 - 1.0 on 18.11.2026 [DifferentiableHybridModel project]

*Created by*
 - DifferentiableHybridModel project (Hadi Shokati), with Claude
"""
gppPotential_MonteithLegacy
