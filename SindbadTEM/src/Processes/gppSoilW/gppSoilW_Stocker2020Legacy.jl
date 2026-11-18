export gppSoilW_Stocker2020Legacy

#! format: off
@bounds @describe @units @timescale @with_kw struct gppSoilW_Stocker2020Legacy{T1,T2,T3,T4,T5} <: gppSoilW
    q::T1 = 1.0 | (0.01, 4.0) | "sensitivity of GPP to soil moisture " | "" | ""
    θstar::T2 = 0.6 | (0.1, 1.0) | "" | "" | ""
    τ_legacy::T3 = 365.0 | (30.0, 1500.0) | "e-folding time of the event-triggered drought-legacy state L_legacy (fixed, not learned; design 26)" | "day" | ""
    τ_charge::T4 = 30.0 | (1.0, 365.0) | "charging time of the legacy state: L_legacy gains f_drought / τ_charge per day (f_drought = max(0, -SPEI3 - 0.5) on catalogued drought days, else 0); 30 d: one sd·month of excess dryness adds 1" | "day" | ""
    L_scale::T5 = 2.0 | (0.1, 20.0) | "scale of the saturating legacy response legacy_g = 1 - exp(-L_legacy / L_scale) read by the legacy couplings" | "" | ""
end
#! format: on

function define(params::gppSoilW_Stocker2020Legacy, forcing, land, helpers)
    ## unpack parameters and land variables
    @unpack_gppSoilW_Stocker2020Legacy params
    @unpack_nt z_zero ⇐ land.constants

    ## initial state: no remembered drought
    gpp_f_soilW = one(q)
    L_legacy = z_zero
    legacy_g = z_zero

    ## pack land variables
    @pack_nt L_legacy ⇒ land.states
    @pack_nt (gpp_f_soilW, legacy_g) ⇒ land.diagnostics
    return land
end

function compute(params::gppSoilW_Stocker2020Legacy, forcing, land, helpers)
    ## unpack parameters and forcing
    @unpack_gppSoilW_Stocker2020Legacy params
    @unpack_nt f_drought ⇐ forcing

    ## unpack land variables
    @unpack_nt begin
        (∑w_fc, ∑w_wp) ⇐ land.properties
        soilW ⇐ land.pools
        L_legacy ⇐ land.states
        (o_one, t_two) ⇐ land.constants
    end

    ## base factor: identical arithmetic to gppSoilW_Stocker2020 (not touched by the legacy)
    SM = sum(soilW)
    max_AWC = at_least_zero(∑w_fc - ∑w_wp)
    actAWC = at_least_zero(SM - ∑w_wp)
    SM_nor = at_most_one(actAWC / max_AWC)
    tf_soilW = -q * (SM_nor - θstar)^t_two + o_one
    tmp_f_soilW = SM_nor <= θstar ? tf_soilW : one(tf_soilW)
    gpp_f_soilW = clamp_zero_one(tmp_f_soilW)

    ## event-triggered legacy state: charges on catalogued drought days (forcing f_drought > 0), decays with τ_legacy otherwise
    L_legacy = L_legacy * (o_one - o_one / τ_legacy) + f_drought / τ_charge
    legacy_g = o_one - exp(-L_legacy / L_scale)

    ## pack land variables
    @pack_nt L_legacy ⇒ land.states
    @pack_nt (gpp_f_soilW, legacy_g) ⇒ land.diagnostics
    return land
end

purpose(::Type{gppSoilW_Stocker2020Legacy}) = "Soil moisture stress on GPP potential based on Stocker (2020), unchanged, plus an event-triggered drought-legacy state (charged by the catalogued-drought forcing f_drought, fixed e-folding time) exported as legacy_g for the legacy couplings in gppPotential_MonteithLegacy and WUE_expVPDDayCo2Legacy."

@doc """
$(getModelDocString(gppSoilW_Stocker2020Legacy))

---

# Extended help

*Design (DifferentiableHybridModel design 26, 2026-11-18)*
 - `gpp_f_soilW`: exactly the arithmetic of `gppSoilW_Stocker2020`; the legacy does not act here.
 - State `L_legacy` (in `land.states`): `L(t) = L(t−1)·(1 − 1/τ_legacy) + f_drought(t)/τ_charge`, where the forcing `f_drought` is
   `max(0, −SPEI3 − 0.5)` on the days of catalogued drought months and 0 otherwise (hydrology-independent trigger), so the state moves
   only during catalogued droughts and relaxes with the fixed time `τ_legacy`. Initialised at 0.
 - Diagnostic `legacy_g = 1 − exp(−L/L_scale)` ∈ [0, 1): the saturating response read by the couplings on the next process call
   (the couplings `gppPotential_MonteithLegacy` and `WUE_expVPDDayCo2Legacy` run before this approach in the standard order, so they
   see the previous day's value; irrelevant at τ_legacy ≫ 1 d).
 - With `s_c = s_w = 0` in the couplings the whole structure reproduces the structure without the legacy bit for bit.

*Versions*
 - 1.0 on 18.11.2026 [DifferentiableHybridModel project]: event-triggered legacy state (design 26, directions D1 / D2)

*Created by*
 - DifferentiableHybridModel project (Hadi Shokati), with Claude
"""
gppSoilW_Stocker2020Legacy
