export WUE_expVPDDayCo2Legacy

#! format: off
@bounds @describe @units @timescale @with_kw struct WUE_expVPDDayCo2Legacy{T1,T2,T3,T4,T5,T6} <: WUE
    WUE_one_hpa::T1 = 9.2 | (2.0, 20.0) | "WUE at 1 hpa VPD" | "gC/mmH2O" | ""
    κ::T2 = 0.4 | (0.06, 0.7) | "" | "kPa-1" | ""
    base_ambient_CO2::T3 = 380.0 | (300.0, 500.0) | "" | "ppm" | ""
    sat_ambient_CO2::T4 = 500.0 | (10.0, 2000.0) | "" | "ppm" | ""
    kpa_to_hpa::T5 = 10.0 | (-Inf, Inf) | "unit conversion kPa to hPa" | "" | ""
    s_w::T6 = 0.0 | (-0.5, 0.5) | "two-sided drought-legacy sensitivity of the water-use efficiency: WUE × (1 + s_w · legacy_g); 0 = identical to WUE_expVPDDayCo2 (design 26, direction D2)" | "fraction" | ""
end
#! format: on

function compute(params::WUE_expVPDDayCo2Legacy, forcing, land, helpers)
    ## unpack parameters and forcing
    @unpack_WUE_expVPDDayCo2Legacy params
    @unpack_nt f_VPD_day ⇐ forcing

    ## unpack land variables
    @unpack_nt begin
        ambient_CO2 ⇐ land.states
        legacy_g ⇐ land.diagnostics
        o_one ⇐ land.constants
    end

    ## calculate variables (identical to WUE_expVPDDayCo2), then the legacy factor (s_w = 0 → factor exactly 1)
    WUENoCO2 = WUE_one_hpa * exp(κ * -(f_VPD_day))
    fCO2_CO2 = one(ambient_CO2) + (ambient_CO2 - base_ambient_CO2) / (ambient_CO2 - base_ambient_CO2 + sat_ambient_CO2)
    WUE = WUENoCO2 * fCO2_CO2 * (o_one + s_w * legacy_g)

    ## pack land variables
    @pack_nt WUENoCO2 ⇒ land.diagnostics
    @pack_nt WUE ⇒ land.diagnostics
    return land
end

purpose(::Type{WUE_expVPDDayCo2Legacy}) = "WUE as a function of WUE at 1 hPa, daily VPD and CO₂ (WUE_expVPDDayCo2), multiplied by a two-sided drought-legacy factor (1 + s_w · legacy_g) driven by the event-triggered legacy state of gppSoilW_Stocker2020Legacy."

@doc """
$(getModelDocString(WUE_expVPDDayCo2Legacy))

---

# Extended help

*Design (DifferentiableHybridModel design 26, direction D2)*
 - `WUE = WUE_expVPDDayCo2 · (1 + s_w · legacy_g)`: with GPP demand-limited, a positive `s_w` lowers transpiration (= GPP / WUE) after
   droughts at unchanged GPP (conservative water use); two-sided; `s_w = 0` reproduces `WUE_expVPDDayCo2` bit for bit.

*Versions*
 - 1.0 on 18.11.2026 [DifferentiableHybridModel project]

*Created by*
 - DifferentiableHybridModel project (Hadi Shokati), with Claude
"""
WUE_expVPDDayCo2Legacy
