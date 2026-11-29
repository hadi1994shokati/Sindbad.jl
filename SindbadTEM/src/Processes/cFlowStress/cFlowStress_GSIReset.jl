export cFlowStress_GSIReset

#! format: off
@bounds @describe @units @timescale @with_kw struct cFlowStress_GSIReset{T1} <: cFlowStress
    f_τ::T1 = 0.03 | (0.01, 0.10) | "contribution factor for current stressor" | "fraction" | "day"
end
#! format: on

function define(params::cFlowStress_GSIReset, forcing, land, helpers)
    @unpack_cFlowStress_GSIReset params
    @unpack_nt begin
        soilW ⇐ land.pools
        ∑w_sat ⇐ land.properties
    end
    ## Instantiate variables (identical to cFlowStress_GSI)
    eco_stressor_prev = totalS(soilW) / ∑w_sat
    slope_eco_stressor_prev = zero(eco_stressor_prev)

    @pack_nt begin
        (eco_stressor_prev, slope_eco_stressor_prev) ⇒ land.diagnostics
    end

    return land
end

function precompute(params::cFlowStress_GSIReset, forcing, land, helpers)
    @unpack_cFlowStress_GSIReset params
    @unpack_nt begin
        soilW ⇐ land.pools
        ∑w_sat ⇐ land.properties
    end
    # the only difference to cFlowStress_GSI: the two memory values of the stressor are set back to their define values at the start of every
    # run of a location (precompute runs once per location, before its spin-up). In cFlowStress_GSI they are set in define only, and the land
    # template every location starts from has already run one day of the first loaded location: every location then starts with that
    # location's first-day stressor and slope.
    # Note: soilW is at this point still the soil water of the land template (one day of the first loaded location); ∑w_sat is the location's own.
    eco_stressor_prev = totalS(soilW) / ∑w_sat
    slope_eco_stressor_prev = zero(eco_stressor_prev)

    @pack_nt begin
        (eco_stressor_prev, slope_eco_stressor_prev) ⇒ land.diagnostics
    end

    return land
end

function compute(params::cFlowStress_GSIReset, forcing, land, helpers)
    ## unpack parameters
    @unpack_cFlowStress_GSIReset params
    ## unpack land variables
    @unpack_nt begin
        (c_allocation_f_soilW, c_allocation_f_soilT, c_allocation_f_cloud,
            eco_stressor_prev, slope_eco_stressor_prev)  ⇐ land.diagnostics
    end
    ## calculate variables (identical to cFlowStress_GSI)
    # attention, the stressors are to be interepreted like this:
    #   high stressor (close to 1) means actually low stress
    #   low stressor (close to 0) means actually high stress
    eco_stressor = c_allocation_f_soilW * c_allocation_f_soilT * c_allocation_f_cloud

    # get the smoothened stressor based on contribution of previous steps using ARMA-like formulation
    slope_eco_stressor_now = eco_stressor - eco_stressor_prev
    slope_eco_stressor = (one(f_τ) - f_τ) * slope_eco_stressor_prev + f_τ * slope_eco_stressor_now

    # store them for next time
    eco_stressor_prev = eco_stressor
    slope_eco_stressor_prev = slope_eco_stressor

    ## pack land variables
    @pack_nt begin
        (
            eco_stressor, slope_eco_stressor,
            eco_stressor_prev, slope_eco_stressor_prev,
        ) ⇒ land.diagnostics
    end
    return land
end

purpose(::Type{cFlowStress_GSIReset}) = "Carbon transfer rates between pools based on the GSI approach, with the two memory values of the stressor set back to their start values at the start of every location's run (diagnostic variant of cFlowStress_GSI)."

@doc """

$(getModelDocString(cFlowStress_GSIReset))

---

# Extended help

*Design (DifferentiableHybridModel, RESULTS_F §83.2 and §84) — DIAGNOSTIC VARIANT, not selected by any reference experiment*
 - Same equations and parameter as `cFlowStress_GSI`. That approach sets its two memory values (`eco_stressor_prev`,
   `slope_eco_stressor_prev`) in `define` only. The land template every location starts from has already run one day of the first loaded
   location, so every location starts its spin-up with that location's first-day stressor and slope: the result of a location depends
   (a little) on which location was loaded first.
 - Here `precompute` sets the two values back to their `define` values (soil water / saturation, slope 0). `precompute` runs once per
   location, before its spin-up.
 - Not removed by this variant: the soil water used for the start value is still that of the land template (first loaded location), and
   the other first-day pools of the template are untouched. Unlike `gppDiffRadiation_Wang2015Reset`, this variant is NOT bit-identical to
   the base approach for a location that is itself loaded first (the base approach has there seen one day more).
 - See also `cFlowStress_GSIResetFirstDay` (the previous-day stressor is taken from the location's own first day).

*Versions*
 - 1.0 on 29.11.2026 [DifferentiableHybridModel project]: diagnostic variant of `cFlowStress_GSI` (version 1.2)

*Created by*
 - DifferentiableHybridModel project (Hadi Shokati), with Claude; `cFlowStress_GSI` by ncarvalhais, sbesnard, skoirala
"""
cFlowStress_GSIReset
