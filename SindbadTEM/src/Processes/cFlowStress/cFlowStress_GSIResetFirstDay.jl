export cFlowStress_GSIResetFirstDay

#! format: off
@bounds @describe @units @timescale @with_kw struct cFlowStress_GSIResetFirstDay{T1} <: cFlowStress
    f_τ::T1 = 0.03 | (0.01, 0.10) | "contribution factor for current stressor" | "fraction" | "day"
end
#! format: on

function define(params::cFlowStress_GSIResetFirstDay, forcing, land, helpers)
    @unpack_cFlowStress_GSIResetFirstDay params
    @unpack_nt begin
        soilW ⇐ land.pools
        ∑w_sat ⇐ land.properties
    end
    ## Instantiate variables (identical to cFlowStress_GSI; the values are replaced in precompute)
    eco_stressor_prev = totalS(soilW) / ∑w_sat
    slope_eco_stressor_prev = zero(eco_stressor_prev)

    @pack_nt begin
        (eco_stressor_prev, slope_eco_stressor_prev) ⇒ land.diagnostics
    end

    return land
end

function precompute(params::cFlowStress_GSIResetFirstDay, forcing, land, helpers)
    @unpack_nt begin
        (eco_stressor_prev, slope_eco_stressor_prev) ⇐ land.diagnostics
    end
    # at the start of every run of a location (precompute runs once per location, before its spin-up) the memory of the stressor is emptied:
    # the slope is zero and the previous-day stressor is marked as "not yet seen" with a negative value (a stressor is a product of factors
    # in [0, 1], so it is never negative). compute fills it with the stressor of the location's own first day.
    eco_stressor_prev = -one(eco_stressor_prev)
    slope_eco_stressor_prev = zero(slope_eco_stressor_prev)

    @pack_nt begin
        (eco_stressor_prev, slope_eco_stressor_prev) ⇒ land.diagnostics
    end

    return land
end

function compute(params::cFlowStress_GSIResetFirstDay, forcing, land, helpers)
    ## unpack parameters
    @unpack_cFlowStress_GSIResetFirstDay params
    ## unpack land variables
    @unpack_nt begin
        (c_allocation_f_soilW, c_allocation_f_soilT, c_allocation_f_cloud,
            eco_stressor_prev, slope_eco_stressor_prev)  ⇐ land.diagnostics
    end
    ## calculate variables (identical to cFlowStress_GSI, except for the first day of a location's run)
    # attention, the stressors are to be interepreted like this:
    #   high stressor (close to 1) means actually low stress
    #   low stressor (close to 0) means actually high stress
    eco_stressor = c_allocation_f_soilW * c_allocation_f_soilT * c_allocation_f_cloud

    # first day of a location's run: there is no previous day, so the previous-day stressor is today's (the slope starts at zero)
    eco_stressor_prev = eco_stressor_prev < zero(eco_stressor_prev) ? eco_stressor : eco_stressor_prev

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

purpose(::Type{cFlowStress_GSIResetFirstDay}) = "Carbon transfer rates between pools based on the GSI approach, with the memory of the stressor started from the location's own first day at the start of every location's run (diagnostic variant of cFlowStress_GSI)."

@doc """

$(getModelDocString(cFlowStress_GSIResetFirstDay))

---

# Extended help

*Design (DifferentiableHybridModel, RESULTS_F §83.2 and §84) — DIAGNOSTIC VARIANT, not selected by any reference experiment*
 - Same equations and parameter as `cFlowStress_GSI`. That approach sets its two memory values (`eco_stressor_prev`,
   `slope_eco_stressor_prev`) in `define` only. The land template every location starts from has already run one day of the first loaded
   location, so every location starts its spin-up with that location's first-day stressor and slope: the result of a location depends
   (a little) on which location was loaded first.
 - Here `precompute` (once per location, before its spin-up) empties the memory: slope 0, previous-day stressor "not yet seen". On the
   first day `compute` takes the day's own stressor as the previous-day value, so the slope stays 0 on that day and the memory builds up
   from the location's own record. No start value is taken from the soil water of the land template (as `cFlowStress_GSIReset` does).
 - Not removed by this variant: the first-day stressor is computed from the first-day pools of the land template (first loaded location),
   which are untouched. Unlike `gppDiffRadiation_Wang2015Reset`, this variant is NOT bit-identical to the base approach for a location
   that is itself loaded first (the base approach starts there with a small non-zero slope).

*Versions*
 - 1.0 on 29.11.2026 [DifferentiableHybridModel project]: diagnostic variant of `cFlowStress_GSI` (version 1.2)

*Created by*
 - DifferentiableHybridModel project (Hadi Shokati), with Claude; `cFlowStress_GSI` by ncarvalhais, sbesnard, skoirala
"""
cFlowStress_GSIResetFirstDay
