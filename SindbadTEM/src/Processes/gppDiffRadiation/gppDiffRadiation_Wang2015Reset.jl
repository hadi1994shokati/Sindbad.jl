export gppDiffRadiation_Wang2015Reset

#! format: off
@bounds @describe @units @timescale @with_kw struct gppDiffRadiation_Wang2015Reset{T1} <: gppDiffRadiation
    μ::T1 = 0.46 | (0.0001, 1.0) | "" | "" | ""
end
#! format: on

function define(params::gppDiffRadiation_Wang2015Reset, forcing, land, helpers)
    ## unpack parameters and forcing
    @unpack_gppDiffRadiation_Wang2015Reset params

    ## calculate variables
    CI = one(μ)
    CI_min = CI
    CI_max = CI
    @pack_nt (CI_min, CI_max) ⇒ land.gppDiffRadiation
    return land
end

function precompute(params::gppDiffRadiation_Wang2015Reset, forcing, land, helpers)
    ## unpack parameters and forcing
    @unpack_gppDiffRadiation_Wang2015Reset params
    ## calculate variables
    gpp_f_cloud = one(μ)
    # the only difference to gppDiffRadiation_Wang2015: the running extremes of the cloudiness index are set back to their define values at the
    # start of every run of a location (precompute runs once per location, before its spin-up), so that they are extremes of this location's own
    # record and not of the day the land template was built with (the first day of the first loaded location)
    CI_min = one(μ)
    CI_max = one(μ)
    ## pack land variables
    @pack_nt gpp_f_cloud ⇒ land.diagnostics
    @pack_nt (CI_min, CI_max) ⇒ land.gppDiffRadiation
    return land
end


function compute(params::gppDiffRadiation_Wang2015Reset, forcing, land, helpers)
    ## unpack parameters and forcing
    @unpack_gppDiffRadiation_Wang2015Reset params

    @unpack_nt (f_rg, f_rg_pot) ⇐ forcing

    @unpack_nt begin
        (CI_min, CI_max) ⇐ land.gppDiffRadiation
    end

    ## calculate variables (identical to gppDiffRadiation_Wang2015)
    rg_frac = safe_divide(f_rg, f_rg_pot)

    CI = clamp_zero_one(one(rg_frac) - rg_frac)

    # update the minimum and maximum on the go
    CI_min = min(CI, CI_min)
    CI_max = max(CI, CI_max)

    CI_nor = clamp_zero_one(safe_divide(CI - CI_min, CI_max - CI_min))

    cScGPP = one(μ) - μ * (one(μ) - CI_nor)
    gpp_f_cloud = f_rg_pot > zero(f_rg_pot) ? cScGPP : zero(cScGPP)

    ## pack land variables
    @pack_nt gpp_f_cloud ⇒ land.diagnostics
    @pack_nt (CI_min, CI_max) ⇒ land.gppDiffRadiation
    return land
end

purpose(::Type{gppDiffRadiation_Wang2015Reset}) = "Cloudiness scalar (radiation diffusion) on GPP potential based on Wang (2015), with the running extremes of the cloudiness index reset at the start of every location's run."

@doc """

$(getModelDocString(gppDiffRadiation_Wang2015Reset))

---

# Extended help

*Design (DifferentiableHybridModel, RESULTS_F §81.5 and §82)*
 - Same equations and parameter as `gppDiffRadiation_Wang2015`. That approach keeps a running minimum and maximum of the cloudiness index
   (`CI_min`, `CI_max`) that is never reset. The land template every location starts from has already seen the first day of the first loaded
   location, so every location ran with `min(first-day CI of the first loaded location, its own lowest CI)`: the result of a location depended
   on which location was loaded first.
 - Here `precompute` sets `CI_min` and `CI_max` back to their `define` values (1). `precompute` runs once per location, before its spin-up,
   so the extremes are those of the location's own record (spin-up included). A location that is itself the first loaded one gives the same
   result with both approaches.
 - Not changed: the extremes still run over the whole history of the location (the note "originally, CI_min and max were based on the year's
   data" in `gppDiffRadiation_Wang2015` stays open).

*References*
 - Turner, D. P., Ritts, W. D., Styles, J. M., Yang, Z., Cohen, W. B., Law, B. E., & Thornton, P. E. (2006).  A diagnostic carbon flux model to monitor the effects of disturbance & interannual variation in  climate on regional NEP. Tellus B: Chemical & Physical Meteorology, 58[5], 476-490.  DOI: 10.1111/j.1600-0889.2006.00221.x

*Versions*
 - 1.0 on 28.11.2026 [DifferentiableHybridModel project]

*Created by*
 - DifferentiableHybridModel project (Hadi Shokati), with Claude
"""
gppDiffRadiation_Wang2015Reset
