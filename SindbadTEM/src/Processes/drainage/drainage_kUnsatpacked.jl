export drainage_kUnsatpacked

struct drainage_kUnsatpacked <: drainage end

function define(params::drainage_kUnsatpacked, forcing, land, helpers)
    @unpack_nt soilW ⇐ land.pools
    ## Instantiate drainage
    drainage = zero(soilW)
    ## pack land variables
    @pack_nt drainage ⇒ land.fluxes
    return land
end

function compute(params::drainage_kUnsatpacked, forcing, land, helpers)

    ## unpack land variables
    @unpack_nt begin
        drainage ⇐ land.fluxes
        unsat_k_model ⇐ land.models
        (w_sat, w_fc, soil_β, k_fc, k_sat) ⇐ land.properties
        soilW ⇐ land.pools
        ΔsoilW ⇐ land.pools
        (z_zero, o_one) ⇐ land.constants
        tolerance ⇐ helpers.numbers
    end

    ## calculate drainage
    for sl ∈ 1:(length(soilW)-1)
        holdCap = w_sat[sl+1] - (soilW[sl+1] + ΔsoilW[sl+1])
        max_drain = w_sat[sl] - w_fc[sl]
        lossCap = min(soilW[sl] + ΔsoilW[sl], max_drain)
        k = unsatK(land, helpers, sl, unsat_k_model)
        drain = min(k, holdCap, lossCap)
        tmp = drain > tolerance ? drain : zero(drain)
        @rep_elem tmp ⇒ (drainage, sl)
        @add_to_elem -tmp ⇒ (ΔsoilW, sl)
        @add_to_elem tmp ⇒ (ΔsoilW, sl + 1)
    end

    ## pack land variables
    @pack_nt begin
    	drainage ⇒ land.fluxes
    	ΔsoilW ⇒ land.pools
    end
    return land
end

purpose(::Type{drainage_kUnsatpacked}) = "Drainage flux based on unsaturated hydraulic conductivity (results written back: flux and layer water; corrected copy of drainage_kUnsat)."

@doc """

$(getModelDocString(drainage_kUnsatpacked))

---

# Extended help

*References*

*Versions*
 - 1.0 on 18.11.2019 [skoirala | @dr-ko]
 - 1.1 on 08.12.2026 [DifferentiableHybridModel project]: copy of `drainage_kUnsat` 1.0 with the final `@pack_nt` block active,
   both lines (`drainage ⇒ land.fluxes`, `ΔsoilW ⇒ land.pools`), as in `drainage_dos`. In `drainage_kUnsat` the block is commented out
   (and its `ΔsoilW` line twice), so with static arrays neither the flux nor the moved water reach `land`. Equations unchanged.

*Created by*
 - skoirala | @dr-ko
"""
drainage_kUnsatpacked
