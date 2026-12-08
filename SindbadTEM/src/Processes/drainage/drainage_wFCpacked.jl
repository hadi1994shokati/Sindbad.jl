export drainage_wFCpacked

struct drainage_wFCpacked <: drainage end

function define(params::drainage_wFCpacked, forcing, land, helpers)
    ## Instantiate drainage
    @unpack_nt soilW ⇐ land.pools
    drainage = zero(soilW)
    ## pack land variables
    @pack_nt drainage ⇒ land.fluxes
    return land
end

function compute(params::drainage_wFCpacked, forcing, land, helpers)

    ## unpack land variables
    @unpack_nt begin
        drainage ⇐ land.fluxes
        (w_fc, w_sat) ⇐ land.properties
        soilW ⇐ land.pools
        ΔsoilW ⇐ land.pools
        z_zero ⇐ land.constants
        tolerance ⇐ helpers.numbers
    end

    ## calculate drainage
    for sl ∈ 1:(length(soilW)-1)
        holdCap = w_sat[sl+1] - (soilW[sl+1] + ΔsoilW[sl+1])
        lossCap = soilW[sl] + ΔsoilW[sl]
        drain_over = at_least_zero(soilW[sl] + ΔsoilW[sl] - w_fc[sl])
        drain = min(drain_over, holdCap, lossCap)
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

purpose(::Type{drainage_wFCpacked}) = "Drainage flux based on overflow above field capacity (results written back: flux and layer water; corrected copy of drainage_wFC)."

@doc """

$(getModelDocString(drainage_wFCpacked))

---

# Extended help

*References*

*Versions*
 - 1.0 on 18.11.2019 [skoirala | @dr-ko]: clean up & consistency  
 - 1.1 on 08.12.2026 [DifferentiableHybridModel project]: copy of `drainage_wFC` 1.0 with the final `@pack_nt` block active,
   both lines (`drainage ⇒ land.fluxes`, `ΔsoilW ⇒ land.pools`), as in `drainage_dos`. In `drainage_wFC` the block is commented out
   (and its `ΔsoilW` line twice), so with static arrays neither the flux nor the moved water reach `land`. Equations unchanged.

*Created by*
 - mjung
 - skoirala | @dr-ko
"""
drainage_wFCpacked
