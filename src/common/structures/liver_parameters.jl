module LiverParameters

    export LiverPressures,
        LiverFlows,
        LiverRadii,
        LiverPVLigation,
        pvl_parts,
        LIVER_VOLUME,
        BLOOD_VISCOSITY_PA_S

    using Parameters

    const LIVER_VOLUME = 1.5 # [L]
    const BLOOD_VISCOSITY_PA_S = 3.71e-3 # dynamic viscosity of blood [Pa·s]

    """
    LiverPressures()

    Pressures of every tree in mmHg (absolute values, not scaled by the volume):
    - `root_mmHg`: at the marginal node (inlet of an inflow tree, outlet of an outflow tree);
    - `terminal_mmHg`: median pressure of the terminal nodes (the width of the band around it is
      `PressureDistribution().terminal_tolerance`).
    """
    @with_kw struct LiverPressures
        root_mmHg::Dict{String,Float64} = Dict(
            "A" => 80.0,
            "P" => 10.0,
            "V" => 3.0,
            "B" => 4.0,
        )
        terminal_mmHg::Dict{String,Float64} = Dict(
            "A" => 25.0,
            "P" => 8.0,
            "V" => 4.0,
            "B" => 7.0,
        )
    end

    @with_kw struct LiverFlows
        root_L_per_min::Dict{String,Float64} = Dict(
            "A" => 0.35,
            "P" => 1.0,
            "V" => 1.35,
            "B" => 0.00013
        )
        total_L_per_min::Float64 = root_L_per_min["A"] + root_L_per_min["P"]
        buffer_fraction::Float64 = 0.4 # arterial buffer fraction
    end

    @with_kw struct LiverRadii
        root_mm::Dict{String,Float64} = Dict(
            "A" => 1.7,
            "P" => 5.0,
            "V" => 3.0,
            "B" => 2.0
        )
    end

    @with_kw struct LiverPVLigation
        flows::LiverFlows = LiverFlows()
        fraction_ligated::Float64 = 0.0          # fraction of liver tissue whose portal branch is ligated
        nonlig_arterial_factor::Float64 = 1.0    # arterial change in non-ligated part (≈0.6–1.0)
        @assert 0 <= fraction_ligated <= 1

        # perfusion factors: change of the flow per tissue of every tree after the ligation,
        # relative to the baseline (new = factor * baseline), see pvl_parts
        ligated_perfusion_factors::Dict{String, Float64} = let r = flows.root_L_per_min, k = flows.buffer_fraction
            fA = 1 + k * r["P"] / r["A"]
            fP = 0.0
            fV = (r["A"] * fA + r["P"] * fP) / flows.total_L_per_min
            Dict("A" => fA, "P" => fP, "V" => fV, "B" => fV)
        end

        nonligated_perfusion_factors::Dict{String, Float64} = let r = flows.root_L_per_min
            fA = nonlig_arterial_factor
            fP = 1 / (1 - fraction_ligated)
            fV = (r["A"] * fA + r["P"] * fP) / flows.total_L_per_min
            Dict("A" => fA, "P" => fP, "V" => fV, "B" => fV)
        end
    end

    """
        pvl_parts(pvl::LiverPVLigation) -> Vector{NamedTuple}

    Volume parts of the mesh for the portal vein ligation `pvl`. Every volume part holds the same
    baseline trees, with its own pressures and flows, in its own folder `<GRAPH_DIR>/<run_dir>`:
    - `name`: `"baseline"`, `"ligated"` or `"non_ligated"`;
    - `run_dir`: folder of the volume part, relative to the graph folder;
    - `perfusion_factors`: tree id => `perfusion_factor`, the change of the flow per tissue of the
      tree after the ligation (`0`: the tree carries no flow, e.g. `P` in the ligated part).

    Every tree is built and fitted once (radius fit and LP without ligation, see
    `process_julia_graph`); every volume part gets a copy whose pressures and flows are multiplied
    by `perfusion_factor` (see `apply_pvl_scaling!`). Radii, conductances, vessel volumes and
    terminal volumes are those of the baseline.

    | `fraction_ligated` | volume parts (`run_dir`)                                                   |
    |:-------------------|:---------------------------------------------------------------------------|
    | `0`                | `baseline` (all perfusion factors 1)                                        |
    | `0 < f < 1`        | `baseline`, `pvl_<f>_a<a>/ligated`, `pvl_<f>_a<a>/non_ligated`              |
    | `1`                | `baseline`, `pvl_1.0_a<a>/ligated` (there is no non-ligated tissue)         |

    The baseline is always the first volume part, so it is built, simulated and visualized next
    to the ligated parts.

    `<a>` is `nonlig_arterial_factor`.
    """
    function pvl_parts(pvl::LiverPVLigation)
        f = pvl.fraction_ligated
        ones = Dict(tree => 1.0 for tree in keys(pvl.ligated_perfusion_factors))
        volume_parts = [(; name = "baseline", run_dir = "baseline", perfusion_factors = ones)]
        f == 0 && return volume_parts
        scenario = "pvl_$(f)_a$(pvl.nonlig_arterial_factor)"
        push!(volume_parts, (; name = "ligated", run_dir = joinpath(scenario, "ligated"),
                               perfusion_factors = pvl.ligated_perfusion_factors))
        # fraction_ligated = 1: no non-ligated tissue (its portal factor 1 / (1 - f) is infinite)
        f < 1 && push!(volume_parts, (; name = "non_ligated", run_dir = joinpath(scenario, "non_ligated"),
                                        perfusion_factors = pvl.nonligated_perfusion_factors))
        return volume_parts
    end
end
