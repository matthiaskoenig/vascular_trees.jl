module LiverParameters

    export LiverPressures,
        LiverFlows,
        LiverRadii,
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
    end

    @with_kw struct LiverRadii
        root_mm::Dict{String,Float64} = Dict(
            "A" => 1.7,
            "P" => 5.0,
            "V" => 3.0,
            "B" => 2.0
        )
    end
end