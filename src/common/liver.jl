module LiverParameters

    export RootPressures,
        LiverFlows

    using Parameters

    """
    RootPressures()

    Boundary pressure of every tree at its marginal node (inlet of an inflow tree,
    outlet of an outflow tree), in mmHg:

    Converted to Pa in the pressure system (`MMHG_TO_PA` in `trees/pressure.jl`).
    """
    @with_kw struct LiverPressures{I <: Int}
        root_mmHg::Dict{String,I} = Dict(
            "A" => 80.0,
            "P" => 10.0,
            "V" => 3.0,
            "B" => 4.0,
        )
        terminal_mmHg::Dict{String,I} = Dict(
            "A" => 25,
            "P" => 8,
            "V" => 4,
            "B" => 7,
        )
    end

    @with_kw struct LiverFlows
        root_L_per_min::Dict{String,Float64} = Dict(
            "A" => 0.4,
            "P" => 1.15,
            "V" => 1.45,
            "B" => 0.00013
        )
    end
end