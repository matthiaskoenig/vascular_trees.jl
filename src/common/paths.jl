module Paths
    export PROJECT_ROOT, JULIA_RESULTS_DIR, BENCHMARKING_RESULTS_PATH, simulation_path

    # repository root (paths.jl lives in src/common/)
    const PROJECT_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
    # absolute, so that the results do not depend on the working directory of the script
    const JULIA_RESULTS_DIR = joinpath(PROJECT_ROOT, "results", "julia_vessel_trees")
    const BENCHMARKING_RESULTS_PATH = joinpath(JULIA_RESULTS_DIR, "jrunning_times.csv")

    """
        simulation_path(tree_info, graph_subsystem, flow_scaling_factor, dt, format)

    Path of the file with the simulation of `graph_subsystem`, in `<GRAPH_DIR>/simulations/`:
    `<graph_subsystem>[_<f>Q]_simulations_<dt>_dt.<format>`. The flow scaling factor is part of
    the file name only if it differs from 1.0. The folder is not created here: the writer creates it.
    """
    function simulation_path(tree_info, graph_subsystem, flow_scaling_factor, dt, format::String)
        flow_part = flow_scaling_factor == 1.0 ? "" : "_$(flow_scaling_factor)Q"
        return joinpath(
            tree_info.GRAPH_DIR,
            "simulations",
            "$(graph_subsystem)$(flow_part)_simulations_$(dt)_dt.$(format)",
        )
    end
end
