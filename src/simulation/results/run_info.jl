#=
Run info of a simulation: everything its results depend on, written to
`<GRAPH_DIR>/simulations/<run_id>[_<f>Q]_run_info_<dt>_dt.toml` (see `run_info_path`) and as Arrow
metadata `run_info` in every simulation file of the run.

Sections (see `Provenance` in src/common/provenance.jl for `run`, `git`, `environment`):
- `simulation`: mode (coupled / independent), tree, subsystems, flow scaling factor, wall time
  of the solve and number of stored time points;
- `simulation_options`, `solver_options`, `additional_solver_options`: the settings of the run;
- `intervention`: active input function and its constants (`intervention_info`);
- `graph`: the graph build the run used (see `graph_build_reference`);
- `outputs`: added after saving, per subsystem its `.arrow` file and number of states.

Only runs whose results are saved get a run info (not benchmarking, `save_simulations = true`).
=#

"""
    run_info_path(tree_info, run_id, flow_scaling_factor, dt) -> String

Path of the run info of a simulation in the `simulations` folder of the graph, named like the
simulation files (see [`simulation_path`](@ref)): `<run_id>[_<f>Q]_run_info_<dt>_dt.toml`, with
`run_id = "coupled"` for the coupled run and e.g. `"iA"` for the independent run of tree `A`.
"""
function run_info_path(tree_info, run_id, flow_scaling_factor, dt)
    flow_part = flow_scaling_factor == 1.0 ? "" : "_$(flow_scaling_factor)Q"
    return joinpath(mkpath(joinpath(tree_info.GRAPH_DIR, "simulations")),
                    "$(run_id)$(flow_part)_run_info_$(dt)_dt.toml")
end

"""
    graph_build_reference(tree_info, subsystems) -> Dict{String,Any}

The graph build a simulation uses: the `.arrow` files of `subsystems` (path, size, SHA-256), and,
from `graphs/build_info.toml`, its file entry, timestamp, git section and the settings sections
`tree`, `pressure_distribution`, `liver_parameters`, `mesh`.

Warnings (no errors): no `build_info.toml` (graph built before the build logging,
`build_info_available = false`), or `.arrow` files that differ from the ones listed in its
`outputs` (`files_match_build = false`, the subsystems in `changed_files`).
"""
function graph_build_reference(tree_info, subsystems)
    GRAPHS_DIR = joinpath(tree_info.GRAPH_DIR, "graphs")
    BUILD_PATH = joinpath(GRAPHS_DIR, "build_info.toml")
    files = Dict{String,Any}(s => file_entry(joinpath(GRAPHS_DIR, "$(s).arrow")) for s in subsystems)
    graph = Dict{String,Any}("graph_id" => tree_info.graph_id, "files" => files)

    if !isfile(BUILD_PATH)
        @warn "No build_info.toml in $(GRAPHS_DIR): the graph was built before the build logging, " *
              "its settings are not known (rebuild it with build_arrow_graphs.jl)"
        graph["build_info_available"] = false
        return graph
    end

    build = TOML.parsefile(BUILD_PATH)
    graph["build_info_available"] = true
    graph["build_info"] = file_entry(BUILD_PATH)
    for key in ("git", "tree", "pressure_distribution", "liver_parameters", "mesh")
        haskey(build, key) && (graph[key] = build[key])
    end
    haskey(build, "run") && (graph["build_timestamp"] = build["run"]["timestamp"])

    # the files on disk must be the ones the build wrote
    build_sha(s) = get(get(get(get(build, "outputs", Dict()), s, Dict()), "file", Dict()), "sha256", nothing)
    changed = [s for s in subsystems if build_sha(s) != get(files[s], "sha256", missing)]
    graph["files_match_build"] = isempty(changed)
    if !isempty(changed)
        graph["changed_files"] = changed
        @warn "Graph files $(changed) of $(tree_info.graph_id) differ from the ones listed in " *
              "$(BUILD_PATH): they were changed after that build, its settings may not apply"
    end
    return graph
end

"""
    collect_run_info(tree_info, run_id, subsystems, sim_options, sol_options, additional_sol_options,
                     flow_scaling_factor; tree = nothing) -> Dict{String,Any}

Settings, inputs and code version of one simulation run (all sections except `outputs`; the
wall time and stored time points are added by the caller). `tree` is the tree of an independent
run, `nothing` for the coupled run.
"""
function collect_run_info(tree_info, run_id, subsystems, sim_options, sol_options, additional_sol_options,
                          flow_scaling_factor; tree = nothing)
    info = environment_info()
    info["git"]["available"] && info["git"]["dirty"] &&
        @warn "Uncommitted changes in tracked files: this simulation can't be reproduced from the commit " *
              "$(info["git"]["commit"]) alone (see git.changed_files in the run info)" maxlog = 1
    merge!(info, Dict{String,Any}(
        "simulation" => Dict{String,Any}(
            "mode" => isnothing(tree) ? "coupled" : "independent",
            "run_id" => run_id,
            "tree" => isnothing(tree) ? "all" : tree,
            "subsystems" => to_toml_value(subsystems),
            "flow_scaling_factor" => flow_scaling_factor,
        ),
        "simulation_options" => struct_to_dict(sim_options),
        "solver_options" => struct_to_dict(sol_options),
        "additional_solver_options" => to_toml_value(additional_sol_options),
        "intervention" => to_toml_value(intervention_info()),
        "graph" => graph_build_reference(tree_info, subsystems),
    ))
    return info
end

"""
    subsystem_output_info(path, n_states) -> Dict{String,Any}

`outputs` entry of one subsystem: its simulation file (path, size, SHA-256) and number of states.
"""
subsystem_output_info(path, n_states) =
    Dict{String,Any}("file" => file_entry(path), "n_states" => n_states)
