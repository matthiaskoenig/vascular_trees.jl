using VascularTrees
using VascularTrees.Simulation:
    run_simulations,
    run_independent_simulation
using VascularTrees.Visualization: write_simulation_report

# Definitions of the available tree configurations (inflow / outflow trees)
const trees::TreeDefinitions = TreeDefinitions()

"""
    main(; t_options, flow_scaling_factors, independent_trees, sim_options, sol_options,
           additional_sol_options, bench_options, debug, write_report)

Load graph files in arrow format and run the coupled-tree simulations, or, if
`independent_trees` is not empty, simulate each of these trees on its own (inflow trees only).

Run: `julia --project scripts/run_simulations.jl`, or in the REPL
`include("scripts/run_simulations.jl")` (or `includet` with Revise loaded), then
`main(t_options = TreeOptions(n_nodes = [10], tree_configurations = ["Rectangle_quad"]))`.
Single trees of the configuration, simulated independently:
`main(t_options = TreeOptions(n_nodes = [10], tree_configurations = ["Rectangle_quad"]), independent_trees = ["A", "P"])`.

The graph tables must exist (see "Inputs"); the `simulations` output folder is created if needed.

What must/may be specified (keyword arguments, defaults below):
1. must
    1.1. t_options (graph options)
    1.2. sim_options (simulation options)
2. may (if you want to add additional data and do not like default variants)
    2.1. benchmark options
    2.2. solver options
    2.3. additional solver options (these arguments are not mandatory)

Inputs:
1. Graph tables (`graphs/<tree>.arrow` and `graphs/T.arrow`, written by build_arrow_graphs.jl from
   a graph generated in SyntheticVascularTrees.jl), expected in
   `results/julia_vessel_trees/<tree_configuration>/<tree_configuration>_<n_nodes>/`

Showed in the terminal:
1. Julia stuff (progress bar, @info messages)
2. benchmark results if sim_options.benchmark=true

Outputs:
1. `<subsystem>[_<f>Q]_simulations_<dt>_dt.arrow` in the `simulations` folder of the graph directory,
   one file per vascular tree and one for the terminal part - if you do not do benchmarking
   and sim_options.save_simulations = true
   (independent runs: `i<tree>[_<f>Q]_simulations_<dt>_dt.arrow`, one file per tree in `independent_trees`)
   with `<run_id>[_<f>Q]_run_info_<dt>_dt.toml` next to them (`run_id` = `coupled` or `i<tree>`):
   settings, intervention, graph build and code version of the run (also stored as Arrow
   metadata `run_info` in the simulation files)
2. jrunning_times.csv - if sim_options.benchmark and bench_options.save_running_times = true
3. `reports/simulation_report[_<f>Q]_<dt>_dt.html` in the graph directory - if `write_report = true`
   and the simulations were saved: the intervention and the terminal edges of every tree in the
   mesh, for the coupled and the independent simulations whose files exist (see
   `write_simulation_report`; to rewrite it without simulating, call that function directly)

Order of the runs: configurations (outermost), number of nodes, flow scaling factors (innermost).

TODO: run macros @timeit only when you need it - now it is so, but it is dirty
"""
function main(;
    # === Graph options ===
    # options for graph, i.e., number of nodes and type of tree
    t_options = TreeOptions(
        n_nodes = [10, 100, 1000, 10000],  #, 10, 100, 1000, 10000, 100000, 1000000, 10000000
        tree_configurations = [
            "Rectangle_quad",
            #"Rectangle_trio",
        ],
    ),
    # factors by which the flow is scaled, 1.0 is the original flow
    flow_scaling_factors = [1.0], # 1.0/16, 1.0/8, 1.0/4, 1.0/2, 1.0, 1.0*2, 1.0*4, 1.0*8, 1.0*16
    # trees simulated on their own (without the terminal part and the other trees), e.g. ["A", "P"];
    # only inflow trees of the configuration. Empty: the coupled system is simulated.
    independent_trees::Vector{String} = String["A", "P"], 

    # === Simulation options ===
    sim_options = SimulationOptions(
        tspan = (0.0, 16.0),  # [min]
        steps = 800,          # number of time steps, dt = tspan[2] / steps
        save_simulations = true,
        benchmark = false,
        save_abstol = 1e-6,
        save_reltol = 1e-3
    ),

    # === ODE Solver options ===
    # integrator, tolerances
    sol_options = SolverOptions(),
    # additional integrator arguments
    # these arguments are not mandatory
    additional_sol_options::NamedTuple = (
        dense = false,
        save_everystep = false,
        progress = false
    ),

    # === Benchmark options ===
    # do not write anything here in brackets if you are okay with default variant
    # version: number of this benchmark series in jrunning_times.csv (last used: 7)
    bench_options = BenchmarkOptions(save_running_times = true, n_iterations = 5, version = 8),

    # colored log prefixes; debug = true also shows the per-subsystem debug messages of VascularTrees
    debug = false,

    # HTML report of the saved simulations (intervention, terminal edges in the mesh),
    # written after the runs of every graph and flow scaling factor
    write_report = true,
)
    setup_logging(debug = debug)

    # product varies its first iterator fastest, so the order is reversed here
    for (flow_scaling_factor, n_node, tree_configuration) ∈ Iterators.product(
        flow_scaling_factors,
        t_options.n_nodes,
        t_options.tree_configurations,
    )
        tree_info =
            TreeStructure(; tree_configuration = tree_configuration, n_node = n_node, tree_components = trees.vascular_trees[tree_configuration])
        @info "Working on $(tree_info.graph_id)"
        if isempty(independent_trees)
            run_simulations(
                tree_info,
                sim_options,
                sol_options,
                additional_sol_options,
                flow_scaling_factor,
                bench_options,
            )
        else
            for tree in independent_trees
                if !(tree in tree_info.tree_components[:inflow_trees])
                    @warn "Skipping $tree: not an inflow tree of $(tree_configuration) " *
                          "(inflow trees: $(tree_info.tree_components[:inflow_trees]))"
                    continue
                end
                @info "Independent simulation of tree $tree"
                run_independent_simulation(
                    tree,
                    tree_info,
                    sim_options,
                    sol_options,
                    additional_sol_options,
                    flow_scaling_factor,
                    bench_options,
                )
            end
        end
        # only if the simulations were saved (no files with benchmarking or save_simulations = false);
        # dt of the file names = sim_options.dt
        if write_report && sim_options.save_simulations && !sim_options.benchmark
            write_simulation_report(tree_info, flow_scaling_factor, sim_options.dt)
        end
    end
end

# run only when started as a script, not when included in the REPL
# (VS Code "Execute File in REPL" also includes the file, so call main() yourself there)
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
