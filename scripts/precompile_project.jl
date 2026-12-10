using VascularTrees
using VascularTrees.TreesProcessing: process_julia_graph
using VascularTrees.Simulation: run_simulations
using VascularTrees.Visualization: write_vtkhdf_files

trees = TreeDefinitions()
for cfg in ["Rectangle_quad"]           
    tree_info = TreeStructure(; tree_configuration = cfg, n_node = 10,
                              tree_components = trees.vascular_trees[cfg])
    # also writes T.arrow (terminal nodes)
    process_julia_graph(tree_info, PressureDistribution(id = :gaussian, length_scale = 25.0))
    run_simulations(
        tree_info,
        SimulationOptions(tspan = (0.0, 16.0), 
        steps = 800,
        save_simulations = true, 
        benchmark = false
        ),
        SolverOptions(),
        (dense = false, save_everystep = false, progress = false),
        1.0,
        BenchmarkOptions()
    )
    # coupled simulation (no independent trees), flow scaling factor 1.0, dt = 16.0 / 800
    write_vtkhdf_files(tree_info, String[], 1.0, 0.02)
end

# in the julia terminal with activated environment run
# using PackageCompiler
# create_sysimage(
#     [
#         "VascularTrees",
#         # ODE solving
#         "OrdinaryDiffEq", "Sundials", "SciMLBase", "SparseArrays",
#         # tables / IO
#         "Arrow", "CSV", "DataFrames", "Tables", "Dictionaries", "HDF5",
#         # utilities used inside the package
#         "Parameters", "Reexport", "ProgressMeter", "TimerOutputs",
#     ];
#     sysimage_path = "JuliaSysimage.so",
#     project = ".",
#     precompile_execution_file = "scripts/precompile_project.jl",
# )
