using DataFrames
using VascularTrees.TreesProcessing: process_julia_graph, process_terminal_nodes, create_pressure_distribution
using VascularTrees.TableUtils: load_arrow

# End-to-end run on the smallest tree, in a temporary copy of the input files,
# so that results/ is not touched.
GRAPH_DIR = joinpath(mktempdir(), "Rectangle_quad_10")
cp(joinpath(DATA_DIR, "Rectangle_quad_10"), GRAPH_DIR)

tree_info = TreeStructure(;
    tree_configuration = "Rectangle_quad",
    n_node = 10,
    tree_components = TreeDefinitions().vascular_trees["Rectangle_quad"],
    GRAPH_DIR = GRAPH_DIR,
    CONFIG_DIR = DATA_DIR
)
flow_scaling_factor = 1.0

distribution = PeakValueGaussian(peak_value = 1.0, min_value = 0.5, spread = 25.0)
create_pressure_distribution(tree_info, distribution)
# the temporary GRAPH_DIR is deleted after the tests, keep a copy in test/output for ParaView
out_dir = joinpath(@__DIR__, "output")
mkpath(out_dir)
for file ∈ ["pressure.vtu", "pressure_volume.vti"]
    pressure_file = joinpath(GRAPH_DIR, file)
    @test isfile(pressure_file)
    cp(pressure_file, joinpath(out_dir, file); force = true)
end
# process_julia_graph(tree_info)
# process_terminal_nodes(tree_info)
# for tree ∈ [tree_info.vascular_trees; "T"]
#     @test isfile(joinpath(GRAPH_DIR, "graphs", "$(tree).arrow"))
# end