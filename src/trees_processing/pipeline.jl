#=
Converts every individual vessel tree (e.g. arterial `A`, portal `P`, venous `V`, biliary `B`)
from the graph files written by the tree generator into one `.arrow` table that contains
everything the ODE model and the terminal-nodes processing need.

# Input (per tree, in `<GRAPH_DIR>/julia/`)
- `<tree>.lg`        - list of edges (graph skeleton).
- `<tree>_edges.csv` - edge attributes (radius, flow, length, ...), stored per target node.
- `<tree>_nodes.csv` - node attributes (id, x/y/z coordinates).

# Output
- `<GRAPH_DIR>/graphs/<tree>.arrow` - one table per tree, see [`build_arrow_df`](@ref).

# Main steps
1. read the files into an edges dataframe and a nodes dataframe;
2. add ids, edge labels, terminal and marginal edges, ODE groups;
3. reverse edges of outflow trees;
4. find predecessors and successors of every edge;
5. collect everything in one table and save it.

TODO: ids of outflow edges are wrong: they are built before the edges are reversed, so they are
`source_target` of the original direction (`target_source` of the final one).
=#

"""
    process_julia_graph(tree_info, pressure_distrib)

Process every vessel tree listed in `tree_info.vascular_trees` and save one `.arrow` file per tree.

# Arguments
- `tree_info`: a `TreeStructure` (provides `vascular_trees`, `GRAPH_DIR` and `MESH`).
- `pressure_distrib`: settings of the terminal pressure distribution (see `create_distribution_shape`).
"""
function process_julia_graph(tree_info, pressure_distrib)
    @info "Processing individual trees..."
    mesh = load_mesh(tree_info.MESH) # loaded once, shared by all trees
    # size of the mesh: volume in L, length unit of its coordinates, bounding box (in that unit)
    # and reach = largest distance from the center to a mesh vertex or a tree node (all trees,
    # nodes outside the mesh included): the length scale of the distribution, same for all trees
    bbox = boundingbox(mesh)
    mesh_info = (;
        volume_L = compute_mesh_volume(mesh, tree_info.tree_configuration),
        length_unit = MeshUnits().length_units[tree_info.tree_configuration],
        lo = strip_units(minimum(bbox)),
        hi = strip_units(maximum(bbox)),
        reach = compute_domain_reach(mesh, tree_info.GRAPH_DIR, tree_info.vascular_trees),
    )
    @info "Pressure distribution: reach of the domain R = $(mesh_info.reach) $(mesh_info.length_unit)"
    # distribution over the mesh: saves pressure.vtu / pressure_volume.vti, the volume data
    # is also shown in the pressure reports
    field = create_pressure_field(tree_info, pressure_distrib, mesh, mesh_info.reach)
    for vascular_tree ∈ tree_info.vascular_trees
        process_individual_tree(tree_info.GRAPH_DIR, vascular_tree, mesh, pressure_distrib, field, mesh_info)
    end
end

"""
    process_individual_tree(GRAPH_DIR, vascular_tree, mesh, pressure_distrib, field, mesh_info)

Full pipeline for one vessel tree: read its files, add the information needed for the ODE
system, build the output table, scale it to the volume of the mesh (all trees, see
`volume_scaling.jl`), set up the pressure system (inflow and outflow trees, with an HTML report in
`<GRAPH_DIR>/reports`) and save the table to `<GRAPH_DIR>/graphs/<vascular_tree>.arrow`.
`field` is the result of [`create_pressure_field`](@ref). `mesh_info` holds the size of the mesh:
`volume_L` (the tree and the liver boundary values are scaled to it, see [`compute_volume_scaling`](@ref)),
`length_unit` and the bounding box `lo` / `hi` (shown in the report).
"""
function process_individual_tree(GRAPH_DIR::String, vascular_tree::String, mesh, pressure_distrib, field, mesh_info)
    GRAPH_PATH, EDGES_PATH, NODES_PATH = get_tree_paths(GRAPH_DIR, vascular_tree)
    edges_df, nodes_df = read_graph(GRAPH_PATH, EDGES_PATH, NODES_PATH)
    add_graph_characteristics!(edges_df, vascular_tree)
    graph_df = build_arrow_df(edges_df, nodes_df, vascular_tree)

    # all scaling to the mesh volume in one step (radius, conductance, vessel volume, flow; raw
    # columns kept), for every tree, before anything uses the values
    scaling = compute_volume_scaling(vascular_tree, mesh_info.volume_L)
    apply_volume_scaling!(graph_df, scaling)

    # pressures and flows of every tree (inflow and outflow), with an HTML report
    solve_tree_pressures!(graph_df, mesh, pressure_distrib, scaling, mesh_info.reach)
    write_pressure_report(joinpath(GRAPH_DIR, "reports", "pressure_report_$(vascular_tree).html"), graph_df, field;
        mesh_info = mesh_info, scaling = scaling, terminal_tolerance = pressure_distrib.terminal_tolerance,
        root_condition = pressure_distrib.root_condition)

    mkpath(joinpath(GRAPH_DIR, "graphs"))
    save_as_arrow(graph_df, joinpath(GRAPH_DIR, "graphs/$(vascular_tree).arrow"))
end
