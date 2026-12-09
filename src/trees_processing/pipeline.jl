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

Settings, inputs, outputs and code version of the build are written to
`<GRAPH_DIR>/graphs/build_info.toml` (see `build_info.jl`); the same settings are stored as Arrow
metadata `build_info` in every `.arrow` file. Returns the path of `build_info.toml`.
"""
function process_julia_graph(tree_info, pressure_distrib)
    @info "Processing individual trees..."
    mesh_info = collect_mesh_info(tree_info)
    @info "Pressure distribution: reach of the domain R = $(mesh_info.reach) $(mesh_info.length_unit)"

    build_info = collect_build_info(tree_info, pressure_distrib, mesh_info)
    build_info["git"]["available"] && build_info["git"]["dirty"] &&
        @warn "Uncommitted changes in tracked files: this build can't be reproduced from the commit " *
              "$(build_info["git"]["commit"]) alone (see git.changed_files in build_info.toml)"
    arrow_metadata = Dict("build_info" => toml_string(build_info))

    # distribution over the mesh: saves pressure.vtu / pressure_volume.vti (the volume data is
    # read again by the pressure reports, see Visualization.write_pressure_reports)
    create_pressure_field(tree_info, pressure_distrib, mesh_info.mesh, mesh_info.reach)
    outputs = Dict{String,Any}(
        "pressure_field" => file_entry(joinpath(tree_info.GRAPH_DIR, "pressure_volume.vti")),
        "pressure_surface" => file_entry(joinpath(tree_info.GRAPH_DIR, "pressure.vtu")),
    )
    for vascular_tree ∈ tree_info.vascular_trees
        result = process_individual_tree(tree_info.GRAPH_DIR, vascular_tree, pressure_distrib, mesh_info;
            metadata = arrow_metadata)
        outputs[vascular_tree] = tree_output_info(result)
    end
    # load (.arrow) every graph that this tree includes, collect info that we
    # need for the correct ODEs for the terminal part that connects all the parts of this tree
    # together and save it in one file (as .arrow)
    # nothing: the trees have different numbers of terminals, T.arrow not created (see T_not_created.log)
    T_PATH = process_terminal_nodes(tree_info, mesh_info.volume_L; metadata = arrow_metadata)
    isnothing(T_PATH) || (outputs["T"] = Dict{String,Any}("file" => file_entry(T_PATH)))

    # written last: only a complete build has a build_info.toml
    build_info["outputs"] = outputs
    return write_build_info(joinpath(tree_info.GRAPH_DIR, "graphs", "build_info.toml"), build_info)
end

"""
    process_individual_tree(GRAPH_DIR, vascular_tree, pressure_distrib, mesh_info; metadata = Dict())
        -> (; path, radius_fit, scaling)

Full pipeline for one vessel tree: read its files, add the information needed for the ODE
system, build the output table, scale it to the volume of the mesh (all trees, see
`volume_scaling.jl`), set up the pressure system (inflow and outflow trees) and save the table to
`<GRAPH_DIR>/graphs/<vascular_tree>.arrow`. The pressure report is written from the saved files
(see `Visualization.write_pressure_reports`). `mesh_info` holds the size of the mesh:
`volume_L` (the tree and the liver boundary values are scaled to it, see [`compute_volume_scaling`](@ref)),
`length_unit`, the bounding box `lo` / `hi` and the reach of the domain.

`metadata` (`String => String`) is stored in the `.arrow` file, together with `tree_build`: the
radius fit λ and the scaling of this tree (TOML). Returns the path of the `.arrow` file, λ and the
scaling (for the `outputs` of the build info).
"""
function process_individual_tree(GRAPH_DIR::String, vascular_tree::String, pressure_distrib, mesh_info;
    metadata = Dict{String,String}())
    GRAPH_PATH, EDGES_PATH, NODES_PATH = get_tree_paths(GRAPH_DIR, vascular_tree)
    edges_df, nodes_df = read_graph(GRAPH_PATH, EDGES_PATH, NODES_PATH)
    add_graph_characteristics!(edges_df, vascular_tree)
    graph_df = build_arrow_df(edges_df, nodes_df, vascular_tree)

    
    # all scaling to the mesh volume in one step (radius, conductance, vessel volume, flow; raw
    # columns kept), for every tree, before anything uses the values
    r0 = find_r0(graph_df)
    scaling = compute_volume_scaling(vascular_tree, mesh_info.volume_L, r0)
    apply_volume_scaling!(graph_df, scaling)

    # pressures and flows of every tree (inflow and outflow)
    # radii scaled uniformly by λ so that the solved root flow equals LiverFlows · s
    λ = fit_tree_radii!(graph_df, mesh_info.mesh, pressure_distrib, scaling, mesh_info.reach)

    mkpath(joinpath(GRAPH_DIR, "graphs"))
    ARROW_PATH = joinpath(GRAPH_DIR, "graphs/$(vascular_tree).arrow")
    tree_build = Dict{String,Any}("radius_fit" => λ, "scaling" => to_toml_value(scaling))
    save_as_arrow(graph_df, ARROW_PATH;
        metadata = merge(metadata, Dict("tree_build" => toml_string(tree_build))))
    return (; path = ARROW_PATH, radius_fit = λ, scaling = scaling)
end

function find_r0(df)
    k = findfirst(==(groups.marginal), df.ODE_groups)
    isnothing(k) && error("Tree $(df.vascular_tree_id[1]) has no marginal edge")
    neighbors = df.is_inflow[1] ? df.successors[k] : df.predecessors[k]
    length(neighbors) == 1 || error("Tree $(df.vascular_tree_id[1]) has $(length(neighbors)) root edges")
    return df.radius_mm[neighbors[1]]
end