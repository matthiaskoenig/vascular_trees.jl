#=
Mesh of the domain (`.ply` in CONFIG_DIR): summary used by the tree processing and reach
(largest distance from its center to a mesh vertex or a tree node). Loading, unitless
coordinates, surface and volume are shared with the visualization: src/common/mesh.jl (MeshUtils).
=#

function collect_mesh_info(tree_info)
    mesh = load_mesh(tree_info.MESH) # loaded once, shared by all trees
    bbox = boundingbox(mesh)
    return (;
        mesh = mesh,
        volume_L = compute_mesh_volume(mesh, tree_info.tree_configuration),
        length_unit = MeshUnits().length_units[tree_info.tree_configuration],
        lo = strip_units(minimum(bbox)),
        hi = strip_units(maximum(bbox)),
        reach = compute_domain_reach(mesh, tree_info.GRAPH_DIR, tree_info.vascular_trees),
    )
end

"""
    compute_domain_reach(mesh, GRAPH_DIR, vascular_trees) -> Float64

Largest distance from the center (centroid) of `mesh` to any mesh vertex or any node of the
trees `vascular_trees` (read from `<GRAPH_DIR>/julia/<tree>_nodes.csv`), in mesh units.
Nodes outside the mesh are included, so the distribution reaches all of them.
"""
function compute_domain_reach(mesh, GRAPH_DIR, vascular_trees)
    center = compute_mesh_center(mesh)
    dist(c) = sqrt(sum(abs2, c .- center))
    reach = maximum(dist(strip_units(v)) for v in vertices(mesh))
    for tree in vascular_trees
        _, _, NODES_PATH = get_tree_paths(GRAPH_DIR, tree)
        nodes_df = read_nodes(NODES_PATH)
        reach = max(reach, maximum(dist((x, y, z)) for (x, y, z) in zip(nodes_df.x, nodes_df.y, nodes_df.z)))
    end
    return reach
end
