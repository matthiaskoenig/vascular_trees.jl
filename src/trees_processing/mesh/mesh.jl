#=
Mesh of the domain (`.ply` in CONFIG_DIR): loading, unitless coordinates, volume and
reach (largest distance from its center to a mesh vertex or a tree node).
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

function load_mesh(MESH_DIR)
    return GeoIO.load(only(MESH_DIR)).geometry
end

strip_units(p) = ustrip.(to(p))

"""
    compute_mesh_volume(mesh, tree_configuration) -> Float64

Volume enclosed by the closed surface `mesh` in L. The mesh coordinates are unitless numbers;
their length unit is taken from `MeshUnits().length_units[tree_configuration]` (e.g. `"mm"`),
so the raw volume is in that unit cubed and is then converted to L.

Divergence theorem: every face, split into triangles `(a, b, c)` (fan from its first vertex,
so quads / polygons work too), adds the signed volume of the tetrahedron `(o, a, b, c)`:

    V = |log_sd (a - o) · ((b - o) * (c - o))| / 6

`o` is the centroid of the mesh (any point gives the same result for a closed surface, a point
close to the mesh reduces rounding errors). `abs` makes the result independent of whether
the faces point outward or inward. The surface must be closed and consistently oriented,
otherwise the result is wrong.
"""
function compute_mesh_volume(mesh, tree_configuration::AbstractString)
    o = strip_units(centroid(mesh))
    six_volume = 0.0 # 6 · signed volume
    for face in elements(mesh)
        v = [strip_units(p) .- o for p in vertices(face)]
        for k in 2:(length(v) - 1) # triangle fan (v1, vk, vk+1)
            six_volume += _compute_triple_product(v[1], v[k], v[k + 1])
        end
    end
    volume_raw = abs(six_volume) / 6 # in (mesh length unit)³

    # unit resolution: "mm" -> mm, volume in mm³ -> L
    length_unit = uparse(MeshUnits().length_units[tree_configuration])
    return ustrip(uconvert(u"L", volume_raw * length_unit^3))
end

# a · (b * c)
_compute_triple_product(a, b, c) =
    a[1] * (b[2] * c[3] - b[3] * c[2]) -
    a[2] * (b[1] * c[3] - b[3] * c[1]) +
    a[3] * (b[1] * c[2] - b[2] * c[1])

"""
    compute_domain_reach(mesh, GRAPH_DIR, vascular_trees) -> Float64

Largest distance from the center (centroid) of `mesh` to any mesh vertex or any node of the
trees `vascular_trees` (read from `<GRAPH_DIR>/julia/<tree>_nodes.csv`), in mesh units.
Nodes outside the mesh are included, so the distribution reaches all of them.
"""
function compute_domain_reach(mesh, GRAPH_DIR, vascular_trees)
    center = strip_units(centroid(mesh))
    dist(c) = sqrt(sum(abs2, c .- center))
    reach = maximum(dist(strip_units(v)) for v in vertices(mesh))
    for tree in vascular_trees
        _, _, NODES_PATH = get_tree_paths(GRAPH_DIR, tree)
        nodes_df = read_nodes(NODES_PATH)
        reach = max(reach, maximum(dist((x, y, z)) for (x, y, z) in zip(nodes_df.x, nodes_df.y, nodes_df.z)))
    end
    return reach
end
