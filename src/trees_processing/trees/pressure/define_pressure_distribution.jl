"""
    create_pressure_field(tree_info, pressure_distrib, mesh, reach; grid_dims = (50, 50, 50))

Evaluate the pressure distribution on the mesh `tree_info.MESH` and save two files in
`tree_info.GRAPH_DIR`:
- `pressure.vtu`: values on the surface vertices of the mesh;
- `pressure_volume.vti`: values at the vertices (voxel corners) of a `grid_dims` grid over the
  bounding box of the mesh, plus `inside` (1 = point inside or on the closed surface, 0 = outside).
  Stored as point data, so it can be sliced / clipped / thresholded and volume rendered in ParaView.

Returns the volume data as a NamedTuple (used by [`write_pressure_report`](@ref)):
`center` (centroid of the mesh), `grid_xyz` (unitless coordinates of the grid vertices),
`pressure` and `inside` (one value per grid vertex, as in the `.vti`).
"""
function create_pressure_field(tree_info, pressure_distrib, mesh, reach; grid_dims = (50, 50, 50))
    f = pressure_field(mesh, pressure_distrib, reach)

    p_nodes = assign_pressure(vertices(mesh), f)
    gt = GeoTable(mesh; vtable = (; pressure = p_nodes))   # values on vertices (rank 0)
    GeoIO.save(joinpath(tree_info.GRAPH_DIR, "pressure.vtu"), gt)
    @info "Saved $(joinpath(tree_info.GRAPH_DIR, "pressure.vtu"))"

    # volume: regular grid over the bounding box, values at the grid vertices
    # (voxel corners) -> PointData in the .vti, needed for Volume rendering in ParaView
    bbox = boundingbox(mesh)
    grid = CartesianGrid(minimum(bbox), maximum(bbox); dims = grid_dims)
    grid_points = collect(vertices(grid))
    p_points = assign_pressure(grid_points, f)
    # 1 if the point is inside or on the (closed) surface, for Threshold in ParaView;
    # != OUT, because the outer grid points lie exactly on the surface of the box
    inside = Int.(sideof(grid_points, mesh) .!= OUT)
    gt_volume = GeoTable(grid; vtable = (; pressure = p_points, inside = inside))
    volume_file = joinpath(tree_info.GRAPH_DIR, "pressure_volume.vti")
    GeoIO.save(volume_file, gt_volume)
    @info "Saved $volume_file"

    return (; center = xyz(centroid(mesh)), grid_xyz = xyz.(grid_points), pressure = p_points, inside = inside)
end

function load_mesh(MESH_DIR)
    return GeoIO.load(only(MESH_DIR)).geometry
end

xyz(p) = ustrip.(to(p))

"""
    mesh_volume(mesh, tree_configuration) -> Float64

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
function mesh_volume(mesh, tree_configuration::AbstractString)
    o = xyz(centroid(mesh))
    six_volume = 0.0 # 6 · signed volume
    for face in elements(mesh)
        v = [xyz(p) .- o for p in vertices(face)]
        for k in 2:(length(v) - 1) # triangle fan (v1, vk, vk+1)
            six_volume += _triple_product(v[1], v[k], v[k + 1])
        end
    end
    volume_raw = abs(six_volume) / 6 # in (mesh length unit)³

    # unit resolution: "mm" -> mm, volume in mm³ -> L
    length_unit = uparse(MeshUnits().length_units[tree_configuration])
    return ustrip(uconvert(u"L", volume_raw * length_unit^3))
end

# a · (b * c)
_triple_product(a, b, c) =
    a[1] * (b[2] * c[3] - b[3] * c[2]) -
    a[2] * (b[1] * c[3] - b[3] * c[1]) +
    a[3] * (b[1] * c[2] - b[2] * c[1])

# shape 1 at the center, → 0 far from it; spread: standard deviation (see `pressure_field`)
gaussian(x, center, spread) = exp(-sum(abs2, x .- center) / (2 * spread^2))

# shape 1 at the center, → 0 far from it: right half of a log-normal shifted to the center;
# log_mean, log_sd: mean / sd of log(distance) (from `log_normal_parameters`)
function log_normal(x, center, log_mean, log_sd)
    r = sqrt(sum(abs2, x .- center))                       # distance from the center
    r0 = exp(log_mean - log_sd^2)                          # mode of the log-normal → shifted to r = 0
    L(y) = exp(-(log(y) - log_mean)^2 / (2log_sd^2)) / y   # log-normal density without its constant factor
    return L(r + r0) / L(r0)
end

"""
    log_normal_parameters(settings, reach) -> (log_mean, log_sd)

Log-space parameters of the `:log_normal` shape of a `PressureDistribution`: mean
m = `length_scale` (default `reach / 2`), variance v = `(cv · m)²`; then
log_sd = √(ln(1 + v/m²)) and log_mean = ln m - log_sd²/2.
"""
function log_normal_parameters(settings, reach)
    m = something(settings.length_scale, reach / 2)
    v = (settings.cv * m)^2
    log_sd = sqrt(log(1 + v / m^2))
    log_mean = log(m) - log_sd^2 / 2
    return log_mean, log_sd
end

"""
    domain_reach(mesh, GRAPH_DIR, vascular_trees) -> Float64

Largest distance from the center (centroid) of `mesh` to any mesh vertex or any node of the
trees `vascular_trees` (read from `<GRAPH_DIR>/julia/<tree>_nodes.csv`), in mesh units.
Nodes outside the mesh are included, so the distribution reaches all of them.
"""
function domain_reach(mesh, GRAPH_DIR, vascular_trees)
    center = xyz(centroid(mesh))
    dist(c) = sqrt(sum(abs2, c .- center))
    reach = maximum(dist(xyz(v)) for v in vertices(mesh))
    for tree in vascular_trees
        _, _, NODES_PATH = paths_initialization(GRAPH_DIR, tree)
        nodes_df = read_nodes(NODES_PATH)
        reach = max(reach, maximum(dist((x, y, z)) for (x, y, z) in zip(nodes_df.x, nodes_df.y, nodes_df.z)))
    end
    return reach
end

"""
    assign_pressure(points, f)

Evaluate the pressure field `f` (from [`pressure_field`](@ref)) at each `Meshes.Point` in `points`.
"""
assign_pressure(points, f) = [f(xyz(p)) for p in points]

"""
    pressure_field(mesh, pressure_distrib, reach)

Return the shape of the distribution as a function `x -> value ∈ (0, 1]` (1 at the center of
the mesh) for unitless coordinates `x` (in the units of `mesh`), chosen by `pressure_distrib.id`
(`:gaussian` or `:log_normal`, see `PressureDistribution`). `reach` (from [`domain_reach`](@ref))
sets the default `length_scale = R / 2` (Gaussian: standard deviation, log-normal: mean).
"""
function pressure_field(mesh, pressure_distrib, reach)
    center = xyz(centroid(mesh))
    if pressure_distrib.id == :gaussian
        spread = something(pressure_distrib.length_scale, reach / 2)
        return x -> gaussian(x, center, spread)
    elseif pressure_distrib.id == :log_normal
        log_mean, log_sd = log_normal_parameters(pressure_distrib, reach)
        return x -> log_normal(x, center, log_mean, log_sd)
    else
        error("Unknown pressure distribution $(pressure_distrib.id)")
    end
end