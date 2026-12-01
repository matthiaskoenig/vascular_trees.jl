"""
    create_pressure_field(tree_info, pressure_distrib; grid_dims = (50, 50, 50))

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
function create_pressure_field(tree_info, pressure_distrib, mesh; grid_dims = (50, 50, 50))
    f = pressure_field(mesh, pressure_distrib)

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
    mesh_volume(mesh) -> Float64

Volume enclosed by the closed surface `mesh`, in the cube of the mesh length unit
(e.g. mm³ if the coordinates are in mm; unitless, like [`xyz`](@ref)).

Divergence theorem: every face, split into triangles `(a, b, c)` (fan from its first vertex,
so quads / polygons work too), adds the signed volume of the tetrahedron `(o, a, b, c)`:

    V = |Σ (a - o) · ((b - o) × (c - o))| / 6

`o` is the centroid of the mesh (any point gives the same result for a closed surface, a point
close to the mesh reduces rounding errors). `abs` makes the result independent of whether
the faces point outward or inward. The surface must be closed and consistently oriented,
otherwise the result is wrong.
"""
function mesh_volume(mesh)
    o = xyz(centroid(mesh))
    six_volume = 0.0 # 6 · signed volume
    for face in elements(mesh)
        v = [xyz(p) .- o for p in vertices(face)]
        for k in 2:(length(v) - 1) # triangle fan (v1, vk, vk+1)
            six_volume += _triple_product(v[1], v[k], v[k + 1])
        end
    end
    return abs(six_volume) / 6
end

# a · (b × c)
_triple_product(a, b, c) =
    a[1] * (b[2] * c[3] - b[3] * c[2]) -
    a[2] * (b[1] * c[3] - b[3] * c[1]) +
    a[3] * (b[1] * c[2] - b[2] * c[1])

# peak_value at the center, approaches min_value far from it
gaussian(x, center, settings) = settings.min_value +
    (settings.peak_value - settings.min_value) * exp(-sum(abs2, x .- center) / (2*settings.spread^2))

"""
    assign_pressure(points, f)

Evaluate the pressure field `f` (from [`pressure_field`](@ref)) at each `Meshes.Point` in `points`.
"""
assign_pressure(points, f) = [f(xyz(p)) for p in points]

"""
    pressure_field(mesh, pressure_distrib)

Return a function `x -> pressure` for unitless coordinates `x` (in the units of `mesh`),
defined by `pressure_distrib`.
"""
function pressure_field(mesh, pressure_distrib)
    pressure_distrib.id == :gaussian || error("Only gaussian")
    pressure_distrib.peak_position == :center || error("Only center")
    center = xyz(centroid(mesh))
    return x -> gaussian(x, center, pressure_distrib)
end