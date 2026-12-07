"""
    create_pressure_field(tree_info, pressure_distrib, mesh, reach; grid_dims = (50, 50, 50))

Evaluate the pressure distribution on the mesh `tree_info.MESH` and save two files in
`tree_info.GRAPH_DIR`:
- `pressure.vtu`: values on the surface vertices of the mesh;
- `pressure_volume.vti`: values at the vertices (voxel corners) of a `grid_dims` grid over the
  bounding box of the mesh, plus `inside` (1 = point inside or on the closed surface, 0 = outside).
  Stored as point data, so it can be sliced / clipped / thresholded and volume rendered in ParaView.

Returns the volume data as a NamedTuple (the pressure report reads the same data from the `.vti`):
`center` (centroid of the mesh), `grid_xyz` (unitless coordinates of the grid vertices),
`pressure` and `inside` (one value per grid vertex, as in the `.vti`).
"""
function create_pressure_field(tree_info, pressure_distrib, mesh, reach; grid_dims = (50, 50, 50))
    f = create_distribution_shape(mesh, pressure_distrib, reach)

    p_nodes = compute_distribution_values(vertices(mesh), f)
    gt = GeoTable(mesh; vtable = (; pressure = p_nodes))   # values on vertices (rank 0)
    GeoIO.save(joinpath(tree_info.GRAPH_DIR, "pressure.vtu"), gt)
    @info "Saved $(joinpath(tree_info.GRAPH_DIR, "pressure.vtu"))"

    # volume: regular grid over the bounding box, values at the grid vertices
    # (voxel corners) -> PointData in the .vti, needed for Volume rendering in ParaView
    bbox = boundingbox(mesh)
    grid = CartesianGrid(minimum(bbox), maximum(bbox); dims = grid_dims)
    grid_points = collect(vertices(grid))
    p_points = compute_distribution_values(grid_points, f)
    # 1 if the point is inside or on the (closed) surface, for Threshold in ParaView;
    # != OUT, because the outer grid points lie exactly on the surface of the box
    inside = Int.(sideof(grid_points, mesh) .!= OUT)
    gt_volume = GeoTable(grid; vtable = (; pressure = p_points, inside = inside))
    volume_file = joinpath(tree_info.GRAPH_DIR, "pressure_volume.vti")
    GeoIO.save(volume_file, gt_volume)
    @info "Saved $volume_file"

    return (; center = compute_mesh_center(mesh), grid_xyz = strip_units.(grid_points), pressure = p_points, inside = inside)
end

# shape 1 at the center, → 0 far from it; spread: standard deviation (see `create_distribution_shape`)
compute_gaussian(x, center, spread) = exp(-sum(abs2, x .- center) / (2 * spread^2))

# shape 1 at the center, → 0 far from it: right half of a log-normal shifted to the center;
# log_mean, log_sd: mean / sd of log(distance) (from `compute_log_normal_parameters`)
function compute_log_normal(x, center, log_mean, log_sd)
    r = sqrt(sum(abs2, x .- center))                       # distance from the center
    r0 = exp(log_mean - log_sd^2)                          # mode of the log-normal → shifted to r = 0
    L(y) = exp(-(log(y) - log_mean)^2 / (2log_sd^2)) / y   # log-normal density without its constant factor
    return L(r + r0) / L(r0)
end

"""
    compute_log_normal_parameters(settings, reach) -> (log_mean, log_sd)

Log-space parameters of the `:log_normal` shape of a `PressureDistribution`: mean
m = `length_scale` (default `reach / 2`), variance v = `(cv · m)²`; then
log_sd = √(ln(1 + v/m²)) and log_mean = ln m - log_sd²/2.
"""
function compute_log_normal_parameters(settings, reach)
    m = something(settings.length_scale, reach / 2)
    v = (settings.cv * m)^2
    log_sd = sqrt(log(1 + v / m^2))
    log_mean = log(m) - log_sd^2 / 2
    return log_mean, log_sd
end

"""
    compute_distribution_values(points, f)

Evaluate the pressure field `f` (from [`create_distribution_shape`](@ref)) at each `Meshes.Point` in `points`.
"""
compute_distribution_values(points, f) = [f(strip_units(p)) for p in points]

"""
    create_distribution_shape(mesh, pressure_distrib, reach)

Return the shape of the distribution as a function `x -> value ∈ (0, 1]` (1 at the center of
the mesh) for unitless coordinates `x` (in the units of `mesh`), chosen by `pressure_distrib.id`
(`:gaussian` or `:log_normal`, see `PressureDistribution`). `reach` (from [`compute_domain_reach`](@ref))
sets the default `length_scale = R / 2` (Gaussian: standard deviation, log-normal: mean).
"""
function create_distribution_shape(mesh, pressure_distrib, reach)
    center = compute_mesh_center(mesh)
    if pressure_distrib.id == :gaussian
        spread = something(pressure_distrib.length_scale, reach / 2)
        return x -> compute_gaussian(x, center, spread)
    elseif pressure_distrib.id == :log_normal
        log_mean, log_sd = compute_log_normal_parameters(pressure_distrib, reach)
        return x -> compute_log_normal(x, center, log_mean, log_sd)
    else
        error("Unknown pressure distribution $(pressure_distrib.id)")
    end
end

"""
    compute_terminal_pressures(t_values, p_median, tolerance) -> Vector{Float64}

Pressure of every terminal of one tree (mmHg) from the distribution values `t_values` at the
terminal positions. Only the shape of the distribution is used (any shift / scale of the values
cancels); it is normalised around its median over the terminals of THIS tree:

    ŝ_n = (s_n - median(s)) / max|s - median(s)|      ∈ [-1, 1]
    p_n = p_median · (1 + tolerance · ŝ_n)

So exactly: median(p) = `p_median` and all terminals lie in `p_median · (1 ± tolerance)`
(e.g. 25 ± 5 mmHg); the terminal farthest from the median value reaches the edge of the band.
Higher distribution value → higher pressure (peak in the middle → highest pressure there).
If all values are equal, all terminals get `p_median`.
"""
function compute_terminal_pressures(t_values, p_median, tolerance)
    sorted = sort(t_values)
    T = length(sorted)
    s_median = isodd(T) ? sorted[(T + 1) ÷ 2] : (sorted[T ÷ 2] + sorted[T ÷ 2 + 1]) / 2
    deviation = maximum(abs(s - s_median) for s in t_values)
    deviation == 0 && return fill(float(p_median), T)
    return [p_median * (1 + tolerance * (s - s_median) / deviation) for s in t_values]
end
