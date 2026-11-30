"""
    create_pressure_distribution(tree_info, pressure_distrib; grid_dims = (50, 50, 50))

Evaluate the pressure distribution on the mesh `tree_info.MESH` and save two files in
`tree_info.GRAPH_DIR`:
- `pressure.vtu`: values on the surface vertices of the mesh;
- `pressure_volume.vti`: values at the vertices (voxel corners) of a `grid_dims` grid over the
  bounding box of the mesh, plus `inside` (1 = point inside or on the closed surface, 0 = outside).
  Stored as point data, so it can be sliced / clipped / thresholded and volume rendered in ParaView.
"""
function create_pressure_distribution(tree_info, pressure_distrib; grid_dims = (50, 50, 50))
    mesh = GeoIO.load(only(tree_info.MESH)).geometry
    if pressure_distrib.id == :gaussian
        if pressure_distrib.peak_position == :center
            center = xyz(centroid(mesh))
            p_nodes = [gaussian(xyz(v), center, pressure_distrib) for v in vertices(mesh)] 
            gt = GeoTable(mesh; vtable = (; pressure = p_nodes))   # values on vertices (rank 0)
            GeoIO.save(joinpath(tree_info.GRAPH_DIR, "pressure.vtu"), gt)
            @info "Saved $(joinpath(tree_info.GRAPH_DIR, "pressure.vtu"))"

            # volume: regular grid over the bounding box, values at the grid vertices
            # (voxel corners) -> PointData in the .vti, needed for Volume rendering in ParaView
            bbox = boundingbox(mesh)
            grid = CartesianGrid(minimum(bbox), maximum(bbox); dims = grid_dims)
            grid_points = collect(vertices(grid))
            p_points = [gaussian(xyz(p), center, pressure_distrib) for p in grid_points]
            # 1 if the point is inside or on the (closed) surface, for Threshold in ParaView;
            # != OUT, because the outer grid points lie exactly on the surface of the box
            inside = Int.(sideof(grid_points, mesh) .!= OUT)
            gt_volume = GeoTable(grid; vtable = (; pressure = p_points, inside = inside))
            volume_file = joinpath(tree_info.GRAPH_DIR, "pressure_volume.vti")
            GeoIO.save(volume_file, gt_volume)
            @info "Saved $volume_file"
        else 
            error("Only center")
        end
    else 
        error("Only gaussian")
    end
end

xyz(p) = ustrip.(to(p))

# peak_value at the center, approaches min_value far from it
gaussian(x, center, settings) = settings.min_value +
    (settings.peak_value - settings.min_value) * exp(-sum(abs2, x .- center) / (2*settings.spread^2))