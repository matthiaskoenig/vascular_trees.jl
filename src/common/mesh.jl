"""
    MeshUtils

Mesh of the domain (`.ply` in `CONFIG_DIR`), shared by the tree processing (volume, pressure
distribution) and the visualization (mesh surface in the simulation report): loading, unitless
coordinates, triangulated surface and enclosed volume.

The `.ply` file has no units; GeoIO reads its numbers as meters, [`strip_units`](@ref) turns them
back into the plain numbers of the file, which are in `MeshUnits().length_units[tree_configuration]`.
"""
module MeshUtils

    export load_mesh,
        strip_units,
        compute_mesh_center,
        compute_mesh_triangles,
        compute_mesh_volume

    using GeoIO,
        Meshes,
        Unitful

    using ..Definitions: MeshUnits

    """
        load_mesh(MESH) -> Mesh

    Load the mesh from `MESH`, the vector of `.ply` paths of a `TreeStructure` (`tree_info.MESH`);
    it must hold exactly one file.
    """
    function load_mesh(MESH)
        return GeoIO.load(only(MESH)).geometry
    end

    """
        strip_units(p) -> NTuple{3,Float64}-like

    Coordinates of the point `p` as plain numbers (the numbers of the `.ply` file).
    """
    strip_units(p) = ustrip.(to(p))

    """
        compute_mesh_center(mesh) -> coordinates

    Center (centroid) of `mesh` as plain numbers, see [`strip_units`](@ref).
    """
    compute_mesh_center(mesh) = strip_units(centroid(mesh))

    """
        compute_mesh_triangles(mesh) -> NamedTuple

    Surface of `mesh` as triangles: `points` (one `(x, y, z)` per vertex, unitless) and `triangles`
    (one `(a, b, c)` of 1-based vertex indices per triangle). Faces with more than three vertices
    (quads, polygons) are split as a fan from their first vertex: `(v1, vk, vk+1)`.
    """
    function compute_mesh_triangles(mesh)
        points = [Tuple(Float64.(strip_units(p))) for p in vertices(mesh)]
        triangles = NTuple{3,Int}[]
        for connectivity in elements(topology(mesh))
            v = indices(connectivity)
            for k in 2:(length(v) - 1)
                push!(triangles, (v[1], v[k], v[k + 1]))
            end
        end
        return (; points, triangles)
    end

    """
        compute_mesh_volume(mesh, tree_configuration) -> Float64

    Volume enclosed by the closed surface `mesh` in L. The mesh coordinates are unitless numbers;
    their length unit is taken from `MeshUnits().length_units[tree_configuration]` (e.g. `"mm"`),
    so the raw volume is in that unit cubed and is then converted to L.

    Divergence theorem: every triangle `(a, b, c)` of the surface (see [`compute_mesh_triangles`](@ref))
    adds the signed volume of the tetrahedron `(o, a, b, c)`:

        V = |Σ (a - o) · ((b - o) × (c - o))| / 6

    `o` is the centroid of the mesh (any point gives the same result for a closed surface, a point
    close to the mesh reduces rounding errors). `abs` makes the result independent of whether
    the faces point outward or inward. The surface must be closed and consistently oriented,
    otherwise the result is wrong.
    """
    function compute_mesh_volume(mesh, tree_configuration::AbstractString)
        o = compute_mesh_center(mesh)
        surface = compute_mesh_triangles(mesh)
        v = [p .- o for p in surface.points]
        six_volume = 0.0 # 6 · signed volume
        for (a, b, c) in surface.triangles
            six_volume += _compute_triple_product(v[a], v[b], v[c])
        end
        volume_raw = abs(six_volume) / 6 # in (mesh length unit)³

        # unit resolution: "mm" -> mm, volume in mm³ -> L
        length_unit = uparse(MeshUnits().length_units[tree_configuration])
        return ustrip(uconvert(u"L", volume_raw * length_unit^3))
    end

    # a · (b × c)
    _compute_triple_product(a, b, c) =
        a[1] * (b[2] * c[3] - b[3] * c[2]) -
        a[2] * (b[1] * c[3] - b[3] * c[1]) +
        a[3] * (b[1] * c[2] - b[2] * c[1])

end
