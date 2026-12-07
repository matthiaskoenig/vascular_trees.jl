"""
    Visualization

Output for viewing the results, written from the files on disk (graph build and simulations):
- `vtkhdf.jl`: the simulation results of every vascular tree as time-dependent VTKHDF files for
  ParaView, see [`write_vtkhdf_files`](@ref);
- `reports/`: stand-alone HTML reports in `<GRAPH_DIR>/reports/`:
  - `pressure_report.jl`: solved pressures and flows of every tree, from the graph build
    (`graphs/<tree>.arrow`, `graphs/build_info.toml`, `pressure_volume.vti`), see
    [`write_pressure_reports`](@ref);
  - `simulation_report.jl`: intervention and terminal edges of every tree in the mesh, from the
    simulation files, see [`write_simulation_report`](@ref);
  - `report_utils.jl`: report paths, number formatting, Julia → JavaScript literals.
"""
module Visualization

    export write_vtkhdf_files,
        write_vtkhdf,
        write_pressure_reports,
        write_simulation_report

    using DataFrames,
        HDF5,
        GeoIO,
        GeoTables,
        Meshes,
        Unitful,
        TOML

    using ..TableUtils:
        load_arrow,
        decompose_lists

    using ..Definitions: ODE_groups, MeshUnits
    using ..MeshUtils: load_mesh, compute_mesh_center, compute_mesh_triangles, strip_units
    using ..Provenance: file_sha256
    using ..TreesProcessing: get_terminal_node, get_root_node
    using ..Simulation: simulation_path
    using ..PharmacokineticModels: Interventions
    using ..PharmacokineticModels.Interventions: f_intervention

    # ODE group codes, defined in definitions.jl
    const groups = ODE_groups()

    include("vtkhdf.jl")
    include("reports/report_utils.jl")
    include("reports/pressure_report.jl")
    include("reports/simulation_report.jl")
end
