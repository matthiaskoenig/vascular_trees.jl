"""
Functions that convert the vessel trees written by the SyntheticVascularTrees generator into the
`.arrow` tables used by the simulations.

Data flow:
1. `process_julia_graph` (pipeline.jl): for every individual tree (A, P, V, B, ...) the
   generator files are read (io/), the tree table is built and scaled to the mesh volume
   (graph/), its pressures and flows are solved over the mesh (mesh/, pressure/), and
   `<GRAPH_DIR>/graphs/<tree>.arrow` is saved.
2. `process_terminal_nodes` (terminal_nodes.jl): the `.arrow` tables of all trees are loaded,
   the terminal node information is collected (terminal k = k-th preterminal edge of every
   tree), and `<GRAPH_DIR>/graphs/T.arrow` is saved.

Step 1 must run before step 2.

Folders:
- `io/`       reading the generator files;
- `graph/`    edge labels, the tree table, volume scaling;
- `mesh/`     the mesh of the domain (volume, reach);
- `pressure/` hydraulics, terminal pressure distribution, equations, solve, report.
"""
module TreesProcessing

    export process_julia_graph,
        process_terminal_nodes,
        create_pressure_field

    using DataFrames,
        Parameters,
        Arrow,
        ProgressMeter,
        CSV,
        SparseArrays,
        GeoIO,
        Meshes,
        Unitful,
        GeoTables,
        LinearSolve

    # qualified (JuMP.Model, ...): JuMP exports many common names
    import JuMP, HiGHS

    using ..Definitions:
        MeshUnits,
        FlowDirections,
        ODE_groups,
        TreeStructure

    using ..LiverParameters:
        LiverPressures,
        LiverFlows,
        LiverRadii,
        LIVER_VOLUME,
        BLOOD_VISCOSITY_PA_S

    using ..Units:
        MM3_PER_L,
        S_PER_MIN,
        PA_PER_MMHG

    using ..MeshUtils:
        load_mesh,
        strip_units,
        compute_mesh_center,
        compute_mesh_volume

    using ..TableUtils:
        get_extended_vector,
        rows_to_tuples,
        selection_from_df,
        save_as_arrow,
        swap_parts,
        block_to_df,
        load_arrow

    # ODE group codes and inflow/outflow tree names, defined in definitions.jl
    const groups::ODE_groups = ODE_groups()
    const flow_direction = FlowDirections()

    # Volume of the liver cube in which the tree was grown (0.1 cm sides): [cm^3] -> [L].
    # It is split equally between all terminal nodes.
    const volume_geometry::Float64 = (0.100 * 0.100 * 0.10) / 1000

    # in pipeline order
    include("io/read_tree_files.jl")
    include("graph/edge_labeling.jl")
    include("graph/graph_table.jl")
    include("graph/volume_scaling.jl")
    include("mesh/mesh.jl")
    include("pressure/hydraulics.jl")
    include("pressure/distribution.jl")
    include("pressure/equations.jl")
    include("pressure/solve.jl")
    include("pressure/terminal_lp.jl")
    include("pressure/report.jl")
    include("pipeline.jl")
    include("terminal_nodes.jl")
end
