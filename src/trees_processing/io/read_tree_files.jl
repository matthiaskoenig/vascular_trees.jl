#=
Read vascular tree data from CSV files produced by the SyntheticVascularTree generator
and assemble them into DataFrames ready for graph construction.

## Edge attribute convention

In the SyntheticVascularTree format, all attributes are stored on *nodes*, not edges.
The file writer therefore iterates over nodes (nnodes) rather than edges (nedges).
Attributes of a node describe the edge *arriving at* that node (the "target" edge):

    1 → 2 → 3

- Node 1 (root): has `flow`, `radius` — no `length` or `pressure_drop` (no incoming edge).
- Node 2: has `flow`, `radius`, `length`, `pressure_drop` → these values characterise edge (1, 2).

Inflow/outflow direction is irrelevant at this stage; every tree is read as flowing from
the highest-index node to the lowest. Direction reversal is handled downstream.
=#


"""
    read_edges(GRAPH_PATH, EDGES_PATH) -> DataFrame

Load a complete edge table by joining the graph skeleton (connectivity) with edge
attributes (physical quantities).

The two LG are joined on `:target_id`. Missing values are not allowed in the
result and will raise an error if any join keys are unmatched.

# Arguments
- `GRAPH_PATH`: path to the LG containing edge connectivity (source/target node ids).
- `EDGES_PATH`: path to the CSV containing per-edge physical attributes.

# Returns
A `DataFrame` with columns from both sources, with units converted as described in
[`read_edge_attributes`](@ref).
"""
function read_edges(GRAPH_PATH::String, EDGES_PATH::String)::DataFrame
    edges_df::DataFrame = read_graph_skeleton(GRAPH_PATH)
    edges_attrib_df::DataFrame = read_edge_attributes(EDGES_PATH)
    leftjoin!(edges_df, edges_attrib_df, on = :target_id)
    disallowmissing!(edges_df)

    return edges_df
end

"""
    read_graph_skeleton(GRAPH_PATH) -> DataFrame

Read edge connectivity from a Graphs.jl LGFormat file and return it as a `DataFrame`
with columns `[:source_id, :target_id]`.

The first line of an LGFormat file is a metadata header not column names, so it is skipped.

# Arguments
- `GRAPH_PATH`: path to the `.lg` file with source and target node ids.
"""
function read_graph_skeleton(GRAPH_PATH::String)::DataFrame
    graph_skeleton::DataFrame = CSV.read(GRAPH_PATH, DataFrame;
                                         header=[:source_id, :target_id], skipto=2, delim=',',
                                         types=Dict(:source_id => Int, :target_id => Int))

    return graph_skeleton
end

"""
    read_edge_attributes(EDGES_PATH) -> DataFrame

Read per-edge physical attributes from CSV, rename columns to short canonical names,
and convert units to SI-adjacent values used throughout the pipeline:

| Original column                 | Renamed to        | Unit conversion         |
|:--------------------------------|:------------------|:------------------------|
| `edge_idx`                      | `target_id`       | —                       |
| `leaf_count`                    | `leaf`            | —                       |
| `radius_in_mm`                  | `radius_mm`       | mm (unchanged)          |
| `flow_in_mm3_per_s`             | `flows_L_per_min` | mm³/s → L/min           |
| `length_in_mm`                  | `length_mm`       | mm (unchanged)          |
| `pressure_drop_in_kg_per_mm_s2` | `pressure_drop`   | kg/(mm·s²) (unchanged)  |

New columns:
- `volumes_L`: `π · radius² · length / 10⁶` [L];
- `conductances_L_per_mmHg_min`: Poiseuille conductance `π d⁴ / (128 μ l)` (see
  `compute_hydraulic_conductance`), mm³/(Pa·s) → L/(mmHg·min), so that
  `flow [L/min] = conductance · Δp [mmHg]`.

# Arguments
- `EDGES_PATH`: path to the CSV file with edge attributes.
"""
function read_edge_attributes(EDGES_PATH::String)::DataFrame
    edges_attrib_df::DataFrame = CSV.read(
        EDGES_PATH, 
        DataFrame,
        types=Dict(
            :edge_idx => Int,
            :leaf_count => Int,
            :radius_in_mm => Float64,
            :flow_in_mm3_per_s => Float64,
            :length_in_mm => Float64,
            :pressure_drop_in_kg_per_mm_s2 => Float64
        ); 
        delim=","
    )
    rename!(
        edges_attrib_df,
        Dict(
            :edge_idx => :target_id,
            :leaf_count => :leaf,
            :radius_in_mm => :radius_mm,
            :flow_in_mm3_per_s => :flows_L_per_min,
            :length_in_mm => :length_mm,
            :pressure_drop_in_kg_per_mm_s2 => :pressure_drop
        )
    )
    edges_attrib_df.flows_L_per_min .= edges_attrib_df.flows_L_per_min .* (S_PER_MIN / MM3_PER_L) # mm³/s → L/min
    edges_attrib_df.volumes_L = π .* edges_attrib_df.radius_mm .^ 2 .* edges_attrib_df.length_mm ./ MM3_PER_L  # mm³ → L
    edges_attrib_df.conductances_L_per_mmHg_min =
        compute_hydraulic_conductance.(2 .* edges_attrib_df.radius_mm, edges_attrib_df.length_mm) .*
        (PA_PER_MMHG * S_PER_MIN / MM3_PER_L) # mm³/(Pa·s) → L/(mmHg·min)
    return edges_attrib_df
end

"""
    read_nodes(NODES_PATH) -> DataFrame

Read node spatial coordinates from CSV and return a `DataFrame` with columns
`[:ids, :x, :y, :z]` (coordinates in mm, unchanged from source).

# Arguments
- `NODES_PATH`: path to the CSV file with node coordinates.
"""
function read_nodes(NODES_PATH::String)::DataFrame
    nodes_df::DataFrame = CSV.read(
        NODES_PATH, DataFrame,
        types=Dict(
            :node_idx => Int,
            :x_coord_in_mm => Float64,
            :y_coord_in_mm => Float64,
            :z_coord_in_mm => Float64,
        ); 
        delim=","
    )
    rename!(
        nodes_df,
        Dict(
            :node_idx => :ids,
            :x_coord_in_mm => :x,
            :y_coord_in_mm => :y,
            :z_coord_in_mm => :z,
        )
    )

    return nodes_df
end

"""
    get_tree_paths(GRAPH_DIR, vascular_tree) -> (GRAPH_PATH, EDGES_PATH, NODES_PATH)

Return paths to the `.lg`, `_edges.csv` and `_nodes.csv` files of `vascular_tree`
(all in `<GRAPH_DIR>/julia/`).
"""
function get_tree_paths(
    GRAPH_DIR::String,
    vascular_tree::String,
)::Tuple{String,String,String}
    GRAPH_PATH::String = joinpath(GRAPH_DIR, "julia/$(vascular_tree).lg")
    EDGES_PATH::String = joinpath(GRAPH_DIR, "julia/$(vascular_tree)_edges.csv")
    NODES_PATH::String = joinpath(GRAPH_DIR, "julia/$(vascular_tree)_nodes.csv")

    return GRAPH_PATH, EDGES_PATH, NODES_PATH
end

"""
    read_graph(GRAPH_PATH, EDGES_PATH, NODES_PATH) -> (edges_df, nodes_df)

Read the graph files of one tree.

# Returns
- `edges_df`: one row per edge; `source_id`, `target_id` joined with the edge
  attributes (`leaf`, `radius_mm`, `flows_L_per_min`, `length_mm`, `pressure_drop`, `volumes_L`,
  `conductances_L_per_mmHg_min`).
- `nodes_df`: one row per node; `ids`, `x`, `y`, `z`.

See `read_edges` / `read_nodes` in read_tree_files.jl for renaming and unit conversion.
"""
function read_graph(
    GRAPH_PATH::String,
    EDGES_PATH::String,
    NODES_PATH::String,
)::Tuple{DataFrame,DataFrame}
    edges_df::DataFrame = read_edges(GRAPH_PATH, EDGES_PATH)
    nodes_df::DataFrame = read_nodes(NODES_PATH)

    return edges_df, nodes_df
end
