#=
Collecting information about terminal nodes from the files of all individual
vessel trees (arterial, portal, etc.).

Input: .arrow (table) for every individual vessel tree (arterial, portal, etc.).

Output: `T.arrow` (table) with information about terminal nodes.

Idea of this module: to collect and save the information about terminal nodes that is needed
    for the terminal part of the ODEs. These nodes are the connection points between the
    individual vessel trees.

Workflow:
1. [`process_terminal_nodes`](@ref) - entry point: load, process, save.
2. [`collect_graphs_information!`](@ref) - load the `.arrow` table of every tree.
3. [`build_tnodes_table`](@ref) - fill the blocks of the output table, tree by tree.
    - [`get_terminal_coordinates`](@ref) - coordinates of every terminal in one tree.
    - [`assemble_tnodes_table`](@ref) - stack the blocks into one `DataFrame`.

TODO: Flow affiliations are wrong.
=#

"""
    process_terminal_nodes(tree_info, mesh_volume; metadata = nothing) -> path or nothing

Load every individual vessel tree listed in `tree_info.vascular_trees`, collect the
terminal node information with [`build_tnodes_table`](@ref), and save it to
`<tree_info.GRAPH_DIR>/graphs/T.arrow` (with the Arrow `metadata`, e.g. the build info).
Returns the path of `T.arrow`.

Terminal k is paired by position across the trees, so every tree must have the same number of
terminals (preterminal edges). If not, `T.arrow` is not created (an old one is removed), a
warning is shown, the counts are written to `<GRAPH_DIR>/T_not_created.log` and `nothing` is
returned. After a successful build an old `T_not_created.log` is removed.

`tree_info` must provide `GRAPH_DIR`, `vascular_trees` and `tree_components`
(with the keys `:inflow_trees` and `:outflow_trees`).
"""
function process_terminal_nodes(tree_info, mesh_volume; metadata = nothing)
    @info "Processing terminal nodes..."

    # tree name => its table; the order of the output rows comes from
    # tree_info.vascular_trees, not from this (unordered) Dict
    graphs = Dict{String,DataFrame}()
    # load the tables of all trees (graphs) that belong to this tree configuration
    collect_graphs_information!(graphs, tree_info)

    T_PATH = joinpath(tree_info.GRAPH_DIR, "graphs/T.arrow")
    LOG_PATH = joinpath(tree_info.GRAPH_DIR, "T_not_created.log")

    # number of terminals (preterminal edges) of every tree, in the order of tree_info.vascular_trees
    n_terminals = [tree => count(==(groups.preterminal), graphs[tree].ODE_groups)
                   for tree in tree_info.vascular_trees]
    if !allequal(last.(n_terminals))
        log_terminal_mismatch(tree_info, n_terminals, T_PATH, LOG_PATH)
        return nothing
    end

    tnodes_info_df = build_tnodes_table(graphs, tree_info, mesh_volume)
    save_as_arrow(tnodes_info_df, T_PATH; metadata = metadata)
    # CSV.write(joinpath(tree_info.GRAPH_DIR, "graphs/T.csv"),tnodes_info_df)
    rm(LOG_PATH; force = true) # left from an earlier build that failed here
    return T_PATH
end

"""
    log_terminal_mismatch(tree_info, n_terminals, T_PATH, LOG_PATH)

Different numbers of terminals between the trees (`n_terminals`: tree => count): remove an old
`T.arrow` (it would not belong to the new tree tables), show a warning and write the counts
to `LOG_PATH`.
"""
function log_terminal_mismatch(tree_info, n_terminals, T_PATH, LOG_PATH)
    counts = join(("$tree = $n" for (tree, n) in n_terminals), ", ")
    removed_old = isfile(T_PATH)
    rm(T_PATH; force = true)

    @warn "T.arrow can not be created for $(tree_info.graph_id): the number of terminal nodes " *
          "differs between the trees ($counts). Terminals are paired by position, so all trees " *
          "need the same number. See $LOG_PATH"

    open(LOG_PATH, "w") do io
        println(io, "T.arrow not created - $(now())")
        println(io, "graph: $(tree_info.graph_id)")
        println(io, "directory: $(tree_info.GRAPH_DIR)")
        println(io)
        println(io, "The number of terminal nodes (preterminal edges) differs between the trees:")
        for (tree, n) in n_terminals
            println(io, "  $tree: $n")
        end
        println(io)
        println(io, "Terminal k is paired by position across the trees (build_tnodes_table),")
        println(io, "so every tree must have the same number of terminals.")
        removed_old && println(io, "An old T.arrow (from an earlier build) was removed.")
    end
    return LOG_PATH
end

"""
    collect_graphs_information!(graphs::Dict{String,DataFrame}, tree_info)

Load the `.arrow` table of every tree in `tree_info.vascular_trees` into `graphs`,
keyed by the tree name (e.g. `"A"`, `"V"`). Only the columns needed for the terminal
nodes are loaded.
"""
function collect_graphs_information!(graphs::Dict{String,DataFrame}, tree_info)
    # iterate over all graphs (tree) that belongs to this tree
    for vascular_tree ∈ tree_info.vascular_trees
        # get path to the .arrow file of this currently iterated graph
        GRAPH_PATH::String =
            joinpath(tree_info.GRAPH_DIR, "graphs", "$(vascular_tree).arrow")
        # load .arrow file as dataframe and store it in the dictionary with corresponding key
        graphs[vascular_tree] = load_arrow(
            GRAPH_PATH, 
            [
                :vascular_tree_id,
                :is_inflow,
                :nodes_ids,
                :nodes_coordinates,
                :all_edges,
                :terminal_edges,
                :preterminal_edges,
                :pressure_flows_L_per_min,
                :species_ids,
                :flow_ids,
                :ODE_groups,
            ]
        )
    end
end

"""
    build_tnodes_table(graphs::Dict{String,DataFrame}, tree_info) -> DataFrame

Build the terminal node table from the loaded trees in `graphs`.

The output has one row per terminal node. The number of terminals is taken from the `"V"`
graph. Terminal k (row k) connects the k-th preterminal edge (table order) of every tree;
the trees are not matched by distance.

Inside this function the data are collected in blocks of size `rows * n_terminals`
(`n_in` = number of inflow trees, `n_trees` = number of all trees), column k of a block
belongs to terminal k. [`assemble_tnodes_table`](@ref) turns each block into columns of the
output, see there for the column names.

| Block                  | Rows      | Content                                                              |
|:-----------------------|:----------|:---------------------------------------------------------------------|
| `species_ids`          | `1+n_in`  | row 1 is the terminal `T_k`, then one row per inflow tree            |
| `species_coordinates`  | `n_trees` | coordinates `(x, y, z)` of the terminal, one row per tree            |
| `species_affiliations` | `n_trees` | tree id each coordinate row belongs to                               |
| `flow_ids`             | `1+n_in`  | row 1 is `"Outflow"`, then one row per inflow tree                   |
| `flow_values`          | `1+n_in`  | row 1 is the sum of all outflow flows, then one row per inflow tree  |

Inflow rows and coordinate rows follow the order of `tree_info.vascular_trees`.
Coordinates come from [`get_terminal_coordinates`](@ref). A terminal whose leaf node
is not found keeps the coordinates `(0.0, 0.0, 0.0)` and the tree id `""`.
"""
function build_tnodes_table(
    graphs::Dict{String,DataFrame},
    tree_info,
    mesh_volume
)::DataFrame
    @info "Preparation steps"
    # === Table sizes, needed to preallocate the arrays below
    # Number of terminal nodes = number of columns of the output table.
    # TODO: taken from the "V" tree only; assumes every configuration has a "V" tree.
    n_terminals::Int = count(==(groups.terminal), graphs["V"].ODE_groups)
    n_inflow::Int = length(tree_info.tree_components[:inflow_trees])
    n_vascular_trees::Int = length(tree_info.vascular_trees)

    # === Preallocated blocks of the output table (row layout: see the docstring)
    # Column k belongs to terminal k in every block.
    # Blocks with `n_inflow + 1` rows: row 1 = the terminal itself / all outflow trees,
    # rows 2, 3, ... = one row per inflow tree.
    flow_values::Array{Float64,2} = zeros(n_inflow + 1, n_terminals)
    flow_ids::Array{String,2} = fill("", n_inflow + 1, n_terminals)
    flow_ids[1, :] .= "Outflow"
    species_ids::Array{String,2} = fill("", n_inflow + 1, n_terminals)
    species_ids[1, :] .= ["T_$n_terminal" for n_terminal = 1:n_terminals]
    # Blocks with one row per tree: coordinates of the terminal in that tree,
    # and the id of the tree the coordinates come from.
    species_coordinates::Array{NTuple{3,Float64}} = fill((0.0, 0.0, 0.0), n_vascular_trees, n_terminals)
    species_affiliations::Array{String,2} = fill("", n_vascular_trees, n_terminals)

    # Row that the next inflow tree writes to (row 1 is reserved for the outflow trees).
    k_inflow::Int = 2
    # The order of tree_info.vascular_trees fixes the order of the rows.
    for (tree_row, tree_id) in enumerate(tree_info.vascular_trees)
        graph = graphs[tree_id]
        # rows of this tree's table that are preterminal edges (one per terminal)
        preterminal = graph.ODE_groups .== groups.preterminal
        is_inflow = graph[1, :is_inflow]
        if is_inflow
            # each inflow tree gets its own row with flows, flow ids and species ids
            flow_values[k_inflow, :] .=
                selection_from_df(graph, (preterminal, :pressure_flows_L_per_min))
            flow_ids[k_inflow, :] .= selection_from_df(
                graph,
                (preterminal, :flow_ids),
            )
            species_ids[k_inflow, :] .= selection_from_df(
                graph,
                (preterminal, :species_ids),
            )
            k_inflow += 1
        else
            flow_values[1, :] .+= selection_from_df(graph, (preterminal, :pressure_flows_L_per_min))
        end

        tree_name = tree_id #graph[1, :vascular_tree_id]

        # coordinates of every terminal in this tree; `found` marks the terminals
        # whose leaf node was found, only those get the tree id
        species_coordinates[tree_row, :], found = get_terminal_coordinates(
            graph.nodes_ids,
            graph.nodes_coordinates,
            graph.all_edges[preterminal],
            is_inflow
        )
        species_affiliations[tree_row, found] .= tree_name
    end

    tnodes_info_df = assemble_tnodes_table(
        species_ids, 
        species_coordinates, 
        species_affiliations, 
        flow_ids, 
        flow_values, 
        n_terminals,
        mesh_volume
    )
    return tnodes_info_df
end

"""
    get_terminal_coordinates(nodes_ids, nodes_coordinates, preterminal_edges, is_inflow)
        -> (leaf_coordinates, found)

Coordinates of every terminal in one tree: element k belongs to the k-th preterminal
edge, i.e. to terminal k.

Only nodes have coordinates, so each preterminal edge takes the coordinates of one of
its two nodes, its leaf node (the attribute convention is described in read_tree_files.jl),
given by [`get_terminal_node`](@ref): the target in an inflow tree (e.g. edge `(3, 6)` gets
the coordinates of node 6), the source in an outflow tree (its edges were reversed).

Takes the table columns, not the whole `DataFrame`, so that Julia compiles this
function for the actual column types (function barrier).

Returns the coordinates and a `BitVector` `found`. If the leaf node of an edge is not
found, its coordinates stay `(0.0, 0.0, 0.0)` and `found` is `false`.
"""
function get_terminal_coordinates(
    nodes_ids,
    nodes_coordinates,
    preterminal_edges,
    is_inflow::Bool,
)
    leaf_coordinates::Vector{NTuple{3,Float64}} = fill((0.0, 0.0, 0.0), length(preterminal_edges))
    found = falses(length(preterminal_edges))
    # Node id => (x, y, z). Built once per tree so that each edge finds its node
    # directly instead of searching all nodes. Node columns are padded with
    # `missing` at the end; those rows are skipped.
    coordinates_by_node = Dict(
        id => coordinates
        for (id, coordinates) in zip(nodes_ids, nodes_coordinates)
        if !ismissing(id)
    )

    # k-th preterminal edge -> coordinates of terminal k as seen from this tree
    for (kg, edge) in enumerate(preterminal_edges)
        coordinates = get(coordinates_by_node, get_terminal_node(edge, is_inflow), nothing)
        # leaf node not found: keep the default (0, 0, 0), found[kg] stays false
        isnothing(coordinates) && continue
        leaf_coordinates[kg] = coordinates
        found[kg] = true
    end
    
    return leaf_coordinates, found
end

"""
    assemble_tnodes_table(species_ids, species_coordinates, species_affiliations,
        flow_ids, flow_values, n_terminals, mesh_volume) -> DataFrame

Convert the blocks filled by [`build_tnodes_table`](@ref) into the output table:
one row per terminal, every column has one concrete type (no `Any`).

# Columns
| Columns                        | Type                | Content                                               |
|:-------------------------------|:--------------------|:------------------------------------------------------|
| `species_id_1`                 | `String`            | terminal id `T_k`                                     |
| `species_id_2`, …              | `String`            | species of the terminal in each inflow tree           |
| `coordinates_1`, …             | `NTuple{3,Float64}` | `(x, y, z)` of the terminal in each tree              |
| `affiliation_1`, …             | `String`            | tree id of each `coordinates_*` (`""` if not found)   |
| `flow_id_1`                    | `String`            | `"Outflow"`                                           |
| `flow_id_2`, …                 | `String`            | flow id of the terminal in each inflow tree           |
| `pressure_flows_L_per_min_1`       | `Float64`           | sum of the flows of all outflow trees [L/min]         |
| `pressure_flows_L_per_min_2`, …    | `Float64`           | flow of the terminal in each inflow tree [L/min]      |
| `volume_L`                     | `Float64`           | terminal volume, `terminal_volume_L(mesh_volume, n_terminals)` [L] |

The index in `species_id_*`, `flow_id_*` and `pressure_flows_L_per_min_*` runs over inflow trees (after the
first column), in `coordinates_*` and `affiliation_*` over all trees, in the order of
`tree_info.vascular_trees`.

To get a block back in its `rows * n_terminals` form:
`permutedims(Matrix(df[:, r"^coordinates_"]))`.
"""
function assemble_tnodes_table(species_ids, species_coordinates, species_affiliations,
                            flow_ids, flow_values, n_terminals, mesh_volume)
    return hcat(
        block_to_df(species_ids, "species_id"),          # species_id_1 = T_k, then inflow species
        block_to_df(species_coordinates, "coordinates"), # one column per tree
        block_to_df(species_affiliations, "affiliation"),
        block_to_df(flow_ids, "flow_id"),                # flow_id_1 = "Outflow"
        block_to_df(flow_values, "pressure_flows_L_per_min"), # pressure_flows_L_per_min = summed outflow
        DataFrame(volume_L = fill(terminal_volume_L(mesh_volume, n_terminals), n_terminals))
    )
end
