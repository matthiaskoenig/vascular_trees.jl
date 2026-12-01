function compute_hydraulic_conductance(d, l)
    # mm⁴ / (Pa·s * mm) -> mm³ / (Pa·s)
    μ = 3.71e-3 # Pa·s, dynamic viscosity of blood
    c = π * d^4 / (128 * μ * l)
    return c
end

function pressure_solving_algorithm(tree_info, pressure_distrib)
    mesh = load_mesh(tree_info.MESH)
    for tree ∈ tree_info.vascular_trees
        df = load_tree(tree_info.GRAPH_DIR, tree)
        df.is_inflow[1] && create_problem(df, mesh, pressure_distrib)
    end
end

function load_tree(GRAPH_DIR, tree)
    ARROW_PATH::String = normpath(joinpath(GRAPH_DIR, "graphs/$(tree).arrow"))
    return load_arrow(ARROW_PATH)
end

function create_problem(df, mesh, pressure_distrib)
    id = df.vascular_tree_id[1] # tree id, e.g. "A": key for TreePressures / TreeFlows

    # The sparse matrix is collected as a list of entries instead of being written cell by cell
    # (inserting into a SparseMatrixCSC one cell at a time is slow).
    # Entry n means: matrix[rows[n], cols[n]] += values[n]
    rows   = Int[]     # equation index (matrix row) of each entry
    cols   = Int[]     # pressure-unknown index (matrix column) of each entry
    values = Float64[] # conductance coefficient of each entry
    labels = String[]  # same entry as text, e.g. "-c1,2" (only for the printed table)
    is_inflow = df.is_inflow[1]

    # column of node n = n, so the node columns are 1:(largest node id)
    n_pressure_cols = maximum(skipmissing(df.nodes_ids))
    # column names: one pressure unknown per node, e.g. "p3_A", then ΔP and Q of the tree
    # (columns dP_col = n_pressure_cols + 1, q_col = n_pressure_cols + 2)
    pressures = ["p$(i)_$(id)" for i in 1:n_pressure_cols]
    push!(pressures, "dP$(id)", "Q$(id)")

    # root node: the real node of the marginal edge (0, root)
    root = df.all_edges[findfirst(==(groups.marginal), df.ODE_groups)][2]

    # inflow trees: flow splits into successors; outflow trees: flow merges from predecessors
    neighbors = is_inflow ? df.successors : df.predecessors
    add_equations!(rows, cols, values, labels, df.all_edges, df.conductances_L_per_mmHg_min, df.ODE_groups,
            neighbors, is_inflow)
    
    # terminal (leaf) node of every preterminal edge
    pre = findall(==(2), df.ODE_groups)
    t_nodes = [is_inflow ? df.all_edges[k][2] : df.all_edges[k][1] for k in pre]

    # coordinates: nodes_ids / nodes_coordinates are parallel vectors, padded with `missing`
    coord_by_node = Dict(node => c for (node, c) in zip(df.nodes_ids, df.nodes_coordinates) if !ismissing(node))
    t_coords = [coord_by_node[n] for n in t_nodes]

    # relative pressure DROP root → terminal: the distribution flipped (reverse Gaussian), so that
    # terminals in the middle lose the least pressure, i.e. have the HIGHEST pressure:
    #   d = (peak + min - f) / peak   →  center: min/peak,  far from the center: 1
    # ΔP is the drop to a terminal far from the center (d = 1): p_n = p_root - d_n·ΔP
    f = pressure_field(mesh, pressure_distrib)
    peak, low = pressure_distrib.peak_value, pressure_distrib.min_value
    t_weights = [(peak + low - f(collect(c))) / peak for c in t_coords]

    # extra unknowns go right after the node pressure columns 1:n_pressure_cols
    dP_col = n_pressure_cols + 1
    q_col = n_pressure_cols + 2
    # rows 1:length(df.all_edges) are edge rows (row of edge k = k), terminal rows follow
    first_row = length(df.all_edges) + 1

    # system size before compaction: edge rows + one row per terminal + p_root row + Q row;
    # node columns + ΔP + Q
    n_rows = length(df.all_edges) + length(t_nodes) + 2
    n_cols = n_pressure_cols + 2
    right_side = zeros(n_rows)

    next_row = add_terminal_boundary!(rows, cols, values, labels, t_nodes, t_weights, root, dP_col, first_row)

    if is_inflow
        # uses THIS tree's offsets: the root edge's row and pressure columns lie in this tree's block
        add_inflow_boundary!(rows, cols, values, labels, df.all_edges, df.conductances_L_per_mmHg_min, df.ODE_groups,
            neighbors, q_col)

        # One more row, fix the root pressure of the tree to its known value.
        push!(rows, next_row)
        push!(cols, root)
        push!(values, 1.0)
        push!(labels, "+1")
        right_side[next_row] = TreePressures().pressures_mmHg[id]
    end

    # One more row, the known inflow Q of the tree: 1·Q = Q_in
    next_row += 1
    push!(rows, next_row)
    push!(cols, q_col)
    push!(values, 1.0)
    push!(labels, "+1")
    right_side[next_row] = TreeFlows().flows_L_per_min[id]

    # Compact numbering: keep only rows / columns that have at least one entry.
    # Empty rows (edges of groups 2, 3, outflow marginal edges) and empty columns
    # (unused node numbers) make the matrix singular.
    used_rows = sort!(unique(rows)) # old row numbers that are kept, new row r = used_rows[r]
    used_cols = sort!(unique(cols)) # old column numbers that are kept, new column c = used_cols[c]
    row_map = zeros(Int, n_rows); row_map[used_rows] = 1:length(used_rows) # old row → new row
    col_map = zeros(Int, n_cols); col_map[used_cols] = 1:length(used_cols) # old column → new column
    rows_compact = row_map[rows]
    cols_compact = col_map[cols]
    n_rows_compact = length(used_rows)
    n_cols_compact = length(used_cols)
    unknowns = pressures[used_cols]                    # names of the kept unknowns, e.g. "p3_A", "QA"
    right_side_compact = Vector(right_side)[used_rows] # every row with b ≠ 0 also has matrix entries

    # Build the matrix in one step. Entries with the same (row, col) are summed,
    # e.g. the shared node gets -c_k - Σ c_s from several pushed entries.
    conductances = sparse(rows_compact, cols_compact, values, n_rows_compact, n_cols_compact)
    @info "Pressure system: $(n_rows_compact) equations * $(n_cols_compact) unknowns " *
        "(removed $(n_rows - n_rows_compact) empty rows, $(n_cols - n_cols_compact) empty columns)"
    # square sparse system: `\` factorizes with UMFPACK (SparseArrays), throws if singular
    solution = conductances \ right_side_compact
    pressure_by_unknown = Dict(zip(unknowns, solution)) # e.g. "p3_A" => 52.1, "dPA" => ..., "QA" => ...
    @info "Tree $(id): root → periphery ΔP =$(pressure_by_unknown["dP$(id)"]) mmHg, Q = $(pressure_by_unknown["Q$(id)"]) L/min"

    # results as new columns of the tree table (padding rows / nodes and edges outside the system: NaN)
    df.nodes_pressures_mmHg = node_pressures(df, pressure_by_unknown)       # one per node, as nodes_ids
    df.pressure_drops_mmHg = edge_pressure_drops(df, df.nodes_pressures_mmHg) # one per edge, as all_edges
    df.pressure_flows_L_per_min = edge_flows(df, df.pressure_drops_mmHg, pressure_by_unknown)
    return df
end

"""
    add_equations!(rows, cols, values, labels, edges, conductances, groups, neighbors, is_inflow, row_offset, col_offset)

Append the flow-conservation equations of one tree as matrix entries
(`rows`, `cols`, `values`) plus their text form (`labels`).

One equation (matrix row) per edge `k = i → j` with conductance `c_k`:

- inflow  (successors `j → h`):   c_k·p_i - c_k·p_j + Σ c_s·(p_h - p_j) = 0
- outflow (predecessors `g → i`): c_k·p_i - c_k·p_j + Σ c_s·(p_i - p_g) = 0

i.e. flow through edge `k` = sum of flows through its neighbor edges `s`.

```
 inflow: flow SPLITS at the shared node j        neighbors = successors of k
                                                 edges[s] = (g, h) with g == j
                            s1
                       +---------> h1
            k          |
     i ----------> j --+                         c_k(p_i - p_j) = c_s1(p_j - p_h1)
                       |    s2                                  + c_s2(p_j - p_h2)
                       +---------> h2


 outflow: flow MERGES at the shared node i       neighbors = predecessors of k
                                                 edges[s] = (g, h) with h == i
            s1
     g1 ---------+
                 |      k
                 +--> i ----------> j            c_k(p_i - p_j) = c_s1(p_g1 - p_i)
                 |                                              + c_s2(p_g2 - p_i)
     g2 ---------+
            s2
```

Matrix row of edge `k` (`row_offset + k`), columns are node pressures (`col_offset + node`):

```
             p_i            p_j            p_far (h or g)
 inflow:    +c_k      -c_k - Σ c_s           +c_s
 outflow:   +c_k + Σ c_s     -c_k            -c_s
```

`row_offset` / `col_offset` shift the tree's block inside the full matrix.
"""
function add_equations!(rows, cols, values, labels, edges, conductances, groups, neighbors,
                        is_inflow::Bool)
    # Inflow and outflow differ only in signs and in which node is shared with the neighbor edges:
    #                 shared node   far node of neighbor   far coeff   shared coeff
    #   inflow:       j             h (of j → h)           +c_s        -c_s
    #   outflow:      i             g (of g → i)           -c_s        +c_s
    neighbor_sign = is_inflow ? 1 : -1
    far_sign_str, shared_sign_str = is_inflow ? ("+", "-") : ("-", "+")

    for (k, group) in enumerate(groups)
        group == 1 || continue # only "other" edges
        i, j = edges[k]
        c_edge = conductances[k]
        row = k

        # own edge term: +c_k·p_i - c_k·p_j
        push!(rows, row, row)
        push!(cols,  i,  j)
        push!(values, c_edge, -c_edge)
        push!(labels, "+c$i,$j", "-c$i,$j")

        shared = is_inflow ? j : i # node connecting this edge to its neighbors
        for s in neighbors[k]
            g, h = edges[s]
            if (is_inflow ? g : h) != shared
                @warn "Edge $(i) → $(j) has neighbor $(g) → $(h), which is not a successor/predecessor of the same edge."
            end
            far = is_inflow ? h : g # other end of the neighbor edge
            c_neighbor = conductances[s]

            # neighbor term: ±c_s·p_far ∓ c_s·p_shared
            push!(rows, row, row)
            push!(cols,  far,  shared)
            push!(values, neighbor_sign * c_neighbor, -neighbor_sign * c_neighbor)
            push!(labels, far_sign_str * "c$g,$h", shared_sign_str * "c$g,$h")
        end
    end
end

"""
    add_inflow_boundary!(rows, cols, values, labels, edges, conductances, groups, neighbors, row_offset, col_offset, q_col)

Inflow boundary of one inflow tree: the flow `Q` entering through the single marginal
(root, group 0) edge `k = i → j` equals the flow through its successors `j → h`:

    Q = Σ c_s·(p_j - p_h)   ⇔   1·Q + Σ c_s·p_h - Σ c_s·p_j = 0

Written into edge `k`'s row of this tree's block (`row_offset + k`, empty otherwise since
`add_equations!` only fills group-1 edges). `row_offset` / `col_offset` must be THIS tree's
offsets; `q_col` is the matrix column of this tree's `Q`.
"""
function add_inflow_boundary!(rows, cols, values, labels, edges, conductances, groups, neighbors, q_col::Int)
    for (k, group) in enumerate(groups)
        group == 0 || continue # the single "marginal" (root) edge
        i, j = edges[k]
        row = k

        # Q term
        push!(rows, row)
        push!(cols, q_col)
        push!(values, 1.0)
        push!(labels, "+1")

        shared = j # node connecting the root edge to its successors
        for s in neighbors[k]
            g, h = edges[s]
            if g != shared
                @warn "Edge $(i) → $(j) has neighbor $(g) → $(h), which is not a successor of the same edge."
            end
            far = h # other end of the successor edge
            c_neighbor = conductances[s]

            # successor term: +c_s·p_far - c_s·p_shared
            push!(rows, row, row)
            push!(cols, far, shared)
            push!(values, c_neighbor, -c_neighbor)
            push!(labels, "+c$g,$h", "-c$g,$h")
        end
        return nothing # only one marginal edge per tree
    end
    @warn "No marginal edge (group 0) found in inflow tree."
    return nothing
end

"""
    add_terminal_boundary!(rows, cols, values, labels, t_nodes, t_weights, root, dP_col, first_row)

Terminal boundary of one tree: the pressure DROP from the root to every terminal node `n` is the
relative drop `w_n` at its coordinates times the unknown drop `ΔP` of the tree (the drop from the
root to a terminal with `w = 1`). `create_problem` uses the flipped distribution, so `w = 1` far
from the center of the mesh and `w = min/peak` at the center (highest pressure in the middle):

    p_root - p_n = w_n·ΔP   ⇔   1·p_n - 1·p_root + w_n·ΔP = 0

So the ratios of the drops follow the distribution, and every terminal is below the root
as long as `ΔP > 0` (positive inflow). One matrix row per terminal node, starting at
`first_row`; the right side of these rows is 0.

```
             p_n    p_root    ΔP
 row:        +1      -1      +w_n
```

# Arguments
- `rows`, `cols`, `values`, `labels`: matrix entries, appended in place (see `add_equations!`).
- `t_nodes`: terminal node ids (the leaf end of each preterminal edge) = their pressure columns.
- `t_weights`: distribution value `w_n` (relative drop) at each terminal node, same order as `t_nodes`.
- `root`: node id (= pressure column) of the root of the tree.
- `dP_col`: matrix column of this tree's unknown `ΔP`.
- `first_row`: matrix row of the first terminal equation.

Returns the next free row (`first_row + length(t_nodes)`).
"""
function add_terminal_boundary!(rows, cols, values, labels, t_nodes, t_weights, root, dP_col, first_row)
    for (m, (n, w)) in enumerate(zip(t_nodes, t_weights))
        row = first_row + m - 1
        push!(rows, row, row, row)
        push!(cols, n, root, dP_col)
        push!(values, 1.0, -1.0, w)
        push!(labels, "+1", "-1", "+w$n")
    end
    return first_row + length(t_nodes)   # next free row
end

"""
    node_pressures(df, pressure_by_unknown) -> Vector{Float64}

Pressure (mmHg) of every node of one tree. Element `n` belongs to the same node as
`df.nodes_ids[n]` and `df.nodes_coordinates[n]`, so one index gives node id, coordinates and pressure.

`pressure_by_unknown` maps the unknown names of the solved system (`"p<node id>_<tree id>"`) to values.
Padding rows (`missing` node id) and nodes without an unknown in the system get `NaN`.
"""
function node_pressures(df, pressure_by_unknown::AbstractDict{String,Float64})
    tree_id = df.vascular_tree_id[1]
    pressures = fill(NaN, length(df.nodes_ids))
    for (n, id) in enumerate(df.nodes_ids)
        ismissing(id) && continue
        pressures[n] = get(pressure_by_unknown, "p$(id)_$(tree_id)", NaN)
    end
    return pressures
end

"""
    edge_pressure_drops(df, pressures) -> Vector{Float64}

Pressure drop `p_i - p_j` (mmHg) of every edge `i → j` of one tree. Element `k` belongs to
`df.all_edges[k]`. The marginal edge (group 0) gets `0`; padding rows and edges with a node
without pressure get `NaN`. `pressures` is the result of [`node_pressures`](@ref) for the same `df`.
"""
function edge_pressure_drops(df, pressures::AbstractVector{Float64})
    # node id => pressure, so that the edge's node ids need not equal positions in nodes_ids
    pressure_by_id = Dict(
        id => pressures[n] for (n, id) in enumerate(df.nodes_ids) if !ismissing(id)
    )
    drops = fill(NaN, length(df.all_edges))
    for (k, edge) in enumerate(df.all_edges)
        ismissing(edge) && continue
        if df.ODE_groups[k] == 0 # marginal edge: its outer node is not in the system
            drops[k] = 0.0
            continue
        end
        i, j = edge
        drops[k] = get(pressure_by_id, i, NaN) - get(pressure_by_id, j, NaN)
    end
    return drops
end

"""
    edge_flows(df, drops, pressure_by_unknown) -> Vector{Float64}

Volume flow `q_k = c_k·(p_i - p_j)` (L/min, conductances are in L/(mmHg·min)) of every edge `k` of one tree. Element `k` belongs to
`df.all_edges[k]`; `drops` is the result of [`edge_pressure_drops`](@ref) for the same `df`.

The marginal edge (group 0) has no pressure drop; its flow is taken from the flow balance instead:
- inflow tree: the unknown `Q<tree id>` of the solution,
- outflow tree: the sum of the flows of its predecessor edges.

Padding rows and edges without pressure get `NaN`.
"""
function edge_flows(df, drops::AbstractVector{Float64}, pressure_by_unknown::AbstractDict{String,Float64})
    flows = fill(NaN, length(df.all_edges))
    for k in eachindex(flows)
        (ismissing(df.all_edges[k]) || ismissing(df.conductances_L_per_mmHg_min[k])) && continue
        df.ODE_groups[k] == 0 && continue # marginal edge, set below
        flows[k] = df.conductances_L_per_mmHg_min[k] * drops[k]
    end
    tree_id = df.vascular_tree_id[1]
    for k in eachindex(flows)
        (ismissing(df.all_edges[k]) || df.ODE_groups[k] != 0) && continue
        flows[k] = df.is_inflow[1] ?
            get(pressure_by_unknown, "Q$(tree_id)", NaN) :
            sum(flows[s] for s in df.predecessors[k]; init = 0.0)
    end
    return flows
end