"""
    fit_tree_radii!(df, mesh, pressure_distrib, scaling, reach; tol = 1e-8) -> (df, λ)

Solve the pressures of one tree and scale its radii so that the solved root flow equals the
ground truth `scaling.Q_root_L_per_min` (`LiverFlows` · s). Needs `root_condition = :pressure`
(p_root and terminal pressures fixed, Q is a result of the system). The terminal pressures are
chosen in the first solve (see `terminal_method` of `PressureDistribution`) and kept in the second.

1. solve the pressure system → root flow Q;
2. scale all radii of the real edges (groups `other`, `preterminal`) by λ = (Q_target / Q)^(1/4):
   at fixed pressures the system is linear in the conductances (c ∝ r⁴), so Q scales by λ⁴ and
   hits Q_target in one step. Radius ratios (Murray, from the generator) are kept; conductances
   and vessel volumes are recomputed from the new radii;
3. solve again, so the table holds the pressures and flows of the final radii, and check
   |Q - Q_target| / Q_target < `tol`.

The root radius is a result (logged next to `LiverRadii` · s^(1/3)). Returns the table and the
fit factor λ (shown in the pressure report).

A Murray redistribution r_k ∝ ∛q_k at fixed pressures is NOT used: it is unstable
(sibling branches: r' ∝ r^(4/3), the weaker branch shrinks to 0 and the matrix becomes singular).
"""
function fit_tree_radii!(df, mesh, pressure_distrib, scaling, reach; tol = 1e-8)
    id = df.vascular_tree_id[1]
    pressure_distrib.root_condition == :pressure ||
        error("Tree $(id): fit_tree_radii! needs root_condition = :pressure (with :flow, Q is prescribed " *
              "and always equals Q_root, so there is nothing to fit)")
    Q_target = scaling.Q_root_L_per_min
    # real edges only: marginal and terminal self-edges have length 0 and keep their values
    edges = findall(g -> g == groups.other || g == groups.preterminal, df.ODE_groups)

    _, Q, t_pressures = solve_tree_pressures!(df, mesh, pressure_distrib, scaling, reach)
    λ = (Q_target / Q)^(1 / 4)
    set_radii!(df, edges, df.radius_scaled_mm[edges] .* λ)

    # same terminal pressures as in the first solve: with fixed pressures, scaling all conductances
    # by λ⁴ leaves the pressures unchanged and scales Q by λ⁴ (with :lp_l1 the LP optimum need not be
    # unique, so it is not solved again)
    _, Q, _ = solve_tree_pressures!(df, mesh, pressure_distrib, scaling, reach; verbose = false,
                                    t_pressures = t_pressures)
    dQ = abs(Q - Q_target) / Q_target
    dQ < tol || error("Tree $(id): Q = $(Q) L/min after radius scaling, target $(Q_target) " *
                      "(rel. error $(dQ))")

    n_back = count(<(0), df.pressure_flows_L_per_min[edges])
    if n_back > 0
        # :lp_l1 with a positive minimal pressure drop excludes backflow
        pressure_distrib.terminal_method == :lp_l1 && pressure_distrib.min_pressure_drop_mmHg > 0 &&
            error("Tree $(id): $(n_back) edges with backflow despite terminal_method = :lp_l1")
        @warn "Tree $(id): $(n_back) edges with backflow (set by the terminal pressures)"
    end

    # root edge: the single neighbor of the marginal edge
    k = findfirst(==(groups.marginal), df.ODE_groups)
    root_edge = (df.is_inflow[1] ? df.successors[k] : df.predecessors[k])[1]
    @info "Tree $(id): radii * λ = $(round(λ; sigdigits = 4)), Q = $(Q) L/min (target $(Q_target)), " *
        "r_root = $(round(df.radius_scaled_mm[root_edge]; sigdigits = 4)) mm " *
        "(LiverRadii · s^(1/3): $(round(LiverRadii().root_mm[id] * scaling.volume_ratio^(1 / 3); sigdigits = 4)) mm)"
    return λ
end


"""
    solve_tree_pressures!(df, mesh, pressure_distrib, scaling, reach; verbose = false,
                          t_pressures = nothing) -> (df, Q, t_pressures)

Solve the pressure system of one tree (see [`assemble_pressure_system`](@ref)) and write the
columns `nodes_pressures_mmHg`, `nodes_target_pressures_mmHg`, `pressure_drops_mmHg` and
`pressure_flows_L_per_min`. Returns the table, the flow `Q` at the root and the terminal pressures
used (same order as the terminals of the system).

The terminal targets are the distribution values ([`compute_terminal_target_pressures`](@ref)).
What the terminals are fixed at depends on `pressure_distrib.terminal_method`:
- `:fixed`: the targets;
- `:lp_l1`: the targets if the solution with them has a pressure drop
  `≥ pressure_distrib.min_pressure_drop_mmHg` on every real edge; otherwise the terminal pressures
  of [`choose_terminal_pressures_l1`](@ref) (shared band, minimal L1 distance to the targets).

`t_pressures` (given): fix the terminals at these values instead (no choice, no LP); used by
[`fit_tree_radii!`](@ref) to keep the terminal pressures of the first solve after scaling the radii.
"""
function solve_tree_pressures!(df, mesh, pressure_distrib, scaling, reach; verbose = false,
                               t_pressures = nothing)
    id = df.vascular_tree_id[1] # tree id, e.g. "A"
    hasproperty(df, :conductances_scaled_L_per_mmHg_min) ||
        error("Tree $(id) is not scaled to the mesh volume, call apply_volume_scaling! first")
    # what is fixed at the root besides the terminal pressures: :flow (Q_in) or :pressure (p₁)
    root_condition = pressure_distrib.root_condition
    fixed_root = root_condition == :flow ? "Q_root = $(scaling.Q_root_L_per_min) L/min" :
                                           "p_root = $(scaling.p_root_mmHg) mmHg"
    verbose && @info "Tree $(id): mesh = $(round(100 * scaling.volume_ratio; sigdigits = 3)) % of the liver volume, " *
        "fixed: $(fixed_root), terminal p = $(scaling.p_terminal_mmHg) ± " *
        "$(100 * pressure_distrib.terminal_tolerance) % mmHg ($(pressure_distrib.terminal_method))"

    system = assemble_pressure_system(df, root_condition, scaling)
    verbose && @info "Pressure system: $(size(system.coefficients, 1)) equations * $(size(system.coefficients, 2)) unknowns " *
        "(removed $(system.n_removed_rows) empty rows, $(system.n_removed_cols) empty columns)"

    # distribution values of the terminals (curve over the mesh, sampled at the terminals, mapped into the band)
    t_targets = compute_terminal_target_pressures(df, system.t_nodes, mesh, pressure_distrib, scaling, reach)
    verbose && @info "Tree $(id): terminal pressures $(round(minimum(t_targets); sigdigits = 4)) … " *
        "$(round(maximum(t_targets); sigdigits = 4)) mmHg ($(length(t_targets)) terminals)"

    if isnothing(t_pressures)
        t_pressures = t_targets
        if pressure_distrib.terminal_method == :lp_l1
            min_drop = pressure_distrib.min_pressure_drop_mmHg
            smallest = minimum_edge_drop(system, solve_pressure_system(system, t_targets))
            if smallest < min_drop
                p_terminal = scaling.p_terminal_mmHg
                tol = pressure_distrib.terminal_tolerance
                band = (p_terminal * (1 - tol), p_terminal * (1 + tol))
                t_pressures = choose_terminal_pressures_l1(system, t_targets, band, min_drop; id = id)
                shifts = abs.(t_pressures .- t_targets)
                n_moved = count(>(1e-9), shifts)
                @info "Tree $(id): smallest edge pressure drop $(round(smallest; sigdigits = 3)) mmHg < $(min_drop) mmHg " *
                    "with the distribution values; LP (L1) moved $(n_moved) of $(length(t_targets)) terminals, " *
                    "largest shift $(round(maximum(shifts); sigdigits = 3)) mmHg"
            end
        end
    end

    solution = solve_pressure_system(system, t_pressures)
    pressure_by_unknown = Dict(zip(system.unknowns, solution)) # e.g. "p3_A" => 52.1, "QA" => ...
    verbose && @info "Tree $(id) ($(root_condition) fixed): p_root = $(pressure_by_unknown["p$(system.root)_$(id)"]) mmHg " *
        "(LiverPressures: $(scaling.p_root_mmHg)), Q = $(pressure_by_unknown["Q$(id)"]) L/min " *
        "(LiverFlows · ρ: $(scaling.Q_root_L_per_min))"

    # results as new columns of the tree table (padding rows / nodes and edges outside the system: NaN)
    df.nodes_pressures_mmHg = collect_node_pressures(df, pressure_by_unknown)       # one per node, as nodes_ids
    df.nodes_target_pressures_mmHg = collect_terminal_targets(df, system.t_nodes, t_targets)
    df.pressure_drops_mmHg = compute_edge_pressure_drops(df, df.nodes_pressures_mmHg) # one per edge, as all_edges
    df.pressure_flows_L_per_min = compute_edge_flows(df, df.pressure_drops_mmHg, pressure_by_unknown)
    return df, pressure_by_unknown["Q$(id)"], t_pressures
end

"""
    assemble_pressure_system(df, root_condition, scaling) -> NamedTuple

Sparse linear system of one tree with the node pressures and the root flow `Q` as unknowns:
flow conservation of every inner edge, the root flow equation, one row per terminal
(`1·p_t = value`, its right side is set by [`solve_pressure_system`](@ref)) and the root condition
(`:flow`: `1·Q = Q_root`; `:pressure`: `1·p₁ = p_root`). Rows and columns without entries are
removed (compact numbering), otherwise the matrix is singular.

Fields of the result:
- `coefficients`, `right_side`: the compact matrix and right side (terminal rows: 0);
- `unknowns`: names of the compact columns, e.g. `"p3_A"`, `"QA"`;
- `t_nodes`: terminal node ids (leaf end of each preterminal edge);
- `terminal_rows`, `t_cols`: compact row / column of each terminal, same order as `t_nodes`;
- `edge_cols`: `(column of p_i, column of p_j)` of every real edge `i → j` (groups `other`,
  `preterminal`), in the stored orientation (= direction of the blood, also for outflow trees);
- `root`: root node id; `n_removed_rows`, `n_removed_cols`: removed empty rows / columns.
"""
function assemble_pressure_system(df, root_condition::Symbol, scaling)
    id = df.vascular_tree_id[1]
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
    # column names: one pressure unknown per node, e.g. "p3_A", then Q of the tree
    # (column q_col = n_pressure_cols + 1)
    pressures = ["p$(i)_$(id)" for i in 1:n_pressure_cols]
    push!(pressures, "Q$(id)")

    root = get_root_node(df.all_edges, df.ODE_groups, is_inflow)

    # inflow trees: flow splits into successors; outflow trees: flow merges from predecessors
    neighbors = is_inflow ? df.successors : df.predecessors
    add_conservation_equations!(rows, cols, values, labels, df.all_edges, df.conductances_scaled_L_per_mmHg_min, df.ODE_groups,
            neighbors, is_inflow)

    # terminal (leaf) node of every preterminal edge
    pre = findall(==(groups.preterminal), df.ODE_groups)
    t_nodes = [get_terminal_node(df.all_edges[k], is_inflow) for k in pre]

    # extra unknown (Q) goes right after the node pressure columns 1:n_pressure_cols
    q_col = n_pressure_cols + 1
    # rows 1:length(df.all_edges) are edge rows (row of edge k = k), terminal rows follow
    first_row = length(df.all_edges) + 1

    # system size before compaction: edge rows + one row per terminal + root row (Q or p₁);
    # node columns + Q
    n_rows = length(df.all_edges) + length(t_nodes) + 1
    n_cols = n_pressure_cols + 1
    right_side = zeros(n_rows)

    # terminal rows with right side 0 for now: the values are set in solve_pressure_system
    next_row = add_terminal_equations!(rows, cols, values, labels, right_side, t_nodes, zeros(length(t_nodes)), first_row)
    terminal_rows_old = first_row:(next_row - 1)

    # marginal-edge row: defines Q = flow entering (inflow) / leaving (outflow) the tree at the root
    add_root_flow_equation!(rows, cols, values, labels, df.all_edges, df.conductances_scaled_L_per_mmHg_min, df.ODE_groups,
        neighbors, is_inflow, q_col)

    # One more row at the root, chosen by root_condition (inflow and outflow trees alike):
    #   :flow      1·Q  = Q_root  (LiverFlows scaled to the mesh volume) → p_root is a result
    #   :pressure  1·p₁ = p_root  (LiverPressures, not scaled)            → Q is a result
    push!(rows, next_row)
    push!(values, 1.0)
    push!(labels, "+1")
    if root_condition == :flow
        push!(cols, q_col)
        right_side[next_row] = scaling.Q_root_L_per_min
    else
        push!(cols, root)
        right_side[next_row] = scaling.p_root_mmHg
    end

    # Compact numbering: keep only rows / columns that have at least one entry.
    # Empty rows (edges of groups 2, 3, outflow marginal edges) and empty columns
    # (unused node numbers) make the matrix singular.
    used_rows = sort!(unique(rows)) # old row numbers that are kept, new row r = used_rows[r]
    used_cols = sort!(unique(cols)) # old column numbers that are kept, new column c = used_cols[c]
    row_map = zeros(Int, n_rows); row_map[used_rows] = 1:length(used_rows) # old row → new row
    col_map = zeros(Int, n_cols); col_map[used_cols] = 1:length(used_cols) # old column → new column

    # Build the matrix in one step. Entries with the same (row, col) are summed,
    # e.g. the shared node gets -c_k - Σ c_s from several pushed entries.
    coefficients = sparse(row_map[rows], col_map[cols], values, length(used_rows), length(used_cols))

    # real edges i → j as pairs of compact columns, for the pressure-drop condition of the LP
    edge_cols = Tuple{Int,Int}[]
    for (k, edge) in enumerate(df.all_edges)
        ismissing(edge) && continue
        df.ODE_groups[k] in (groups.other, groups.preterminal) || continue
        i, j = edge
        push!(edge_cols, (col_map[i], col_map[j]))
    end

    return (
        coefficients = coefficients,
        right_side = Vector(right_side)[used_rows], # every row with b ≠ 0 also has matrix entries
        unknowns = pressures[used_cols],            # names of the kept unknowns, e.g. "p3_A", "QA"
        t_nodes = t_nodes,
        terminal_rows = row_map[terminal_rows_old],
        t_cols = col_map[t_nodes],
        edge_cols = edge_cols,
        root = root,
        n_removed_rows = n_rows - length(used_rows),
        n_removed_cols = n_cols - length(used_cols),
    )
end

"""
    solve_pressure_system(system, t_pressures) -> Vector{Float64}

Solve the system of [`assemble_pressure_system`](@ref) with the terminals fixed at `t_pressures`
(same order as `system.t_nodes`). Returns the values of `system.unknowns`.
"""
function solve_pressure_system(system, t_pressures::AbstractVector{<:Real})
    b = copy(system.right_side)
    b[system.terminal_rows] .= t_pressures
    # square sparse system: `\` factorizes with UMFPACK (SparseArrays), throws if singular
    return system.coefficients \ b
end

"""
    minimum_edge_drop(system, solution) -> Float64

Smallest pressure drop `p_i - p_j` (mmHg) over the real edges of the system (`system.edge_cols`);
negative if an edge has backflow.
"""
minimum_edge_drop(system, solution) =
    minimum((solution[ci] - solution[cj] for (ci, cj) in system.edge_cols); init = Inf)

"""
    compute_terminal_target_pressures(df, t_nodes, mesh, pressure_distrib, scaling, reach) -> Vector{Float64}

Distribution value `p_target` of every terminal node in `t_nodes`: the shape of the pressure
distribution (only its shape is used: highest in the middle) at the terminal's position, mapped
around the median of this tree's terminals so that median = `p_terminal` and all terminals lie in
the band `p_terminal · (1 ± terminal_tolerance)` (see [`compute_terminal_pressures`](@ref)).
"""
function compute_terminal_target_pressures(df, t_nodes, mesh, pressure_distrib, scaling, reach)
    # coordinates: nodes_ids / nodes_coordinates are parallel vectors, padded with `missing`
    coord_by_node = Dict(node => c for (node, c) in zip(df.nodes_ids, df.nodes_coordinates) if !ismissing(node))
    t_coords = [coord_by_node[n] for n in t_nodes]
    f = create_distribution_shape(mesh, pressure_distrib, reach) # same curve as in the .vti (same reach)
    t_values = [f(collect(c)) for c in t_coords]
    return compute_terminal_pressures(t_values, scaling.p_terminal_mmHg, pressure_distrib.terminal_tolerance)
end

"""
    collect_terminal_targets(df, t_nodes, t_targets) -> Vector{Float64}

Distribution value (mmHg) of every terminal node, one element per row of `df.nodes_ids`
(as [`collect_node_pressures`](@ref)); other nodes and padding rows get `NaN`. With
`terminal_method = :lp_l1` the solved terminal pressures can differ from these values.
"""
function collect_terminal_targets(df, t_nodes, t_targets)
    target_by_node = Dict(zip(t_nodes, t_targets))
    return [ismissing(id) ? NaN : get(target_by_node, id, NaN) for id in df.nodes_ids]
end

"""
    collect_node_pressures(df, pressure_by_unknown) -> Vector{Float64}

Pressure (mmHg) of every node of one tree. Element `n` belongs to the same node as
`df.nodes_ids[n]` and `df.nodes_coordinates[n]`, so one index gives node id, coordinates and pressure.

`pressure_by_unknown` maps the unknown names of the solved system (`"p<node id>_<tree id>"`) to values.
Padding rows (`missing` node id) and nodes without an unknown in the system get `NaN`.
"""
function collect_node_pressures(df, pressure_by_unknown::AbstractDict{String,Float64})
    tree_id = df.vascular_tree_id[1]
    pressures = fill(NaN, length(df.nodes_ids))
    for (n, id) in enumerate(df.nodes_ids)
        ismissing(id) && continue
        pressures[n] = get(pressure_by_unknown, "p$(id)_$(tree_id)", NaN)
    end
    return pressures
end

"""
    compute_edge_pressure_drops(df, pressures) -> Vector{Float64}

Pressure drop `p_i - p_j` (mmHg) of every edge `i → j` of one tree. Element `k` belongs to
`df.all_edges[k]`. The marginal edge (group 0) gets `0`; padding rows and edges with a node
without pressure get `NaN`. `pressures` is the result of [`collect_node_pressures`](@ref) for the same `df`.
"""
function compute_edge_pressure_drops(df, pressures::AbstractVector{Float64})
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
    compute_edge_flows(df, drops, pressure_by_unknown) -> Vector{Float64}

Volume flow `q_k = c_k·(p_i - p_j)` (L/min, conductances are in L/(mmHg·min)) of every edge `k` of one tree. Element `k` belongs to
`df.all_edges[k]`; `drops` is the result of [`compute_edge_pressure_drops`](@ref) for the same `df`.

The marginal edge (group 0) has no pressure drop; its flow is the unknown `Q<tree id>` of the
solution (flow into an inflow tree / out of an outflow tree, see `add_root_flow_equation!`).

Padding rows and edges without pressure get `NaN`.
"""
function compute_edge_flows(df, drops::AbstractVector{Float64}, pressure_by_unknown::AbstractDict{String,Float64})
    flows = fill(NaN, length(df.all_edges))
    for k in eachindex(flows)
        (ismissing(df.all_edges[k]) || ismissing(df.conductances_scaled_L_per_mmHg_min[k])) && continue
        df.ODE_groups[k] == 0 && continue # marginal edge, set below
        flows[k] = df.conductances_scaled_L_per_mmHg_min[k] * drops[k] # same conductances as in the system
    end
    tree_id = df.vascular_tree_id[1]
    for k in eachindex(flows)
        (ismissing(df.all_edges[k]) || df.ODE_groups[k] != 0) && continue
        # Q of the solution: flow into (inflow) / out of (outflow) the tree, see add_root_flow_equation!
        flows[k] = get(pressure_by_unknown, "Q$(tree_id)", NaN)
    end
    return flows
end


"""
    set_radii!(df, edges, radii)

Set `radius_scaled_mm` of the rows `edges` to `radii` and recompute their
`conductances_scaled_L_per_mmHg_min` (π d⁴ / (128 μ l)) and `volumes_scaled_L` (π r² l).
"""
function set_radii!(df, edges, radii)
    lengths = df.length_mm[edges]
    df.radius_scaled_mm[edges] .= radii
    df.conductances_scaled_L_per_mmHg_min[edges] .=
        compute_hydraulic_conductance.(2 .* radii, lengths) .*
        (PA_PER_MMHG * S_PER_MIN / MM3_PER_L) # mm³/(Pa·s) → L/(mmHg·min)
    df.volumes_scaled_L[edges] .= π .* radii .^ 2 .* lengths ./ MM3_PER_L  # mm³ → L
end