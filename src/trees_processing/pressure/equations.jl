#=
Equations of the pressure system of one tree, collected as sparse matrix entries
(`rows`, `cols`, `values`, `labels`): flow conservation, root flow and terminal pressures.
=#

"""
    add_neighbor_terms!(rows, cols, values, labels, edges, conductances, neighbors, k, is_inflow)

Append, to matrix row `k`, the flows through the neighbor edges `s` of edge `k = i → j` (its
successors in an inflow tree, its predecessors in an outflow tree), as seen from the node
`shared` that connects them to edge `k`. This is the only place where inflow and outflow differ:

```
              shared node   neighbor s   far node   term            far coeff   shared coeff
 inflow:      j             j → h        h          + c_s·(p_h - p_j)    +c_s        -c_s
 outflow:     i             g → i        g          - c_s·(p_g - p_i)    -c_s        +c_s
```

i.e. per neighbor: `±c_s·p_far ∓ c_s·p_shared`. Used by [`add_conservation_equations!`](@ref)
(edge `k` of group 1) and [`add_root_flow_equation!`](@ref) (the marginal edge). Warns if a
neighbor does not touch `shared` (i.e. is not a successor / predecessor of edge `k`).
"""
function add_neighbor_terms!(rows, cols, values, labels, edges, conductances, neighbors, k, is_inflow::Bool)
    i, j = edges[k]
    shared = is_inflow ? j : i # node connecting edge k to its neighbors
    neighbor_sign = is_inflow ? 1 : -1
    far_sign_str, shared_sign_str = is_inflow ? ("+", "-") : ("-", "+")
    for s in neighbors[k]
        g, h = edges[s]
        if (is_inflow ? g : h) != shared
            @warn "Edge $(i) → $(j) has neighbor $(g) → $(h), which is not a successor/predecessor of the same edge."
        end
        far = is_inflow ? h : g # other end of the neighbor edge
        c_neighbor = conductances[s]

        # neighbor term: ±c_s·p_far ∓ c_s·p_shared
        push!(rows, k, k)
        push!(cols, far, shared)
        push!(values, neighbor_sign * c_neighbor, -neighbor_sign * c_neighbor)
        push!(labels, far_sign_str * "c$g,$h", shared_sign_str * "c$g,$h")
    end
end

"""
    add_conservation_equations!(rows, cols, values, labels, edges, conductances, groups, neighbors, is_inflow)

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

Matrix row of edge `k` (row `k`), columns are node pressures (column = node id):

```
             p_i            p_j            p_far (h or g)
 inflow:    +c_k      -c_k - Σ c_s           +c_s
 outflow:   +c_k + Σ c_s     -c_k            -c_s
```

The neighbor terms (the only part that differs between inflow and outflow) come from
[`add_neighbor_terms!`](@ref).
"""
function add_conservation_equations!(rows, cols, values, labels, edges, conductances, groups, neighbors,
                        is_inflow::Bool)
    for (k, group) in enumerate(groups)
        group == 1 || continue # only "other" edges
        i, j = edges[k]
        c_edge = conductances[k]

        # own edge term: +c_k·p_i - c_k·p_j
        push!(rows, k, k)
        push!(cols,  i,  j)
        push!(values, c_edge, -c_edge)
        push!(labels, "+c$i,$j", "-c$i,$j")

        add_neighbor_terms!(rows, cols, values, labels, edges, conductances, neighbors, k, is_inflow)
    end
end

"""
    add_root_flow_equation!(rows, cols, values, labels, edges, conductances, groups, neighbors, is_inflow, q_col)

Root boundary of one tree: the flow `Q` through the single marginal (group 0) edge equals the
flow through its neighbor edges at the root (same neighbor / sign logic as `add_conservation_equations!`):

- inflow  (marginal `0 → j`, successors `j → h`, blood enters at `j`):
      Q = Σ c_s·(p_j - p_h)   ⇔   1·Q + Σ c_s·p_h - Σ c_s·p_j = 0
- outflow (marginal `i → 0`, predecessors `g → i`, edges reversed, blood leaves at `i`):
      Q = Σ c_s·(p_g - p_i)   ⇔   1·Q - Σ c_s·p_g + Σ c_s·p_i = 0

`Q > 0` in both cases (flow into / out of the tree). Written into the marginal edge's row `k`
(empty otherwise, since `add_conservation_equations!` only fills group-1 edges); `q_col` is the matrix column
of this tree's `Q`, `neighbors` the successors (inflow) or predecessors (outflow).
"""
function add_root_flow_equation!(rows, cols, values, labels, edges, conductances, groups, neighbors,
                            is_inflow::Bool, q_col::Int)
    k = findfirst(==(0), groups) # the single "marginal" (root) edge
    isnothing(k) && (@warn "No marginal edge (group 0) found in $(is_inflow ? "inflow" : "outflow") tree."; return nothing)

    # Q term
    push!(rows, k)
    push!(cols, q_col)
    push!(values, 1.0)
    push!(labels, "+1")

    # flows of the neighbor edges at the root (the shared node of the marginal edge)
    add_neighbor_terms!(rows, cols, values, labels, edges, conductances, neighbors, k, is_inflow)
end

"""
    add_terminal_equations!(rows, cols, values, labels, right_side, t_nodes, t_targets, first_row)

Terminal boundary of one tree: every terminal node `n` has its known pressure `t_targets[n]`
(from [`compute_terminal_pressures`](@ref)):

    1·p_n = p_target,n

One matrix row per terminal node, starting at `first_row`: `+1` in the pressure column of the
terminal, right side `p_target,n`.

# Arguments
- `rows`, `cols`, `values`, `labels`: matrix entries, appended in place (see `add_conservation_equations!`).
- `right_side`: right side of the system, filled in place.
- `t_nodes`: terminal node ids (the leaf end of each preterminal edge) = their pressure columns.
- `t_targets`: pressure (mmHg) of each terminal node, same order as `t_nodes`.
- `first_row`: matrix row of the first terminal equation.

Returns the next free row (`first_row + length(t_nodes)`).
"""
function add_terminal_equations!(rows, cols, values, labels, right_side, t_nodes, t_targets, first_row)
    for (m, (n, p)) in enumerate(zip(t_nodes, t_targets))
        row = first_row + m - 1
        push!(rows, row)
        push!(cols, n)
        push!(values, 1.0)
        push!(labels, "+1")
        right_side[row] = p
    end
    return first_row + length(t_nodes)   # next free row
end
