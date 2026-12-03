"""
    choose_terminal_pressures_l1(system, p_target, band, min_drop; id = "") -> Vector{Float64}

Terminal pressures of one tree without backflow, as close as possible to the distribution values
`p_target` (same order as `system.t_nodes`). Used by `solve_tree_pressures!` with
`PressureDistribution(terminal_method = :lp_l1)` when the solution with `p_t = p_target` has an
edge with a pressure drop below `min_drop`.

Linear program over all unknowns `x` of the pressure system (node pressures and `Q`, compact
numbering, see [`assemble_pressure_system`](@ref)) and one auxiliary `e_t` per terminal:

```
minimize    Σ_t e_t                                     (= Σ_t |p_t - p_target_t|, L1)
subject to  A_eq · x = b_eq                             conservation, root flow, root condition
            band[1] ≤ p_t ≤ band[2]                     shared terminal band, all terminals
            p_i - p_j ≥ min_drop                        every real edge i → j (no backflow)
            e_t ≥ p_t - p_target_t,  e_t ≥ p_target_t - p_t
```

`A_eq · x = b_eq` are all rows of the pressure system except the terminal rows (the terminal
pressures are the free values here). The band is the one the distribution values were mapped
into (`p_terminal · (1 ± terminal_tolerance)`), so a terminal near the upper boundary can move
down by up to the full band width but hardly up, and vice versa.

With the L1 objective usually only the terminals that cause backflow move; all others keep their
distribution value. The optimum is not always unique, so `fit_tree_radii!` solves this only once
and reuses the result after scaling the radii.

Raises an error if the program is infeasible (e.g. `min_drop` too large for the band) or not solved.
"""
function choose_terminal_pressures_l1(system, p_target::AbstractVector{Float64}, band::Tuple{Float64,Float64},
                                      min_drop::Float64; id = "")
    A = system.coefficients
    n_unknowns = size(A, 2)
    eq_rows = setdiff(1:size(A, 1), system.terminal_rows)
    A_eq = A[eq_rows, :]
    b_eq = system.right_side[eq_rows]
    t_cols = system.t_cols
    n_terminals = length(t_cols)

    model = JuMP.Model(HiGHS.Optimizer)
    JuMP.set_silent(model)
    JuMP.@variable(model, x[1:n_unknowns])
    JuMP.@variable(model, e[1:n_terminals] >= 0)
    JuMP.@constraint(model, A_eq * x .== b_eq)
    for (m, c) in enumerate(t_cols)
        JuMP.set_lower_bound(x[c], band[1])
        JuMP.set_upper_bound(x[c], band[2])
        JuMP.@constraint(model, e[m] >= x[c] - p_target[m])
        JuMP.@constraint(model, e[m] >= p_target[m] - x[c])
    end
    for (ci, cj) in system.edge_cols
        JuMP.@constraint(model, x[ci] - x[cj] >= min_drop)
    end
    JuMP.@objective(model, Min, sum(e))
    JuMP.optimize!(model)

    if !JuMP.is_solved_and_feasible(model)
        error("Tree $(id): no terminal pressures in the band $(round(band[1]; sigdigits = 4)) … " *
              "$(round(band[2]; sigdigits = 4)) mmHg give a pressure drop ≥ $(min_drop) mmHg on every edge " *
              "(LP: $(JuMP.termination_status(model)), $(JuMP.primal_status(model))); " *
              "lower min_pressure_drop_mmHg or widen terminal_tolerance")
    end
    return JuMP.value.(x[t_cols])
end
