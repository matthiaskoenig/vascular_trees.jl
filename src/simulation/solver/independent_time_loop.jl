"""
    solve_independent_tree!(id, solution, u0, p, sim_options, sol_options,
                            additional_sol_options) -> times

Integrate a single inflow tree `id` on its own (without the terminal part and the other trees)
over `sim_options.tspan`, see [`run_independent_simulation`](@ref). The terminal species of the
tree are integrated (`jf_ind_inflow!`), not set by synchronization.

Every time step of length `dt` the values at the start of the step are stored in `solution`
(with adaptive saving only if they changed enough, see [`integrate_independent!`](@ref)), then
the tree is advanced by `dt`.

`solution` and `u0` are modified in place. Returns the stored time points; `solution[:, k]` is
the state at `times[k]`, columns after `length(times)` are unused.

If `sol_options.compute_jacobian`, the tree is solved with the analytic Jacobian
`jac!(J, p, true)`.

# Arguments
- `id`: tree id, e.g. `"A"`.
- `solution`: `(n_states, steps+1)` matrix, one column per stored time point; not used when
  `sim_options.benchmark` (nothing is stored, see [`integrate_independent!`](@ref)).
- `u0`, `p`: initial values and parameters of the tree.
- `sim_options`, `sol_options`, `additional_sol_options`: see [`run_independent_simulation`](@ref).
"""
function solve_independent_tree!(
    id,
    solution,
    u0,
    p,
    sim_options,
    sol_options,
    additional_sol_options,
)
    # collecting integrator arguments together
    integrator_options = (
        reltol = sol_options.relative_tolerance,
        abstol = sol_options.absolute_tolerance,
        save_start = false,
        save_end = false,
        maxiters = (sim_options.steps + 1) * 100_000,
        additional_sol_options...
    )

    tmin = sim_options.tspan[1]
    tmax = sim_options.tspan[2]
    dt = sim_options.dt
    # integrate over the whole time span; the loop advances it in steps of dt
    # (tmax + 2dt as margin so that float drift in t never steps past tf)
    tspan = (tmin, tmax + 2dt)

    integrator = stage("setting up integrator") do
        init_subsystem(id, u0, p, tspan, sol_options, integrator_options, true)
    end

    progress = Progress(
        Int(sim_options.steps);
        dt = 1.0,
        barglyphs = BarGlyphs('|', '█', ['▁', '▂', '▃', '▄', '▅', '▆', '▇'], ' ', '|'),
        color = :magenta,
        enabled = sim_options.show_progress && !sim_options.benchmark
    )
    save_criteria = (abstol = sim_options.save_abstol, reltol = sim_options.save_reltol,
                    max_gap = sim_options.save_max_gap)
    return stage("integration ($(sim_options.steps) steps)") do
        integrate_independent!(integrator, solution, tmin, dt, sim_options.steps + 1,
                !sim_options.benchmark, save_criteria, progress)
    end
end

"""
    integrate_independent!(integrator, solution, tmin, dt, n_time_points, store,
                           save_criteria, progress) -> times

Time loop of [`solve_independent_tree!`](@ref): store the state of the tree at the current time
point (one column of `solution` per stored time point), then advance it by `dt`. After the last
of the `n_time_points` time points is stored, no further step is integrated.

With `store = false` (benchmarking) nothing is stored or checked: `solution` is not touched
(it may have 0 columns) and the returned `times` is empty.

Adaptive saving (`save_criteria = (abstol, reltol, max_gap)`, see `SimulationOptions`): a time
point is stored only if it is the first or the last one, if `max_gap` steps passed since the
last stored one, or if any species changed by more than the tolerance since the last stored
time point (see [`exceeds_tolerance`](@ref)). With `abstol = reltol = 0` every time point is stored.

The marginal element (`u[end]`, the dose) is not integrated (`du = 0`), and `jf_ind_inflow!`
sets it only in the solver's work vector, so the state would keep its initial value. It is
therefore set to `dose_concentration(p, t)` before every time point is checked and stored.
"""
function integrate_independent!(integrator, solution, tmin, dt, n_time_points, store,
                                save_criteria, progress)
    save_all = save_criteria.abstol == 0 && save_criteria.reltol == 0
    times = Float64[]
    n_saved = 0
    kl_last_saved = 0
    for kl in 1:n_time_points
        t = tmin + (kl - 1) * dt
        if store
            # dose at the kl-th time point, so that it is stored and seen by the adaptive saving
            integrator.u[end] = dose_concentration(integrator.p, t)
            # store the state at the kl-th time point in the next free column
            if save_all || kl == 1 || kl == n_time_points ||
                    kl - kl_last_saved >= save_criteria.max_gap ||
                    exceeds_tolerance(integrator.u, view(solution, :, n_saved),
                                      save_criteria.abstol, save_criteria.reltol)
                n_saved += 1
                copyto!(view(solution, :, n_saved), integrator.u)
                push!(times, t)
                kl_last_saved = kl
            end
        end
        # last time point stored: nothing left to integrate
        kl == n_time_points && break

        # solve current step: advance exactly to t + dt
        step!(integrator, dt, true)

        # showvalues as a function: evaluated only when the bar is redrawn
        next!(progress; showvalues = () -> [(:t, tmin + kl * dt), (:stored, n_saved)])
    end
    return times
end
