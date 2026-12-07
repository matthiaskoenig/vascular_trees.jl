"""
    run_independent_simulation(tree, tree_info, sim_options, sol_options, additional_sol_options,
                               flow_scaling_factor, bench_options)

Simulate the single inflow tree `tree` (e.g. `"A"`) of the graph `tree_info` on its own, without
the terminal part and the other trees of the configuration. The terminal species of the tree are
integrated (`dT/dt = (Q_pre * A_pre - Q_pre * T) / V_T`, see `jf_ind_inflow!`) instead of being
set by synchronization with the terminal part (see [`run_simulations`](@ref) for the coupled system).

Only inflow trees are supported; an outflow tree raises an error.

If `sim_options.benchmark` is `true`, the simulation is run `bench_options.n_iterations` times
and timed (the results are printed and, if `bench_options.save_running_times`, saved to a CSV
with `tree_id = "<graph_id>_i<tree>"`). Otherwise it is run once and, if
`sim_options.save_simulations`, the solution is saved to `i<tree>[_<f>Q]_simulations_<dt>_dt.arrow`
(see [`save_independent_solution`](@ref)).

# Arguments
- `tree`: id of the tree, must be an inflow tree of `tree_info` (e.g. `"A"` or `"P"`).
- other arguments: see [`run_simulations`](@ref).
"""
function run_independent_simulation(
    tree::String,
    tree_info,
    sim_options,
    sol_options,
    additional_sol_options,
    flow_scaling_factor::AbstractFloat,
    bench_options,
)
    n_time_points::Int = sim_options.steps + 1
    # name of the temporary and result files, distinct from the coupled run ("A" -> "iA")
    file_id = "i$tree"

    # 1. parameters of the tree
    p = get_ODE_parameters(tree_info, tree, flow_scaling_factor)
    p.is_inflow || error("Independent simulation is implemented only for inflow trees, got $tree")
    # 2. initial values
    u0 = get_initial_values(p.ODE_groups)
    n_states = length(u0)

    # 3. preallocated solution, one column per (possibly) stored time point; the disk space
    #    is checked first, because a full disk is noticed only while writing (crash)
    solution = if sim_options.benchmark
        # nothing is stored when benchmarking (see integrate_independent!): no temporary file
        Matrix{Float64}(undef, n_states, 0)
    else
        @info "Preallocating solution ($n_states states × $n_time_points time points)"
        check_disk_space(tree_info, n_states, n_time_points, sim_options)
        mmap_solution(tree_info, file_id, n_states, n_time_points)
    end

    try
        if sim_options.benchmark
            to::TimerOutput = TimerOutput()
            bench_id = "$(tree_info.graph_id)_$(file_id)"
            @timeit to bench_id begin
                for ki = 1:bench_options.n_iterations
                    @timeit to "$(bench_id)_$ki" solve_independent_tree!(
                        tree,
                        solution,
                        u0,
                        p,
                        sim_options,
                        sol_options,
                        additional_sol_options,
                    )
                end
            end

            show(to, sortby = :firstexec)
            if bench_options.save_running_times
                species_counts = count_species(p)
                # one column per field, see save_times_as_csv
                run_info = (
                    n_states           = species_counts.n_states,
                    n_distinct_species = species_counts.n_distinct,
                    solver             = sol_options.solver_name,
                    n_node             = tree_info.n_node,
                    tree_id            = bench_id,
                    tolerance          = sol_options.relative_tolerance,
                    abs_tolerance      = sol_options.absolute_tolerance,
                    jacobian           = sol_options.compute_jacobian,
                    dt                 = sim_options.dt,
                    save_reltol        = sim_options.save_reltol,
                    save_abstol        = sim_options.save_abstol,
                    version            = bench_options.version,
                )
                save_times_as_csv(to, run_info)
            end
            reset_timer!(to)
        else
            # settings, inputs (graph build) and code version of this run, collected before the
            # solve (warnings about the graph come first); written only if the results are saved
            info = sim_options.save_simulations ?
                collect_run_info(tree_info, file_id, [tree], sim_options, sol_options,
                                 additional_sol_options, flow_scaling_factor; tree = tree) : nothing
            started = time()
            # stored time points (adaptive saving, see integrate_independent!)
            times = solve_independent_tree!(
                tree,
                solution,
                u0,
                p,
                sim_options,
                sol_options,
                additional_sol_options,
            )
            duration = time() - started
            @info "Simulation finished in $(round(duration; digits = 2)) s: " *
                  "stored $(length(times)) of $(n_time_points) time points"
            if sim_options.save_simulations
                info["simulation"]["duration_s"] = duration
                info["simulation"]["n_stored_time_points"] = length(times)
                # only the stored columns, the rest of the preallocated matrix is unused
                stored_solution = view(solution, :, 1:length(times))
                @info "Saving results"
                path = save_independent_solution(file_id, stored_solution, p.species_ids, times,
                                                 tree_info, sim_options.dt, flow_scaling_factor;
                                                 metadata = Dict("run_info" => toml_string(info)))
                # written last: only runs whose results were saved have a run info
                info["outputs"] = Dict{String,Any}(file_id => subsystem_output_info(path, n_states))
                write_build_info(run_info_path(tree_info, file_id, flow_scaling_factor, sim_options.dt), info;
                                 what = "simulation run")
            end
        end
    finally
        # temporary storage of the solution (see mmap_solution), the results are in the .arrow file
        rm(mmap_path(tree_info, file_id); force = true)
    end
end

"""
    count_species(p::VascularTreeParameters) -> (n_states, n_distinct)

Number of states of a single tree simulated independently. Its terminal edges are integrated,
so they are distinct species: `n_distinct == n_states`.
"""
function count_species(p::VascularTreeParameters)
    n_states = length(p.ODE_groups)
    return (n_states = n_states, n_distinct = n_states)
end
