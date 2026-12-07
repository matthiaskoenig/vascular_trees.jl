"""
Functions that set up and run the coupled simulation of the vascular trees and save the results.

Data flow of `run_simulations`:
1. Preparation: ODE parameters, initial values and species ids are loaded for every vascular
   tree (A, P, V, B, ...) and for the terminal part ("T").
2. Integration (`solve_tree!`): time is advanced in steps of `dt`. In every step each tree and
   the terminal part are integrated separately and then coupled through the values at the
   connecting species (see `solve_tree!`).
3. Saving: for each subsystem an ARROW file with one row per species (column `species_ids`) and
   one column per time point (`t_<time>`) is written (only if `sim_options.save_simulations = true`
   and no benchmarking).

Subsystem = vascular tree (e.g. "A") or the terminal part ("T").

`run_independent_simulation` simulates a single inflow tree of a configuration on its own
(without the terminal part and the other trees, see `solve_independent_tree!`); its result is
saved as `i<tree>_simulations_<dt>_dt.arrow`.

Every saved run also writes its settings, inputs (graph build) and code version to
`simulations/<run_id>[_<f>Q]_run_info_<dt>_dt.toml` (`coupled` or `i<tree>`) (see `results/run_info.jl`), stored as Arrow
metadata `run_info` in its simulation files as well.

The steps are logged with `@info` (the wall time of the solve when it ends); per-subsystem
messages are logged at `Debug` level, shown with `ENV["JULIA_DEBUG"] = "VascularTrees"`
(`debug = true` in the run scripts).
"""
module Simulation

    export run_simulations,
        run_independent_simulation

    using OrdinaryDiffEq,
        SciMLBase,
        DataFrames,
        CSV,
        Dictionaries,
        TimerOutputs,
        ProgressMeter,
        Arrow,
        SparseArrays,
        Sundials,
        Mmap,
        TOML

    using ..Paths: simulation_path
    using ..Definitions: FlowDirections, ODE_groups, VascularTreeParameters
    using ..Provenance: environment_info, struct_to_dict, to_toml_value, file_entry, toml_string, write_build_info
    using ..Benchmarking: save_times_as_csv
    using ..TableUtils: save_as_arrow
    using ..ODEparameters: get_ODE_parameters, get_initial_values
    using ..PharmacokineticModels: jf_dxdt!, jf_ind_inflow!, jac!, jac_prototype, dose_concentration
    using ..PharmacokineticModels.Interventions: f_intervention, intervention_info

    # Which trees are inflow / outflow, and the numbers marking the ODE groups of the species
    # (both defined in definitions.jl)
    const flow_direction = FlowDirections()
    const groups = ODE_groups()

   include("results/output.jl")
   include("results/run_info.jl")
   include("setup/problems.jl")
   include("solver/coupling.jl")
   include("solver/time_loop.jl")
   include("solver/independent_time_loop.jl")
   include("run.jl")
   include("run_independent.jl")

end
