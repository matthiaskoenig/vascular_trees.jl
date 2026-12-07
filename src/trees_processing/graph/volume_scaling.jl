#=
All scaling of a tree to the volume of the mesh, in one place.

The generator grows every tree with the flow of the WHOLE liver (`LiverFlows`, volume
`LIVER_VOLUME`) and sets the radii with Murray's law, r³ ∝ Q (checked on the generated trees:
r_A³ / r_P³ = Q_A / Q_P). The mesh only holds the volume `V_mesh`, i.e. the share
s = V_mesh / LIVER_VOLUME of the liver, so its tree should carry the flow s·Q. The tree that the
generator would grow for that flow has the same topology and lengths (fixed by the mesh) and
radii scaled with Murray's law:

    quantity                      factor      reason
    flow                          s           perfusion per volume is constant
    radius                        s^(1/3)     Murray: r³ ∝ Q
    conductance  π d⁴ / (128 μ l) s^(4/3)     c ∝ r⁴, lengths fixed
    vessel volume  π r² l         s^(2/3)     V ∝ r², lengths fixed
    pressures                     1           absolute boundary values
    lengths, coordinates          1           fixed by the mesh

The terminal (tissue) compartments are not vessels: they share the mesh volume equally,
V_T = V_mesh / n_terminals (see `terminal_volume_L`), in the tree tables and in `T.arrow`.
=#

"""
    terminal_volume_L(mesh_volume_L, n_terminals) -> Float64

Volume of one terminal compartment [L]: the mesh volume split equally between all terminals.
Used for the terminal rows of the tree tables ([`apply_volume_scaling!`](@ref)) and for `T.arrow`
([`assemble_tnodes_table`](@ref)), so that both always agree.
"""
terminal_volume_L(mesh_volume_L, n_terminals) = mesh_volume_L / n_terminals

"""
    compute_volume_scaling(id, V_mesh) -> NamedTuple

All scaling of tree `id` to a mesh of volume `V_mesh` (L), in one place (see the table at the top
of `volume_scaling.jl`):
- `mesh_volume_L` V_mesh (for the terminal volumes) and `volume_ratio` s = V_mesh / `LIVER_VOLUME`;
- factors: `flow_factor` (s), `radius_factor` (s^(1/3)), `conductance_factor` (s^(4/3)),
  `vessel_volume_factor` (s^(2/3));
- boundary values: `p_root_mmHg`, `p_terminal_mmHg` (`LiverPressures`, not scaled) and
  `Q_root_L_per_min` (`LiverFlows` · s; prescribed inflow of the pressure system, the root
  pressure `p_root_mmHg` is only a reference to compare the solved root pressure with).
"""
function compute_volume_scaling(id, V_mesh, r0)
    root_radius_factor = LiverRadii().root_mm[id] / r0
    mesh_volume_factor = V_mesh / LIVER_VOLUME
    return (;
        mesh_volume_L = V_mesh,
        volume_ratio = mesh_volume_factor,
        radius_ratio = root_radius_factor,
        # factors for the tree (applied by apply_volume_scaling!)
        flow_factor = mesh_volume_factor,
        radius_factor = root_radius_factor * mesh_volume_factor^(1 / 3),
        conductance_factor = root_radius_factor^4 * mesh_volume_factor^(4 / 3),
        vessel_volume_factor = root_radius_factor^2 * mesh_volume_factor^(2 / 3),
        # boundary values of the pressure system
        p_root_mmHg = LiverPressures().root_mmHg[id],
        p_terminal_mmHg = LiverPressures().terminal_mmHg[id],
        Q_root_L_per_min = LiverFlows().root_L_per_min[id] * mesh_volume_factor,
    )
end

"""
    apply_volume_scaling!(df, scaling) -> df

Add the scaled columns of one tree table (raw generator columns are kept), with the factors of
`scaling` (from [`compute_volume_scaling`](@ref)):
- `radius_scaled_mm` = `radius_scaled_mm` · `radius_factor`;
- `conductances_scaled_L_per_mmHg_min` = `conductances_L_per_mmHg_min` · `conductance_factor`
  (the same as recomputing π d⁴ / (128 μ l) from the scaled radius);
- `volumes_scaled_L` = `volumes_L` · `vessel_volume_factor` for the vessels; terminal rows
  (`ODE_groups == terminal`) get [`terminal_volume_L`](@ref)`(mesh_volume_L, n_terminals)`;
- `flows_scaled_L_per_min` = `flows_L_per_min` · `flow_factor` (generator flows for the mesh volume).
"""
function apply_volume_scaling!(df, scaling)
    df.radius_scaled_mm = df.radius_mm .* scaling.radius_factor
    df.conductances_scaled_L_per_mmHg_min = df.conductances_L_per_mmHg_min .* scaling.conductance_factor
    df.volumes_scaled_L = df.volumes_L .* scaling.vessel_volume_factor
    terminal = df.ODE_groups .== groups.terminal
    df.volumes_scaled_L[terminal] .= terminal_volume_L(scaling.mesh_volume_L, count(terminal))
    df.flows_scaled_L_per_min = df.flows_L_per_min .* scaling.flow_factor
end
