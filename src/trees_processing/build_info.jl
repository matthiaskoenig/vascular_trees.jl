#=
Build info of the `.arrow` graphs: everything the tables depend on, written to
`<GRAPH_DIR>/graphs/build_info.toml` (and as Arrow metadata `build_info` in every `.arrow` file).

Sections (see `Provenance` in src/common/provenance.jl for `run`, `git`, `environment`):
- `tree`: configuration, number of nodes, inflow / outflow trees;
- `pressure_distribution`: all fields of `PressureDistribution`, defaults included;
- `liver_parameters`: `LiverPressures`, `LiverFlows`, `LiverRadii`, liver volume, blood viscosity;
- `mesh`: volume, length unit, bounding box, reach of the domain;
- `inputs`: generator files of every tree and the mesh (path, size, SHA-256);
- `outputs`: added after the build, per tree its `.arrow` file, the radius fit λ and the scaling;
  `T` (`T.arrow`), `pressure_field` (`pressure_volume.vti`) and `pressure_surface` (`pressure.vtu`).
=#

"""
    collect_build_info(tree_info, pressure_distrib, mesh_info) -> Dict{String,Any}

Settings, inputs and code version of the build of `tree_info` (all sections except `outputs`).
`mesh_info` is the result of [`collect_mesh_info`](@ref).
"""
function collect_build_info(tree_info, pressure_distrib, mesh_info)
    tree_inputs = Dict{String,Any}()
    for vascular_tree ∈ tree_info.vascular_trees
        GRAPH_PATH, EDGES_PATH, NODES_PATH = get_tree_paths(tree_info.GRAPH_DIR, vascular_tree)
        tree_inputs[vascular_tree] = Dict{String,Any}(
            "graph" => file_entry(GRAPH_PATH),
            "edges" => file_entry(EDGES_PATH),
            "nodes" => file_entry(NODES_PATH),
        )
    end

    build_info = environment_info()
    merge!(build_info, Dict{String,Any}(
        "tree" => Dict{String,Any}(
            "tree_configuration" => tree_info.tree_configuration,
            "n_node" => tree_info.n_node,
            "graph_id" => tree_info.graph_id,
            "inflow_trees" => to_toml_value(get(tree_info.tree_components, :inflow_trees, String[])),
            "outflow_trees" => to_toml_value(get(tree_info.tree_components, :outflow_trees, String[])),
        ),
        "pressure_distribution" => struct_to_dict(pressure_distrib),
        "liver_parameters" => Dict{String,Any}(
            "pressures_mmHg" => struct_to_dict(LiverPressures()),
            "flows_L_per_min" => struct_to_dict(LiverFlows()),
            "radii_mm" => struct_to_dict(LiverRadii()),
            "liver_volume_L" => LIVER_VOLUME,
            "blood_viscosity_Pa_s" => BLOOD_VISCOSITY_PA_S,
        ),
        "mesh" => Dict{String,Any}(
            "volume_L" => mesh_info.volume_L,
            "length_unit" => mesh_info.length_unit,
            "lo" => to_toml_value(mesh_info.lo),
            "hi" => to_toml_value(mesh_info.hi),
            "reach" => mesh_info.reach,
        ),
        "inputs" => Dict{String,Any}(
            "trees" => tree_inputs,
            "mesh" => [file_entry(path) for path in tree_info.MESH],
        ),
    ))
    return build_info
end

"""
    tree_output_info(result) -> Dict{String,Any}

`outputs` entry of one tree from the result of [`process_individual_tree`](@ref): its `.arrow`
file, the radius fit λ and the scaling factors / boundary values.
"""
tree_output_info(result) = Dict{String,Any}(
    "file" => file_entry(result.path),
    "radius_fit" => result.radius_fit,
    "scaling" => to_toml_value(result.scaling),
)
