"""
    Definitions

Constants and parameter types shared by the whole package: tree configurations, flow
directions, ODE group codes and the parameter structs passed as `p` to the ODE functions
in pharmacokinetic_models.jl.
"""
module Definitions

    export TreeDefinitions,
        MeshUnits,
        FlowDirections,
        TreeStructure,  
        ODE_groups, 
        VascularTreeParameters,
        TerminalParameters,
        PressureDistribution

    using Parameters

    using ..Paths:
        JULIA_RESULTS_DIR

    """
    TreeDefinitions()

    Supported tree configurations. `vascular_trees` maps a configuration name to its trees,
    grouped as `:inflow_trees` and `:outflow_trees`:

    | Configuration      | Inflow trees | Outflow trees |
    |:-------------------|:-------------|:--------------|
    | `"Rectangle_trio"` | `A`, `P`     | `V`           |
    | `"Rectangle_quad"` | `A`, `P`     | `V`, `B`      |

    `trees.vascular_trees[tree_configuration]` is passed as `tree_components` to [`TreeStructure`](@ref).
    """
    @with_kw struct TreeDefinitions
        vascular_trees::Dict{String,Dict{Symbol,Vector{String}}} = Dict(
            "Rectangle_trio" => Dict(:inflow_trees => ["A", "P"], :outflow_trees => ["V"]),
            "Rectangle_quad" =>
                Dict(:inflow_trees => ["A", "P"], :outflow_trees => ["V", "B"]), #["P", "A", "V", "B"]
            "Cube_quad" =>
                Dict(:inflow_trees => ["A", "P"], :outflow_trees => ["V", "B"]), #["P", "A", "V", "B"]
            "Liver" =>
                Dict(:inflow_trees => ["A", "P"], :outflow_trees => ["V", "B"]), #["P", "A", "V", "B"]
        )
    end

    """
    MeshUnits()

    Length unit of the mesh coordinates (`.ply` in `CONFIG_DIR`) of every tree configuration,
    same keys as `TreeDefinitions().vascular_trees`. The `.ply` file has no units itself, so the
    numbers in it are interpreted in this unit (e.g. to compare them with the tree coordinates,
    which are in mm, or to convert the mesh volume to L).

    | Configuration      | Unit |
    |:-------------------|:-----|
    | `"Rectangle_trio"` | mm   |
    | `"Rectangle_quad"` | mm   |

    Use: `MeshUnits().length_units["Rectangle_quad"]` → `"mm"`; where a Unitful unit is needed,
    convert it there with `uparse("mm")`.
    """
    @with_kw struct MeshUnits
        length_units::Dict{String,String} = Dict(
            "Rectangle_trio" => "mm",
            "Rectangle_quad" => "mm",
            "Cube_quad" => "mm",
            "Liver" => "mm",
        )
    end

    """
    FlowDirections()

    Tree ids by direction of blood flow: `inflow_trees` (`A` arterial, `P` portal) carry
    blood into the liver and `outflow_trees` (`V` venous, `B` biliary) carry it out. Outflow
    trees have their edges reversed during processing (see `prepare_graph_info`).
    """
    @with_kw struct FlowDirections{NI,NO}
        inflow_trees::NTuple{NI,String} = ("A", "P")
        outflow_trees::NTuple{NO,String} = ("V", "B")
    end

    """
    TreeStructure(; tree_configuration, n_node)

    Basic information about the tree that differs between its types (Rectangle_quad, trio, etc.)
    and which is used repeatedly in simulations. Only `tree_configuration` and `n_node` are meant
    to be given, the other fields are derived from them (DO NOT CHANGE).

    # Fields
    - `tree_configuration`: type of the tree, e.g. `"Rectangle_quad"`.
    - `n_node`: number of nodes of the graph.
    - `graph_id`: `"<tree_configuration>_<n_node>"`, name of the graph folder.
    - `tree_components`: tree ids of the configuration, grouped as `:inflow_trees` / `:outflow_trees`.
    - `vascular_trees`: flat list of all tree ids, e.g. `["A", "P", "V", "B"]`.
    - `CONFIG_DIR`: directory of the tree configuration, parent of `GRAPH_DIR`.
    - `MESH`: paths of the `.ply` mesh files in `CONFIG_DIR` (empty if there are none or the folder doesn't exist).
    - `GRAPH_DIR`: directory with the graph files; simulation results go to its `simulations` subfolder.
    """
    Base.@kwdef struct TreeStructure{S<:String}
        tree_configuration::S
        n_node::Int
        graph_id::S = "$(tree_configuration)_$(n_node)"
        tree_components::Dict{Symbol,Vector{S}}
        vascular_trees::Vector{S} = reduce(vcat, values(tree_components))
        CONFIG_DIR::S = joinpath(JULIA_RESULTS_DIR, tree_configuration)
        MESH::Vector{S} = isdir(CONFIG_DIR) ? filter(endswith(".ply"), readdir(CONFIG_DIR, join=true)) : String[]
        GRAPH_DIR::S = joinpath(CONFIG_DIR, graph_id)
    end

    """
    ODE_groups()

    Integer code of every edge, stored in the `ODE_groups` column. The ODE functions use it
    to choose the equation of the edge:

    | Field         | Code | Edge                                                         |
    |:--------------|:-----|:-------------------------------------------------------------|
    | `marginal`    | `0`  | `(0, root)`, connects the tree to the outside (dose input)   |
    | `other`       | `1`  | inner edges of the tree                                       |
    | `preterminal` | `2`  | edge that ends in a leaf node, connected to a terminal       |
    | `terminal`    | `3`  | self-edge `(n, n)` of a leaf node, the terminal compartment  |

    Stored as `Int16` to keep the `.arrow` tables and `p.ODE_groups` small.
    """
    @with_kw struct ODE_groups
        marginal::Int16 = 0
        preterminal::Int16 = 2
        terminal::Int16 = 3
        other::Int16 = 1
    end

    """
    VascularTreeParameters(id, is_inflow, species_ids, flow_values, volume_values,
                             ODE_groups, predecessors_idx, predecessors_offset, successors_idx, successors_offset)

    Parameters of one vessel tree (`p` for `jf_inflow!` / `jf_outflow!`), built by
    `get_tree_parameters` from `<tree>.arrow`. All vectors have one entry per edge, in the
    row order of the table.

    # Fields
    - `id`: tree id, e.g. `"A"`.
    - `is_inflow`: `true` for inflow trees, chooses `jf_inflow!` or `jf_outflow!`.
    - `species_ids`: names of the state variables, `<tree>_<source>_<target>`.
    - `flow_values`: flow of the edge [L/min], already multiplied by `flow_scaling_factor`.
    - `volume_values`: volume of the edge [L].
    - `ODE_groups`: group code of the edge, see [`ODE_groups`](@ref).
    - `predecessors_idx`, `predecessors_offset`, `successors_idx`, `successors_offset`: indices of
      the predecessor / successor edges as flat vectors (see `decompose_lists`); the neighbours of
      edge `ke` are `predecessors_idx[predecessors_offset[ke] : predecessors_offset[ke+1]-1]`.
    """
    struct VascularTreeParameters{T<:AbstractFloat, I<:Int}
        id::String
        is_inflow::Bool
        species_ids::Vector{String}
        flow_values::Vector{T}
        volume_values::Vector{T}
        ODE_groups::Vector{Int16}
        predecessors_idx::Vector{I}
        predecessors_offset::Vector{I}
        successors_idx::Vector{I}
        successors_offset::Vector{I}
    end

    """
    TerminalParameters(; id, species_ids, flow_values, volumes)

    Parameters of the terminal nodes (`p` for `jf_terminal!`), built by `get_terminal_parameters`
    from `T.arrow`. Matrices have shape `(n_inflow+1) * n_terminals`: column k = terminal k,
    row 1 = the terminal itself, rows 2… = one row per inflow tree.

    # Fields
    - `id`: always `"T"`.
    - `species_ids`: names of the state variables; row 1 `T_k`, then the inflow species
    connected to terminal k.
    - `flow_values`: row 1 = summed outflow of the terminal, rows 2… = inflow from each inflow tree.
    - `volumes`: volume of one terminal (the same for all terminals).

    # Preallocated work arrays (derived, DO NOT PASS)
    - `terminal_matrix_size`: `size(species_ids)`.
    - `terminal_inflow`: `(n_inflow) * n_terminals`, inflow flow * concentration.
    - `terminal_outflow`: `1 * n_terminals`, outflow flow * concentration.
    - `terminal_difference`: `1 * n_terminals`, inflow - outflow of every terminal.
    """
    Base.@kwdef struct TerminalParameters{T<:AbstractFloat, I<:Int}
        id::String
        species_ids::Array{String, 2}
        flow_values::Array{T, 2}
        volumes::T
        terminal_matrix_size::Tuple{I, I} = size(species_ids)
        terminal_inflow::Array{T, 2} = zeros(terminal_matrix_size[1]-1, terminal_matrix_size[2])
        terminal_outflow::Array{T, 2} = zeros(1, terminal_matrix_size[2])
        terminal_difference::Array{T, 2} = zeros(1, terminal_matrix_size[2])
    end

    """
    PressureDistribution(; id = :gaussian, length_scale = nothing, cv = 0.5, terminal_tolerance = 0.2,
                           root_condition = :pressure, peak_position = :center,
                           terminal_method = :fixed, min_pressure_drop_mmHg = 1e-3)

    Terminal pressure distribution over the mesh. Its shape is 1 at the center, decaying with the
    distance from it; only the shape is used: per tree, the terminal pressures are mapped into the
    band `LiverPressures().terminal_mmHg · (1 ± terminal_tolerance)` (see `compute_terminal_pressures`).

    # Fields
    - `id`: the shape, one of
      - `:gaussian`: exp(-r² / (2·length_scale²));
      - `:log_normal`: right half of a log-normal, shifted so that its mode is at the center
        (sharper top, longer tail than the Gaussian), see `compute_log_normal`.
    - `length_scale` (mesh units, e.g. mm): Gaussian: standard deviation; log-normal: mean m.
      `nothing` (default): `R / 2`, where `R` is the reach of the domain = largest distance from
      the center to a mesh vertex or a tree node (nodes outside the mesh included), see `compute_domain_reach`.
    - `cv`: `:log_normal` only, coefficient of variation √v / m = skewness
      (small: almost Gaussian, large: sharp top and long tail).
    - `terminal_tolerance`: relative half-width of the terminal pressure band: all terminal
      pressures lie in `terminal_mmHg · (1 ± terminal_tolerance)` around their median
      `terminal_mmHg`, e.g. 25 ± 5 mmHg for A with 0.2.
    - `root_condition`: what is fixed at the root of an inflow tree (besides the terminal pressures):
      - `:flow`: the inflow Q = `LiverFlows` scaled to the mesh volume; the root pressure is a result;
      - `:pressure`: the root pressure p₁ = `LiverPressures().root_mmHg`; the inflow Q is a result.
    - `peak_position`: only `:center` is supported.
    - `terminal_method`: how the terminal pressures of the pressure system are set:
      - `:fixed`: every terminal at its distribution value `p_target` (the values mapped into the band);
        edges may get backflow (flow against their direction) if neighbouring terminals differ too much;
      - `:lp_l1`: the distribution values are kept where possible; if the `:fixed` solution has an edge
        with `p_i - p_j < min_pressure_drop_mmHg`, the terminal pressures are chosen by a linear program:
        minimal Σ |p_t - p_target_t| (L1, few terminals move), all terminals within the shared band
        `terminal_mmHg · (1 ± terminal_tolerance)`, and `p_i - p_j ≥ min_pressure_drop_mmHg` on every
        real edge, i.e. no backflow (see `choose_terminal_pressures_l1`).
    - `min_pressure_drop_mmHg`: `:lp_l1` only, smallest allowed pressure drop `p_i - p_j` (mmHg) along
      every real edge (groups `other`, `preterminal`); `> 0` also excludes edges without flow.
    """
    @with_kw struct PressureDistribution
        id::Symbol = :gaussian
        length_scale::Union{Nothing,Float64} = nothing   # mesh units; nothing: R / 2
        cv::Float64 = 0.5                                 # :log_normal only
        terminal_tolerance::Float64 = 0.2                 # terminal pressures in median · (1 ± tolerance)
        root_condition::Symbol = :pressure                    # :flow (fix Q_in) or :pressure (fix p₁)
        peak_position::Symbol = :center
        terminal_method::Symbol = :fixed                  # :fixed (distribution values) or :lp_l1
        min_pressure_drop_mmHg::Float64 = 1e-3            # :lp_l1 only, smallest p_i - p_j per edge
        @assert id in (:gaussian, :log_normal) "id must be :gaussian or :log_normal"
        @assert root_condition in (:flow, :pressure) "root_condition must be :flow or :pressure"
        @assert isnothing(length_scale) || length_scale > 0 "length_scale must be > 0"
        @assert cv > 0 "cv must be > 0"
        @assert terminal_tolerance >= 0 "terminal_tolerance must be >= 0"
        @assert peak_position == :center "only peak_position = :center is supported"
        @assert terminal_method in (:fixed, :lp_l1) "terminal_method must be :fixed or :lp_l1"
        @assert min_pressure_drop_mmHg >= 0 "min_pressure_drop_mmHg must be >= 0"
    end
end