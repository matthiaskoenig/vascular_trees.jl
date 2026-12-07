#=
HTML report of the solved pressures and flows of one tree, written from the files of the graph
build (`build_arrow_graphs.jl`), so it can be rewritten without rebuilding:
- `graphs/<tree>.arrow`: the tree table after `fit_tree_radii!`;
- `graphs/build_info.toml`: scaling, radius fit λ, pressure distribution settings, mesh and liver
  parameters of the build (see `trees_processing/build_info.jl`);
- `pressure_volume.vti`: the distribution over the mesh (see `create_pressure_field`).
=#

"""
    write_pressure_reports(tree_info; trees = tree_info.vascular_trees) -> Vector{String}

Write one pressure report per tree in `trees` (default: every tree of the graph), e.g.
`trees = ["A"]` for a single one, to [`pressure_report_path`](@ref). Read are the files of the
graph build: `graphs/<tree>.arrow`, `graphs/build_info.toml` and `pressure_volume.vti`.
The values shown as prescribed (`LiverPressures`, `LiverFlows`, `LiverRadii`, liver volume) are
those of the build, not the current constants of the code. Returns the paths of the reports.

Errors if `build_info.toml` is missing (graph built before the build logging: rebuild it); warns
if an `.arrow` file or `pressure_volume.vti` differ from the ones the build wrote. Without a
single `.ply` mesh or without `pressure_volume.vti`, the pages have no slices of the distribution.
"""
write_pressure_reports(tree_info; trees = tree_info.vascular_trees) =
    [_write_pressure_report(tree_info, tree) for tree in trees]

"""
    _write_pressure_report(tree_info, vascular_tree) -> path

Pressure report of one tree, see [`write_pressure_reports`](@ref).
"""
function _write_pressure_report(tree_info, vascular_tree)
    GRAPHS_DIR = joinpath(tree_info.GRAPH_DIR, "graphs")
    BUILD_PATH = joinpath(GRAPHS_DIR, "build_info.toml")
    ARROW_PATH = joinpath(GRAPHS_DIR, "$(vascular_tree).arrow")
    FIELD_PATH = joinpath(tree_info.GRAPH_DIR, "pressure_volume.vti")
    isfile(BUILD_PATH) || error("No build_info.toml in $(GRAPHS_DIR): the graph was built before the " *
                                "build logging, rebuild it with build_arrow_graphs.jl to write its pressure report")
    build = TOML.parsefile(BUILD_PATH)
    outputs = get(build, "outputs", Dict())
    haskey(outputs, vascular_tree) || error("Tree $(vascular_tree) is not in the outputs of $(BUILD_PATH)")
    # the files must be the ones the build wrote, otherwise its settings may not apply
    _check_build_file(ARROW_PATH, get(outputs[vascular_tree], "file", Dict()), BUILD_PATH)
    haskey(outputs, "pressure_field") && _check_build_file(FIELD_PATH, outputs["pressure_field"], BUILD_PATH)

    pd = build["pressure_distribution"]
    liver = build["liver_parameters"]
    mesh = build["mesh"]
    return _render_pressure_report(
        pressure_report_path(tree_info, vascular_tree),
        load_arrow(ARROW_PATH),
        _load_pressure_field(tree_info, FIELD_PATH);
        mesh_info = (; volume_L = mesh["volume_L"], length_unit = mesh["length_unit"],
                       lo = Tuple(mesh["lo"]), hi = Tuple(mesh["hi"])),
        scaling = (; (Symbol(k) => v for (k, v) in outputs[vascular_tree]["scaling"])...),
        radius_fit = outputs[vascular_tree]["radius_fit"],
        terminal_tolerance = pd["terminal_tolerance"],
        root_condition = Symbol(pd["root_condition"]),
        terminal_method = Symbol(pd["terminal_method"]),
        min_pressure_drop = pd["min_pressure_drop_mmHg"],
        liver = (; root_radius_mm = liver["radii_mm"]["root_mm"][vascular_tree],
                   volume_L = liver["liver_volume_L"]),
    )
end

"""
    _check_build_file(path, entry, BUILD_PATH)

Warn if the file `path` is missing or its SHA-256 differs from `entry` (a `file_entry` in the
outputs of the build info at `BUILD_PATH`).
"""
function _check_build_file(path, entry, BUILD_PATH)
    if !isfile(path)
        @warn "$(path) does not exist"
    elseif get(entry, "sha256", nothing) != file_sha256(path)
        @warn "$(path) differs from the file listed in $(BUILD_PATH): it was changed after that build, " *
              "the settings of the build may not apply"
    end
end

"""
    _load_pressure_field(tree_info, FIELD_PATH) -> NamedTuple or nothing

The distribution over the mesh as written by `create_pressure_field`, read from
`pressure_volume.vti`: `center` (centroid of the mesh), `grid_xyz` (unitless grid vertices),
`pressure` and `inside`. `nothing` (with a warning) without the file or without a single mesh.
"""
function _load_pressure_field(tree_info, FIELD_PATH)
    if !isfile(FIELD_PATH) || length(tree_info.MESH) != 1
        @warn "No $(basename(FIELD_PATH)) or no single .ply mesh for $(tree_info.graph_id): " *
              "the pressure report is written without the distribution over the mesh"
        return nothing
    end
    gt = GeoIO.load(FIELD_PATH)
    point_values = values(gt, 0)   # point data of the .vti (one value per grid vertex)
    return (; center = compute_mesh_center(load_mesh(tree_info.MESH)),
              grid_xyz = strip_units.(collect(vertices(domain(gt)))),
              pressure = collect(point_values.pressure),
              inside = collect(point_values.inside))
end

"""
    _render_pressure_report(path, df, field = nothing; mesh_info = nothing, scaling = nothing,
                            terminal_tolerance = nothing, root_condition = :flow, radius_fit = NaN,
                            terminal_method = :fixed, min_pressure_drop = NaN, liver = nothing)

Write a stand-alone HTML page to `path` with the solved pressures and flows of one tree (inflow
or outflow; outflow edges are reversed, so in both cases edges follow the blood).
`df` is the tree table after `fit_tree_radii!`, i.e. with the columns
`nodes_pressures_mmHg`, `pressure_drops_mmHg` and `pressure_flows_L_per_min`.
`radius_fit` is the factor λ of `fit_tree_radii!` (all radii * λ so that Q = `LiverFlows` · s).
`terminal_method` and `min_pressure_drop` are those of `PressureDistribution`; the summary shows
how many terminals differ from their distribution value (column `nodes_target_pressures_mmHg`).
`liver` holds the liver values of the build: `root_radius_mm` (`LiverRadii` of this tree) and
`volume_L` (liver volume).
`field` is the distribution over the mesh (see [`_load_pressure_field`](@ref));
if given, the page also shows the distribution over the mesh as three slices (xy, xz, yz)
through the center of the mesh.

The page contains:
- a summary: root pressure and inflow `Q` of the solution next to the prescribed values
  (`LiverPressures`, `LiverFlows` scaled to the mesh volume, see [`compute_volume_scaling`](@ref)),
  and the flow balance `Q` vs. the sum of the preterminal flows;
- all scaling factors (mesh volume s, root radius k, fit λ) and the root vessel at every step;
- the mesh: volume (L and the cube of its length unit), share of the liver and dimensions
  of its bounding box. Shown only if `mesh_info` is given: a NamedTuple with `volume_L`,
  `length_unit` (e.g. `"mm"`) and the bounding box corners `lo`, `hi` (in that unit);
- sign checks: number of negative node pressures, negative edge flows (backflow) and
  terminals on the wrong side of the root pressure (inflow: above it, outflow: below it),
  with the offending nodes / edges;
- 3D views of the tree: nodes colored by pressure, edges colored by flow (log10|Q|, Turbo palette;
  a button switches to a linear scale; edges with backflow are drawn on top as red dashed lines);
- histograms of the node / terminal pressures and of the edge flows (|Q| on a log axis, backflow in red);
- results vs. generator, side by side: edge flow (solved vs. `flows_scaled_L_per_min`) and
  pressure drop (solved vs. generator flow / final conductance, see below);
- a table of all edges (generator and final radius, final conductance, Δp and flow of both).

"Generator" values: the flow the tree generator assigned to each edge (× s), i.e. without the
terminal pressure field; its pressure drop is that flow through the same final conductances,
Δp_gen = q_gen / c (= the generator's Poiseuille drop scaled like the tree). "Solved" values:
q = c·(p_i − p_j) from the pressure system with fixed root and terminal pressures.

Only real edges are shown (groups `other` and `preterminal`); the marginal edge `(0, root)` has
no geometry and the terminal edges are self-loops. Plots use Plotly (loaded from a CDN), so the
page needs internet access to render.
"""
function _render_pressure_report(path, df, field = nothing; mesh_info = nothing, scaling = nothing,
                                 terminal_tolerance = nothing, root_condition = :flow, radius_fit = NaN,
                                 terminal_method = :fixed, min_pressure_drop = NaN, liver = nothing)
    # which root value was prescribed (PressureDistribution.root_condition): :flow → Q, :pressure → p₁
    fixed(prescribed) = prescribed ? "prescribed" : "reference, not prescribed"
    id = df.vascular_tree_id[1]

    # === nodes (padding rows of nodes_ids are `missing`)
    node_rows = [n for n in eachindex(df.nodes_ids) if !ismissing(df.nodes_ids[n])]
    node_ids = df.nodes_ids[node_rows]
    node_xyz = df.nodes_coordinates[node_rows]
    node_p = df.nodes_pressures_mmHg[node_rows]
    coord_by_node = Dict(zip(node_ids, node_xyz))
    pressure_by_node = Dict(zip(node_ids, node_p))

    # === edges: only real ones (with two different nodes that have coordinates)
    edge_rows = [k for k in eachindex(df.all_edges)
                 if df.ODE_groups[k] in (groups.other, groups.preterminal)]
    edges = df.all_edges[edge_rows]
    edge_group = df.ODE_groups[edge_rows]
    # solved: q = c·(p_i - p_j) of the pressure system
    edge_q = df.pressure_flows_L_per_min[edge_rows]
    edge_dp = df.pressure_drops_mmHg[edge_rows]
    # generator: flow set by the tree generator * s (not used by the pressure system), and the
    # pressure drop of that flow through the same final conductances
    edge_q_gen = df.flows_scaled_L_per_min[edge_rows]
    edge_c = df.conductances_scaled_L_per_mmHg_min[edge_rows] # final (s, k, λ)
    edge_dp_gen = edge_q_gen ./ edge_c
    edge_r = df.radius_scaled_mm[edge_rows]                   # final (s, k, λ)
    edge_r_gen = df.radius_mm[edge_rows]
    edge_len = df.length_mm[edge_rows]

    # terminal and root nodes, for inflow and outflow trees (see get_terminal_node / get_root_node)
    is_inflow = df.is_inflow[1]
    terminal_nodes = [get_terminal_node(e, is_inflow) for (e, g) in zip(edges, edge_group) if g == groups.preterminal]
    terminal_p = [pressure_by_node[n] for n in terminal_nodes]

    # === summary values
    k_marginal = findfirst(==(groups.marginal), df.ODE_groups)
    root = get_root_node(df.all_edges, df.ODE_groups, is_inflow)
    p_root = pressure_by_node[root]
    Q = df.pressure_flows_L_per_min[k_marginal]
    Q_terminals = sum(q for (q, g) in zip(edge_q, edge_group) if g == groups.preterminal; init = 0.0)
    # prescribed boundary values and scaling factors for the mesh volume: the same `scaling`
    # (from compute_volume_scaling) that solve_tree_pressures! used
    bc = scaling
    p_root_given = isnothing(bc) ? NaN : bc.p_root_mmHg
    p_terminal_given = isnothing(bc) ? NaN : bc.p_terminal_mmHg
    Q_given = isnothing(bc) ? NaN : bc.Q_root_L_per_min
    p_terminal_median = _compute_median(terminal_p)
    # distribution values of the terminals (differ from the solved pressures only with :lp_l1)
    terminal_shift = if hasproperty(df, :nodes_target_pressures_mmHg)
        target_by_node = Dict(zip(node_ids, df.nodes_target_pressures_mmHg[node_rows]))
        [abs(p - target_by_node[n]) for (n, p) in zip(terminal_nodes, terminal_p)]
    else
        Float64[]
    end
    n_moved = count(>(1e-9), terminal_shift)

    # === sign checks: physically all pressures are > 0, all flows follow the edges (> 0), and the
    # root is the highest (inflow: blood enters there) / lowest (outflow: blood leaves there) pressure
    neg_nodes = [(n, p) for (n, p) in zip(node_ids, node_p) if p < 0]
    neg_edges = [(e, g, q) for (e, g, q) in zip(edges, edge_group, edge_q) if q < 0]
    wrong_side = [(n, p) for (n, p) in zip(terminal_nodes, terminal_p) if (is_inflow ? p > p_root : p < p_root)]
    n_neg_other = count(x -> x[2] == groups.other, neg_edges)
    n_neg_pre = count(x -> x[2] == groups.preterminal, neg_edges)
    checks = [
        ("Negative node pressures", length(neg_nodes), length(node_ids),
            join(("node $(n): $(_format_number(p)) mmHg" for (n, p) in neg_nodes), "; ")),
        ("Negative edge flows", length(neg_edges), length(edges),
            "other: $(n_neg_other), preterminal: $(n_neg_pre)" *
            (isempty(neg_edges) ? "" : " — " *
             join(("$(e[1]) → $(e[2]): $(_format_number(q)) L/min" for (e, _, q) in neg_edges), "; "))),
        ("Terminals $(is_inflow ? "above" : "below") the root pressure", length(wrong_side), length(terminal_nodes),
            join(("node $(n): $(_format_number(p)) mmHg" for (n, p) in wrong_side), "; ")),
    ]

    # root vessel: first real edge after (inflow) / before (outflow) the marginal edge
    k_root = first(is_inflow ? df.successors[k_marginal] : df.predecessors[k_marginal])
    r_root_given = isnothing(bc) || isnothing(liver) ? NaN : liver.root_radius_mm * bc.volume_ratio^(1 / 3)

    # summary: sections (title, rows), shown as cards two per row; rows are (name, value, unit)
    summary = [
        ("Root", [
            ("Pressure (solved)", _format_number(p_root), "mmHg"),
            ("Pressure (LiverPressures, $(fixed(root_condition == :pressure)))", _format_number(p_root_given), "mmHg"),
            ("Q (solved)", _format_number(Q), "L/min"),
            ("Q (LiverFlows · s, $(fixed(root_condition == :flow)))", _format_number(Q_given), "L/min"),
            ("Vessel radius (final)", _format_number(df.radius_scaled_mm[k_root]), "mm"),
            ("Vessel radius (LiverRadii · s^(1/3))", _format_number(r_root_given), "mm"),
        ]),
        ("Terminals", [
            ("Median pressure (solved)", _format_number(p_terminal_median), "mmHg"),
            ("Median pressure (LiverPressures, prescribed)", _format_number(p_terminal_given), "mmHg"),
            ("Pressure band (prescribed)", isnothing(bc) || isnothing(terminal_tolerance) ? "–" :
                "$(_format_number(p_terminal_given * (1 - terminal_tolerance))) … " *
                "$(_format_number(p_terminal_given * (1 + terminal_tolerance))) (± $(_format_number(100 * terminal_tolerance)) %)", "mmHg"),
            ("Pressures (min … max)", "$(_format_number(minimum(terminal_p))) … $(_format_number(maximum(terminal_p)))", "mmHg"),
            ("Pressures set by", terminal_method == :lp_l1 ?
                "LP (L1), min. edge pressure drop $(_format_number(min_pressure_drop))" : "distribution values (fixed)",
                terminal_method == :lp_l1 ? "mmHg" : ""),
            ("Terminals moved from the distribution value", isempty(terminal_shift) ? "–" :
                "$(n_moved) of $(length(terminal_nodes)), largest shift $(_format_number(maximum(terminal_shift; init = 0.0)))",
                isempty(terminal_shift) ? "" : "mmHg"),
            ("Σ preterminal flows", _format_number(Q_terminals), "L/min"),
            ("Nodes / edges / terminals", "$(length(node_ids)) / $(length(edges)) / $(length(terminal_nodes))", ""),
        ]),
        ("Mesh", _build_mesh_rows(mesh_info, bc, liver)),
        ("Scaling factors", _build_scaling_rows(df, bc, k_root, radius_fit)),
    ]

    # === flows on a log scale: they span several orders of magnitude (root ≫ preterminal edges), on a
    # linear color scale almost all edges get the same color. log10|Q|, with |Q| = 0 raised to the
    # smallest non-zero |Q| of the tree (no -Inf); the sign stays in edge_q (hover, backflow trace)
    q_floor = minimum((abs(q) for q in edge_q if isfinite(q) && q != 0); init = 1e-12)
    edge_logq = [isfinite(q) ? log10(max(abs(q), q_floor)) : NaN for q in edge_q]

    # === edge segments for the 3D plot: x1, x2, null, ... (null breaks the line between edges)
    seg_x, seg_y, seg_z, seg_q, seg_logq = Any[], Any[], Any[], Any[], Any[]
    # edges with backflow (Q < 0), drawn once more on top in red
    back_x, back_y, back_z, back_q = Any[], Any[], Any[], Any[]
    for (e, q, lq) in zip(edges, edge_q, edge_logq)
        a, b = coord_by_node[e[1]], coord_by_node[e[2]]
        append!(seg_x, (a[1], b[1], missing))
        append!(seg_y, (a[2], b[2], missing))
        append!(seg_z, (a[3], b[3], missing))
        append!(seg_q, (q, q, q))
        append!(seg_logq, (lq, lq, lq))
        if q < 0
            append!(back_x, (a[1], b[1], missing))
            append!(back_y, (a[2], b[2], missing))
            append!(back_z, (a[3], b[3], missing))
            append!(back_q, (q, q, q))
        end
    end

    # === distribution over the mesh (data of pressure_volume.vti): slices through the center
    slices = isnothing(field) ? [] : _extract_mesh_slices(field)
    slices_js = "[" * join(("{name: $(_to_js(s.name)), a: $(s.a - 1), b: $(s.b - 1), " *
                            "u: $(_to_js(s.us)), v: $(_to_js(s.vs)), z: $(_to_js(s.rows))}" for s in slices), ",") * "]"
    terminal_xyz = [collect(coord_by_node[n]) for n in terminal_nodes]

    # === terminals: flow of the preterminal edge feeding each terminal (same order as terminal_nodes)
    # and distance from the center of the mesh (mean of the tree nodes if no field is given)
    terminal_q = [q for (q, g) in zip(edge_q, edge_group) if g == groups.preterminal]
    center = isnothing(field) ? [sum(c[k] for c in node_xyz) / length(node_xyz) for k in 1:3] :
             collect(field.center)
    terminal_dist = [sqrt(sum(abs2, c .- center)) for c in terminal_xyz]

    data = """
    const D = {
      slices: $(slices_js),
      terminal_xyz: $(_to_js(terminal_xyz)),
      terminal_ids: $(_to_js(terminal_nodes)),
      terminal_q: $(_to_js(terminal_q)),
      terminal_dist: $(_to_js(terminal_dist)),
      id: $(_to_js(id)),
      nodes: {id: $(_to_js(node_ids)), x: $(_to_js(first.(node_xyz))), y: $(_to_js(getindex.(node_xyz, 2))),
              z: $(_to_js(last.(node_xyz))), p: $(_to_js(node_p))},
      seg: {x: $(_to_js(seg_x)), y: $(_to_js(seg_y)), z: $(_to_js(seg_z)), q: $(_to_js(seg_q)),
            logq: $(_to_js(seg_logq))},
      back: {x: $(_to_js(back_x)), y: $(_to_js(back_y)), z: $(_to_js(back_z)), q: $(_to_js(back_q))},
      edges: {i: $(_to_js(first.(edges))), j: $(_to_js(last.(edges))), g: $(_to_js(edge_group)), q: $(_to_js(edge_q)),
              logq: $(_to_js(edge_logq)),
              q_gen: $(_to_js(edge_q_gen)), dp: $(_to_js(edge_dp)), dp_gen: $(_to_js(edge_dp_gen)),
              r: $(_to_js(edge_r)), r_gen: $(_to_js(edge_r_gen)), len: $(_to_js(edge_len)),
              c: $(_to_js(edge_c))},
      terminal_p: $(_to_js(terminal_p))
    };
    """

    mkpath(dirname(path))
    open(path, "w") do io
        print(io, """
        <!DOCTYPE html>
        <html lang="en">
        <head>
        <meta charset="UTF-8">
        <meta name="viewport" content="width=device-width, initial-scale=1">
        <title>Pressures tree $(id)</title>
        <script src="https://cdn.jsdelivr.net/npm/plotly.js-dist-min@2.35.2/plotly.min.js"></script>
        <style>$(_PRESSURE_REPORT_CSS)</style>
        </head>
        <body>
        <h1>Pressures and flows, tree $(id)</h1>
        <p class="note">Pressures in mmHg, flows in L/min. $(root_condition == :flow ?
            "Flow-driven: the inflow Q (scaled to the mesh volume) and the pressure of every terminal are prescribed, the root pressure is a result." :
            "Pressure-driven: the root pressure and the pressure of every terminal are prescribed, the inflow Q is a result.")
        Terminal pressures follow the shape of the distribution
        (highest in the middle), mapped around the median of this tree's terminals:
        p<sub>n</sub> = p<sub>median</sub>·(1 + tolerance·ŝ<sub>n</sub>), ŝ<sub>n</sub> ∈ [−1, 1].</p>
        <div class="grid summary-grid">
        """)
        for (title, rows) in summary
            println(io, "<div class=\"card\"><h2>$(title)</h2><table class=\"summary\">")
            for (name, value, unit) in rows
                println(io, "<tr><th>$(name)</th><td>$(value)</td><td>$(unit)</td></tr>")
            end
            println(io, "</table></div>")
        end
        println(io, "</div>\n<h2 class=\"section\">Sign checks</h2>\n<table class=\"summary checks\">")
        for (name, n_bad, n_all, details) in checks
            status = n_bad == 0 ? "ok" : "bad"
            println(io, "<tr><th>$(name)</th><td class=\"$(status)\">$(n_bad) of $(n_all)</td>",
                "<td class=\"details\">$(details)</td></tr>")
        end
        print(io, """
        </table>
        <div class="grid">
          <div class="card"><h2>Node pressures</h2><div id="tree_p" class="plot3d"></div></div>
          <div class="card"><h2>Edge flows</h2><div id="tree_q" class="plot3d"></div></div>
          <div class="card"><h2>Pressure distribution</h2><div id="hist_p" class="plot"></div></div>
          <div class="card"><h2>Flow distribution</h2><div id="hist_q" class="plot"></div></div>
        </div>
        <h2 class="section">Terminals</h2>
        <p class="note">$(length(terminal_nodes)) terminal nodes. Flow of a terminal = flow of the
        preterminal edge feeding it. Distance is measured from the center of the
        $(isnothing(field) ? "tree (mean of its nodes)" : "mesh").</p>
        <div class="grid">
          <div class="card"><h2>Terminal pressures</h2><div id="term_hist_p" class="plot"></div></div>
          <div class="card"><h2>Terminal flows</h2><div id="term_hist_q" class="plot"></div></div>
          <div class="card"><h2>Terminal pressure vs. distance from center</h2><div id="term_p_dist" class="plot"></div></div>
          <div class="card"><h2>Terminal flow vs. distance from center</h2><div id="term_q_dist" class="plot"></div></div>
        </div>
        """)
        if !isempty(slices)
            print(io, """
            <h2 class="section">Distribution over the mesh</h2>
            <p class="note">Values of the distribution (as in <code>pressure_volume.vti</code>) on slices
            through the center of the mesh; points outside the mesh are blank. Only the shape is used by the solver:
            a higher value here means a higher terminal pressure (mapped per tree into the prescribed band).</p>
            <div class="grid">
            """)
            axes_name = ("x", "y", "z")
            for s in slices
                println(io, "<div class=\"card\"><h2>$(uppercase(s.name)) slice, ",
                    "$(axes_name[s.c]) = $(_format_number(s.level))</h2><div id=\"slice_$(s.name)\" class=\"plot slice\"></div></div>")
            end
            println(io, "</div>")
        end
        print(io, """
        <h2 class="section">Solved vs. generator</h2>
        <p class="note"><b>Solved</b>: q = c·(p<sub>i</sub> − p<sub>j</sub>) from the pressure system
        (root and terminal pressures fixed, final conductances). <b>Generator</b>: the flow the tree
        generator assigned to each edge when it grew the tree, * s (share of the liver volume); it
        does not know the terminal pressure field. Generator Δp = generator flow / final conductance,
        i.e. both sit in the same tree and differ only in how the flow is distributed.
        Points on the dashed line: solved = generator.</p>
        <div class="grid">
          <div class="card"><h2>Edge flow</h2><div id="q_vs_gen" class="plot"></div></div>
          <div class="card"><h2>Edge pressure drop</h2><div id="dp_vs_gen" class="plot"></div></div>
        </div>
        <h2 class="section">Edges</h2>
        <div class="tablewrap"><table class="edges" id="edges"></table></div>
        <script>
        $(data)
        $(_PRESSURE_REPORT_JS)
        </script>
        </body>
        </html>
        """)
    end
    @info "Pressure report written to $(path)"
    return path
end

"""
    _extract_mesh_slices(field) -> Vector

Three axis-aligned slices (xy, xz, yz) of the grid in `field` (from `create_pressure_field`),
each at the grid level closest to the center of the mesh. Every slice has the in-plane
coordinates `us` (horizontal axis `a`) and `vs` (vertical axis `b`), and `rows`: the values as
rows over `vs`, `NaN` outside the mesh.
"""
function _extract_mesh_slices(field)
    pts = field.grid_xyz
    slices = []
    for (name, a, b, c) in (("xy", 1, 2, 3), ("xz", 1, 3, 2), ("yz", 2, 3, 1))
        # grid level along the normal axis c closest to the center
        levels = unique(p[c] for p in pts)
        level = levels[argmin(abs.(levels .- field.center[c]))]
        sel = [k for k in eachindex(pts) if pts[k][c] == level]
        us = sort(unique(pts[k][a] for k in sel))
        vs = sort(unique(pts[k][b] for k in sel))
        iu = Dict(u => i for (i, u) in enumerate(us))
        iv = Dict(v => i for (i, v) in enumerate(vs))
        Z = fill(NaN, length(vs), length(us)) # row = vertical axis b, column = horizontal axis a
        for k in sel
            field.inside[k] == 1 && (Z[iv[pts[k][b]], iu[pts[k][a]]] = field.pressure[k])
        end
        push!(slices, (; name, a, b, c, level, us, vs, rows = [Z[i, :] for i in axes(Z, 1)]))
    end
    return slices
end

"""
    _build_mesh_rows(mesh_info, bc, liver) -> Vector{Tuple{String,String,String}}

Summary rows `(name, value, unit)` about the mesh: volume in L and in the cube of the mesh
length unit, share of the liver volume (`liver.volume_L` of the build), and the size of the
bounding box.
"""
function _build_mesh_rows(mesh_info, bc, liver)
    isnothing(mesh_info) && return [("Mesh", "–", "")]
    u = mesh_info.length_unit
    volume_raw = ustrip(uconvert(uparse(u)^3, mesh_info.volume_L * u"L")) # volume in u³
    size = mesh_info.hi .- mesh_info.lo
    return [
        ("Mesh volume", "$(_format_number(mesh_info.volume_L)) L = $(_format_number(volume_raw)) $(u)³", ""),
        ("Share of the liver volume", isnothing(bc) || isnothing(liver) ? "–" :
            "$(_format_number(100 * bc.volume_ratio)) % of $(_format_number(liver.volume_L)) L", ""),
        ("Mesh dimensions (bounding box)", join(_format_number.(size), " * "), u),
    ]
end

"""
    _build_scaling_rows(df, bc, k, λ) -> Vector{Tuple{String,String,String}}

Summary rows `(name, value, unit)` with all scaling factors and, as a spot check, the root vessel
at every step. Three factors, applied in this order:
- s = V_mesh / V_liver (mesh volume, `bc` from [`compute_volume_scaling`](@ref)): flow * s,
  radius * s^(1/3), conductance * s^(4/3), vessel volume * s^(2/3);
- k = `LiverRadii` / r₀ (root radius of the generator tree r₀): radius * k, conductance * k⁴,
  vessel volume * k²;
- λ (fit of [`fit_tree_radii!`](@ref), solved Q = `LiverFlows` · s): radius * λ, conductance * λ⁴,
  vessel volume * λ².
`k` is the row of the root vessel: the real edge next to the marginal edge, i.e. its successor in
an inflow tree (marginal `(0, root)`) or its predecessor in an outflow tree (marginal `(root, 0)`).
"""
function _build_scaling_rows(df, bc, k, λ)
    isnothing(bc) && return [("Scaling", "–", "")]
    s, k_r = bc.volume_ratio, bc.radius_ratio
    r_gen, c_gen = df.radius_mm[k], df.conductances_L_per_mmHg_min[k]
    steps(x, f1, f2) = "$(_format_number(x)) → $(_format_number(x * f1)) → $(_format_number(x * f1 * f2))"
    return [
        ("Mesh: s = V_mesh / V_liver", _format_number(s), ""),
        ("Mesh: flow * s, radius * s^(1/3), conductance * s^(4/3), volume * s^(2/3)",
            join(_format_number.((bc.flow_factor, s^(1 / 3), s^(4 / 3), s^(2 / 3))), ", "), ""),
        ("Root radius: k = LiverRadii / r₀", _format_number(k_r), ""),
        ("Root radius: radius * k, conductance * k⁴, volume * k²",
            join(_format_number.((k_r, k_r^4, k_r^2)), ", "), ""),
        ("Fit to LiverFlows: λ = (Q_target / Q)^(1/4)", _format_number(λ), ""),
        ("Fit: radius * λ, conductance * λ⁴, volume * λ²",
            join(_format_number.((λ, λ^4, λ^2)), ", "), ""),
        ("Total: radius / conductance / volume factor",
            join(_format_number.((bc.radius_factor * λ, bc.conductance_factor * λ^4, bc.vessel_volume_factor * λ^2)), " / "), ""),
        ("Root vessel radius (generator → s, k → final, λ)",
            steps(r_gen, bc.radius_factor, λ) * " (table: $(_format_number(df.radius_scaled_mm[k])))", "mm"),
        ("Root vessel conductance (generator → s, k → final, λ)",
            steps(c_gen, bc.conductance_factor, λ^4) *
            " (table: $(_format_number(df.conductances_scaled_L_per_mmHg_min[k])))", "L/(mmHg·min)"),
        ("Root vessel flow (generator → * s → solved)",
            "$(_format_number(df.flows_L_per_min[k])) → $(_format_number(df.flows_scaled_L_per_min[k])) → " *
            "$(_format_number(df.pressure_flows_L_per_min[k]))", "L/min"),
    ]
end

# median without Statistics: middle value, or the average of the two middle values
function _compute_median(v)
    s = sort(v)
    n = length(s)
    return isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2
end

const _PRESSURE_REPORT_CSS = """
:root { --bg: #ffffff; --fg: #1d1d1f; --muted: #6e6e73; --card: #f5f5f7; --line: #d2d2d7; }
@media (prefers-color-scheme: dark) {
  :root { --bg: #161617; --fg: #f5f5f7; --muted: #a1a1a6; --card: #222224; --line: #3a3a3c; }
}
body { background: var(--bg); color: var(--fg); font: 14px/1.45 system-ui, sans-serif;
       margin: 0 auto; padding: 16px; max-width: 1400px; }
h1 { font-size: 22px; margin: 4px 0 6px; }
h2 { font-size: 15px; margin: 0 0 6px; }
.note { color: var(--muted); margin: 0 0 14px; }
table.summary { border-collapse: collapse; margin-bottom: 16px; }
table.summary th { text-align: left; font-weight: 500; color: var(--muted); padding: 3px 16px 3px 0; }
table.summary td { padding: 3px 8px 3px 0; font-variant-numeric: tabular-nums; }
td.ok { color: #1a7f37; font-weight: 600; } td.bad, td.neg { color: #cf222e; font-weight: 600; }
td.details { color: var(--muted); font-size: 12px; }
@media (prefers-color-scheme: dark) { td.ok { color: #3fb950; } td.bad, td.neg { color: #f85149; } }
.grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(420px, 1fr)); gap: 12px; }
.summary-grid { grid-template-columns: repeat(2, minmax(0, 1fr)); align-items: start; margin-bottom: 16px; }
.summary-grid table.summary { margin-bottom: 0; }
@media (max-width: 700px) { .summary-grid { grid-template-columns: 1fr; } }
.card { background: var(--card); border-radius: 10px; padding: 12px; min-width: 0; }
.card.wide { grid-column: 1 / -1; }
.plot3d { height: 460px; } .plot { height: 320px; } .plot.slice { height: 380px; }
h2.section { margin-top: 22px; }
.tablewrap { overflow-x: auto; }
table.edges { border-collapse: collapse; font-variant-numeric: tabular-nums; width: 100%; }
table.edges th, table.edges td { padding: 3px 10px; border-bottom: 1px solid var(--line); text-align: right; }
table.edges th { position: sticky; top: 0; background: var(--bg); cursor: pointer; }
@media (max-width: 480px) { .grid { grid-template-columns: 1fr; } }
"""

const _PRESSURE_REPORT_JS = raw"""
const dark = window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches;
const fg = dark ? '#f5f5f7' : '#1d1d1f', grid = dark ? '#3a3a3c' : '#d2d2d7';
const base = {paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)', font: {color: fg},
              margin: {l: 50, r: 20, t: 10, b: 45}};
const axis = t => ({title: {text: t}, gridcolor: grid, zerolinecolor: grid});
const scene = {xaxis: axis('x, mm'), yaxis: axis('y, mm'), zaxis: axis('z, mm'), aspectmode: 'data'};
const cfg = {responsive: true, displaylogo: false};
const fmt = v => v === null ? '–' : Number(v).toPrecision(5);
const groupName = g => g === 2 ? 'preterminal' : 'other';

// mean / median of the finite values of v
function stats(v) {
  const s = v.filter(x => x !== null && isFinite(x)).sort((a, b) => a - b), n = s.length;
  return {mean: s.reduce((a, b) => a + b, 0) / n,
          median: n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2};
}
// mean and median of v as dashed lines with labels: dir 'x' = vertical lines (histograms),
// dir 'y' = horizontal lines (values vs distance); scope is added to the label, e.g. 'all nodes'
// label(val) formats the shown value; meanName names the mean (e.g. 'geom. mean' for log10 values)
function statLines(v, dir, scope = '', label = fmt, meanName = 'mean') {
  const st = stats(v), suffix = scope ? ' (' + scope + ')' : '';
  const lines = [[meanName, st.mean, '#d62728', 'dash'], ['median', st.median, '#2ca02c', 'dot']];
  return {
    shapes: lines.map(([, val, color, dash]) => dir === 'x'
      ? {type: 'line', xref: 'x', yref: 'paper', x0: val, x1: val, y0: 0, y1: 1, line: {color, dash, width: 2}}
      : {type: 'line', xref: 'paper', yref: 'y', x0: 0, x1: 1, y0: val, y1: val, line: {color, dash, width: 2}}),
    annotations: lines.map(([name, val, color], k) => dir === 'x'
      ? {xref: 'x', yref: 'paper', x: val, y: 1 - 0.1 * k, xanchor: 'left', yanchor: 'top', showarrow: false,
         text: ' ' + name + suffix + ' ' + label(val), font: {color, size: 11}}
      : {xref: 'paper', yref: 'y', x: 1, y: val, xanchor: 'right', yanchor: k ? 'top' : 'bottom', showarrow: false,
         text: name + suffix + ' ' + label(val), font: {color, size: 11}})
  };
}

// 3D: nodes colored by pressure, edges in grey
Plotly.newPlot('tree_p', [
  {type: 'scatter3d', mode: 'lines', x: D.seg.x, y: D.seg.y, z: D.seg.z,
   line: {color: grid, width: 3}, hoverinfo: 'skip', showlegend: false},
  {type: 'scatter3d', mode: 'markers', x: D.nodes.x, y: D.nodes.y, z: D.nodes.z,
   marker: {size: 4, color: D.nodes.p, colorscale: 'Viridis', colorbar: {title: {text: 'mmHg'}}},
   text: D.nodes.id.map((n, k) => 'node ' + n + '<br>p = ' + fmt(D.nodes.p[k]) + ' mmHg'),
   hoverinfo: 'text', showlegend: false}
], {...base, margin: {l: 0, r: 0, t: 0, b: 0}, scene}, cfg);

// flows on a log scale: ticks at whole decades, labelled in L/min
const finite = v => v.filter(x => x !== null && isFinite(x));
const qLog = finite(D.edges.logq), qLin = finite(D.edges.q);
// (+ 0: Math.ceil(-0.5) is -0)
const logLo = Math.floor(Math.min(...qLog)) + 0, logHi = Math.max(Math.ceil(Math.max(...qLog)) + 0, logLo + 1);
const decades = Array.from({length: logHi - logLo + 1}, (_, k) => logLo + k);
const decadeText = e => (e >= -2 && e <= 2) ? String(Number((10 ** e).toPrecision(1))) : '1e' + e;
const logLabel = v => fmt(10 ** v);

// 3D: edges colored by flow; log10|Q| (default) or Q (button), backflow on top in red
const logColor = {'line.color': [D.seg.logq], 'line.cmin': [logLo], 'line.cmax': [logHi],
  'line.colorbar.tickmode': ['array'], 'line.colorbar.tickvals': [decades],
  'line.colorbar.ticktext': [decades.map(decadeText)], 'line.colorbar.title.text': ['L/min (log scale)']};
const linColor = {'line.color': [D.seg.q], 'line.cmin': [Math.min(...qLin)], 'line.cmax': [Math.max(...qLin)],
  'line.colorbar.tickmode': ['auto'], 'line.colorbar.title.text': ['L/min']};
const flowTraces = [
  {type: 'scatter3d', mode: 'lines', x: D.seg.x, y: D.seg.y, z: D.seg.z,
   line: {color: D.seg.logq, colorscale: 'Turbo', cmin: logLo, cmax: logHi, width: 6,
          colorbar: {title: {text: 'L/min (log scale)'}, tickmode: 'array', tickvals: decades,
                     ticktext: decades.map(decadeText)}},
   text: D.seg.q.map(q => 'Q = ' + fmt(q) + ' L/min'), hoverinfo: 'text', showlegend: false}
];
if (D.back.x.length) flowTraces.push(
  {type: 'scatter3d', mode: 'lines', x: D.back.x, y: D.back.y, z: D.back.z, name: 'backflow (Q < 0)',
   line: {color: '#d62728', width: 9, dash: 'dash'},
   text: D.back.q.map(q => 'backflow: Q = ' + fmt(q) + ' L/min'), hoverinfo: 'text', showlegend: true});
Plotly.newPlot('tree_q', flowTraces, {...base, margin: {l: 0, r: 0, t: 30, b: 0}, scene,
  legend: {x: 0, y: 1, bgcolor: 'rgba(0,0,0,0)'},
  updatemenus: [{type: 'buttons', direction: 'right', x: 1, xanchor: 'right', y: 1.08, yanchor: 'top',
    showactive: true, active: 0, bgcolor: 'rgba(0,0,0,0)', font: {color: fg, size: 11},
    buttons: [{label: 'log', method: 'restyle', args: [logColor, [0]]},
              {label: 'linear', method: 'restyle', args: [linColor, [0]]}]}]}, cfg);

// histograms
Plotly.newPlot('hist_p', [
  {type: 'histogram', x: D.nodes.p, name: 'all nodes', opacity: 0.6},
  {type: 'histogram', x: D.terminal_p, name: 'terminal nodes', opacity: 0.8}
], {...base, barmode: 'overlay', xaxis: axis('pressure, mmHg'), yaxis: axis('count'),
    legend: {orientation: 'h', y: 1.12}, ...statLines(D.nodes.p, 'x', 'all nodes')}, cfg);
// |Q| on a log axis: histogram of log10|Q| (equal bins per decade), ticks labelled in L/min;
// mean of log10|Q| = geometric mean of |Q|
const histBins = {start: logLo, end: logHi, size: (logHi - logLo) / 40};
const flowHist = [
  {type: 'histogram', x: D.edges.logq.filter((q, k) => D.edges.g[k] === 1), name: 'other', opacity: 0.6, xbins: histBins},
  {type: 'histogram', x: D.edges.logq.filter((q, k) => D.edges.g[k] === 2), name: 'preterminal', opacity: 0.8, xbins: histBins}
];
const backLog = D.edges.logq.filter((q, k) => D.edges.q[k] < 0);
if (backLog.length) flowHist.push(
  {type: 'histogram', x: backLog, name: 'backflow (Q < 0)', opacity: 0.9, xbins: histBins, marker: {color: '#d62728'}});
Plotly.newPlot('hist_q', flowHist,
  {...base, barmode: 'overlay',
   xaxis: {...axis('|flow|, L/min (log scale)'), tickmode: 'array', tickvals: decades, ticktext: decades.map(decadeText)},
   yaxis: axis('count'), legend: {orientation: 'h', y: 1.12},
   ...statLines(D.edges.logq, 'x', 'all edges', logLabel, 'geom. mean')}, cfg);

// solved vs generator, per group, with the identity line (linear axes: negative values stay visible)
function vsGenerator(div, gen, solved, xTitle, yTitle) {
  const all = solved.concat(gen).filter(v => v !== null && isFinite(v));
  const lo = Math.min(...all), hi = Math.max(...all);
  Plotly.newPlot(div, [
    {type: 'scatter', mode: 'lines', x: [lo, hi], y: [lo, hi], name: 'equal',
     line: {color: grid, dash: 'dash'}, hoverinfo: 'skip'},
    ...[1, 2].map(g => ({
      type: 'scatter', mode: 'markers', name: groupName(g),
      x: gen.filter((v, k) => D.edges.g[k] === g),
      y: solved.filter((v, k) => D.edges.g[k] === g),
      text: D.edges.i.map((i, k) => i + ' → ' + D.edges.j[k]).filter((v, k) => D.edges.g[k] === g),
      hovertemplate: '%{text}<br>generator %{x:.4g}<br>solved %{y:.4g}<extra></extra>',
      marker: {size: 7}}))
  ], {...base, xaxis: axis(xTitle), yaxis: axis(yTitle), legend: {orientation: 'h', y: 1.12}}, cfg);
}
vsGenerator('q_vs_gen', D.edges.q_gen, D.edges.q, 'generator flow · s, L/min', 'solved flow, L/min');
vsGenerator('dp_vs_gen', D.edges.dp_gen, D.edges.dp, 'generator Δp (q_gen / c), mmHg', 'solved Δp, mmHg');

// terminals: histograms and values vs distance from the center
const termText = D.terminal_ids.map(n => 'node ' + n);
Plotly.newPlot('term_hist_p', [{type: 'histogram', x: D.terminal_p, marker: {color: '#e8710a'}}],
  {...base, xaxis: axis('pressure, mmHg'), yaxis: axis('count'), ...statLines(D.terminal_p, 'x')}, cfg);
Plotly.newPlot('term_hist_q', [{type: 'histogram', x: D.terminal_q, marker: {color: '#7b3fe4'}}],
  {...base, xaxis: axis('flow, L/min'), yaxis: axis('count'), ...statLines(D.terminal_q, 'x')}, cfg);
Plotly.newPlot('term_p_dist', [{type: 'scatter', mode: 'markers', x: D.terminal_dist, y: D.terminal_p,
  text: termText, hovertemplate: '%{text}<br>distance %{x:.4g} mm<br>p %{y:.5g} mmHg<extra></extra>',
  marker: {size: 7, color: '#e8710a'}}],
  {...base, xaxis: axis('distance from center, mm'), yaxis: axis('pressure, mmHg'),
   ...statLines(D.terminal_p, 'y')}, cfg);
Plotly.newPlot('term_q_dist', [{type: 'scatter', mode: 'markers', x: D.terminal_dist, y: D.terminal_q,
  text: termText, hovertemplate: '%{text}<br>distance %{x:.4g} mm<br>Q %{y:.4g} L/min<extra></extra>',
  marker: {size: 7, color: '#7b3fe4'}}],
  {...base, xaxis: axis('distance from center, mm'), yaxis: axis('flow, L/min'),
   ...statLines(D.terminal_q, 'y')}, cfg);

// distribution over the mesh: one heatmap per slice
const axisNames = ['x', 'y', 'z'];
D.slices.forEach(s => {
  Plotly.newPlot('slice_' + s.name, [
    {type: 'heatmap', x: s.u, y: s.v, z: s.z, colorscale: 'Viridis', hoverongaps: false,
     colorbar: {title: {text: 'value'}},
     hovertemplate: axisNames[s.a] + ' %{x:.4g}<br>' + axisNames[s.b] + ' %{y:.4g}<br>value %{z:.4g}<extra></extra>'}
  ], {...base, xaxis: axis(axisNames[s.a] + ', mm'),
      yaxis: {...axis(axisNames[s.b] + ', mm'), scaleanchor: 'x'}}, cfg);
});

// sortable edge table
const cols = [['edge', k => D.edges.i[k] + ' → ' + D.edges.j[k]], ['group', k => groupName(D.edges.g[k])],
  ['length, mm', k => D.edges.len[k]],
  ['radius generator, mm', k => D.edges.r_gen[k]], ['radius final (s, k, λ), mm', k => D.edges.r[k]],
  ['conductance final, L/(mmHg·min)', k => D.edges.c[k]],
  ['Δp solved, mmHg', k => D.edges.dp[k]], ['Δp generator, mmHg', k => D.edges.dp_gen[k]],
  ['flow solved, L/min', k => D.edges.q[k]], ['flow generator · s, L/min', k => D.edges.q_gen[k]]];
let order = D.edges.i.map((_, k) => k), sortCol = -1, asc = true;
function renderTable() {
  const t = document.getElementById('edges');
  t.innerHTML = '<tr>' + cols.map((c, m) => '<th data-m="' + m + '">' + c[0] +
    (m === sortCol ? (asc ? ' ▲' : ' ▼') : '') + '</th>').join('') + '</tr>' +
    order.map(k => '<tr>' + cols.map(c => { const v = c[1](k);
      return '<td' + (typeof v === 'number' && v < 0 ? ' class="neg"' : '') + '>' +
        (typeof v === 'number' || v === null ? fmt(v) : v) + '</td>'; }).join('') + '</tr>').join('');
  t.querySelectorAll('th').forEach(th => th.onclick = () => {
    const m = +th.dataset.m; asc = (m === sortCol) ? !asc : true; sortCol = m;
    order.sort((a, b) => { const x = cols[m][1](a), y = cols[m][1](b);
      return (x < y ? -1 : x > y ? 1 : 0) * (asc ? 1 : -1); });
    renderTable();
  });
}
renderTable();
"""
