"""
    write_pressure_report(path, df, field = nothing)

Write a stand-alone HTML page to `path` with the solved pressures and flows of one inflow tree.
`df` is the tree table after [`create_problem`](@ref), i.e. with the columns
`nodes_pressures_mmHg`, `pressure_drops_mmHg` and `pressure_flows_L_per_min`.
`field` is the result of [`create_pressure_field`](@ref) (the data of `pressure_volume.vti`);
if given, the page also shows the distribution over the mesh as three slices (xy, xz, yz)
through the center of the mesh.

The page contains:
- a summary: root pressure and inflow `Q` of the solution next to the prescribed values
  (`TreePressures`, `TreeFlows`), and the flow balance `Q` vs. the sum of the preterminal flows;
- sign checks: number of negative node pressures, negative edge flows (backflow) and
  terminals above the root pressure, with the offending nodes / edges;
- 3D views of the tree: nodes colored by pressure, edges colored by flow;
- histograms of the node / terminal pressures and of the edge flows;
- pressure-based flow vs. generator flow (`flows_L_per_min`) of every edge;
- a table of all edges.

Only real edges are shown (groups `other` and `preterminal`); the marginal edge `(0, root)` has
no geometry and the terminal edges are self-loops. Plots use Plotly (loaded from a CDN), so the
page needs internet access to render.
"""
function write_pressure_report(path, df, field = nothing)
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
    edge_q = df.pressure_flows_L_per_min[edge_rows]
    edge_q_gen = df.flows_L_per_min[edge_rows]
    edge_dp = df.pressure_drops_mmHg[edge_rows]
    edge_r = df.radius_mm[edge_rows]
    edge_c = df.conductances_L_per_mmHg_min[edge_rows]

    # terminal (leaf) nodes: target of every preterminal edge (inflow tree)
    terminal_nodes = [e[2] for (e, g) in zip(edges, edge_group) if g == groups.preterminal]
    terminal_p = [pressure_by_node[n] for n in terminal_nodes]

    # === summary values
    k_marginal = findfirst(==(groups.marginal), df.ODE_groups)
    root = df.all_edges[k_marginal][2]
    p_root = pressure_by_node[root]
    Q = df.pressure_flows_L_per_min[k_marginal]
    Q_terminals = sum(q for (q, g) in zip(edge_q, edge_group) if g == groups.preterminal; init = 0.0)
    p_root_given = get(TreePressures().pressures_mmHg, id, NaN)
    Q_given = get(TreeFlows().flows_L_per_min, id, NaN)

    # === sign checks: physically all pressures are > 0, all flows go root → terminals (> 0)
    neg_nodes = [(n, p) for (n, p) in zip(node_ids, node_p) if p < 0]
    neg_edges = [(e, g, q) for (e, g, q) in zip(edges, edge_group, edge_q) if q < 0]
    above_root = [(n, p) for (n, p) in zip(terminal_nodes, terminal_p) if p > p_root]
    n_neg_other = count(x -> x[2] == groups.other, neg_edges)
    n_neg_pre = count(x -> x[2] == groups.preterminal, neg_edges)
    checks = [
        ("Negative node pressures", length(neg_nodes), length(node_ids),
            join(("node $(n): $(_fmt(p)) mmHg" for (n, p) in neg_nodes), "; ")),
        ("Negative edge flows", length(neg_edges), length(edges),
            "other: $(n_neg_other), preterminal: $(n_neg_pre)" *
            (isempty(neg_edges) ? "" : " — " *
             join(("$(e[1]) → $(e[2]): $(_fmt(q)) L/min" for (e, _, q) in neg_edges), "; "))),
        ("Terminals above the root pressure", length(above_root), length(terminal_nodes),
            join(("node $(n): $(_fmt(p)) mmHg" for (n, p) in above_root), "; ")),
    ]

    summary = [
        ("Root node", string(root), ""),
        ("Root pressure (solved)", _fmt(p_root), "mmHg"),
        ("Root pressure (TreePressures)", _fmt(p_root_given), "mmHg"),
        ("Inflow Q (solved)", _fmt(Q), "L/min"),
        ("Inflow Q (TreeFlows)", _fmt(Q_given), "L/min"),
        ("Σ preterminal flows", _fmt(Q_terminals), "L/min"),
        ("Terminal pressures (min … max)", "$(_fmt(minimum(terminal_p))) … $(_fmt(maximum(terminal_p)))", "mmHg"),
        ("Nodes / edges / terminals", "$(length(node_ids)) / $(length(edges)) / $(length(terminal_nodes))", ""),
    ]

    # === edge segments for the 3D plot: x1, x2, null, ... (null breaks the line between edges)
    seg_x, seg_y, seg_z, seg_q = Any[], Any[], Any[], Any[]
    for (e, q) in zip(edges, edge_q)
        a, b = coord_by_node[e[1]], coord_by_node[e[2]]
        append!(seg_x, (a[1], b[1], missing))
        append!(seg_y, (a[2], b[2], missing))
        append!(seg_z, (a[3], b[3], missing))
        append!(seg_q, (q, q, q))
    end

    # === distribution over the mesh (data of pressure_volume.vti): slices through the center
    slices = isnothing(field) ? [] : _mesh_slices(field)
    slices_js = "[" * join(("{name: $(_js(s.name)), a: $(s.a - 1), b: $(s.b - 1), " *
                            "u: $(_js(s.us)), v: $(_js(s.vs)), z: $(_js(s.rows))}" for s in slices), ",") * "]"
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
      terminal_xyz: $(_js(terminal_xyz)),
      terminal_ids: $(_js(terminal_nodes)),
      terminal_q: $(_js(terminal_q)),
      terminal_dist: $(_js(terminal_dist)),
      id: $(_js(id)),
      nodes: {id: $(_js(node_ids)), x: $(_js(first.(node_xyz))), y: $(_js(getindex.(node_xyz, 2))),
              z: $(_js(last.(node_xyz))), p: $(_js(node_p))},
      seg: {x: $(_js(seg_x)), y: $(_js(seg_y)), z: $(_js(seg_z)), q: $(_js(seg_q))},
      edges: {i: $(_js(first.(edges))), j: $(_js(last.(edges))), g: $(_js(edge_group)), q: $(_js(edge_q)),
              q_gen: $(_js(edge_q_gen)), dp: $(_js(edge_dp)), r: $(_js(edge_r)), c: $(_js(edge_c))},
      terminal_p: $(_js(terminal_p))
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
        <p class="note">Pressures in mmHg, flows in L/min. Solved with the root pressure and the inflow
        prescribed; the pressure drop root → terminal follows the flipped distribution
        (smallest drop, i.e. highest pressure, in the middle): p<sub>root</sub> − p<sub>n</sub> = w<sub>n</sub>·ΔP.</p>
        <table class="summary">
        """)
        for (name, value, unit) in summary
            println(io, "<tr><th>$(name)</th><td>$(value)</td><td>$(unit)</td></tr>")
        end
        println(io, "</table>\n<h2>Sign checks</h2>\n<table class=\"summary checks\">")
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
            through the center of the mesh; points outside the mesh are blank. The solver uses the flipped distribution as the relative
            pressure drop, so high values here mean a small drop, i.e. a high terminal pressure.</p>
            <div class="grid">
            """)
            axes_name = ("x", "y", "z")
            for s in slices
                println(io, "<div class=\"card\"><h2>$(uppercase(s.name)) slice, ",
                    "$(axes_name[s.c]) = $(_fmt(s.level))</h2><div id=\"slice_$(s.name)\" class=\"plot slice\"></div></div>")
            end
            println(io, "</div>")
        end
        print(io, """
        <h2 class="section">Flow from pressures vs. generator flow</h2>
        <div class="card"><div id="q_vs_gen" class="plot"></div></div>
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
    _mesh_slices(field) -> Vector

Three axis-aligned slices (xy, xz, yz) of the grid in `field` (from `create_pressure_field`),
each at the grid level closest to the center of the mesh. Every slice has the in-plane
coordinates `us` (horizontal axis `a`) and `vs` (vertical axis `b`), and `rows`: the values as
rows over `vs`, `NaN` outside the mesh.
"""
function _mesh_slices(field)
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

# number formatting for the summary table
_fmt(x) = isfinite(x) ? string(round(x; sigdigits = 6)) : "–"

# Julia value -> JavaScript literal (NaN / Inf / missing -> null)
_js(::Missing) = "null"
_js(x::Bool) = string(x)
_js(x::Integer) = string(x)
_js(x::Real) = isfinite(x) ? string(Float64(x)) : "null"
_js(x::AbstractString) = "\"" * escape_string(x) * "\""
_js(t::Tuple) = _js(collect(t))
_js(v::AbstractVector) = "[" * join((_js(x) for x in v), ",") * "]"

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

// 3D: nodes colored by pressure, edges in grey
Plotly.newPlot('tree_p', [
  {type: 'scatter3d', mode: 'lines', x: D.seg.x, y: D.seg.y, z: D.seg.z,
   line: {color: grid, width: 3}, hoverinfo: 'skip', showlegend: false},
  {type: 'scatter3d', mode: 'markers', x: D.nodes.x, y: D.nodes.y, z: D.nodes.z,
   marker: {size: 4, color: D.nodes.p, colorscale: 'Viridis', colorbar: {title: {text: 'mmHg'}}},
   text: D.nodes.id.map((n, k) => 'node ' + n + '<br>p = ' + fmt(D.nodes.p[k]) + ' mmHg'),
   hoverinfo: 'text', showlegend: false}
], {...base, margin: {l: 0, r: 0, t: 0, b: 0}, scene}, cfg);

// 3D: edges colored by flow
Plotly.newPlot('tree_q', [
  {type: 'scatter3d', mode: 'lines', x: D.seg.x, y: D.seg.y, z: D.seg.z,
   line: {color: D.seg.q, colorscale: 'Plasma', width: 6, colorbar: {title: {text: 'L/min'}}},
   text: D.seg.q.map(q => 'Q = ' + fmt(q) + ' L/min'), hoverinfo: 'text', showlegend: false}
], {...base, margin: {l: 0, r: 0, t: 0, b: 0}, scene}, cfg);

// histograms
Plotly.newPlot('hist_p', [
  {type: 'histogram', x: D.nodes.p, name: 'all nodes', opacity: 0.6},
  {type: 'histogram', x: D.terminal_p, name: 'terminal nodes', opacity: 0.8}
], {...base, barmode: 'overlay', xaxis: axis('pressure, mmHg'), yaxis: axis('count'),
    legend: {orientation: 'h', y: 1.12}}, cfg);
Plotly.newPlot('hist_q', [
  {type: 'histogram', x: D.edges.q.filter((q, k) => D.edges.g[k] === 1), name: 'other', opacity: 0.6},
  {type: 'histogram', x: D.edges.q.filter((q, k) => D.edges.g[k] === 2), name: 'preterminal', opacity: 0.8}
], {...base, barmode: 'overlay', xaxis: axis('flow, L/min'), yaxis: axis('count'),
    legend: {orientation: 'h', y: 1.12}}, cfg);

// flow from pressures vs generator flow, with the identity line (linear axes: negative flows stay visible)
const all = D.edges.q.concat(D.edges.q_gen).filter(v => v !== null);
const lo = Math.min(...all), hi = Math.max(...all);
Plotly.newPlot('q_vs_gen', [
  {type: 'scatter', mode: 'lines', x: [lo, hi], y: [lo, hi], name: 'equal',
   line: {color: grid, dash: 'dash'}, hoverinfo: 'skip'},
  ...[1, 2].map(g => ({
    type: 'scatter', mode: 'markers', name: groupName(g),
    x: D.edges.q_gen.filter((v, k) => D.edges.g[k] === g),
    y: D.edges.q.filter((v, k) => D.edges.g[k] === g),
    text: D.edges.i.map((i, k) => i + ' → ' + D.edges.j[k]).filter((v, k) => D.edges.g[k] === g),
    hovertemplate: '%{text}<br>generator %{x:.4g}<br>pressure %{y:.4g}<extra></extra>',
    marker: {size: 7}}))
], {...base, xaxis: axis('generator flow, L/min'), yaxis: axis('flow from pressures, L/min'),
    legend: {orientation: 'h', y: 1.12}}, cfg);

// terminals: histograms and values vs distance from the center
const termText = D.terminal_ids.map(n => 'node ' + n);
Plotly.newPlot('term_hist_p', [{type: 'histogram', x: D.terminal_p, marker: {color: '#e8710a'}}],
  {...base, xaxis: axis('pressure, mmHg'), yaxis: axis('count')}, cfg);
Plotly.newPlot('term_hist_q', [{type: 'histogram', x: D.terminal_q, marker: {color: '#7b3fe4'}}],
  {...base, xaxis: axis('flow, L/min'), yaxis: axis('count')}, cfg);
Plotly.newPlot('term_p_dist', [{type: 'scatter', mode: 'markers', x: D.terminal_dist, y: D.terminal_p,
  text: termText, hovertemplate: '%{text}<br>distance %{x:.4g} mm<br>p %{y:.5g} mmHg<extra></extra>',
  marker: {size: 7, color: '#e8710a'}}],
  {...base, xaxis: axis('distance from center, mm'), yaxis: axis('pressure, mmHg')}, cfg);
Plotly.newPlot('term_q_dist', [{type: 'scatter', mode: 'markers', x: D.terminal_dist, y: D.terminal_q,
  text: termText, hovertemplate: '%{text}<br>distance %{x:.4g} mm<br>Q %{y:.4g} L/min<extra></extra>',
  marker: {size: 7, color: '#7b3fe4'}}],
  {...base, xaxis: axis('distance from center, mm'), yaxis: axis('flow, L/min')}, cfg);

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
  ['radius, mm', k => D.edges.r[k]], ['conductance, L/(mmHg·min)', k => D.edges.c[k]],
  ['Δp, mmHg', k => D.edges.dp[k]], ['flow, L/min', k => D.edges.q[k]],
  ['generator flow, L/min', k => D.edges.q_gen[k]]];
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
