"""
    write_simulation_report(tree_info, flow_scaling_factor, dt; n_frames = 50, n_intervention_points = 1000)

Write a stand-alone HTML page with the results of run_simulations.jl for one graph, flow scaling
factor and time step to `<GRAPH_DIR>/reports/simulation_report[_<f>Q]_<dt>_dt.html` (see
[`simulation_report_path`](@ref)). Read are the graph tables `graphs/<tree>.arrow` of the individual
trees and the simulation files; `graphs/T.arrow` is not used.

A dropdown chooses the simulation shown (only runs with at least one file are offered, a tree
without a file is left out):
- **Coupled simulation** (`simulations/<subsystem>…arrow`):
  - inflow trees: only their marginal element (intervention check, see below); their terminal edges
    get the values of the terminal part by synchronization and are not shown separately;
  - terminal part `T`: the terminal species `T_k` (rows `T_…` of `T…arrow`; the copies of the inflow
    species in that file are skipped), without coordinates;
  - outflow trees: their terminal edges, in the mesh;
- **Independent simulations** (`simulations/i<tree>…arrow`, inflow trees simulated on their own):
  marginal element and terminal edges, in the mesh.

The page contains:
- **Intervention**: the infusion rate `f_intervention(t)` (mmol/min) on a fine time grid and the
  cumulative dose (mmol); for the chosen run, the concentration of the marginal element of every
  inflow tree from the simulation file next to `f(t) / Q_root` of the current graph (`Q_root`: flow
  of the root edge × flow scaling factor, as in `dose_concentration`). The root flow the simulation
  used, `f(t) / stored value`, is compared with the one of the graph: if they differ by more than
  0.1 %, the simulation was run with another version of the graph (or another intervention) and a
  warning is shown on the page and in the log;
- **one block per tree / terminal part**:
  - over time: min … max, 5 … 95 % band, median and mean over all terminal edges (species), from
    every stored time point;
  - at the time chosen with the slider (or the play button): a histogram of the values and, for
    the trees, the terminal edges in the mesh (self-edges `(n, n)` placed at node `n`, colored by
    concentration on a linear or log scale, mesh surface drawn transparently) and the values vs.
    the distance from the center of the mesh.
    The slider has `n_frames` time points, chosen as evenly as possible from the stored ones
    (stored time points are not equally spaced with adaptive saving), so that the page stays small
    for large trees. Colors and histogram range are shared by all time points of a block, unless
    "rescale per time point" is checked.

Rows of the simulation file are matched to the edges by `species_ids`; a tree whose terminal or
marginal species are missing from its file (e.g. simulated with an older graph) is left out with
a warning. The concentrations are in mmol/L (dose in mmol/min, flows in L/min).

Plots use Plotly (loaded from a CDN), so the page needs internet access to render.
"""
function write_simulation_report(tree_info, flow_scaling_factor, dt; n_frames::Int = 50,
                                 n_intervention_points::Int = 1000)
    # mesh: surface for the 3D views and center for the distances (no mesh: center of each tree's terminals)
    mesh = length(tree_info.MESH) == 1 ? load_mesh(tree_info.MESH) : nothing
    isnothing(mesh) && @warn "No single .ply mesh in $(tree_info.CONFIG_DIR): the report is written without the mesh surface"
    center = isnothing(mesh) ? nothing : collect(Float64.(compute_mesh_center(mesh)))
    length_unit = get(MeshUnits().length_units, tree_info.tree_configuration, "mm")
    inflow_trees = tree_info.tree_components[:inflow_trees]
    outflow_trees = tree_info.tree_components[:outflow_trees]
    # one entry: (tree, prefix of the file, marginal element shown, terminal edges shown)
    collect_entry(tree, prefix; marginal, terminals) = collect_tree_entry(
        tree_info, tree, prefix, flow_scaling_factor, dt, center, n_frames; marginal, terminals)

    # coupled: inflow trees (marginal only), terminal part T, outflow trees (terminal edges)
    coupled = Any[collect_entry(tree, ""; marginal = true, terminals = false) for tree in inflow_trees]
    T_PATH = simulation_path(tree_info, "T", flow_scaling_factor, dt, "arrow")
    if isfile(T_PATH)
        times, term = collect_terminal_part(load_arrow(T_PATH), n_frames)
        push!(coupled, (; id = "T", file = basename(T_PATH), kind = "terminal", times, marginal = nothing, term))
    end
    append!(coupled, [collect_entry(tree, ""; marginal = false, terminals = true) for tree in outflow_trees])
    # independent: inflow trees simulated on their own (marginal and terminal edges)
    independent = [collect_entry(tree, "i"; marginal = true, terminals = true) for tree in inflow_trees]

    runs = []
    for (key, label, entries) in (("coupled", "Coupled simulation", coupled),
                                  ("independent", "Independent simulations", independent))
        entries = filter(!isnothing, entries)
        isempty(entries) || push!(runs, (; key, label, trees = entries))
    end
    if isempty(runs)
        @warn "No simulation files for $(tree_info.graph_id) (flow scaling factor $(flow_scaling_factor), dt = $(dt)): no report written"
        return nothing
    end

    # intervention on a fine grid over the simulated time span
    t_lo = minimum(e.times[1] for r in runs for e in r.trees)
    t_hi = maximum(e.times[end] for r in runs for e in r.trees)
    t_grid = collect(range(t_lo, t_hi; length = n_intervention_points))
    f_grid = f_intervention.(t_grid)
    dose_grid = _compute_cumulative_integral(t_grid, f_grid)

    data = """
    const D = {
      graph: $(_to_js(tree_info.graph_id)), unit: $(_to_js(length_unit)),
      intervention: {t: $(_to_js(t_grid)), f: $(_to_js(f_grid)), dose: $(_to_js(dose_grid)),
                     stop_time: $(_to_js(Interventions.stop_time))},
      mesh: $(isnothing(mesh) ? "null" : _mesh_to_js(mesh)),
      runs: [$(join((_run_to_js(r) for r in runs), ",\n"))]
    };
    """

    REPORT_PATH = simulation_report_path(tree_info, flow_scaling_factor, dt)
    open(REPORT_PATH, "w") do io
        print(io, """
        <!DOCTYPE html>
        <html lang="en">
        <head>
        <meta charset="UTF-8">
        <meta name="viewport" content="width=device-width, initial-scale=1">
        <title>Simulation $(tree_info.graph_id)</title>
        <script src="https://cdn.jsdelivr.net/npm/plotly.js-dist-min@2.35.2/plotly.min.js"></script>
        <style>$(_SIMULATION_REPORT_CSS)</style>
        </head>
        <body>
        <h1>Simulation results, $(tree_info.graph_id)</h1>
        <p class="note">Time step dt = $(dt) min, flow scaling factor $(flow_scaling_factor).
        Concentrations in mmol/L, coordinates in $(length_unit). Values are read from the simulation
        files (rows matched by species id).</p>
        <div class="controls"><label for="run">Simulation</label> <select id="run"></select>
        <span id="run_files" class="note"></span></div>
        <div id="warning" class="warning"></div>
        <h2 class="section">Intervention</h2>
        <p class="note">Infusion rate <code>f_intervention(t)</code> from <code>src/models/interventions.jl</code>
        as it is now (dose = $(_format_number(Interventions.dose)) mmol/min, hill = $(_format_number(Interventions.hill)),
        stop time = $(_format_number(Interventions.stop_time)) min). It enters each inflow tree as the
        concentration of its marginal element, f(t) / Q<sub>root</sub>.</p>
        <div class="grid">
          <div class="card"><h2>Infusion rate and cumulative dose</h2><div id="intervention" class="plot"></div></div>
          <div class="card"><h2>Inflow concentration (marginal element)</h2>
            <p class="note small">Check of the input. Points: concentration of the marginal element in the
            simulation file (set by the solver to f(t) / Q<sub>root</sub> of the graph it was run with).
            Lines: f(t) / Q<sub>root</sub> of the current graph and intervention. They lie on each
            other only if the simulation is up to date.</p>
            <div id="marginal_note" class="note small"></div>
            <div id="marginal" class="plot"></div></div>
        </div>
        <div id="trees"></div>
        <script>
        $(data)
        $(_SIMULATION_REPORT_JS)
        </script>
        </body>
        </html>
        """)
    end
    @info "Simulation report written to $(REPORT_PATH)"
    return REPORT_PATH
end

"""
    simulation_report_path(tree_info, flow_scaling_factor, dt)

Path of the simulation report in the `reports` folder of the graph (created if needed). As in
[`simulation_path`](@ref), the flow scaling factor is part of the file name only if it differs
from 1.0.
"""
function simulation_report_path(tree_info, flow_scaling_factor, dt)
    flow_part = flow_scaling_factor == 1.0 ? "" : "_$(flow_scaling_factor)Q"
    REPORTS_DIR = mkpath(joinpath(tree_info.GRAPH_DIR, "reports"))
    return joinpath(REPORTS_DIR, "simulation_report$(flow_part)_$(dt)_dt.html")
end

"""
    collect_tree_entry(tree_info, tree, prefix, flow_scaling_factor, dt, center, n_frames;
                       marginal, terminals) -> NamedTuple or nothing

Data of one tree for the report, from `graphs/<tree>.arrow` and `simulations/<prefix><tree>…arrow`:
`id`, `file`, `kind` (`"inflow"` / `"outflow"`), `times` (all stored time points), `marginal`
(see [`collect_marginal`](@ref), only if `marginal` and the tree is an inflow tree) and `term`
(see [`collect_terminal_edges`](@ref), only if `terminals`). `nothing` if the simulation file does
not exist or its species do not match the graph (with a warning).
"""
function collect_tree_entry(tree_info, tree, prefix, flow_scaling_factor, dt, center, n_frames;
                            marginal::Bool, terminals::Bool)
    SIMULATION_PATH = simulation_path(tree_info, prefix * tree, flow_scaling_factor, dt, "arrow")
    isfile(SIMULATION_PATH) || return nothing
    file = basename(SIMULATION_PATH)
    graph_df = load_arrow(joinpath(tree_info.GRAPH_DIR, "graphs", "$(tree).arrow"))
    simulations_df = load_arrow(SIMULATION_PATH)
    is_inflow = graph_df.is_inflow[1]
    times = _parse_times(simulations_df)
    row_by_species = Dict(s => k for (k, s) in enumerate(simulations_df.species_ids))

    m = marginal && is_inflow ? collect_marginal(graph_df, simulations_df, row_by_species, times, flow_scaling_factor) : nothing
    term = terminals ? collect_terminal_edges(graph_df, simulations_df, row_by_species, times, center, n_frames) : nothing
    if (marginal && is_inflow && isnothing(m)) || (terminals && isnothing(term))
        @warn "Skipping $(file): species of graphs/$(tree).arrow are missing in it " *
              "(simulated with another version of the graph?)"
        return nothing
    end
    if !isnothing(m) && m.mismatch
        @warn "$(file): the simulation used Q_root = $(_format_number(m.Q_sim)) L/min, the graph has " *
              "$(_format_number(m.Q_root)) L/min (simulated with another version of the graph or intervention?)"
    end
    return (; id = tree, file, kind = is_inflow ? "inflow" : "outflow", times, marginal = m, term)
end

"""
    collect_marginal(graph_df, simulations_df, row_by_species, times, flow_scaling_factor) -> NamedTuple or nothing

Marginal element of an inflow tree: `stored` (its concentration in the simulation file),
`expected` (`f_intervention(t) / Q_root` of the current graph), `Q_root` (flow of the root edge ×
`flow_scaling_factor`), `Q_sim` (the root flow the simulation used: median of
`f_intervention(t) / stored` over the time points with `stored > 0`) and `mismatch`
(`Q_sim` and `Q_root` differ by more than 0.1 %). `nothing` if the species is missing.
"""
function collect_marginal(graph_df, simulations_df, row_by_species, times, flow_scaling_factor)
    k_marginal = findfirst(==(groups.marginal), graph_df.ODE_groups)
    row = get(row_by_species, graph_df.species_ids[k_marginal], 0)
    row == 0 && return nothing
    Q_root = sum(graph_df.pressure_flows_L_per_min[graph_df.successors[k_marginal]]) * flow_scaling_factor
    stored = [column[row] for column in eachcol(simulations_df)[2:end]]
    f = f_intervention.(times)
    ratios = sort([fk / s for (fk, s) in zip(f, stored) if s > 0 && fk > 0])
    Q_sim = _compute_quantile(ratios, 0.5)
    mismatch = isfinite(Q_sim) && abs(Q_sim / Q_root - 1) > 1e-3
    return (; stored, expected = f ./ Q_root, Q_root, Q_sim, mismatch)
end

"""
    collect_terminal_edges(graph_df, simulations_df, row_by_species, times, center, n_frames) -> NamedTuple or nothing

Terminal edges `(n, n)` of one tree: node ids `nodes`, coordinates of node `n` (`x`, `y`, `z`),
distance `dist` from `center` (`nothing`: mean of the terminal nodes), and the summary of their
values (see [`summarize_values`](@ref)). `nothing` if a species is missing in `simulations_df`.
"""
function collect_terminal_edges(graph_df, simulations_df, row_by_species, times, center, n_frames)
    k_terminal = findall(==(groups.terminal), graph_df.ODE_groups)
    rows = [get(row_by_species, s, 0) for s in graph_df.species_ids[k_terminal]]
    any(==(0), rows) && return nothing
    coordinates_by_node = Dict(id => c for (id, c) in zip(graph_df.nodes_ids, graph_df.nodes_coordinates)
                               if !ismissing(id))
    nodes = [first(e) for e in graph_df.all_edges[k_terminal]]
    xyz = [coordinates_by_node[n] for n in nodes]
    c = isnothing(center) ? [sum(p[k] for p in xyz) / length(xyz) for k in 1:3] : center
    dist = [sqrt(sum(abs2, p .- c)) for p in xyz]
    return (; nodes, x = getindex.(xyz, 1), y = getindex.(xyz, 2), z = getindex.(xyz, 3), dist,
            summarize_values(_read_rows(simulations_df, rows), times, n_frames)...)
end

"""
    collect_terminal_part(simulations_df, n_frames) -> (times, term)

Terminal species `T_k` of the coupled simulation (rows of the `T` file whose species id starts
with `T_`; the other rows are copies of the inflow species), without coordinates: `times` and
`term` with the names `nodes` and the summary of their values (see [`summarize_values`](@ref)).
"""
function collect_terminal_part(simulations_df, n_frames)
    times = _parse_times(simulations_df)
    rows = findall(s -> startswith(s, "T_"), simulations_df.species_ids)
    term = (; nodes = simulations_df.species_ids[rows],
            summarize_values(_read_rows(simulations_df, rows), times, n_frames)...)
    return times, term
end

"""
    summarize_values(values, times, n_frames) -> NamedTuple

Summary of `values` (species × stored time point) for the report:
- `bands`: min, 5 %, median, 95 %, max and mean over the species at every stored time point;
- `frame_times` / `frames`: the values of all species at `n_frames` time points (see
  [`select_frames`](@ref));
- `lo` / `hi`: overall range, `floor`: smallest positive value (bottom of the log color scale;
  values ≤ 0 get its color), `1e-12` if there is none.
"""
function summarize_values(values, times, n_frames)
    bands = (min = Float64[], p05 = Float64[], median = Float64[], p95 = Float64[], max = Float64[], mean = Float64[])
    for j in axes(values, 2)
        s = sort(filter(isfinite, view(values, :, j)))
        for (band, q) in ((bands.min, 0.0), (bands.p05, 0.05), (bands.median, 0.5), (bands.p95, 0.95), (bands.max, 1.0))
            push!(band, _compute_quantile(s, q))
        end
        push!(bands.mean, isempty(s) ? NaN : sum(s) / length(s))
    end
    frame_idxs = select_frames(times, n_frames)
    finite_values = filter(isfinite, values)
    lo, hi = isempty(finite_values) ? (0.0, 1.0) : extrema(finite_values)
    smallest_positive = minimum(filter(>(0), finite_values); init = Inf)
    return (; bands, frame_times = times[frame_idxs], frames = [values[:, j] for j in frame_idxs], lo, hi,
            floor = isfinite(smallest_positive) ? smallest_positive : 1e-12)
end

"""
    select_frames(times, n_frames) -> Vector{Int}

Indices of at most `n_frames` stored time points, as evenly spaced in time as possible: for
`n_frames` equally spaced target times the closest stored time point (duplicates removed). The
first and the last stored time point are always included.
"""
function select_frames(times, n_frames)
    length(times) <= n_frames && return collect(eachindex(times))
    targets = range(first(times), last(times); length = n_frames)
    return unique([argmin(abs.(times .- t)) for t in targets])
end

# stored time points: columns t_<time> of a simulation table
_parse_times(simulations_df) = parse.(Float64, chopprefix.(names(simulations_df)[2:end], "t_"))

# values of the rows `rows` of a simulation table: row × stored time point
function _read_rows(simulations_df, rows)
    time_columns = eachcol(simulations_df)[2:end]
    values = Matrix{Float64}(undef, length(rows), length(time_columns))
    for (j, column) in enumerate(time_columns)
        values[:, j] .= column[rows]
    end
    return values
end

# q-quantile of the sorted vector s, linear interpolation between neighbouring values
function _compute_quantile(s, q)
    isempty(s) && return NaN
    h = 1 + (length(s) - 1) * q
    k = floor(Int, h)
    return k >= length(s) ? s[end] : s[k] + (h - k) * (s[k + 1] - s[k])
end

# cumulative trapezoidal integral of y over t, starting at 0
function _compute_cumulative_integral(t, y)
    out = zeros(length(t))
    for k in 2:length(t)
        out[k] = out[k - 1] + (t[k] - t[k - 1]) * (y[k] + y[k - 1]) / 2
    end
    return out
end

# mesh surface for a Plotly mesh3d trace: vertex coordinates and 0-based triangle indices
function _mesh_to_js(mesh)
    surface = compute_mesh_triangles(mesh)
    p, tri = surface.points, surface.triangles
    return "{x: $(_to_js(getindex.(p, 1))), y: $(_to_js(getindex.(p, 2))), z: $(_to_js(getindex.(p, 3))), " *
           "i: $(_to_js(getindex.(tri, 1) .- 1)), j: $(_to_js(getindex.(tri, 2) .- 1)), k: $(_to_js(getindex.(tri, 3) .- 1))}"
end

function _run_to_js(run)
    entries = map(run.trees) do e
        m = e.marginal
        marginal = isnothing(m) ? "null" :
            "{stored: $(_to_js(m.stored)), expected: $(_to_js(m.expected)), Q_root: $(_to_js(m.Q_root)), " *
            "Q_sim: $(_to_js(m.Q_sim)), mismatch: $(_to_js(m.mismatch))}"
        """
        {id: $(_to_js(e.id)), file: $(_to_js(e.file)), kind: $(_to_js(e.kind)), times: $(_to_js(e.times)),
         marginal: $(marginal), term: $(isnothing(e.term) ? "null" : _term_to_js(e.term))}"""
    end
    return "{key: $(_to_js(run.key)), label: $(_to_js(run.label)), trees: [$(join(entries, ",\n"))]}"
end

function _term_to_js(t)
    b = t.bands
    xyz = hasproperty(t, :x) ?
        "x: $(_to_js(t.x)), y: $(_to_js(t.y)), z: $(_to_js(t.z)), dist: $(_to_js(t.dist))," : ""
    return """
        {nodes: $(_to_js(t.nodes)), $(xyz)
         bands: {min: $(_to_js(b.min)), p05: $(_to_js(b.p05)), median: $(_to_js(b.median)), p95: $(_to_js(b.p95)),
                 max: $(_to_js(b.max)), mean: $(_to_js(b.mean))},
         frame_times: $(_to_js(t.frame_times)), frames: $(_to_js(t.frames)), lo: $(_to_js(t.lo)), hi: $(_to_js(t.hi)),
         floor: $(_to_js(t.floor))}"""
end

# number formatting for the text of the page
_format_number(x) = isfinite(x) ? string(round(x; sigdigits = 6)) : "–"

# Julia value -> JavaScript literal (NaN / Inf / missing -> null); floats with 6 significant
# digits to keep the page small (duplicate of _convert_to_js in the pressure report)
_to_js(::Missing) = "null"
_to_js(::Nothing) = "null"
_to_js(x::Bool) = string(x)
_to_js(x::Integer) = string(x)
_to_js(x::Real) = isfinite(x) ? string(round(Float64(x); sigdigits = 6)) : "null"
_to_js(x::AbstractString) = "\"" * escape_string(x) * "\""
_to_js(t::Tuple) = _to_js(collect(t))
_to_js(v::AbstractVector) = "[" * join((_to_js(x) for x in v), ",") * "]"

# (duplicate of the pressure report CSS, plus the controls and the warning)
const _SIMULATION_REPORT_CSS = """
:root { --bg: #ffffff; --fg: #1d1d1f; --muted: #6e6e73; --card: #f5f5f7; --line: #d2d2d7;
        --warn-bg: #fff4e5; --warn-fg: #8a4b00; }
@media (prefers-color-scheme: dark) {
  :root { --bg: #161617; --fg: #f5f5f7; --muted: #a1a1a6; --card: #222224; --line: #3a3a3c;
          --warn-bg: #3a2a12; --warn-fg: #ffb74d; }
}
body { background: var(--bg); color: var(--fg); font: 14px/1.45 system-ui, sans-serif;
       margin: 0 auto; padding: 16px; max-width: 1400px; }
h1 { font-size: 22px; margin: 4px 0 6px; }
h2 { font-size: 15px; margin: 0 0 6px; }
.note { color: var(--muted); margin: 0 0 14px; }
.note.small { font-size: 12px; margin: 0 0 6px; }
.warning { display: none; background: var(--warn-bg); color: var(--warn-fg); border-radius: 10px;
           padding: 10px 14px; margin: 0 0 12px; font-weight: 500; }
.grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(420px, 1fr)); gap: 12px; }
.card { background: var(--card); border-radius: 10px; padding: 12px; min-width: 0; }
.plot3d { height: 460px; } .plot { height: 320px; }
h2.section { margin-top: 26px; }
.controls { display: flex; flex-wrap: wrap; align-items: center; gap: 10px; margin: 0 0 12px; }
.controls .note { margin: 0; }
.controls input[type=range] { flex: 1; min-width: 200px; }
.controls .time { font-variant-numeric: tabular-nums; min-width: 110px; }
select, button { font: inherit; color: var(--fg); background: var(--card); border: 1px solid var(--line);
                 border-radius: 6px; padding: 3px 10px; }
button { cursor: pointer; min-width: 44px; }
@media (max-width: 480px) { .grid { grid-template-columns: 1fr; } }
"""

const _SIMULATION_REPORT_JS = raw"""
const dark = window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches;
const fg = dark ? '#f5f5f7' : '#1d1d1f', grid = dark ? '#3a3a3c' : '#d2d2d7';
const base = {paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)', font: {color: fg},
              margin: {l: 60, r: 20, t: 10, b: 45}};
const axis = t => ({title: {text: t}, gridcolor: grid, zerolinecolor: grid});
const cfg = {responsive: true, displaylogo: false};
const fmt = v => v === null ? '–' : Number(v).toPrecision(4);
const palette = ['#1f77b4', '#e8710a', '#2ca02c', '#7b3fe4', '#d62728'];
const legendTop = {orientation: 'h', y: 1.14};
const conc = 'concentration, mmol/L';
const finite = v => v.filter(x => x !== null && isFinite(x));

// buttons that switch the y axis between linear and log scale
const yScaleButtons = {type: 'buttons', direction: 'right', x: 1, xanchor: 'right', y: 1.0, yanchor: 'bottom',
  showactive: true, active: 0, bgcolor: 'rgba(0,0,0,0)', font: {color: fg, size: 11},
  buttons: [{label: 'linear', method: 'relayout', args: [{'yaxis.type': 'linear'}]},
            {label: 'log', method: 'relayout', args: [{'yaxis.type': 'log'}]}]};

// mean and median of v as vertical dashed lines with labels (histograms)
function statLines(v) {
  const s = finite(v).sort((a, b) => a - b), n = s.length;
  if (!n) return {shapes: [], annotations: []};
  const mean = s.reduce((a, b) => a + b, 0) / n, median = n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2;
  const lines = [['mean', mean, '#d62728', 'dash'], ['median', median, '#2ca02c', 'dot']];
  return {
    shapes: lines.map(([, val, color, dash]) =>
      ({type: 'line', xref: 'x', yref: 'paper', x0: val, x1: val, y0: 0, y1: 1, line: {color, dash, width: 2}})),
    annotations: lines.map(([name, val, color], k) =>
      ({xref: 'x', yref: 'paper', x: val, y: 1 - 0.1 * k, xanchor: 'left', yanchor: 'top', showarrow: false,
        text: ' ' + name + ' ' + fmt(val), font: {color, size: 11}}))
  };
}

// colorbar ticks of a log10 scale between lo and hi: 1, 2, 5 × 10^e (only decades if there are
// many), evenly spaced values if the range is narrower than that; labels in mmol/L
function logTicks(lo, hi) {
  let vals = [];
  for (let e = Math.floor(lo); e <= Math.ceil(hi); e++)
    for (const m of [1, 2, 5]) { const v = e + Math.log10(m); if (v >= lo - 1e-9 && v <= hi + 1e-9) vals.push(v); }
  if (vals.length > 10) vals = vals.filter(v => Math.abs(v - Math.round(v)) < 1e-9);
  if (vals.length < 3) vals = Array.from({length: 5}, (_, k) => lo + (hi - lo) * k / 4);
  return {vals, text: vals.map(v => String(Number((10 ** v).toPrecision(2))))};
}

// === intervention: rate and cumulative dose (second axis), stop time marked
Plotly.newPlot('intervention', [
  {type: 'scatter', mode: 'lines', x: D.intervention.t, y: D.intervention.f, name: 'rate f(t), mmol/min',
   line: {color: palette[0], width: 2}},
  {type: 'scatter', mode: 'lines', x: D.intervention.t, y: D.intervention.dose, name: 'cumulative dose, mmol',
   yaxis: 'y2', line: {color: palette[1], width: 2, dash: 'dash'}}
], {...base, margin: {...base.margin, r: 60}, xaxis: axis('time, min'), yaxis: axis('rate, mmol/min'),
    yaxis2: {...axis('dose, mmol'), overlaying: 'y', side: 'right', showgrid: false}, legend: legendTop,
    shapes: [{type: 'line', xref: 'x', yref: 'paper', x0: D.intervention.stop_time, x1: D.intervention.stop_time,
              y0: 0, y1: 1, line: {color: grid, dash: 'dot', width: 2}}],
    annotations: [{xref: 'x', yref: 'paper', x: D.intervention.stop_time, y: 1, xanchor: 'left', yanchor: 'top',
                   showarrow: false, text: ' stop time', font: {color: fg, size: 11}}]}, cfg);

// === one run (coupled / independent): marginal check and one block per tree / terminal part
const runSelect = document.getElementById('run');
D.runs.forEach((r, k) => runSelect.add(new Option(r.label, k)));
runSelect.onchange = () => showRun(+runSelect.value);
let timers = [];

function showRun(k) {
  const run = D.runs[k];
  document.getElementById('run_files').textContent = 'files: ' + run.trees.map(e => e.file).join(', ');

  // marginal elements: file vs current graph, root flows, warning if they differ
  const inflow = run.trees.filter(e => e.marginal);
  const bad = inflow.filter(e => e.marginal.mismatch);
  const warning = document.getElementById('warning');
  warning.style.display = bad.length ? 'block' : 'none';
  warning.innerHTML = bad.length ? '⚠ The simulation does not match the current graph / intervention: ' +
    bad.map(e => e.id + ': Q<sub>root</sub> ' + fmt(e.marginal.Q_sim) + ' L/min in the simulation, ' +
      fmt(e.marginal.Q_root) + ' L/min in the graph').join('; ') + '. Re-run the simulation.' : '';
  document.getElementById('marginal_note').innerHTML = inflow.map(e => '<b>' + e.id + '</b>: Q<sub>root</sub> ' +
    fmt(e.marginal.Q_sim) + ' L/min in the simulation, ' + fmt(e.marginal.Q_root) + ' L/min in the graph' +
    (e.marginal.mismatch ? ' — <b>differ</b>' : ' — ok')).join('<br>');
  const traces = [];
  inflow.forEach((e, m) => {
    const color = palette[m % palette.length];
    traces.push({type: 'scatter', mode: 'lines', x: e.times, y: e.marginal.expected, line: {color, width: 2},
                 name: e.id + ': f(t) / Q_root of the current graph'});
    traces.push({type: 'scatter', mode: 'markers', x: e.times, y: e.marginal.stored, marker: {color, size: 4},
                 name: e.id + ': from the simulation file'});
  });
  Plotly.react('marginal', traces, {...base, xaxis: axis('time, min'), yaxis: axis(conc), legend: legendTop,
                                     updatemenus: [yScaleButtons]}, cfg);

  timers.forEach(clearInterval); timers = [];
  const box = document.getElementById('trees');
  box.querySelectorAll('.js-plotly-plot').forEach(div => Plotly.purge(div));
  box.innerHTML = '';
  run.trees.filter(e => e.term).forEach((e, m) => showBlock(box, e, k + '_' + m));
}

// block of one tree (terminal edges, with the mesh) or of the terminal part T (no coordinates)
function showBlock(box, e, uid) {
  const d = e.term, hasXYZ = !!d.x, n = d.nodes.length, nF = d.frame_times.length;
  const what = hasXYZ ? 'terminal edges' : 'terminal species';
  const sec = document.createElement('section');
  sec.innerHTML = `
    <h2 class="section">${e.kind === 'terminal' ? 'Terminal part (T)' : 'Tree ' + e.id + ' (' + e.kind + '), terminal edges'}</h2>
    <p class="note">${hasXYZ ? n + ' terminal edges (n, n), placed at their node n' :
      n + ' terminal species T_k (rows T_… of the file, no coordinates)'}; ${e.times.length} stored time points,
    the slider shows ${nF} of them. File <code>${e.file}</code>.</p>
    <div class="grid">
      <div class="card" style="grid-column: 1 / -1"><h2>Concentration over time (all ${what})</h2>
        <p class="note small">At every stored time point: light band = from the smallest to the largest value
        of all ${what} (min … max), dark band = 5th … 95th percentile (90 % of the ${what} lie in it),
        line = median, dashed = mean.</p>
        <div id="band_${uid}" class="plot"></div></div>
    </div>
    <div class="controls" style="margin-top: 12px">
      <button id="play_${uid}">▶</button>
      <input type="range" id="slider_${uid}" min="0" max="${nF - 1}" step="1">
      <span class="time" id="time_${uid}"></span>
      <label><input type="checkbox" id="rescale_${uid}"> rescale per time point</label>
      ${hasXYZ ? `<label><input type="checkbox" id="log_${uid}"> log color scale (3D)</label>` : ''}
    </div>
    <div class="grid">
      ${hasXYZ ? `<div class="card"><h2>Terminal edges in the mesh</h2><div id="mesh_${uid}" class="plot3d"></div></div>` : ''}
      <div class="card"><h2>Distribution of the ${what}</h2><div id="hist_${uid}" class="plot"></div>
        ${hasXYZ ? `<h2 style="margin-top: 10px">Concentration vs. distance from the center</h2>
        <div id="dist_${uid}" class="plot"></div>` : ''}</div>
    </div>`;
  box.appendChild(sec);
  const el = id => document.getElementById(id + '_' + uid);

  // over time: nested bands, median and mean
  const band = (lo, hi, name, color) => [
    {type: 'scatter', mode: 'lines', x: e.times, y: lo, line: {width: 0}, hoverinfo: 'skip', showlegend: false},
    {type: 'scatter', mode: 'lines', x: e.times, y: hi, line: {width: 0}, fill: 'tonexty', fillcolor: color, name}];
  Plotly.newPlot(el('band'), [
    ...band(d.bands.min, d.bands.max, 'min … max of all ' + what, 'rgba(31,119,180,0.15)'),
    ...band(d.bands.p05, d.bands.p95, '5 … 95 % of the ' + what, 'rgba(31,119,180,0.35)'),
    {type: 'scatter', mode: 'lines', x: e.times, y: d.bands.median, name: 'median', line: {color: palette[0], width: 2}},
    {type: 'scatter', mode: 'lines', x: e.times, y: d.bands.mean, name: 'mean', line: {color: '#d62728', width: 2, dash: 'dash'}}
  ], {...base, xaxis: axis('time, min'), yaxis: axis(conc), legend: legendTop, updatemenus: [yScaleButtons],
      shapes: [{type: 'line', xref: 'x', yref: 'paper', x0: d.frame_times[0], x1: d.frame_times[0], y0: 0, y1: 1,
                line: {color: fg, dash: 'dot', width: 1}}]}, cfg);

  // 3D: mesh surface (transparent) and the terminal edges
  const u = D.unit;
  let iPoints = -1;
  if (hasXYZ) {
    const traces3d = [];
    if (D.mesh) traces3d.push({type: 'mesh3d', ...D.mesh, color: dark ? '#8e8e93' : '#a1a1a6', opacity: 0.12,
                               hoverinfo: 'skip', showscale: false, flatshading: true});
    traces3d.push({type: 'scatter3d', mode: 'markers', x: d.x, y: d.y, z: d.z,
      marker: {size: n > 2000 ? 2 : n > 200 ? 3 : 5, color: d.frames[0], colorscale: 'Viridis', cmin: d.lo, cmax: d.hi,
               colorbar: {title: {text: 'mmol/L'}}},
      hoverinfo: 'text', showlegend: false});
    iPoints = traces3d.length - 1;
    Plotly.newPlot(el('mesh'), traces3d, {...base, margin: {l: 0, r: 0, t: 0, b: 0},
      scene: {xaxis: axis('x, ' + u), yaxis: axis('y, ' + u), zaxis: axis('z, ' + u), aspectmode: 'data'}}, cfg);
  }

  const label = hasXYZ ? d.nodes.map(m => 'node ' + m) : d.nodes;
  function show(f) {
    const v = d.frames[f], tf = d.frame_times[f], rescale = el('rescale').checked, vf = finite(v);
    const lo = rescale && vf.length ? Math.min(...vf) : d.lo, hi = rescale && vf.length ? Math.max(...vf) : d.hi;
    el('time').textContent = 't = ' + fmt(tf) + ' min';
    if (hasXYZ) {
      // colors: c (linear) or log10 c, values <= 0 raised to the smallest positive value d.floor
      const log = el('log').checked;
      const toColor = c => c === null ? null : (log ? Math.log10(Math.max(c, d.floor)) : c);
      let cmin = toColor(lo), cmax = toColor(hi);
      if (!(cmax > cmin)) cmax = cmin + 1e-12;
      const ticks = log ? logTicks(cmin, cmax) : null;
      Plotly.restyle(el('mesh'), {'marker.color': [v.map(toColor)], 'marker.cmin': [cmin], 'marker.cmax': [cmax],
        'marker.colorbar.tickmode': [log ? 'array' : 'auto'],
        'marker.colorbar.tickvals': [log ? ticks.vals : null], 'marker.colorbar.ticktext': [log ? ticks.text : null],
        'marker.colorbar.title.text': [log ? 'mmol/L (log)' : 'mmol/L'],
        text: [v.map((c, k) => label[k] + '<br>c = ' + fmt(c) + ' mmol/L')]}, [iPoints]);
      Plotly.react(el('dist'), [{type: 'scatter', mode: 'markers', x: d.dist, y: v, text: label,
        hovertemplate: '%{text}<br>distance %{x:.4g} ' + u + '<br>c %{y:.4g} mmol/L<extra></extra>',
        marker: {size: n > 2000 ? 3 : 6, color: palette[0], opacity: n > 2000 ? 0.5 : 0.9}}],
        {...base, xaxis: axis('distance from center, ' + u),
         yaxis: {...axis(conc), range: [lo - 0.05 * (hi - lo || 1), hi + 0.05 * (hi - lo || 1)]}}, cfg);
    }
    const span = hi > lo ? hi - lo : 1;
    Plotly.react(el('hist'), [{type: 'histogram', x: v, marker: {color: palette[0]},
      xbins: {start: lo, end: hi + span * 1e-9, size: span / 40}}],
      {...base, xaxis: {...axis(conc), range: [lo - 0.02 * span, hi + 0.02 * span]}, yaxis: axis('count'),
       ...statLines(v)}, cfg);
    Plotly.relayout(el('band'), {'shapes[0].x0': tf, 'shapes[0].x1': tf});
  }

  // start at the time point with the highest median concentration
  const medians = d.frames.map(v => { const s = finite(v).sort((a, b) => a - b);
    return s.length ? s[Math.floor(s.length / 2)] : -Infinity; });
  const start = medians.indexOf(Math.max(...medians));
  const slider = el('slider');
  slider.value = start;
  slider.oninput = () => show(+slider.value);
  el('rescale').onchange = () => show(+slider.value);
  if (hasXYZ) el('log').onchange = () => show(+slider.value);
  let timer = null;
  el('play').onclick = () => {
    if (timer) { clearInterval(timer); timer = null; el('play').textContent = '▶'; return; }
    if (+slider.value >= nF - 1) slider.value = 0;
    el('play').textContent = '⏸';
    timer = setInterval(() => {
      if (+slider.value >= nF - 1) { clearInterval(timer); timer = null; el('play').textContent = '▶'; return; }
      slider.value = +slider.value + 1; show(+slider.value);
    }, 200);
    timers.push(timer);
  };
  show(start);
}

showRun(0);
"""
