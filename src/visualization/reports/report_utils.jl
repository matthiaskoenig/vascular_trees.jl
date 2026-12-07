#=
Helpers shared by the HTML reports (pressure_report.jl, simulation_report.jl): report paths,
number formatting and Julia → JavaScript literals.
=#

"""
    reports_dir(tree_info) -> String

`reports` folder of the graph (created if needed).
"""
reports_dir(tree_info) = mkpath(joinpath(tree_info.GRAPH_DIR, "reports"))

"""
    pressure_report_path(tree_info, vascular_tree) -> String

Path of the pressure report of `vascular_tree`: `<GRAPH_DIR>/reports/pressure_report_<tree>.html`.
"""
pressure_report_path(tree_info, vascular_tree) =
    joinpath(reports_dir(tree_info), "pressure_report_$(vascular_tree).html")

"""
    simulation_report_path(tree_info, flow_scaling_factor, dt) -> String

Path of the simulation report: `<GRAPH_DIR>/reports/simulation_report[_<f>Q]_<dt>_dt.html`. As in
[`simulation_path`](@ref), the flow scaling factor is part of the file name only if it differs
from 1.0.
"""
function simulation_report_path(tree_info, flow_scaling_factor, dt)
    flow_part = flow_scaling_factor == 1.0 ? "" : "_$(flow_scaling_factor)Q"
    return joinpath(reports_dir(tree_info), "simulation_report$(flow_part)_$(dt)_dt.html")
end

# number formatting for the text of the pages
_format_number(x) = isfinite(x) ? string(round(x; sigdigits = 6)) : "–"

# Julia value -> JavaScript literal (NaN / Inf / missing / nothing -> null); floats with 6
# significant digits, enough for the plots and tables and keeps the pages small
_to_js(::Missing) = "null"
_to_js(::Nothing) = "null"
_to_js(x::Bool) = string(x)
_to_js(x::Integer) = string(x)
_to_js(x::Real) = isfinite(x) ? string(round(Float64(x); sigdigits = 6)) : "null"
_to_js(x::AbstractString) = "\"" * escape_string(x) * "\""
_to_js(t::Tuple) = _to_js(collect(t))
_to_js(v::AbstractVector) = "[" * join((_to_js(x) for x in v), ",") * "]"
