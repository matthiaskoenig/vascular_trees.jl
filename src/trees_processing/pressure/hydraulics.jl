"""
    compute_hydraulic_conductance(d, l) -> Float64

Poiseuille conductance `π d⁴ / (128 μ l)` of a vessel with diameter `d` and length `l` (mm), with
the blood viscosity μ = `BLOOD_VISCOSITY_PA_S` (Pa·s): mm⁴ / (Pa·s · mm) → mm³ / (Pa·s).
"""
function compute_hydraulic_conductance(d, l)
    return π * d^4 / (128 * BLOOD_VISCOSITY_PA_S * l)
end
