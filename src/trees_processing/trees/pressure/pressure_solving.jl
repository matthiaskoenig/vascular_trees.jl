function compute_hydraulic_conductance(d, l)
    # mm⁴ / (Pa·s * mm) -> mm³ / (Pa·s)
    μ = 3.71 * 10^-3 # Pa·s, dynamic viscosity of blood
    c = π * d^4 / (128 * μ * l)
    return c
end