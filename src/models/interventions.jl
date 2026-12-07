module Interventions

export f_intervention, intervention_info

const dose = 10.0 # [mmol/min]
const hill = 1.0
const stop_time = 7.0

function f_intervention(t)
    # return f_saturation(t)
    return f_soft_step(t)
end

"""
    intervention_info() -> NamedTuple

Active input function of [`f_intervention`](@ref) and its constants, for the run logs of the
simulations. Change `name` together with the function called in `f_intervention`.
"""
intervention_info() = (; name = "soft_step", dose_mmol_per_min = dose, hill = hill, stop_time_min = stop_time)

f_saturation(t) = dose * (t^hill / (0.1^hill + t^hill)) # amount per time = mmole / min
f_decline(t) = f_saturation(stop_time) * 0.1 / (0.1 + (t - stop_time))

function f_soft_step(t)

    if t < stop_time
        f = t -> f_saturation(t)
    elseif t >= stop_time
        f = t -> f_decline(t)
    end
    return f(t)
end

end
