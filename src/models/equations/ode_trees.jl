# vectors preallocation
const inflow_in = zeros(1)
const inflow_out = zeros(2)
const inflow_out_term = zeros(1)

const outflow_in = zeros(2)
const outflow_out = zeros(1)
const outflow_in_margin = zeros(1)
const outflow_out_margin = zeros(1)

"""
    dose_concentration(p::VascularTreeParameters, t) -> Float64

Value of the marginal element (`u[end]`) of an inflow tree at time `t`: `f_intervention` is an
infusion rate (amount/min), `u` holds concentrations, so the incoming blood has the concentration
rate / Q_root (Q_root: flow of the root edge, the successor of the marginal element).
"""
function dose_concentration(p::VascularTreeParameters, t)
    post_idx, post_off = p.successors_idx, p.successors_offset
    root_element = view(post_idx, post_off[end-1]:post_off[end]-1)
    return f_intervention(t) / sum(view(p.flow_values, root_element))
end

function jf_dxdt!(du::Vector, u::Vector, p::VascularTreeParameters, t::Float64)
    if p.is_inflow
        jf_inflow!(du, u, p, t)
    else
        jf_outflow!(du, u, p, t)
    end
end

"""
    jf_inflow!(du, u, p, t)

Pharmacokinetic ODE model of the drug transport along a vascular inflow tree (e.g. arterial
or portal) in the coupled simulation, see [`inflow_rhs!`](@ref). The terminal species are not
integrated here (`du = 0`): their values are set by synchronization with the terminal part.
They are needed only for the number of outflow ways of the preterminal species.
"""
jf_inflow!(du::Vector, u::Vector, p::VascularTreeParameters, t::Float64) =
    inflow_rhs!(du, u, p, t, false)

"""
    jf_ind_inflow!(du, u, p, t)

Pharmacokinetic ODE model of a single inflow tree simulated independently (without the
terminal part and the other trees), see [`inflow_rhs!`](@ref). The terminal species are
integrated: `dT/dt = (Q_pre * A_pre - Q_pre * T) / V_T`.
"""
jf_ind_inflow!(du::Vector, u::Vector, p::VascularTreeParameters, t::Float64) =
    inflow_rhs!(du, u, p, t, true)

"""
    inflow_rhs!(du, u, p, t, integrate_terminals)

Right-hand side of an inflow tree, shared by [`jf_inflow!`](@ref) (`integrate_terminals = false`,
terminal species constant) and [`jf_ind_inflow!`](@ref) (`integrate_terminals = true`, terminal
species integrated). The marginal element `u[end]` (dose) is set to `dose_concentration(p, t)`
and not integrated.
"""
function inflow_rhs!(du::Vector, u::Vector, p::VascularTreeParameters, t::Float64, integrate_terminals::Bool)
    flows = p.flow_values
    volumes = p.volume_values
    ODE_groups = p.ODE_groups

    pre_idx, pre_off = p.predecessors_idx, p.predecessors_offset
    post_idx, post_off = p.successors_idx, p.successors_offset

    u[end] = dose_concentration(p, t)
    @inbounds for (ke, group) in enumerate(ODE_groups)
        # retrieve information for element
        pre_element = view(pre_idx, pre_off[ke]:pre_off[ke+1]-1)
        post_element = view(post_idx, post_off[ke]:post_off[ke+1]-1)
        # marginal element (dose): set by dose_concentration, not integrated
        if group == 0
            du[ke] = 0
        # in -> inflow & inflow element not connected to terminal
        elseif group == 1
            # dA/dt = QA * A_pre / VA - Q_post * A / VA;
            # species before
            inflow_in .= flows[ke] .* view(u, pre_element)
            # species after
            inflow_out .= view(flows, post_element) .* u[ke]
            # full equation
            du[ke] = sum(inflow_in) - sum(inflow_out)
        # inflow element connected to terminal
        elseif group == 2
            # dA/dt = QA * A_pre / VA - QA * A / VA;
            # species before
            inflow_in .= flows[ke] .* view(u, pre_element)
            # full equation
            du[ke] = sum(inflow_in) - flows[ke] * u[ke] * length(post_element)
        # terminal element
        elseif group == 3
            if integrate_terminals
                # dT/dt = QA * A / VT - QA * T / VT (QA: flow of the preterminal element)
                # species before
                inflow_in .= view(flows, pre_element) .* view(u, pre_element)
                # species output
                inflow_out_term .= view(flows, pre_element) .* u[ke]
                # full equation
                du[ke] = sum(inflow_in) - sum(inflow_out_term)
            else
                # set by synchronization with the terminal part
                du[ke] = 0
            end
        end
    end
    du .= du ./ volumes
end

function jf_outflow!(du::Vector, u::Vector, p::VascularTreeParameters, t::Float64)
    """
    Function with pharmacokinetic ODE based model for the drug(s) transport along
        liver's vascular outflow tree (ex. venous or biliary).
    Actors (variables): species in vascular outflow and terminal species.

    Note: Change in terminal species in this function is equal to zero! However,
        in comparison to the jf_inflow! function, here we need them not for the
        calculation of the number of inflow or outflow ways. Here the right hand
        side of the equation for the preterminal species includes amount of the
        terminal species (includes elements from u vector that represent terminal
        species). Nevertheless, outflow file does not contain all elements for
        calculation of the rate change of terminal species, while this is a separate
        function and terminal and outflow parts are being synchronized using terminal
        elements from u vector. So, their rate of change must be a constant.
    """
    flows = p.flow_values
    volumes = p.volume_values
    ODE_groups = p.ODE_groups

    pre_idx, pre_off = p.predecessors_idx, p.predecessors_offset
    post_idx, post_off = p.successors_idx, p.successors_offset

    @inbounds for (ke, group) in enumerate(ODE_groups)
        # retrieve information for element
        pre_element = view(pre_idx, pre_off[ke]:pre_off[ke+1]-1)
        post_element = view(post_idx, post_off[ke]:post_off[ke+1]-1)
        # write equations
        # marginal (outflow) element
        if group == 0 #target_id == 0
            # dV/dt = QVpre * V_pre / VV - Q * V / VV;
            # species before
            outflow_in_margin .= view(flows, pre_element) .* view(u, pre_element)
            # output
            outflow_out_margin .= view(flows, pre_element) .* u[ke]
            # full equation
            du[ke] = sum(outflow_in_margin) - sum(outflow_out_margin)
        # outflow -> out & outflow element not connected to terminal
        elseif group == 1 #(!is_preterminal .&& !is_terminal .&& target_id != 0) 
            # dV/dt = QV_pre * V_pre / VV - Q * V / VV;
            # species before
            outflow_in .= view(flows, pre_element) .* view(u, pre_element)
            # full equation
            du[ke] = sum(outflow_in) - flows[ke] * u[ke] * length(post_element)
        # outflow element connected to terminal
        elseif group == 2 #(is_preterminal) 
            # dV/dt = QV * T / VV - QV * V / VV;
            outflow_out .= flows[ke] .* view(u, pre_element)
            # full equation
            du[ke] =
                sum(outflow_out) -
                flows[ke] * u[ke] * length(post_element)
        # terminal element
        elseif group == 3 #(is_terminal) 
            du[ke] = 0
        end
    end
    du .= du ./ volumes
end