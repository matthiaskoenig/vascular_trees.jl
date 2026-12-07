"""
    GraphUtils

Conventions of the tree tables shared by the whole package. Edges follow the blood in both tree
types (outflow trees are reversed), so the node at either end of an edge depends on whether
the tree is an inflow or an outflow tree:
- [`get_root_node`](@ref): root of a tree (real node of its marginal edge);
- [`get_terminal_node`](@ref): leaf node of a preterminal edge.
"""
module GraphUtils

    export get_root_node,
        get_terminal_node

    using ..Definitions: ODE_groups

    # ODE group codes, defined in definitions.jl
    const groups = ODE_groups()

    """
        get_root_node(edges, edge_groups, is_inflow) -> Int

    Root of a tree: the real node of its marginal edge (`edge_groups == groups.marginal`).
    Edges follow the blood in both tree types (outflow trees are reversed), so the marginal edge is
    `(0, root)` in an inflow tree (blood enters) and `(root, 0)` in an outflow tree (blood leaves).
    """
    function get_root_node(edges, edge_groups, is_inflow::Bool)
        marginal_edge = edges[findfirst(==(groups.marginal), edge_groups)]
        return is_inflow ? marginal_edge[2] : marginal_edge[1]
    end

    """
        get_terminal_node(preterminal_edge, is_inflow) -> Int

    Terminal (leaf) node of a preterminal edge. Edges follow the blood in both tree types, so the
    leaf is the target in an inflow tree (blood flows towards the leaf, e.g. edge `(3, 6)` → 6)
    and the source in an outflow tree (blood flows away from it).
    """
    get_terminal_node(preterminal_edge, is_inflow::Bool) = is_inflow ? preterminal_edge[2] : preterminal_edge[1]
end
