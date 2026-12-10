# Grow the vascular trees with SyntheticVascularTrees.jl (local copy in the repo root).
# Trees are saved to results/julia_vessel_trees/<problem>/<problem>_<Nterminals>/julia/,
# the input folder of build_arrow_graphs.jl (an existing julia/ folder is overwritten).
# cd ~/git/liver_vascularisation/vascular_trees.jl
# julia scripts/grow_cco.jl
# The script activates the SyntheticVascularTrees.jl environment: in a REPL, run
# `Pkg.activate(".")` (repo root) afterwards before the other scripts.

import Pkg
const SVT_DIR = normpath(joinpath(@__DIR__, "..", "SyntheticVascularTrees.jl"))
Pkg.activate(SVT_DIR)
using SyntheticVascularTrees
import Random.seed!

const VOLUMES_DIR = joinpath(SVT_DIR, "Examples", "Volumes")
const RESULTS_DIR = normpath(joinpath(@__DIR__, "..", "results", "julia_vessel_trees"))

problem = "Liver"

if problem == "Rectangle"
    tree_definitions = ['A']
elseif problem == "Rectangle_duo"
    tree_definitions = ['A', 'V']
elseif problem == "Rectangle_trio"
    tree_definitions = ['A', 'P', 'V']
elseif problem == "Rectangle_quad"
    tree_definitions = ['A', 'P', 'V', 'B']
elseif problem == "Cube_quad"
    tree_definitions = ['A', 'P', 'V', 'B']
elseif problem == "Cube_quad_hole"
    tree_definitions = ['A', 'P', 'V', 'B']
elseif problem == "Liver"
    tree_definitions = ['A', 'P', 'V', 'B']
end

# Define problem
for Nterminals in [10, 1000000] #100, 1000, 10000,

    # Construct tree
    V, ptterm = load_problem(problem, Nterminals; sample_type="random", volumes_dir=VOLUMES_DIR)
    grow_cco!.(V, ptterm)

    # Postprocessing: results/julia_vessel_trees/<problem>/<problem>_<Nterminals>/julia/
    results_dir = joinpath(RESULTS_DIR, problem)
    saveFolder = string(problem, "_", Nterminals)
    for i ∈ eachindex(V)
        write_vtk(V[i], saveFolder, string(tree_definitions[i]); results_dir=results_dir)
        write_graph(V[i], saveFolder, string(tree_definitions[i]); results_dir=results_dir)
    end
end
