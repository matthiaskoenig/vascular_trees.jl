module VascularTrees

    using Reexport # only for common modules, to avoid reexporting everything from the submodules
    using DataFrames

    include("common/paths.jl");            @reexport using .Paths
    include("common/units.jl");            @reexport using .Units
    include("common/structures/definitions.jl");      @reexport using .Definitions
    include("common/utils/graph_utils.jl");      @reexport using .GraphUtils
    include("common/mesh.jl");             @reexport using .MeshUtils
    include("common/structures/liver_parameters.jl"); @reexport using .LiverParameters
    include("common/structures/options.jl");          @reexport using .Options
    include("common/utils/table_utils.jl");      @reexport using .TableUtils
    include("common/utils/log_utils.jl");        @reexport using .LogUtils
    include("common/provenance.jl");       @reexport using .Provenance

    # part that processes initial trees (.vtk files) and saves them in .arrow format
    include("trees_processing/trees_processing.jl")
    
    # part that runs simulations
    include("models/models.jl")

    include("simulation/setup/parameters.jl")
    include("simulation/results/benchmarking.jl")
    include("simulation/simulation.jl")

    # part that writes the simulation results as VTKHDF files (ParaView)
    include("visualization/visualization.jl")

end