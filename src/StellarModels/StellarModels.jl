module StellarModels

export AbstractModel, AbstractModelProperties, OneZone, OneZoneProperties, StellarModel, StellarModelProperties

using Jems.Constants, Jems.Chem, Jems.EOS, Jems.Opacity, Jems.NuclearNetworks

abstract type AbstractModel end
abstract type AbstractModelProperties end

include("Extras.jl")
include("Options.jl")
include("ModelProperties.jl")
include("SolverData.jl")
include("StellarModel.jl")
include("OneZone.jl")
include("EvaluateModelProperties.jl")
include("IO.jl")
include("PolytropeInitialCondition.jl")
include("AdiabaticInitialCondition.jl")
include("Remesher.jl")
include("Timesteps.jl")
include("Termination.jl")

end  # module StellarModels
