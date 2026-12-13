module Plotting

using Makie, LaTeXStrings, MathTeXEngine, ForwardDiff, Jems.DualSupport, Jems.Constants

_plot_primal(x) = x
_plot_primal(x::ForwardDiff.Dual) = _plot_primal(ForwardDiff.value(x))

include("Theming.jl")
include("Plotter.jl")
include("HRPlot.jl")
include("TRhoProfile.jl")
include("KippenLine.jl")
include("Abundances.jl")
include("HistoryPlot.jl")
include("ProfilePlot.jl")

end  # end module Plotting
