using Documenter
using HarmonicPowerModels

# v0.4.0 is being rebuilt; the manual and the API pages, with checkdocs = :all,
# return in phase 7 of the rebuild
makedocs(
    modules  = [HarmonicPowerModels],
    format   = Documenter.HTML(mathengine = Documenter.MathJax()),
    sitename = "HarmonicPowerModels.jl",
    authors  = "Tom Van Acker",
    checkdocs = :none,
    pages    = ["Home" => "index.md"]
)

deploydocs(
     repo = "github.com/timmyfaraday/HarmonicPowerModels.jl.git"
)
