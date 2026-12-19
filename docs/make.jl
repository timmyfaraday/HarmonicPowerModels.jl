using Documenter
using HarmonicPowerModels

makedocs(
    modules   = [HarmonicPowerModels],
    format    = Documenter.HTML(mathengine = Documenter.MathJax()),
    sitename  = "HarmonicPowerModels.jl",
    authors   = "Tom Van Acker",
    checkdocs = :exports,
    pages     = ["Home"     => "index.md",
                 "Data"     => "data.md",
                 "Problems" => ["Power flow"           => "power_flow.md",
                                "Hosting capacity"     => "hosting_capacity.md",
                                "Stochastic"           => "stochastic.md",
                                "Robust"               => "robust.md"],
                 "Extensions" => ["LineCableModels" => "linecablemodels.md"],
                 "Examples" => "examples.md",
                 "API"      => ["Data"       => "api/data.md",
                                "Components" => "api/components.md",
                                "Problems"   => "api/problems.md",
                                "Stochastic" => "api/stochastic.md",
                                "Robust"     => "api/robust.md",
                                "Internals"  => ["Data"       => "api/internals/data.md",
                                                "Components" => "api/internals/components.md",
                                                "Problems"   => "api/internals/problems.md",
                                                "Stochastic" => "api/internals/stochastic.md",
                                                "Robust"     => "api/internals/robust.md"]]]
)

deploydocs(
     repo = "github.com/timmyfaraday/HarmonicPowerModels.jl.git",
     devbranch = "main"
)
