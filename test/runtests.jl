################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/runtests.jl                                                           #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - redispatch and rolling horizon cut                                  #
# v0.4.0 - storage, renewable, flexible load, dc link and switch cut           #
# v0.4.0 - linearized formulation cut                                          #
# v0.4.0 - unused formulation tags and stepped taps cut                        #
# v0.4.0 - harmonic data tests                                                 #
# v0.4.0 - hosting capacity tests                                              #
# v0.4.0 - polynomial chaos tests                                              #
# v0.4.0 - stochastic hosting capacity tests                                   #
# v0.4.0 - robust hosting capacity tests                                       #
################################################################################

using Test
using Logging
using Markdown
using TOML

using Clarabel
using Ipopt
using JuMP
import PowerModels   # `using` would export `parse_file`, `ids`, ... over this package's own

using HarmonicPowerModels

const _HPM = HarmonicPowerModels

const OPTIMIZER = JuMP.optimizer_with_attributes(Ipopt.Optimizer,
                                                 "print_level" => 0,
                                                 "tol"         => 1e-9,
                                                 "sb"          => "yes")

"a conic solver, for the reduced stochastic hosting capacity"
const CONIC = JuMP.optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)

"the path of a Matpower case in the test data"
case(name::String) = joinpath(@__DIR__, "data", "matpower", "$name.m")

"run `f` with warnings suppressed, the bus type corrections are expected here"
quiet(f) = Logging.with_logger(f, Logging.NullLogger())

"the rating of edge `ed` at its terminal `k`, whether it has one rating or one per terminal"
rating_at(ed, k::Int) = ed.s_max isa AbstractVector ? ed.s_max[k] : ed.s_max

include("networks.jl")

@testset "HarmonicPowerModels" begin
    include("dimension.jl")
    include("matpower.jl")
    include("network.jl")
    include("window.jl")
    include("hierarchy.jl")
    include("dispatch.jl")
    include("lf.jl")
    include("opf.jl")
    include("powermodels.jl")
    include("transformer.jl")
    include("arc_controls.jl")
    include("islands.jl")
    include("price.jl")
    include("multinetwork.jl")
    include("hot_path.jl")
    include("validation.jl")
    include("registers.jl")
    include("string_names.jl")
    include("multiterminal.jl")
    include("solution_tables.jl")
    include("thread_safety.jl")
    include("nomenclature.jl")
    include("harmonic_data.jl")
    include("hpf.jl")
    include("hopf.jl")
    include("excitation.jl")
    include("hhc.jl")
    include("pce.jl")
    include("shhc.jl")
    include("rhhc.jl")
end
