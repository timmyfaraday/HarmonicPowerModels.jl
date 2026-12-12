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
################################################################################

using Test
using Logging
using Markdown

using Ipopt
using JuMP
import HiGHS         # `using` would export names of its own into every test file
import Juniper       # the same, and the solver of a nonconvex mixed-integer program
import PowerModels   # `using` would export `parse_file`, `ids`, ... over this package's own

using HarmonicPowerModels

const _HPM = HarmonicPowerModels

const OPTIMIZER = JuMP.optimizer_with_attributes(Ipopt.Optimizer,
                                                 "print_level" => 0,
                                                 "tol"         => 1e-9,
                                                 "sb"          => "yes")

"the path of a Matpower case in the test data"
case(name::String) = joinpath(@__DIR__, "data", "matpower", "$name.m")

"run `f` with warnings suppressed, the bus type corrections are expected here"
quiet(f) = Logging.with_logger(f, Logging.NullLogger())

"the rating of edge `ed` at its terminal `k`, whether it has one rating or one per terminal"
rating_at(ed, k::Int) = ed.s_max isa AbstractVector ? ed.s_max[k] : ed.s_max

"the `(family, id, key, nw)` of every control a model holds equal to its base case"
held_controls(nm) = Set((id..., nw) for ((nw, key, id), _) in registered_constraints(nm)
                                    if key === :cstr_rd_control)

@testset "HarmonicPowerModels" begin
    include("dimension.jl")
    include("matpower.jl")
    include("network.jl")
    include("hierarchy.jl")
    include("dispatch.jl")
    include("lf.jl")
    include("opf.jl")
    include("lpf.jl")
    include("powermodels.jl")
    include("rd.jl")
    include("transformer.jl")
    include("arc_controls.jl")
    include("dc_link.jl")
    include("switch.jl")
    include("islands.jl")
    include("renewable.jl")
    include("curtailable_load.jl")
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
end
