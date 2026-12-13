################################################################################
# HarmonicPowerModels.jl — IEEE 30-bus system with one harmonic ground         #
#                                                                              #
# single_ground!(case) turns data/30bus_network_shhc.m, where every generator #
# bus is a reference bus, into a case where bus 1 is the only reference and   #
# the only ideal harmonic ground:                                              #
#   • bus 1 becomes a clean bus (type 4): the slack at the fundamental, held   #
#     at its set point, and an ideal ground at the harmonics;                  #
#   • the other generator buses become PV buses (type 2), so they reach        #
#     ground at the harmonics through their subtransient impedance only, a     #
#     shunt r''·√h + j x''·h from gen_sc, set to the values of the IEEE 30-bus #
#     data-file header (GEN_ZPP).                                              #
#                                                                              #
# Paper results: examples/shhc at tag v0.3.0. There the subtransient           #
# impedances were branches from each generator bus to bus 1 at the harmonics, #
# and bus 1 an ideal harmonic ground, which is the same network as a shunt to #
# ground at each generator bus.                                                #
################################################################################
# Author: Tom Van Acker                                                        #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - an edit of the case: a clean bus 1 and gen_sc shunts instead of     #
#          branches added to the harmonic networks                             #
################################################################################

"the subtransient impedance (r'', x'') [pu] of the generator at each bus, IEEE 30-bus data-file header"
const GEN_ZPP = Dict(1 => (0.0025, 0.05), 2 => (0.0025, 0.05), 5 => (0.025, 0.5),
                     8 => (0.025, 0.5), 11 => (0.025, 0.5), 13 => (0.025, 0.5))

"""
    single_ground!(case; ground = 1, gen_z = GEN_ZPP)

Make bus `ground` the only reference and ideal harmonic ground of `case`, a
clean bus, and every other generator bus a PV bus that reaches ground at the
harmonics through the subtransient impedance `gen_z[bus]` of its generator.
"""
function single_ground!(case; ground = 1, gen_z = GEN_ZPP)
    gens = Set(Int(g["bus"]) for g in case["gen"])
    for b in case["bus"]
        i = Int(b["bus_i"])
        i == ground ? (b["type"] = 4) : (i in gens && (b["type"] = 2))
    end
    case["bus_harmonics"][findfirst(b -> Int(b["bus_i"]) == ground, case["bus"])]["standard"] = "Clean Bus"
    case["gen_sc"] = [Dict{String,Any}("rsc" => gen_z[Int(g["bus"])][1], "xsc" => gen_z[Int(g["bus"])][2])
                      for g in case["gen"]]
    return case
end
