################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Harmonic power flow of the two-bus example of: Harmonic Optimal Power Flow   #
# with Transformer Excitation, F. Geth and T. Van Acker, p. 7, § IV.A.         #
#                                                                              #
# The four blocks of Table II, bus, load, generator and line, are printed and  #
# go to output/tab_2.csv. Every value is that of the paper, but the total      #
# harmonic distortion at bus i, which is 0 here and 1.000 in the paper.        #
#                                                                              #
# Changes to the input data:                                                   #
# - The case has no zero-sequence data, so the positive-sequence line and      #
#   generator data stand in at the triplen harmonic, as in the paper, see      #
#   `zero_sequence_standins!` in examples/common.jl.                           #
# Bus type 4 is the clean bus: the fundamental reference that is an ideal      #
# source of zero voltage at every harmonic.                                    #
################################################################################
# Authors: Tom Van Acker, Frederik Geth                                        #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
# v0.4.0 - on the v0.4.0 data and solution layout, Table II in the layout of   #
#          the paper                                                           #
################################################################################

using HarmonicPowerModels
using Ipopt, Printf

include(joinpath(@__DIR__, "..", "common.jl"))

solver = HarmonicPowerModels.JuMP.optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)

# data: the harmonics 1 and 3
H    = [1, 3]
case = zero_sequence_standins!(read_case(joinpath(@__DIR__, "data", "two_bus_example_hpf.m")))
data = harmonic_data(case; harmonics = H)

# the harmonic power flow
result = solve_hpf(data, solver)
println("harmonic power flow: ", result["termination_status"])

# RESULTS ######################################################################
sol(h)  = nw_solution(result, only(n for (n, order) in orders(data) if order == h))
v(h, i) = phasor(sol(h)["node"]["$i"], "v")
name    = Dict(1 => "i", 2 => "j")                      # the buses as the paper names them

"the current and the power the units at bus `i` inject, at the order `h`"
current(h, i) = sum(phasor(s, "i_unit") for s in values(sol(h)["unit"]) if s["node"] == i)
power(h, i)   = v(h, i) * conj(current(h, i))

"a value as text, a complex one as the paper writes it"
text(x::AbstractString; digits = 3) = x
text(x::Real; digits = 3) = string(round(x; digits) + 0.0)
text(x::Complex; digits = 3) = text(real(x); digits) * (imag(x) < 0 ? " - " : " + ") * text(abs(imag(x)); digits) * "j"

"print one block of Table II and keep its rows for the file"
rows = Vector{Any}[]
function block(columns, entries)
    println("\n", join(rpad(c, 18) for c in columns))
    for entry in entries
        println(join(rpad(text(x), 18) for x in entry))
        append!(rows, [[columns[1], entry[1], entry[2], c, text(x; digits = 6)]
                       for (c, x) in zip(columns[3:end], entry[3:end])])
    end
end

println("\nTable II: results of the two-bus case [pu, °]")
rms(i) = sqrt(sum(abs2(v(h, i)) for h in H))
thd(i) = sqrt(sum(abs2(v(h, i)) for h in H if h != 1)) / abs(v(1, i))
block(["bus", "harmonic", "|U|", "∠U", "RMS", "THD"],
      [Any[name[i], "h = $h", abs(v(h, i)), abs(v(h, i)) < 1e-9 ? 0.0 : rad2deg(angle(v(h, i))),
           h == 1 ? rms(i) : "-", h == 1 ? thd(i) : "-"] for i in 1:2 for h in H])
block(["load", "harmonic", "P", "Q", "I", "|I|"],
      [Any["d", "h = $h", -real(power(h, 2)), -imag(power(h, 2)), -current(h, 2), abs(current(h, 2))] for h in H])
block(["gen.", "harmonic", "P", "Q", "I", "|I|"],
      [Any["g", "h = $h", real(power(h, 1)), imag(power(h, 1)), current(h, 1), abs(current(h, 1))] for h in H])
block(["line", "harmonic", "P", "Q", "I", "P_loss"],
      map(H) do h
          fr, to = sol(h)["edge"]["1"]["terminal"]["1"], sol(h)["edge"]["1"]["terminal"]["2"]
          Any["l", "h = $h", fr["p_term"], fr["q_term"], phasor(fr, "i_term"), fr["p_term"] + to["p_term"]]
      end)
write_csv(@__DIR__, "tab_2.csv", ["block", "element", "harmonic", "quantity", "value"], rows)
println("\ntable written to output/")
