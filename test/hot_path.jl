################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   test/hot_path.jl                                                           #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - redispatch and rolling horizon cut                                  #
################################################################################

# A build resolves a component at a network index for every node, edge and unit
# it touches, tens of thousands of times. Before v0.12.2 each call boxed every
# field of the component, 1,248 to 2,176 bytes, which no test of an answer could
# see. Counting bytes does.

"bytes allocated by `f(args...)`: the least of five calls, made after one that compiles it"
function allocated(f, args...)
    f(args...)

    return minimum(@allocated(f(args...)) for _ in 1:5)
end

@testset "hot path" begin

    @testset "resolving a component allocates nothing where it holds no network data" begin
        data = quiet(() -> parse_file(case("case14")))
        mn   = set_dimension(data, Dimension(:time => 3, :contingency => 2))
        net  = network(mn)
        dim  = dimension(mn)

        for c in (net.node[first(ids(net, Node))],
                  net.edge[first(ids(net, Branch))],
                  net.unit[first(ids(net, Generator))])
            @test allocated(has_nw_data, c) == 0
            @test allocated(nw_component, dim, c, 1) == 0
        end
    end

end
