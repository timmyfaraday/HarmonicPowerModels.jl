################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/NetworkModelBuilder.jl                                                 #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
# v0.4.0 - redispatch and rolling horizon cut                                  #
# v0.4.0 - storage, renewable, flexible load, dc link and switch cut           #
# v0.4.0 - linearized formulation cut                                          #
# v0.4.0 - tables, arrow and dashboard input and output cut                    #
# v0.4.0 - unused formulation tags and stepped taps cut                        #
# v0.4.0 - harmonic types, limits and the harmonic data of a case              #
# v0.4.0 - the fundamental point and the hosting capacity                      #
# v0.4.0 - polynomial chaos, moments and chance bounds                         #
# v0.4.0 - the stochastic hosting capacity                                     #
# v0.4.0 - its reduction on the responses of the limits                        #
# v0.4.0 - the robust hosting capacity                                         #
################################################################################

module HarmonicPowerModels

    # import pkgs
    import Distributions
    import JuMP
    import LinearAlgebra
    import MathOptInterface as MOI
    import PolyChaos
    import Random
    import SparseArrays
    import Printf

    # pkg constants
    const _HPM = HarmonicPowerModels

    # paths
    const BASE_DIR = dirname(@__DIR__)

    # include — core
    include("core/types.jl")
    include("core/dimension.jl")
    include("core/network.jl")
    include("core/model.jl")
    include("core/rebuild.jl")
    include("core/window.jl")
    include("core/harmonic.jl")
    include("core/fundamental.jl")
    include("core/limit.jl")

    # include — polynomial chaos
    include("pce/basis.jl")
    include("pce/moments.jl")
    include("pce/chance.jl")

    "`include` every `.jl` file under `src/<dir>`, the file named like its own directory first"
    function _include_dir(dir::AbstractString)
        root = joinpath(@__DIR__, dir)
        for (path, subdirs, files) in walkdir(root)
            # a file added here changes no file the compiled package already tracks
            include_dependency(path)
            sort!(subdirs)
            jl      = sort!(filter(f -> endswith(f, ".jl"), files))
            self    = basename(path) * ".jl"
            ordered = self in jl ? [self; filter(!=(self), jl)] : jl
            for f in ordered
                include(joinpath(path, f))
            end
        end
        return nothing
    end

    # include — components, following the (I, E, U) hierarchy; each directory
    # is walked rather than listed, so a new component type needs no edit here
    _include_dir("comp/node")
    _include_dir("comp/edge")
    _include_dir("comp/unit")

    # include — core, depending on the components
    include("core/island.jl")
    include("core/objective.jl")
    include("core/solution.jl")

    # include — polynomial chaos, depending on the components
    include("pce/uncertainty.jl")

    # include — problems
    include("prob/lf.jl")
    include("prob/opf.jl")
    include("prob/hpf.jl")
    include("prob/hopf.jl")
    include("prob/hhc.jl")
    include("prob/shhc.jl")
    include("prob/response.jl")
    include("prob/reduction.jl")

    # include — input and output
    include("io/common.jl")
    include("io/matpower.jl")
    include("io/case.jl")
    include("io/line_model.jl")
    include("io/harmonic_data.jl")

    # include — robust hosting capacity, depending on the line models
    include("robust/box.jl")
    include("robust/evaluator.jl")
    include("robust/dictionary.jl")
    include("robust/cutting_set.jl")

    # export — paths
    export BASE_DIR

    # export — problem types
    export AbstractProblemType, AbstractPowerFlowProblem, AbstractDispatchProblem
    export LoadFlowProblem, OptimalPowerFlowProblem

    # export — formulation types
    export AbstractFormulationType, AbstractACFormulation, AbstractCurrentFormulation
    export IVRFormulation

    # export — network index
    export Dimension, add_dimension
    export dim_names, has_dim, dim_length, dim_position, dim_prop, dim_meta, coordinates
    export nw_ids, similar_id, similar_ids, first_id, last_id, is_first_id, is_last_id
    export prev_id, next_id, prev_ids, next_ids
    export period_id, period_ids, is_first_period_id, is_last_period_id, period_count

    # export — network dependent data
    export NetworkVector, NetworkQuantity
    export nw_value, nw_values, nw_vector, nw_component
    export is_nw_varying, has_nw_data, all_nw

    # export — extended graph
    export AbstractComponent, AbstractNode, AbstractEdge, AbstractUnit
    export Arc, Topology, Network, NetworkData
    export set_dimension, replicate
    export network, dimension, s_base_mva, topology, topologies, switchable, nw_id_default
    export nodes, edges, units, arcs, node, edge, unit
    export node_arcs, node_units, edge_arcs, ids, islands
    export component_id, status, is_active, terminals, nterminals, connects
    export edge_id, terminal_id, node_id

    # export — model
    export constrain!, variable!, variables!, variable_container!, bound!
    export registered_constraints
    export NetworkModel, problem_type, formulation_type
    export instantiate_model, build_model!, update_model!, optimize_model!, solve_model
    export check_islands, register_model!, implemented_models

    # export — objective
    export objective, objective_generation_cost, network_weight, default_weight
    export network_cost, minimize_network_cost, dispatch_cost

    # export — solution
    export build_solution, nw_solution, print_summary, solution, solution_tables

    # export — windows over a dimension
    export window, window_indices
    export same_topology, same_structure, structure_gates, structure_varies

    # export — problems
    export solve_lf, solve_opf

    # export — input and output
    export parse_file, parse_matpower, component_types

end
