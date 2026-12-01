################################################################################
# HarmonicPowerModels.jl                                                       #
# Extension package of PowerModels.jl for Steady-State Power System            #
# Optimization with Power Harmonics.                                           #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker, Frederik Geth, Hakan Ergun                           #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
# v0.2.1 - reviewed TVA                                                        #
################################################################################

module HarmonicPowerModels

    # using pkgs 
    using ProgressMeter

    # import pkgs
    import ForwardDiff
    import JuMP
    import MathOptInterface

    import PowerModels
    import InfrastructureModels

    import SignalDecomposition
    import Interpolations
    import Distributions
    import Random
    import Statistics
    import LinearAlgebra
    import SparseArrays

    # import function to overwrite
    import InfrastructureModels: replicate

    # pkg constants 
    const _HPM = HarmonicPowerModels

    const _MOI = MathOptInterface

    const _PMs = PowerModels
    const _IMs = InfrastructureModels
    
    const _SPA = SparseArrays

    const _SDC = SignalDecomposition
    const _INT = Interpolations

    # const 
    const freq = 50.0

    # funct
    fundamental(pm) = 1
    sorted_nw_ids(pm) = sort(collect(_PMs.nw_ids(pm)))

    # paths
    const BASE_DIR = dirname(@__DIR__)

    # include
    include("core/base.jl")
    include("core/pce_basis.jl")    # unified PolyChaos-based PCE workspace
    include("core/exact_moments.jl") # exact moments of squared harmonic magnitudes
    include("core/types.jl")
    include("core/constraint_template.jl")
    include("core/data.jl")
    include("core/zero_sequence.jl")
    include("core/variable.jl")

    include("form/iv.jl")
    include("form/iv_pce.jl")

    include("prob/hopf.jl")
    include("prob/hpf.jl")
    include("prob/hhc.jl")
    include("prob/shhc.jl")

    include("robust/threads.jl")
    include("robust/network_model.jl")
    include("robust/fast_eval.jl")
    include("robust/sampling.jl")
    include("robust/oracle.jl")
    include("robust/cutting_set.jl")

    include("util/imp.jl")
    include("util/init.jl")
    include("util/ref.jl")
    include("util/sol.jl")
    include("util/xfmr_magn.jl")
    include("util/harmonic_admittance.jl")
    include("core/lp_reduction.jl")

    # export
    export BASE_DIR
    export dHHC_NLP, dHHC_SOC
    export sHHC_QCQP, sHHC_SOC

    export replicate, merge_bus_couplers!
    export solve_hpf, solve_hopf, solve_hhc, solve_shhc
    export update_hdata_with_pce_data!, update_hdata_with_angle_offsets!

    export calculate_pos_seq_harmonic_impedance
    export build_harmonic_Ybus, harmonic_transfer_impedance, bus_voltage_limits
    export reduced_harmonic_impedance, constructive_worst_case_angles, recentre_angle_ranges
    export empirical_lambdas, solve_shhc_calibrated
    export shhc_moments, shhc_master, add_shhc_constraints!
    export ShhcConstraint, shhc_constraints, add_shhc_constraint!, constraint_value, normalized_violation
    export ParameterBox, latent, nominal_point
    export AbstractNetworkModel, ScaledBranchModel, ExactPiModel, uncertain_branches, branch_data
    export networks_at, hdata_at, harmonic_network, harmonic_sequence, admittance_at, moments_at
    export Resonance, reduced_admittance, modal_scan, locate_resonance, resonance_sensitivity
    export Seed, resonance_seeds, background_points
    export ParameterDictionary, build_dictionary, dictionary_violations, add_point!, add_points!
    export OracleResult, pessimize!, max_violation
    export solve_rhhc, posterior_check
    export NetworkCache, ConstraintEvaluator, fast_admittance, fast_violation, fast_violation_gradient
    export compute_C_coefficients, compute_alpha, compute_C_scalar
    export lp_solution, compare_shared_vs_independent
    
end
