################################################################################
# HarmonicPowerModels.jl                                                       #
# Extension package of PowerModels.jl for Steady-State Power System            #
# Optimization with Power Harmonics.                                           #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker, Hakan Ergun                                          #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
# v0.2.1 - reviewed TVA                                                        #
################################################################################

"""
    hhc_limit_active(data, limit::String)
    hhc_limit_active(pm, limit::String)

Return whether the cross-harmonic `limit` is built in a harmonic hosting
capacity model. `limit` is one of

- `"voltage_rms"`: the root-mean-square bus voltage limit,
- `"voltage_thd"`: the total harmonic voltage distortion limit,
- `"current_rms"`: the root-mean-square current limit of the edges, i.e.,
  branches and transformers,
- `"unit_current_rms"`: the root-mean-square current limit of the harmonic
  units, `load["c_rating"]`,
- `"gen_current_rms"`: the root-mean-square current limit of the generators,
  `gen["c_rating"]`.

The limits are set in `hdata["hhc_limits"]`, e.g.,
`hdata["hhc_limits"] = Dict("voltage_rms" => false, "voltage_thd" => false,
"current_rms" => false)` keeps only the individual harmonic voltage limits,
i.e., instance (i) of the dHHC paper. A limit that is switched off is not
built at all, rather than relaxed with a large value, which keeps the model
small and well scaled. The voltage and edge current limits are on by default,
the unit and generator current limits are off by default.

In every formulation the unit and generator limits bound the root-mean-square
current over the fundamental and all harmonics by the rating. Formulations
that do not model the fundamental (`dHHC_SOC`, `sHHC_QCQP`, `sHHC_SOC` and the
robust program) subtract the fundamental current of the harmonic power flow
from the rating, as for the other root-mean-square limits.
"""
hhc_limit_active(data::Dict, limit::String) =
    get(get(data, "hhc_limits", Dict{String,Any}()), limit,
        get(_HHC_LIMIT_DEFAULTS, limit, true))
hhc_limit_active(pm::_PMs.AbstractPowerModel, limit::String) =
    hhc_limit_active(pm.data, limit)

"Default of each switchable limit of `hhc_limit_active`."
const _HHC_LIMIT_DEFAULTS = Dict("voltage_rms" => true, "voltage_thd" => true,
                                 "current_rms" => true, "unit_current_rms" => false,
                                 "gen_current_rms" => false)

""
function solve_hhc(hdata, model_type::Type, optimizer; kwargs...)
    # without the fundamental power flow no angle offsets are computed, so the
    # harmonic angles stay in the network frame (the deprecated "global"
    # reference); the local reference needs solve_hhc(..., hhc_optimizer, hpf_optimizer)
    get(hdata, "angle_reference", "local") == "local" &&
        @warn "solve_hhc without an hpf_optimizer cannot apply the local angle " *
              "reference (it needs the fundamental bus voltage angles); harmonic " *
              "angles are taken in the network frame." maxlog=1

    # update hdata for chosen fairness principle
    update_hdata_with_fairness_principle_data!(hdata, model_type, optimizer) 

    # solve non-linear harmonic hosting capacity problem
    return _PMs.solve_model(hdata, model_type, optimizer, build_hhc; 
                                ref_extensions=[ref_add_filter!,
                                                ref_add_xfmr!], 
                                solution_processors=[ _HPM.sol_data_model!], 
                                multinetwork=true, kwargs...)
end
""
function solve_hhc(hdata, model_type::Type, hhc_optimizer, hpf_optimizer; kwargs...)
    # solve fundamental harmonic power flow problem and update hdata
    update_hdata_with_fundamental_hpf_results!(hdata, model_type, hpf_optimizer)

    # update hdata for chosen fairness principle
    update_hdata_with_fairness_principle_data!(hdata, dHHC_SOC, hhc_optimizer) 

    # solve second order cone harmonic hosting capacity problem
    return _PMs.solve_model(hdata, model_type, hhc_optimizer, build_hhc; 
                                ref_extensions=[ref_add_filter!,
                                                ref_add_xfmr!], 
                                solution_processors=[ _HPM.sol_data_model!], 
                                multinetwork=true, kwargs...)
end

""
function build_hhc(pm::dHHC_NLP)
    # variables 
    for n in _PMs.nw_ids(pm)
        ## fairness variable
        if n ≠ fundamental(pm)
            variable_fairness_principle(pm, nw=n, bounded=true)
        end 

        ## voltage variables 
        variable_bus_voltage(pm, nw=n, bounded=true)
        variable_xfmr_voltage(pm, nw=n, bounded=true)

        ## edge current variables
        variable_branch_current(pm, nw=n, bounded=true)
        variable_xfmr_current(pm, nw=n, bounded=true)

        ## unit current variables
        variable_filter_current(pm, nw=n, bounded=false)
        # the generator current is bounded by its rating at the fundamental
        # only: at a harmonic it is the subtransient shunt current, which the
        # optional root-mean-square limit bounds ("gen_current_rms")
        variable_gen_current(pm, nw=n, bounded=(n == fundamental(pm)))
        variable_load_current(pm, nw=n, bounded=true)
    end

    # objective 
    objective_maximum_hosting_capacity(pm)

    # constraints 
    ## overall or fundamental constraints
    ### node 
    for i in ids(pm, :bus)
        hhc_limit_active(pm, "voltage_rms") && constraint_voltage_rms_limit(pm, i)
        hhc_limit_active(pm, "voltage_thd") && constraint_voltage_thd_limit(pm, i)
    end
    ### branch
    for b in ids(pm, :branch)
        hhc_limit_active(pm, "current_rms") && constraint_current_rms_limit(pm, b)
    end
    ### generator
    for g in ids(pm, :gen)
        hhc_limit_active(pm, "gen_current_rms") && constraint_gen_current_rms_limit(pm, g)

        _PMs.constraint_gen_active_bounds(pm, g, nw=fundamental(pm))
        _PMs.constraint_gen_reactive_bounds(pm, g, nw=fundamental(pm))
        constraint_gen_pv_setpoint(pm, g, nw=fundamental(pm))
    end
    ### xfmr
    for x in ids(pm, :xfmr)
        hhc_limit_active(pm, "current_rms") && constraint_xfmr_current_rms_limit(pm, x)
    end
    ### harmonic unit
    for l in ids(pm, :load)
        hhc_limit_active(pm, "unit_current_rms") && constraint_load_current_rms_limit(pm, l)
    end

    ## harmonic constraints
    for n in _PMs.nw_ids(pm)
        ### fairness principle
        if n ≠ fundamental(pm)
            constraint_fairness_principle(pm, nw=n)
        end

        ### reference / clean buses — the fundamental slack fixes a voltage; at
        ### the harmonics only clean buses are forced to V=0 (ideal ground), all
        ### other buses are grounded through the generator subtransient impedance
        ### and the line/bus shunts.
        if n == fundamental(pm)
            for i in _PMs.ids(pm, :ref_buses, nw=n)
                constraint_voltage_ref_bus(pm, i, nw=n)
            end
        else
            for i in _PMs.ids(pm, :bus, nw=n)
                constraint_voltage_clean_bus(pm, i, nw=n)
            end
        end

        ### node
        for i in _PMs.ids(pm, :bus, nw=n)
            constraint_current_balance(pm, i, nw=n)
            constraint_voltage_ihd_limit(pm, i, nw=n)
        end

        ### branch
        for b in _PMs.ids(pm, :branch, nw=n)
            _PMs.constraint_current_from(pm, b, nw=n)
            _PMs.constraint_current_to(pm, b, nw=n)

            _PMs.constraint_voltage_drop(pm, b, nw=n)
        end

        ### generator — harmonic subtransient-impedance shunt to ground
        for g in _PMs.ids(pm, :gen, nw=n)
            constraint_gen_current(pm, g, nw=n)
        end

        ### harmonic load
        for l in _PMs.ids(pm, :load, nw=n)
            constraint_load_current(pm, l, nw = n)
        end

        ### xfmr
        for x in _PMs.ids(pm, :xfmr, nw=n)
            constraint_xfmr_core_magnetization(pm, x, nw=n)
            constraint_xfmr_core_voltage_drop(pm, x, nw=n)
            constraint_xfmr_core_voltage_phase_shift(pm, x, nw=n)
            constraint_xfmr_core_current_balance(pm, x, nw=n)
            
            constraint_xfmr_winding_config(pm, x, nw=n)
            constraint_xfmr_winding_current_balance(pm, x, nw=n)
        end
    end
end

""
function build_hhc(pm::dHHC_SOC)
    # add SOCtoNonConvexQuadBridge
    JuMP.add_bridge(pm.model, _MOI.Bridges.Constraint.SOCtoNonConvexQuadBridge)

    # variables 
    for n in _PMs.nw_ids(pm) if n ≠ fundamental(pm)
        ## fairness variable 
        if n ≠ fundamental(pm)
            variable_fairness_principle(pm, nw=n, bounded=true)
        end 

        ## voltage variables 
        variable_bus_voltage(pm, nw=n, bounded = true)
        variable_xfmr_voltage(pm, nw=n, bounded = true)

        ## edge current variables
        variable_branch_current(pm, nw=n, bounded = true)
        variable_xfmr_current(pm, nw=n, bounded = true)

        ## node current variables
        variable_filter_current(pm, nw=n, bounded = true)
        variable_load_current(pm, nw=n, bounded = true)
        # harmonic generator current: the subtransient shunt current, bounded
        # only by the optional root-mean-square limit ("gen_current_rms")
        variable_gen_current(pm, nw=n, bounded = false)
    end end

    # objective 
    objective_maximum_hosting_capacity(pm)

    # constraints
    ## overall constraints (cross-harmonic RMS / THD voltage and RMS current)
    ### node
    for i in ids(pm, :bus)
        hhc_limit_active(pm, "voltage_rms") && constraint_voltage_rms_limit(pm, i)
        hhc_limit_active(pm, "voltage_thd") && constraint_voltage_thd_limit(pm, i)
    end
    ### branch
    for b in ids(pm, :branch)
        hhc_limit_active(pm, "current_rms") && constraint_current_rms_limit(pm, b)
    end
    ### generator
    for g in ids(pm, :gen)
        hhc_limit_active(pm, "gen_current_rms") && constraint_gen_current_rms_limit(pm, g)
    end
    ### xfmr
    for x in ids(pm, :xfmr)
        # constraint_xfmr_current_rms_limit(pm, x)
    end
    ### harmonic unit
    for l in ids(pm, :load)
        hhc_limit_active(pm, "unit_current_rms") && constraint_load_current_rms_limit(pm, l)
    end

    ## harmonic constraints
    for n in _PMs.nw_ids(pm) if n ≠ fundamental(pm)
        ### fairness principle
        constraint_fairness_principle(pm, nw=n)

        ### clean buses — only clean buses are forced to V=0 at the harmonics
        ### (ideal ground); all other buses are grounded through the generator
        ### subtransient impedance and the line/bus shunts.
        for i in _PMs.ids(pm, :bus, nw=n)
            constraint_voltage_clean_bus(pm, i, nw=n)
        end

        ### node
        for i in _PMs.ids(pm, :bus, nw=n)
            constraint_current_balance(pm, i, nw=n)
            constraint_voltage_ihd_limit(pm, i, nw=n)
        end

        ### branch
        for b in _PMs.ids(pm, :branch, nw=n)
            _PMs.constraint_current_from(pm, b, nw=n)
            _PMs.constraint_current_to(pm, b, nw=n)

            _PMs.constraint_voltage_drop(pm, b, nw=n)
        end

        ### generator — harmonic subtransient-impedance shunt to ground
        for g in _PMs.ids(pm, :gen, nw=n)
            constraint_gen_current(pm, g, nw=n)
        end

        ### xfmr
        for x in _PMs.ids(pm, :xfmr, nw=n)
            constraint_xfmr_core_magnetization(pm, x, nw=n)
            constraint_xfmr_core_voltage_drop(pm, x, nw=n)
            constraint_xfmr_core_voltage_phase_shift(pm, x, nw=n)
            constraint_xfmr_core_current_balance(pm, x, nw=n)
            
            constraint_xfmr_winding_config(pm, x, nw=n)
            constraint_xfmr_winding_current_balance(pm, x, nw=n)
        end

        ### harmonic unit
        for l in _PMs.ids(pm, :load, nw=n)
            constraint_load_current(pm, l, nw = n)
        end
    end end
end