################################################################################
# HarmonicPowerModels.jl                                                       #
# Extension package of PowerModels.jl for Steady-State Power System            #
# Optimization with Power Harmonics.                                           #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker, Frederik Geth                                        #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed by TVA                                                     #
# v0.2.1 - reviewed by TVA                                                     #
################################################################################

# ref bus
""
function constraint_voltage_ref_bus(pm::_PMs.AbstractPowerModel, i::Int; nw::Int=fundamental(pm))
    if nw == 1
        vref = 1.0
    else
        vref = 0.0
    end

    constraint_voltage_ref_bus(pm, nw, i, vref)
end

# clean bus — an ideal source: a fundamental reference (handled via ref_buses)
# that is additionally forced to V=0 at every harmonic (ideal harmonic ground).
""
function constraint_voltage_clean_bus(pm::_PMs.AbstractPowerModel, i::Int; nw::Int=fundamental(pm))
    if nw ≠ fundamental(pm) && get(_PMs.ref(pm, nw, :bus, i), "is_clean", false)
        constraint_voltage_ref_bus(pm, nw, i, 0.0)
    end
end

# bus
""
function constraint_voltage_rms_limit(pm::_PMs.AbstractPowerModel, i::Int)
    vminrms = _PMs.ref(pm, fundamental(pm), :bus, i, "vminrms")
    vmaxrms = _PMs.ref(pm, fundamental(pm), :bus, i, "vmaxrms")

    constraint_voltage_rms_limit(pm, i, vminrms, vmaxrms)
end
""
function constraint_voltage_rms_limit(pm::dHHC_SOC, i::Int)
    vmaxrms = _PMs.ref(pm, fundamental(pm), :bus, i, "vmaxrms")
    vmfund  = _PMs.ref(pm, fundamental(pm), :bus, i, "vm")

    constraint_voltage_rms_limit(pm, i, vmaxrms, vmfund)
end
""
function constraint_voltage_thd_limit(pm::_PMs.AbstractPowerModel, i::Int)
    thdmax = _PMs.ref(pm, fundamental(pm), :bus, i, "thdmax")
   
    constraint_voltage_thd_limit(pm, i, thdmax)
end
""
function constraint_voltage_thd_limit(pm::dHHC_SOC, i::Int)
    thdmax = _PMs.ref(pm, fundamental(pm), :bus, i, "thdmax")
    vmfund = _PMs.ref(pm, fundamental(pm), :bus, i, "vm")
   
    constraint_voltage_thd_limit(pm, i, thdmax, vmfund)
end
""
function constraint_voltage_ihd_limit(pm::_PMs.AbstractPowerModel, i::Int; nw::Int=fundamental(pm))
    if nw ≠ fundamental(pm)
        ihdmax = _PMs.ref(pm, nw, :bus, i, "ihdmax")

        constraint_voltage_ihd_limit(pm, nw, i, ihdmax)
    end
end
""
function constraint_voltage_ihd_limit(pm::dHHC_SOC, i::Int; nw::Int=fundamental(pm))
    if nw ≠ fundamental(pm)
        ihdmax = _PMs.ref(pm, nw, :bus, i, "ihdmax")
        vmfund = _PMs.ref(pm, fundamental(pm), :bus, i, "vm")

        constraint_voltage_ihd_limit(pm, nw, i, ihdmax, vmfund)
    end
end
""
function constraint_current_balance(pm::_PMs.AbstractPowerModel, i::Int; nw::Int=fundamental(pm))
    bus_arcs      = _PMs.ref(pm, nw, :bus_arcs, i)
    bus_arcs_xfmr = _PMs.ref(pm, nw, :bus_arcs_xfmr, i)

    bus_filters   = _PMs.ref(pm, nw, :bus_filters, i)
    bus_gens      = _PMs.ref(pm, nw, :bus_gens, i)
    bus_loads     = _PMs.ref(pm, nw, :bus_loads, i)
    bus_shunts    = _PMs.ref(pm, nw, :bus_shunts, i)

    bus_gs  = Dict(k => _PMs.ref(pm, nw, :shunt, k, "gs") for k in bus_shunts)
    bus_bs  = Dict(k => _PMs.ref(pm, nw, :shunt, k, "bs") for k in bus_shunts)

    constraint_current_balance(pm, nw, i,   bus_arcs, bus_arcs_xfmr, 
                                            bus_filters, bus_gens, bus_loads, 
                                            bus_gs, bus_bs)
end

# branch
"""
    constraint_branch(pm, b; nw)

Ohm's law and the terminal currents of branch `b`: PowerModels'
`constraint_current_from`, `constraint_current_to` and `constraint_voltage_drop`, unless the
zero-sequence view (`ref_add_zero_sequence!`) opens the branch (`zs_open`) or earths one of
its sides (`earth_fr`, `earth_to`), in which case `constraint_branch_zero_sequence` holds.
"""
function constraint_branch(pm::_PMs.AbstractPowerModel, b::Int; nw::Int=fundamental(pm))
    br = _PMs.ref(pm, nw, :branch, b)
    open     = get(br, "zs_open", false)  == true
    earth_fr = get(br, "earth_fr", false) == true
    earth_to = get(br, "earth_to", false) == true
    if !(open || earth_fr || earth_to)
        _PMs.constraint_current_from(pm, b, nw=nw)
        _PMs.constraint_current_to(pm, b, nw=nw)
        _PMs.constraint_voltage_drop(pm, b, nw=nw)
        return
    end

    f_bus, t_bus = br["f_bus"], br["t_bus"]
    f_idx, t_idx = (b, f_bus, t_bus), (b, t_bus, f_bus)
    tm = get(br, "tap", 1.0); tm == 0.0 && (tm = 1.0)
    sh = get(br, "shift", 0.0); tr, ti = tm * cos(sh), tm * sin(sh)

    constraint_branch_zero_sequence(pm, nw, b, f_bus, t_bus, f_idx, t_idx,
                                    br["br_r"], br["br_x"], tr, ti, tm,
                                    get(br, "g_fr", 0.0), get(br, "b_fr", 0.0),
                                    get(br, "g_to", 0.0), get(br, "b_to", 0.0),
                                    open, earth_fr, earth_to)
end

""
function constraint_current_rms_limit(pm::_PMs.AbstractPowerModel, b::Int)
    branch = _PMs.ref(pm, fundamental(pm), :branch, b)
    f_bus, t_bus = branch["f_bus"], branch["t_bus"]
    f_idx, t_idx = (b, f_bus, t_bus), (b, t_bus, f_bus)

    c_rating = branch["c_rating"]

    constraint_current_rms_limit(pm, f_idx, t_idx, c_rating)
end
""
function constraint_current_rms_limit(pm::dHHC_SOC, b::Int)
    branch = _PMs.ref(pm, fundamental(pm), :branch, b)
    f_bus, t_bus = branch["f_bus"], branch["t_bus"]
    f_idx, t_idx = (b, f_bus, t_bus), (b, t_bus, f_bus)

    c_rating = branch["c_rating"]
    cm_fund_fr = branch["cm_fr"]
    cm_fund_to = branch["cm_to"]

    constraint_current_rms_limit(pm, f_idx, t_idx, c_rating, cm_fund_fr, cm_fund_to)
end

# fairness principle
""
function constraint_fairness_principle(pm::_PMs.AbstractPowerModel; nw::Int=fundamental(pm))
    load_ids = sort(collect(_PMs.ids(pm, :load, nw=nw)))

    constraint_fairness_principle(pm, nw, load_ids)
end

# filter
""
function constraint_active_filter_current(pm::_PMs.AbstractPowerModel, f::Int)
    filter  = _PMs.ref(pm, fundamental(pm), :filter, f)
    bus     = filter["bus"]

    if filter["a/p"] == "a"
        constraint_active_filter_current(pm, f, bus)
    end
end

# gen
""
function constraint_gen_current(pm::_PMs.AbstractPowerModel, g::Int; nw::Int=fundamental(pm))
    gen     = _PMs.ref(pm, fundamental(pm), :gen, g)
    bus     = gen["gen_bus"]

    gen_nw  = _PMs.ref(pm, nw, :gen, g)
    inf     = get(gen_nw, "inf", 0)
    gsc     = get(gen_nw, "gsc", 0.0)   # Y_g(h) = gsc + j*bsc (subtransient adm.)
    bsc     = get(gen_nw, "bsc", 0.0)
    clean   = get(_PMs.ref(pm, nw, :bus, bus), "is_clean", false)

    # only the harmonic networks get the subtransient-impedance shunt; the
    # fundamental keeps free current injection (bounded by P/Q limits).  An
    # "infinite" generator (inf=1) or a generator on a clean bus is an ideal
    # source (its current stays free to absorb the harmonic mismatch) ⇒ no shunt.
    if iszero(inf) && !clean && nw ≠ fundamental(pm)
        constraint_gen_current(pm, nw, g, bus, gsc, bsc)
    end
end
# pv bus — a generator on a PV bus (bus_type 2) holds its fundamental voltage
# magnitude at vg and its active power at pg; the slack (bus_type 3) closes the
# power balance. Only enforced at the fundamental.
""
function constraint_gen_pv_setpoint(pm::_PMs.AbstractPowerModel, g::Int; nw::Int=fundamental(pm), active_bounds::Bool=true)
    nw == fundamental(pm) || return

    gen = _PMs.ref(pm, nw, :gen, g)
    bus = gen["gen_bus"]

    if _PMs.ref(pm, nw, :bus, bus)["bus_type"] == 2
        # with the generator bounds enforced, pmin == pmax already fixes the
        # active power; repeating it as an equality over-determines the model.
        pg = active_bounds && gen["pmin"] == gen["pmax"] ? nothing : gen["pg"]
        constraint_gen_pv_setpoint(pm, nw, g, bus, gen["vg"], pg)
    end
end
"""
    constraint_gen_current_rms_limit(pm, g)

Root-mean-square current limit of generator `g`, over the fundamental and all
harmonics, by its rating `gen["c_rating"]`. In `dHHC_SOC`, which does not model the
fundamental, the fundamental current `gen["cm"]` of the harmonic power flow is
subtracted from the rating. An ideal source (`inf = 1`) or a generator on a clean
bus is not a subtransient shunt at the harmonics and is not limited, as in the
stochastic models.
"""
function constraint_gen_current_rms_limit(pm::_PMs.AbstractPowerModel, g::Int)
    _gen_is_ideal_source(pm, g) && return
    gen = _PMs.ref(pm, fundamental(pm), :gen, g)

    c_rating = gen["c_rating"]

    constraint_gen_current_rms_limit(pm, g, c_rating)
end
""
function constraint_gen_current_rms_limit(pm::dHHC_SOC, g::Int)
    _gen_is_ideal_source(pm, g) && return
    gen = _PMs.ref(pm, fundamental(pm), :gen, g)
    
    cm_fund = gen["cm"]
    c_rating = gen["c_rating"]

    constraint_gen_current_rms_limit(pm, g, c_rating, cm_fund)
end

"Whether generator `g` is an ideal source at the harmonics: `inf = 1` or on a clean bus."
function _gen_is_ideal_source(pm::_PMs.AbstractPowerModel, g::Int)
    gen = _PMs.ref(pm, fundamental(pm), :gen, g)
    return !iszero(get(gen, "inf", 0)) ||
           get(_PMs.ref(pm, fundamental(pm), :bus, gen["gen_bus"]), "is_clean", false)
end

# load
"""
    constraint_load_current_rms_limit(pm, l)

Root-mean-square current limit of harmonic unit `l`, over the fundamental and all
harmonics, by its rating `load["c_rating"]`. In `dHHC_SOC`, which does not model the
fundamental, the fundamental current `load["cm"]` of the harmonic power flow is
subtracted from the rating.
"""
function constraint_load_current_rms_limit(pm::_PMs.AbstractPowerModel, l::Int)
    load = _PMs.ref(pm, fundamental(pm), :load, l)

    constraint_load_current_rms_limit(pm, l, load["c_rating"])
end
""
function constraint_load_current_rms_limit(pm::dHHC_SOC, l::Int)
    load = _PMs.ref(pm, fundamental(pm), :load, l)

    constraint_load_current_rms_limit(pm, l, load["c_rating"], load["cm"])
end
""
function constraint_load_current(pm::_PMs.AbstractPowerModel, l::Int; nw::Int=fundamental(pm))
    load = _PMs.ref(pm, nw, :load, l)

    i      = load["load_bus"]
    pd, qd = load["pd"], load["qd"]

    aref   = load["ref_angle"] + get(load, "angle_offset", 0.0)

    if nw == fundamental(pm)
        constraint_load_constant_power(pm, nw, l, i, pd, qd)
    else
        constraint_load_current_angle(pm, nw, l, aref)
    end  
end
""
function constraint_load_power(pm::_PMs.AbstractPowerModel, l::Int; nw::Int=fundamental(pm))
    load = _PMs.ref(pm, nw, :load, l)

    i       = load["load_bus"]
    pd, qd  = load["pd"], load["qd"]
    mult    = load["multiplier"]

    if nw == 1
        constraint_load_constant_power(pm, nw, l, i, pd, qd)
    else
        constraint_load_constant_current(pm, nw, l, mult)
    end
end

# xfmr
""
function constraint_xfmr_core_magnetization(pm::_PMs.AbstractPowerModel, x::Int; nw::Int=fundamental(pm))
    xfmr    = _PMs.ref(pm, nw, :xfmr, x)
    Hᴵ      = haskey(xfmr, "Hᴵ") ? xfmr["Hᴵ"] : Int[] ;

    if nw in Hᴵ
        int_a = _PMs.ref(pm, nw, :xfmr, x, "Im_A")
        int_b = _PMs.ref(pm, nw, :xfmr, x, "Im_B")

        constraint_xfmr_core_magnetization(pm, nw, x, int_a, int_b)
    else 
        constraint_xfmr_core_magnetization(pm, nw, x)
    end
end
""
function constraint_xfmr_core_voltage_drop(pm::_PMs.AbstractPowerModel, x::Int; nw::Int=fundamental(pm))
    f_bus = _PMs.ref(pm, nw, :xfmr, x, "f_bus")
    t_bus = _PMs.ref(pm, nw, :xfmr, x, "t_bus")
    f_idx = (x,f_bus,t_bus)
    
    xsc = _PMs.ref(pm, nw, :xfmr, x, "xsc")
    
    constraint_xfmr_core_voltage_drop(pm, nw, x, f_idx, xsc)
end
"" 
function constraint_xfmr_core_voltage_phase_shift(pm::_PMs.AbstractPowerModel, x::Int; nw::Int=fundamental(pm))
    f_bus = _PMs.ref(pm, nw, :xfmr, x, "f_bus")
    t_bus = _PMs.ref(pm, nw, :xfmr, x, "t_bus")
    t_idx = (x,t_bus,f_bus)
    
    tr = _PMs.ref(pm, nw, :xfmr, x, "tr")
    ti = _PMs.ref(pm, nw, :xfmr, x, "ti")
    
    constraint_xfmr_core_voltage_phase_shift(pm, nw, x, t_idx, tr, ti)
end
""
function constraint_xfmr_core_current_balance(pm::_PMs.AbstractPowerModel, x::Int; nw::Int=fundamental(pm))
    f_bus = _PMs.ref(pm, nw, :xfmr, x, "f_bus")
    t_bus = _PMs.ref(pm, nw, :xfmr, x, "t_bus")
    f_idx = (x,f_bus,t_bus)
    t_idx = (x,t_bus,f_bus)
    
    tr = _PMs.ref(pm, nw, :xfmr, x, "tr")
    ti = _PMs.ref(pm, nw, :xfmr, x, "ti")

    gsh = _PMs.ref(pm, nw, :xfmr, x, "gsh")

    constraint_xfmr_core_current_balance(pm, nw, x, f_idx, t_idx, tr, ti, gsh)
end
""
function constraint_xfmr_winding_config(pm::_PMs.AbstractPowerModel, x::Int; nw::Int=fundamental(pm))
    f_bus = _PMs.ref(pm, nw, :xfmr, x, "f_bus")
    t_bus = _PMs.ref(pm, nw, :xfmr, x, "t_bus")
    w_bus = [f_bus, t_bus]
    w_idx = [(x,f_bus,t_bus), (x,t_bus,f_bus)]

    r  = [_PMs.ref(pm, nw, :xfmr, x, nk) for nk in ["r1","r2"]]
    re = [_PMs.ref(pm, nw, :xfmr, x, nk) for nk in ["re1","re2"]]
    xe = [_PMs.ref(pm, nw, :xfmr, x, nk) for nk in ["xe1","xe2"]]

    gnd = [_PMs.ref(pm, nw, :xfmr, x, nk) for nk in ["gnd1","gnd2"]]

    for w in 1:2
        constraint_xfmr_winding_config(pm, nw, w_bus[w], w_idx[w], r[w], re[w], xe[w], gnd[w])
    end
end
""
function constraint_xfmr_winding_current_balance(pm::_PMs.AbstractPowerModel, x::Int; nw::Int=fundamental(pm))
    f_bus = _PMs.ref(pm, nw, :xfmr, x, "f_bus")
    t_bus = _PMs.ref(pm, nw, :xfmr, x, "t_bus")
    w_idx = [(x,f_bus,t_bus), (x,t_bus,f_bus)]
    
    r = [_PMs.ref(pm, nw, :xfmr, x, nk) for nk in ["r1","r2"]]
    b_sh = [0.0,0.0]
    g_sh = [0.0,0.0]

    cnf = [_PMs.ref(pm, nw, :xfmr, x, nk) for nk in ["cnf1","cnf2"]]

    for w in 1:2
        constraint_xfmr_winding_current_balance(pm, nw, w_idx[w], r[w], b_sh[w], g_sh[w], cnf[w])
    end
end
""
function constraint_xfmr_current_rms_limit(pm::_PMs.AbstractPowerModel, x::Int)
    xfmr = _PMs.ref(pm, fundamental(pm), :xfmr, x)

    f_bus = _PMs.ref(pm, fundamental(pm), :xfmr, x, "f_bus")
    t_bus = _PMs.ref(pm, fundamental(pm), :xfmr, x, "t_bus")
    w_idx = [(x,f_bus,t_bus), (x,t_bus,f_bus)]

    c_rating = xfmr["c_rating"]

    for w in 1:2
        constraint_xfmr_current_rms_limit(pm, w_idx[w], c_rating)
    end
end
""
function constraint_xfmr_current_rms_limit(pm::dHHC_SOC, x::Int)
    xfmr = _PMs.ref(pm, fundamental(pm), :xfmr, x)

    f_bus = _PMs.ref(pm, fundamental(pm), :xfmr, x, "f_bus")
    t_bus = _PMs.ref(pm, fundamental(pm), :xfmr, x, "t_bus")
    w_idx = [(x,f_bus,t_bus), (x,t_bus,f_bus)]

    c_rating = xfmr["c_rating"]

    cm_fund = [xfmr["ctm_fr"], xfmr["ctm_to"]]

    for w in 1:2
        constraint_xfmr_current_rms_limit(pm, w_idx[w], c_rating, cm_fund[w])
    end
end