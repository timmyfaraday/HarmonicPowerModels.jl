"""Write the converted networks as case files that HarmonicPowerModels v0.4 reads.

    python3 networks/to_case.py

convert.jl saved ieee9.json and ieee39.json in PowerModels' per-unit format.
HPM v0.4 reads Matpower case files (`read_case`), so this script writes the same
data as ieee9.m and ieee39.m, in Matpower units. Changes to the data:

- the loads of a bus are its Pd and Qd, the shunts of a bus its Gs and Bs;
- a branch's total charging b is b_fr + b_to; its shunt conductance g_fr,
  g_to (at most 7e-5 pu in either network) is dropped, a case row has none;
- a transformer branch whose tap is 1 within 1e-12 and whose shift is 0 is
  written with ratio 0, a line, as v0.3.0 modelled it at the harmonics
  (no vector group is declared for these networks);
- the load ids of v0.3.0, which number the harmonic units of a case, are the
  table load_order, the bus of every load by id: they do not follow the bus order;
- the route length of a line is the extra branch column length_m [m], 0 where
  the source has none.
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def num(x):
    if isinstance(x, (bool, int)):
        return str(int(x))
    return repr(float(x)) if not float(x).is_integer() else f"{float(x):.1f}"


def write(name):
    d = json.load(open(os.path.join(HERE, name + ".json")))
    base = d["baseMVA"]
    buses = sorted(d["bus"].values(), key=lambda b: b["bus_i"])
    pd = {b["bus_i"]: [0.0, 0.0] for b in buses}
    for l in d["load"].values():
        if l["status"]:
            pd[l["load_bus"]][0] += l["pd"] * base
            pd[l["load_bus"]][1] += l["qd"] * base
    sh = {b["bus_i"]: [0.0, 0.0] for b in buses}
    for s in d["shunt"].values():
        if s["status"]:
            sh[s["shunt_bus"]][0] += s["gs"] * base
            sh[s["shunt_bus"]][1] += s["bs"] * base
    # a load bus keeps one load each; the load order of v0.3.0 is not the bus order
    load_buses = [l["load_bus"] for l in sorted(d["load"].values(), key=lambda l: l["index"])]
    assert len(set(load_buses)) == len(load_buses), "two loads on one bus"

    out = []
    w = out.append
    w(f"% {name}: converted by networks/convert.jl (PowerImpedance commit {d['origin']['commit']},")
    w(f"% {d['origin']['script']}:{d['origin']['source_lines']}), written by networks/to_case.py.")
    w("% Generated, do not edit: rerun networks/to_case.py.")
    w(f"function mpc = {name}")
    w("mpc.version = '2';")
    w(f"mpc.baseMVA = {num(base)};")
    w("")
    w("%\tbus_i\ttype\tPd\tQd\tGs\tBs\tarea\tVm\tVa\tbaseKV\tzone\tVmax\tVmin")
    w("mpc.bus = [")
    for b in buses:
        i = b["bus_i"]
        w("\t" + "\t".join(num(x) for x in (i, b["bus_type"], pd[i][0], pd[i][1], sh[i][0], sh[i][1],
                                              b["area"], b["vm"], math.degrees(b["va"]), b["base_kv"],
                                              b["zone"], b["vmax"], b["vmin"])) + ";")
    w("];")
    w("")
    w("%column_names%  ref_angle   standard")
    w("mpc.bus_harmonics = [")
    for b in buses:
        w(f"\t{num(b['ref_angle'])}\t'{b['standard']}';")
    w("];")
    w("")
    gens = sorted(d["gen"].values(), key=lambda g: g["index"])
    w("%\tbus\tPg\tQg\tQmax\tQmin\tVg\tmBase\tstatus\tPmax\tPmin")
    w("mpc.gen = [")
    for g in gens:
        w("\t" + "\t".join(num(x) for x in (g["gen_bus"], g["pg"] * base, g["qg"] * base, g["qmax"] * base,
                                              g["qmin"] * base, g["vg"], g["mBase"], g["gen_status"],
                                              g["pmax"] * base, g["pmin"] * base)) + ";")
    w("];")
    w("")
    w("mpc.gencost = [")
    for g in gens:
        w("\t2\t0.0\t0.0\t3\t0.0\t0.0\t0.0;")
    w("];")
    w("")
    w("% the bus of every load of the source, by its load id")
    w("%column_names%  bus")
    w("mpc.load_order = [")
    for i in load_buses:
        w(f"\t{i};")
    w("];")
    w("")
    w("%column_names%  fbus tbus r x b rateA rateB rateC ratio angle status angmin angmax length_m")
    w("mpc.branch = [")
    for br in sorted(d["branch"].values(), key=lambda r: r["index"]):
        line = abs(br["tap"] - 1.0) < 1e-12 and br["shift"] == 0
        ratio = 0.0 if line else br["tap"]
        w("\t" + "\t".join(num(x) for x in (br["f_bus"], br["t_bus"], br["br_r"], br["br_x"],
                                              br["b_fr"] + br["b_to"], br["rate_a"] * base,
                                              br["rate_b"] * base, br["rate_c"] * base, ratio,
                                              math.degrees(br["shift"]), br["br_status"],
                                              math.degrees(br["angmin"]), math.degrees(br["angmax"]),
                                              br.get("length_m", 0.0))) + ";")
    w("];")
    open(os.path.join(HERE, name + ".m"), "w").write("\n".join(out) + "\n")
    gmax = max(max(abs(br["g_fr"]), abs(br["g_to"])) for br in d["branch"].values())
    print(f"{name}: {len(buses)} buses, {len(d['branch'])} branches, {len(load_buses)} loads, max |g| {gmax:.2e} pu")


for name in ("ieee9", "ieee39"):
    write(name)
