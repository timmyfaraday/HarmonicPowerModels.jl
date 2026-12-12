################################################################################
# HarmonicPowerModels.jl                                                       #
# Extension package of PowerModels.jl for Steady-State Power System            #
# Optimization with Power Harmonics.                                           #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# This numerical illustration considers a section of a real-world industrial   #
# phase-balanced three-phase power system across five voltage levels, with     #
# four transformers, three cables, and four harmonic units.                    #
# On top of the fundamental harmonic, the considered harmonic set is           # 
# H ∈ {3, 5, 7}, i.e., one harmonic from each sequence subset. The aim of this # 
# numerical illustration is to                                                 #
#   1) validate the proposed formulations; and                                 #
#   2) show the equivalence between the non-linear and second-order cone       #
#      models.                                                                 #
# For the purpose of proving equivalency, both models are solved using Ipopt,  # 
# where the second-order constraints are translated to their equivalent        #
# non-convex quadratic form using the appropriate MATHOPTINTERFACE constraint  #
# bridge.                                                                      #
################################################################################
# Differences from the published results                                       #
#                                                                              #
# The delta windings of this network have a nonzero resistance, so the         #
# correction of the zero sequence model of lossless delta windings (v0.3.0)    #
# does not change its results.                                                 #
#                                                                              #
# Harmonic angle reference. After the paper, the package default changed to    #
# the local reference, i.e., harmonic angles relative to each unit's own       #
# fundamental voltage (commit 033997c). The joint non-linear solve of this     #
# script cannot apply it, so the two models then solved different problems     #
# and their objectives differed. This script pins the global reference used in #
# the paper. With the data read as below, this gives the objective values of   #
# Table IV for absolute equality, maximum efficiency and maximin for both      #
# models, within 2e-10.                                                        #
#                                                                              #
# Data. The script reads the data with HarmonicPowerModels' parse_file, which  #
# maps bus_type 4 to a clean bus. PowerModels' own parse_file, used before,    #
# took the infinite grid bus as inactive, which changed every result.          #
#                                                                              #
# Unit ratings. The harmonic units of the deterministic models have no         #
# current rating, only the bus voltages and edge currents bound them (v0.3.0). #
# A rating |S| / vmin had been added after the paper and capped, e.g., unit 4  #
# at h = 3 at 7.115e-4 pu, where Table III gives 1.5689e-3 pu.                 #
#                                                                              #
# Zero sequence. Since v0.3.0 every formulation reads the same zero-sequence  #
# network at the triplen harmonics, which needs zero-sequence data for lines  #
# and generators. This case has none, so the script sets                      #
# zero_sequence_fallback, which keeps their positive-sequence data, as the    #
# paper did. Its transformers are xfmr records, modelled with their windings  #
# as before, so the results do not change.                                    #
#                                                                              #
# Kalai-Smorodinsky bargaining and the paper set-up switch. The paper computes #
# the maximum current of each unit with every other unit removed from every    #
# network, the fundamental included (ks_cmdmax = "isolated", as at commit      #
# b001de8). HPM_PAPER_SETUP=true uses it and reproduces Tables III and IV      #
# (1.344029 for both models). The default uses the package default             #
# ("exact"), which keeps the operating point of all units, as the hosting      #
# capacity solve does, and gives 1.458331. The other principles do not depend  #
# on the switch.                                                               #
################################################################################
# Authors: Tom Van Acker, Hakan Ergun                                          #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
################################################################################

# INPUT ########################################################################
# using pkgs
using HarmonicPowerModels, PowerModels
using Ipopt 
using PrettyTables

# pkg cte
const PMs = PowerModels
const HPM = HarmonicPowerModels

# set the solver
solver_nlp = Ipopt.Optimizer

# read-in data 
path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hhc.m")
data = HPM.parse_file(path)    # maps bus_type 4 to a clean bus, see parse_file

# harmonic angle reference: the joint non-linear solve below (solve_hhc without
# an hpf_optimizer) cannot apply the default local reference, so both models use
# the deprecated global reference, as in the paper, to keep them equivalent
data["angle_reference"] = "global"

# input-data change: no zero-sequence line or generator data, so the positive-
# sequence data stand in at h = 3, as in the paper (see the header)
data["zero_sequence_fallback"] = true

# define the set of considered harmonics
H = [1, 3, 5, 7]

# paper set-up switch, see the header
paper_setup = parse(Bool, get(ENV, "HPM_PAPER_SETUP", "false"))
ks_cmdmax   = paper_setup ? "isolated" : "exact"

# COMPUTATION ##################################################################
## absolute equality (ae) ######################################################
data["principle"] = "absolute equality"

# solve HHC problem -- NLP
hdata_nlp_ae = HPM.replicate(data, H=H)
results_hhc_nlp_ae = HPM.solve_hhc(hdata_nlp_ae, dHHC_NLP, solver_nlp)

# solve HHC problem -- SOC 
hdata_soc_ae = HPM.replicate(data, H=H)
results_hhc_soc_ae = HPM.solve_hhc(hdata_soc_ae, dHHC_SOC, solver_nlp, solver_nlp)

## maximum efficiency (me) #####################################################
data["principle"] = "maximum efficiency"

# solve HHC problem -- NLP
hdata_nlp_me = HPM.replicate(data, H=H)
results_hhc_nlp_me = HPM.solve_hhc(hdata_nlp_me, dHHC_NLP, solver_nlp)

# solve HHC problem -- SOC 
hdata_soc_me = HPM.replicate(data, H=H)
results_hhc_soc_me = HPM.solve_hhc(hdata_soc_me, dHHC_SOC, solver_nlp, solver_nlp)

## maximin (mm) ################################################################
data["principle"] = "maximin"

# solve HHC problem -- NLP
hdata_nlp_mm = HPM.replicate(data, H=H)
results_hhc_nlp_mm = HPM.solve_hhc(hdata_nlp_mm, dHHC_NLP, solver_nlp)

# solve HHC problem -- SOC 
hdata_soc_mm = HPM.replicate(data, H=H)
results_hhc_soc_mm = HPM.solve_hhc(hdata_soc_mm, dHHC_SOC, solver_nlp, solver_nlp)

## Kalai-Smorodinsky bargaining (ks) ###########################################
data["principle"] = "Kalai-Smorodinsky bargaining"

# solve HHC problem -- NLP
hdata_nlp_ks = HPM.replicate(data, H=H)
hdata_nlp_ks["ks_cmdmax"] = ks_cmdmax    # see the header
results_hhc_nlp_ks = HPM.solve_hhc(hdata_nlp_ks, dHHC_NLP, solver_nlp)

# solve HHC problem -- SOC 
hdata_soc_ks = HPM.replicate(data, H=H)
hdata_soc_ks["ks_cmdmax"] = ks_cmdmax    # see the header
results_hhc_soc_ks = HPM.solve_hhc(hdata_soc_ks, dHHC_SOC, solver_nlp, solver_nlp)

# RESULTS ######################################################################
# TABLE: Harmonic current injection from the non-linear model with the 
# Kalai-Smorodinsky bargaining fairness objective 

Im(nh,nl) = round(results_hhc_nlp_ks["solution"]["nw"]["$nh"]["load"]["$nl"]["cmd"], digits=7);
Ia(nh,nl) = round(atand(results_hhc_nlp_ks["solution"]["nw"]["$nh"]["load"]["$nl"]["cid"],
                        results_hhc_nlp_ks["solution"]["nw"]["$nh"]["load"]["$nl"]["crd"]), digits=2);

header  = (
            ["", "h=3", "h=3", "h=5", "h=5", "h=7", "h=7"],
            ["unit", "|Ī| [pu]", "∠Ī [°]", "|Ī| [pu]", "∠Ī [°]", "|Ī| [pu]", "∠Ī [°]"]
          );
data    = vcat( hcat("u₁", [Im(3,1), Ia(3,1), Im(5,1), Ia(5,1), Im(7,1), Ia(7,1)]'),
                hcat("u₂", [Im(3,2), Ia(3,2), Im(5,2), Ia(5,2), Im(7,2), Ia(7,2)]'),
                hcat("u₃", [Im(3,3), Ia(3,3), Im(5,3), Ia(5,3), Im(7,3), Ia(7,3)]'),
                hcat("u₄", [Im(3,4), Ia(3,4), Im(5,4), Ia(5,4), Im(7,4), Ia(7,4)]'));

pretty_table(data, column_labels=collect(header))

# FIGURE: The bus and excitation voltage phasors throughout the industrial
# power system for (a) zero, (b) negative, and (c) positive sequence,
# respectively, for the non-linear model with the Kalai-Smorodinsky bargaining
# fairness objective

# TODO

# for nh in [3,5,7] 
#     for nb in 0:8 
#         vr = round(results_hhc_nlp_ks["solution"]["nw"]["$nh"]["bus"]["$nb"]["vr"], digits=5)
#         vi = round(results_hhc_nlp_ks["solution"]["nw"]["$nh"]["bus"]["$nb"]["vi"], digits=5)
#         println("\\coordinate (U$nb)    at ($vr,$vi);") 
#     end
#     for nx in 1:4
#         er = round(results_hhc_nlp_ks["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["erx"], digits=5)
#         ei = round(results_hhc_nlp_ks["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["eix"], digits=5)
#         println("\\coordinate (E$nx)    at ($er,$ei);") 
#     end
#     println("-----")
# end

# TABLE: Objective value and solve times of non-linear and second-order cone 
# models, for each considered fairness objective 

header  = (
            ["obj.", "mod.", "obj. value", "solve time [s]"]
          );
data    = vcat( ["abs. eq." "nl" results_hhc_nlp_ae["objective"] results_hhc_nlp_ae["solve_time"]],
                ["abs. eq." "soc" results_hhc_soc_ae["objective"] results_hhc_soc_ae["solve_time"]],
                ["max. eff." "nl" results_hhc_nlp_me["objective"] results_hhc_nlp_me["solve_time"]],
                ["max. eff." "soc" results_hhc_soc_me["objective"] results_hhc_soc_me["solve_time"]],
                ["maximin" "nl" results_hhc_nlp_mm["objective"] results_hhc_nlp_mm["solve_time"]],
                ["maximin" "soc" results_hhc_soc_mm["objective"] results_hhc_soc_mm["solve_time"]],
                ["KS barg." "nl" results_hhc_nlp_ks["objective"] results_hhc_nlp_ks["solve_time"]],
                ["KS barg." "soc" results_hhc_soc_ks["objective"] results_hhc_soc_ks["solve_time"]]);

pretty_table(data, column_labels=collect(header))