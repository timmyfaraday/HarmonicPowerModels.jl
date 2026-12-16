%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%                                                                  %%%%%
%%%%    IEEE PES Power Grid Library - Optimal Power Flow - v23.07     %%%%%
%%%%          (https://github.com/power-grid-lib/pglib-opf)           %%%%%
%%%%               Benchmark Group - Typical Operations               %%%%%
%%%%                         23 - July - 2023                         %%%%%
%%%%                                                                  %%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   Power flow data for IEEE 30 bus test case.
%   This data was converted from IEEE Common Data Format
%   (ieee30cdf.txt) on 20-Sep-2004 by cdf2matp, rev. 1.11
%
%   Converted from IEEE CDF file from:
%       http://www.ee.washington.edu/research/pstca/
%
%   Copyright (c) 1999 by Richard D. Christie, University of Washington
%   Electrical Engineering Licensed under the Creative Commons Attribution 4.0
%   International license, http://creativecommons.org/licenses/by/4.0/
%
%   CDF Header:
%   08/20/93 UW ARCHIVE           100.0  1961 W IEEE 30 Bus Test Case
%
%   Changes for the purpose of hhc
%   - remove all shunt bus elements
% 	- add short-circuit impedance for all generators:
% 		- 1:6 	: superseded below (see change 3 of the single-slack variant)
%
% Adapted from test/data/matpower/30bus_network_hhc.m for the
% stochastic harmonic hosting capacity (SHHC) paper.
% Changes: fairness principle set to absolute equality; used with
% harmonics h = 5, 7, 11, 13 (6-pulse LCC characteristic harmonics).
% Assumption: Beta phase angle parameters from §II (6-pulse LCC unit)
% are applied to all harmonic units in the network.
%
% Single-slack variant (feature/shhc-recombination, Phase 0). Changes from
% 30bus_network_shhc.m:
%   1. Bus 1 is the only reference (type 3): its fundamental voltage is fixed
%      at 1.0 p.u., 0 deg. The other generator buses (2, 5, 8, 11, 13) are PV
%      (type 2), holding |V| = Vg and P = Pg at the fundamental.
%   2. No clean bus (type 4): at the harmonics no bus voltage is forced to
%      zero. The harmonic return path to ground is the generator subtransient
%      impedance and the branch charging only.
%   4. Fundamental operating point (baseline without capacitor banks; restoring
%      the original banks is the first capacitive scenario). The pglib dispatch does not
%      balance the load (the slack would overload branch 1-2 at 121%), and
%      without the original bus shunts (19 MVAr at bus 10, 4.3 MVAr at bus 24)
%      no AC-OPF keeps every bus above 0.94 p.u. with bus 1 at 1.0 p.u. Pg, Qg
%      and Vg are therefore taken from an AC-OPF (PowerModels, Ipopt) with
%      bus 1 fixed at 1.0 p.u., the slack's reactive limits lifted and the
%      lower voltage limit relaxed to 0.90 p.u. for that solve only. The
%      resulting power flow reaches 0.900 p.u. at the weakest bus.
%   3. Generator short-circuit data aligned with "Impact of Underground Cables
%      on Harmonic Hosting Capacity" (Van Acker and Ergun): 2.0 GVA for the
%      generators at buses 1 and 2, 0.2 GVA for all others, X/R = 20.
%
% Purely inductive variant of 30bus_network_shhc_pv.m (examples/shhc/data at
% tag v0.3.0):
%   5. The line charging b of every line (ratio 0, angle 0) is set to zero.
%   6. Every 33 kV line becomes an underground cable of the same route length,
%      length = x zbase / 0.35 Ohm/km (the overhead reactance), with
%      r = 0.10 Ohm/km, x = 0.11 Ohm/km and c = 0.30 uF/km at 50 Hz.
%
% Line data of the robust harmonic hosting capacity paper (rhhc):
%   7. The table branch_line gives the route length, the product and the
%      formation of every line, see below.
function mpc = ieee30_cables_mv
mpc.version = '2';
mpc.baseMVA = 100.0;
mpc.principle = 'absolute equality'

%% bus data
%	bus_i	type	Pd	Qd	Gs	Bs	area	Vm	Va	baseKV	zone	Vmax	Vmin
mpc.bus = [
	1	 3	 0.0	 0.0	 0.0	 0.0	 1	    1.00000	    0.00000	 132.0	 1	    1.06000	    0.94000;
	2	 2	 21.7	 12.7	 0.0	 0.0	 1	    1.00000	    0.00000	 132.0	 1	    1.06000	    0.94000;
	3	 1	 2.4	 1.2	 0.0	 0.0	 1	    1.00000	    0.00000	 132.0	 1	    1.06000	    0.94000;
	4	 1	 7.6	 1.6	 0.0	 0.0	 1	    1.00000	    0.00000	 132.0	 1	    1.06000	    0.94000;
	5	 2	 94.2	 19.0	 0.0	 0.0	 1	    1.00000	    0.00000	 132.0	 1	    1.06000	    0.94000;
	6	 1	 0.0	 0.0	 0.0	 0.0	 1	    1.00000	    0.00000	 132.0	 1	    1.06000	    0.94000;
	7	 1	 22.8	 10.9	 0.0	 0.0	 1	    1.00000	    0.00000	 132.0	 1	    1.06000	    0.94000;
	8	 2	 30.0	 30.0	 0.0	 0.0	 1	    1.00000	    0.00000	 132.0	 1	    1.06000	    0.94000;
	9	 1	 0.0	 0.0	 0.0	 0.0	 1	    1.00000	    0.00000	 1.0	 1	    1.06000	    0.94000;
	10	 1	 5.8	 2.0	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	11	 2	 0.0	 0.0	 0.0	 0.0	 1	    1.00000	    0.00000	 11.0	 1	    1.06000	    0.94000;
	12	 1	 11.2	 7.5	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	13	 2	 0.0	 0.0	 0.0	 0.0	 1	    1.00000	    0.00000	 11.0	 1	    1.06000	    0.94000;
	14	 1	 6.2	 1.6	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	15	 1	 8.2	 2.5	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	16	 1	 3.5	 1.8	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	17	 1	 9.0	 5.8	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	18	 1	 3.2	 0.9	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	19	 1	 9.5	 3.4	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	20	 1	 2.2	 0.7	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	21	 1	 17.5	 11.2	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	22	 1	 0.0	 0.0	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	23	 1	 3.2	 1.6	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	24	 1	 8.7	 6.7	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	25	 1	 0.0	 0.0	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	26	 1	 3.5	 2.3	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	27	 1	 0.0	 0.0	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	28	 1	 0.0	 0.0	 0.0	 0.0	 1	    1.00000	    0.00000	 132.0	 1	    1.06000	    0.94000;
	29	 1	 2.4	 0.9	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
	30	 1	 10.6	 1.9	 0.0	 0.0	 1	    1.00000	    0.00000	 33.0	 1	    1.06000	    0.94000;
];

%% bus harmonic data
%column_names%  ref_angle   standard
mpc.bus_harmonics = [
                0.0         'IEC61000-3-6:2008';       % 1  (ref)
                0.0         'IEC61000-3-6:2008';       % 2  (PV) 
                0.0         'IEC61000-3-6:2008';       % 3
                0.0         'IEC61000-3-6:2008';       % 4
                0.0         'IEC61000-3-6:2008';       % 5  (PV) 
                0.0         'IEC61000-3-6:2008';       % 6
                0.0         'IEC61000-3-6:2008';       % 7
                0.0         'IEC61000-3-6:2008';       % 8  (PV) 
                0.0         'IEC61000-3-6:2008';       % 9
                0.0         'IEC61000-3-6:2008';       % 10
                0.0         'IEC61000-3-6:2008';       % 11 (PV) 
                0.0         'IEC61000-3-6:2008';       % 12
                0.0         'IEC61000-3-6:2008';       % 13 (PV) 
                0.0         'IEC61000-3-6:2008';       % 14
                0.0         'IEC61000-3-6:2008';       % 15
                0.0         'IEC61000-3-6:2008';       % 16
                0.0         'IEC61000-3-6:2008';       % 17
                0.0         'IEC61000-3-6:2008';       % 18
                0.0         'IEC61000-3-6:2008';       % 19
                0.0         'IEC61000-3-6:2008';       % 20
                0.0         'IEC61000-3-6:2008';       % 21
                0.0         'IEC61000-3-6:2008';       % 22
                0.0         'IEC61000-3-6:2008';       % 23
                0.0         'IEC61000-3-6:2008';       % 24
                0.0         'IEC61000-3-6:2008';       % 25
                0.0         'IEC61000-3-6:2008';       % 26
                0.0         'IEC61000-3-6:2008';       % 27
                0.0         'IEC61000-3-6:2008';       % 28
                0.0         'IEC61000-3-6:2008';       % 29
                0.0         'IEC61000-3-6:2008';       % 30
]

%% generator data
%	bus	Pg	Qg	Qmax	Qmin	Vg	mBase	status	Pmax	Pmin
mpc.gen = [
	1	 219.1404	 10.1201	 10.0	 0.0	 1.000000	 100.0	 1	 271	 0.0; % NG
	2	 82.1692	 30.3589	 46.0	 -40.0	 0.975559	 100.0	 1	 92	 0.0; % NG
	5	 0.0	 40.0	 40.0	 -40.0	 0.939219	 100.0	 1	 0	 0.0; % SYNC
	8	 0.0	 40.0	 40.0	 -10.0	 0.936143	 100.0	 1	 0	 0.0; % SYNC
	11	 0.0	 24.0	 24.0	 -6.0	 1.016300	 100.0	 1	 0	 0.0; % SYNC
	13	 0.0	 24.0	 24.0	 -6.0	 1.016402	 100.0	 1	 0	 0.0; % SYNC
];

%% generator cost data
%	2	startup	shutdown	n	c(n-1)	...	c0
mpc.gencost = [
	2	 0.0	 0.0	 3	   0.000000	  18.421528	   0.000000; % NG
	2	 0.0	 0.0	 3	   0.000000	  52.182254	   0.000000; % NG
	2	 0.0	 0.0	 3	   0.000000	   0.000000	   0.000000; % SYNC
	2	 0.0	 0.0	 3	   0.000000	   0.000000	   0.000000; % SYNC
	2	 0.0	 0.0	 3	   0.000000	   0.000000	   0.000000; % SYNC
	2	 0.0	 0.0	 3	   0.000000	   0.000000	   0.000000; % SYNC
];

%% generator short-circuit impedance data
% Fundamental per-unit subtransient impedance z_sc = rsc + j*xsc per generator
% (rows aligned with mpc.gen).  Derived from the machine short-circuit rating:
%   z = Sbase / Ssc ,  rsc = z / sqrt(1 + XRr^2) ,  xsc = z / sqrt(1 + (1/XRr)^2)
% with Sbase = 100 MVA.  At harmonic h the reader scales z_sc(h) = rsc*sqrt(h) +
% j*xsc*h and stamps the shunt admittance Y_g(h) = 1/z_sc(h) to ground.
%column_names%  rsc         xsc
mpc.gen_sc = [
	0.0024969	0.0499376;	% gen 1  (bus 1):  Ssc = 2.0 GVA, XRr = 20
	0.0024969	0.0499376;	% gen 2  (bus 2):  Ssc = 2.0 GVA, XRr = 20
	0.0249688	0.4993762;	% gen 3  (bus 5):  Ssc = 0.2 GVA, XRr = 20
	0.0249688	0.4993762;	% gen 4  (bus 8):  Ssc = 0.2 GVA, XRr = 20
	0.0249688	0.4993762;	% gen 5  (bus 11): Ssc = 0.2 GVA, XRr = 20
	0.0249688	0.4993762;	% gen 6  (bus 13): Ssc = 0.2 GVA, XRr = 20
]

%% branch data
%	fbus	tbus	r	x	b	rateA	rateB	rateC	ratio	angle	status	angmin	angmax
mpc.branch = [
	1	 2	 0.0192	 0.0575	 0.0	 138	 138	 138	 0.0	 0.0	 1	 -30.0	 30.0;
	1	 3	 0.0452	 0.1652	 0.0	 152	 152	 152	 0.0	 0.0	 1	 -30.0	 30.0;
	2	 4	 0.057	 0.1737	 0.0	 139	 139	 139	 0.0	 0.0	 1	 -30.0	 30.0;
	3	 4	 0.0132	 0.0379	 0.0	 135	 135	 135	 0.0	 0.0	 1	 -30.0	 30.0;
	2	 5	 0.0472	 0.1983	 0.0	 144	 144	 144	 0.0	 0.0	 1	 -30.0	 30.0;
	2	 6	 0.0581	 0.1763	 0.0	 139	 139	 139	 0.0	 0.0	 1	 -30.0	 30.0;
	4	 6	 0.0119	 0.0414	 0.0	 148	 148	 148	 0.0	 0.0	 1	 -30.0	 30.0;
	5	 7	 0.046	 0.116	 0.0	 127	 127	 127	 0.0	 0.0	 1	 -30.0	 30.0;
	6	 7	 0.0267	 0.082	 0.0	 140	 140	 140	 0.0	 0.0	 1	 -30.0	 30.0;
	6	 8	 0.012	 0.042	 0.0	 148	 148	 148	 0.0	 0.0	 1	 -30.0	 30.0;
	6	 9	 0.0	 0.208	 0.0	 142	 142	 142	 0.978	 0.0	 1	 -30.0	 30.0;
	6	 10	 0.0	 0.556	 0.0	 53	 53	 53	 0.969	 0.0	 1	 -30.0	 30.0;
	9	 11	 0.0	 0.208	 0.0	 142	 142	 142	 1.0	 0.0	 1	 -30.0	 30.0;
	9	 10	 0.0	 0.11	 0.0	 267	 267	 267	 1.0	 0.0	 1	 -30.0	 30.0;
	4	 12	 0.0	 0.256	 0.0	 115	 115	 115	 0.932	 0.0	 1	 -30.0	 30.0;
	12	 13	 0.0	 0.14	 0.0	 210	 210	 210	 1.0	 0.0	 1	 -30.0	 30.0;
	12	 14	 0.07311428571428571	 0.0804257142857143	 0.008172014498334504	 29	 29	 29	 0.0	 0.0	 1	 -30.0	 30.0;
	12	 15	 0.03725714285714286	 0.04098285714285714	 0.004164246543895347	 29	 29	 29	 0.0	 0.0	 1	 -30.0	 30.0;
	12	 16	 0.05677142857142858	 0.06244857142857143	 0.006345366474478569	 30	 30	 30	 0.0	 0.0	 1	 -30.0	 30.0;
	14	 15	 0.05705714285714286	 0.06276285714285715	 0.006377300880490037	 20	 20	 20	 0.0	 0.0	 1	 -30.0	 30.0;
	16	 17	 0.05494285714285714	 0.060437142857142856	 0.006140986276005179	 38	 38	 38	 0.0	 0.0	 1	 -30.0	 30.0;
	15	 18	 0.06242857142857144	 0.06867142857142856	 0.006977667713505624	 29	 29	 29	 0.0	 0.0	 1	 -30.0	 30.0;
	18	 19	 0.03691428571428572	 0.040605714285714294	 0.0041259252566815865	 29	 29	 29	 0.0	 0.0	 1	 -30.0	 30.0;
	19	 20	 0.019428571428571434	 0.021371428571428576	 0.0021715396087797828	 29	 29	 29	 0.0	 0.0	 1	 -30.0	 30.0;
	10	 20	 0.05971428571428571	 0.06568571428571428	 0.006674290856396684	 30	 30	 30	 0.0	 0.0	 1	 -30.0	 30.0;
	10	 17	 0.02414285714285715	 0.026557142857142862	 0.002698457307968995	 33	 33	 33	 0.0	 0.0	 1	 -30.0	 30.0;
	10	 21	 0.0214	 0.02354	 0.002391887010258907	 30	 30	 30	 0.0	 0.0	 1	 -30.0	 30.0;
	10	 22	 0.04282857142857143	 0.04711142857142857	 0.004786967461118961	 29	 29	 29	 0.0	 0.0	 1	 -30.0	 30.0;
	21	 22	 0.006742857142857144	 0.007417142857142857	 0.0007536519818706303	 29	 29	 29	 0.0	 0.0	 1	 -30.0	 30.0;
	15	 23	 0.05771428571428572	 0.06348571428571428	 0.006450750014316412	 29	 29	 29	 0.0	 0.0	 1	 -30.0	 30.0;
	22	 24	 0.05114285714285715	 0.05625714285714287	 0.005716258676052663	 26	 26	 26	 0.0	 0.0	 1	 -30.0	 30.0;
	23	 24	 0.07714285714285714	 0.08485714285714285	 0.008622289623096194	 29	 29	 29	 0.0	 0.0	 1	 -30.0	 30.0;
	24	 25	 0.09405714285714287	 0.10346285714285715	 0.010512806458975064	 27	 27	 27	 0.0	 0.0	 1	 -30.0	 30.0;
	25	 26	 0.10857142857142858	 0.11942857142857144	 0.012135074284357608	 25	 25	 25	 0.0	 0.0	 1	 -30.0	 30.0;
	25	 27	 0.059628571428571434	 0.06559142857142858	 0.006664710534593244	 28	 28	 28	 0.0	 0.0	 1	 -30.0	 30.0;
	28	 27	 0.0	 0.396	 0.0	 75	 75	 75	 0.968	 0.0	 1	 -30.0	 30.0;
	27	 29	 0.11865714285714288	 0.13052285714285716	 0.013262358816562408	 28	 28	 28	 0.0	 0.0	 1	 -30.0	 30.0;
	27	 30	 0.17220000000000002	 0.18942	 0.019246866503111394	 28	 28	 28	 0.0	 0.0	 1	 -30.0	 30.0;
	29	 30	 0.12951428571428572	 0.14246571428571428	 0.014475866244998165	 28	 28	 28	 0.0	 0.0	 1	 -30.0	 30.0;
	8	 28	 0.0636	 0.2	 0.0	 140	 140	 140	 0.0	 0.0	 1	 -30.0	 30.0;
	6	 28	 0.0169	 0.0599	 0.0	 149	 149	 149	 0.0	 0.0	 1	 -30.0	 30.0;
];

%% line data
% The route length of every line [m], from its overhead reactance: x zbase / x',
% x' = 0.35 Ohm/km at 33 kV and 0.40 Ohm/km at 132 kV, as the 33 kV cables of
% change 6. The product and formation of every line in the register of
% data/register, see register_lines: a catalogue cable in trefoil at 33 kV, an
% ACSR conductor on the 132 kV tower O132-D under its earth wire at 132 kV.
%column_names%  branch  length_m  line  formation
mpc.branch_line = [
	1	25047.0	'Lion'	'O132-D';	% 1-2, 132 kV
	2	71961.12000000001	'Goat'	'O132-D';	% 1-3, 132 kV
	3	75663.72	'Bear'	'O132-D';	% 2-4, 132 kV
	4	16509.24	'Lion'	'O132-D';	% 3-4, 132 kV
	5	86379.48	'Goat'	'O132-D';	% 2-5, 132 kV
	6	76796.28	'Lion'	'O132-D';	% 2-6, 132 kV
	7	18033.84	'Bear'	'O132-D';	% 4-6, 132 kV
	8	50529.6	'Panther'	'O132-D';	% 5-7, 132 kV
	9	35719.2	'Bear'	'O132-D';	% 6-7, 132 kV
	10	18295.199999999997	'Bear'	'O132-D';	% 6-8, 132 kV
	17	7962.145714285715	'U33-500'	'trefoil';	% 12-14, 33 kV
	18	4057.302857142857	'U33-500'	'trefoil';	% 12-15, 33 kV
	19	6182.408571428572	'U33-500'	'trefoil';	% 12-16, 33 kV
	20	6213.522857142857	'U33-400'	'trefoil';	% 14-15, 33 kV
	21	5983.277142857143	'U33-800'	'trefoil';	% 16-17, 33 kV
	22	6798.471428571429	'U33-500'	'trefoil';	% 15-18, 33 kV
	23	4019.965714285715	'U33-500'	'trefoil';	% 18-19, 33 kV
	24	2115.771428571429	'U33-500'	'trefoil';	% 19-20, 33 kV
	25	6502.885714285714	'U33-500'	'trefoil';	% 10-20, 33 kV
	26	2629.1571428571438	'U33-630'	'trefoil';	% 10-17, 33 kV
	27	2330.46	'U33-500'	'trefoil';	% 10-21, 33 kV
	28	4664.0314285714285	'U33-500'	'trefoil';	% 10-22, 33 kV
	29	734.297142857143	'U33-500'	'trefoil';	% 21-22, 33 kV
	30	6285.085714285715	'U33-500'	'trefoil';	% 15-23, 33 kV
	31	5569.4571428571435	'U33-400'	'trefoil';	% 22-24, 33 kV
	32	8400.857142857143	'U33-500'	'trefoil';	% 23-24, 33 kV
	33	10242.822857142859	'U33-400'	'trefoil';	% 24-25, 33 kV
	34	11823.428571428574	'U33-400'	'trefoil';	% 25-26, 33 kV
	35	6493.551428571429	'U33-500'	'trefoil';	% 25-27, 33 kV
	37	12921.76285714286	'U33-500'	'trefoil';	% 27-29, 33 kV
	38	18752.58	'U33-500'	'trefoil';	% 27-30, 33 kV
	39	14104.105714285713	'U33-500'	'trefoil';	% 29-30, 33 kV
	40	87120.0	'Bear'	'O132-D';	% 8-28, 132 kV
	41	26092.44	'Goat'	'O132-D';	% 6-28, 132 kV
];

% INFO    : === Translation Options ===
% INFO    : Phase Angle Bound:           30.0 (deg.)
% INFO    : Line Capacity Model:         stat
% INFO    : Gen Active Capacity Model:   stat
% INFO    : Gen Reactive Capacity Model: am50ag
% INFO    : Gen Active Cost Model:       stat
% INFO    : Setting Flat Start
% INFO    : Line Capacity PAB:           15.0 (deg.)
% INFO    : 
% INFO    : === Generator Classification Notes ===
% INFO    : SYNC   4   -     0.00
% INFO    : NG     2   -   100.00
% INFO    : 
% INFO    : === Generator Active Capacity Stat Model Notes ===
% INFO    : Gen at bus 1 - NG	: Pg=260.2, Pmax=360.2 -> Pmax=271   samples: 15
% INFO    : Gen at bus 2 - NG	: Pg=40.0, Pmax=140.0 -> Pmax=92   samples: 4
% INFO    : Gen at bus 5 - SYNC	: Pg=0.0, Pmax=100.0 -> Pmax=0   samples: 0
% INFO    : Gen at bus 8 - SYNC	: Pg=0.0, Pmax=100.0 -> Pmax=0   samples: 0
% INFO    : Gen at bus 11 - SYNC	: Pg=0.0, Pmax=100.0 -> Pmax=0   samples: 0
% INFO    : Gen at bus 13 - SYNC	: Pg=0.0, Pmax=100.0 -> Pmax=0   samples: 0
% INFO    : 
% INFO    : === Generator Reactive Capacity Atmost Max 50 Percent Active Model Notes ===
% INFO    : Gen at bus 2 - NG	: Pmax 92.0, Qmin -40.0, Qmax 50.0 -> Qmin -40.0, Qmax 46.0
% INFO    : 
% INFO    : === Generator Active Cost Stat Model Notes ===
% INFO    : Updated Generator Cost: NG - 0.0 20.0 0.038432 -> 0 18.4215281069 0
% INFO    : Updated Generator Cost: NG - 0.0 20.0 0.25 -> 0 52.182254017 0
% INFO    : Updated Generator Cost: SYNC - 0.0 40.0 0.01 -> 0 0.0 0
% INFO    : Updated Generator Cost: SYNC - 0.0 40.0 0.01 -> 0 0.0 0
% INFO    : Updated Generator Cost: SYNC - 0.0 40.0 0.01 -> 0 0.0 0
% INFO    : Updated Generator Cost: SYNC - 0.0 40.0 0.01 -> 0 0.0 0
% INFO    : 
% INFO    : === Generator Bounds Update Notes ===
% INFO    : 
% INFO    : === Base KV Replacement Notes ===
% INFO    : 
% INFO    : === Transformer Setting Replacement Notes ===
% WARNING : Branch 9-11 connects two different voltage levels (1.0, 11.0), changing tap ratio 0.0 => 1.0
% WARNING : Branch 9-10 connects two different voltage levels (1.0, 33.0), changing tap ratio 0.0 => 1.0
% WARNING : Branch 12-13 connects two different voltage levels (33.0, 11.0), changing tap ratio 0.0 => 1.0
% INFO    : 
% INFO    : === Line Capacity Stat Model Notes ===
% INFO    : Updated Thermal Rating: on line 1-2 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 138
% INFO    : Updated Thermal Rating: on line 1-3 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 152
% INFO    : Updated Thermal Rating: on line 2-4 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 139
% INFO    : Updated Thermal Rating: on line 3-4 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 135
% WARNING : Updated Thermal Rating Stat Model was larger than UB Model: on 2-5 : 161 , 143
% INFO    : Updated Thermal Rating: on line 2-5 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 144
% INFO    : Updated Thermal Rating: on line 2-6 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 139
% INFO    : Updated Thermal Rating: on line 4-6 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 148
% INFO    : Updated Thermal Rating: on line 5-7 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 127
% INFO    : Updated Thermal Rating: on line 6-7 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 140
% INFO    : Updated Thermal Rating: on line 6-8 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 148
% WARNING : Missing data for branch flow stat model on line 6-9 using max current model : from_basekv=132.0 to_basekv=1.0 r=0.0 x=0.208
% INFO    : Updated Thermal Rating: on transformer 6-9 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 142
% WARNING : Missing data for branch flow stat model on line 6-10 using max current model : from_basekv=132.0 to_basekv=33.0 r=0.0 x=0.556
% INFO    : Updated Thermal Rating: on transformer 6-10 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 53
% WARNING : Missing data for branch flow stat model on line 9-11 using max current model : from_basekv=1.0 to_basekv=11.0 r=0.0 x=0.208
% INFO    : Updated Thermal Rating: on transformer 9-11 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 142
% WARNING : Missing data for branch flow stat model on line 9-10 using max current model : from_basekv=1.0 to_basekv=33.0 r=0.0 x=0.11
% INFO    : Updated Thermal Rating: on transformer 9-10 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 267
% WARNING : Missing data for branch flow stat model on line 4-12 using max current model : from_basekv=132.0 to_basekv=33.0 r=0.0 x=0.256
% INFO    : Updated Thermal Rating: on transformer 4-12 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 115
% WARNING : Missing data for branch flow stat model on line 12-13 using max current model : from_basekv=33.0 to_basekv=11.0 r=0.0 x=0.14
% INFO    : Updated Thermal Rating: on transformer 12-13 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 210
% INFO    : Updated Thermal Rating: on line 12-14 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 29
% INFO    : Updated Thermal Rating: on line 12-15 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 29
% INFO    : Updated Thermal Rating: on line 12-16 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 30
% INFO    : Updated Thermal Rating: on line 14-15 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 20
% INFO    : Updated Thermal Rating: on line 16-17 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 38
% INFO    : Updated Thermal Rating: on line 15-18 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 29
% INFO    : Updated Thermal Rating: on line 18-19 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 29
% INFO    : Updated Thermal Rating: on line 19-20 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 29
% INFO    : Updated Thermal Rating: on line 10-20 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 30
% INFO    : Updated Thermal Rating: on line 10-17 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 33
% INFO    : Updated Thermal Rating: on line 10-21 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 30
% INFO    : Updated Thermal Rating: on line 10-22 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 29
% INFO    : Updated Thermal Rating: on line 21-22 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 29
% INFO    : Updated Thermal Rating: on line 15-23 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 29
% INFO    : Updated Thermal Rating: on line 22-24 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 26
% INFO    : Updated Thermal Rating: on line 23-24 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 29
% INFO    : Updated Thermal Rating: on line 24-25 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 27
% INFO    : Updated Thermal Rating: on line 25-26 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 25
% INFO    : Updated Thermal Rating: on line 25-27 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 28
% WARNING : Missing data for branch flow stat model on line 28-27 using max current model : from_basekv=132.0 to_basekv=33.0 r=0.0 x=0.396
% INFO    : Updated Thermal Rating: on transformer 28-27 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 75
% INFO    : Updated Thermal Rating: on line 27-29 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 28
% INFO    : Updated Thermal Rating: on line 27-30 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 28
% INFO    : Updated Thermal Rating: on line 29-30 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 28
% WARNING : Updated Thermal Rating Stat Model was larger than UB Model: on 8-28 : 140 , 139
% INFO    : Updated Thermal Rating: on line 8-28 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 140
% INFO    : Updated Thermal Rating: on line 6-28 : Rate A, Rate B, Rate C , 9900.0, 0.0, 0.0 -> 149
% INFO    : 
% INFO    : === Line Capacity Monotonicity Notes ===
% INFO    : 
% INFO    : === Voltage Setpoint Replacement Notes ===
% INFO    : Bus 1	: V=1.06, theta=0.0 -> V=1.0, theta=0.0
% INFO    : Bus 2	: V=1.043, theta=-5.48 -> V=1.0, theta=0.0
% INFO    : Bus 3	: V=1.021, theta=-7.96 -> V=1.0, theta=0.0
% INFO    : Bus 4	: V=1.012, theta=-9.62 -> V=1.0, theta=0.0
% INFO    : Bus 5	: V=1.01, theta=-14.37 -> V=1.0, theta=0.0
% INFO    : Bus 6	: V=1.01, theta=-11.34 -> V=1.0, theta=0.0
% INFO    : Bus 7	: V=1.002, theta=-13.12 -> V=1.0, theta=0.0
% INFO    : Bus 8	: V=1.01, theta=-12.1 -> V=1.0, theta=0.0
% INFO    : Bus 9	: V=1.051, theta=-14.38 -> V=1.0, theta=0.0
% INFO    : Bus 10	: V=1.045, theta=-15.97 -> V=1.0, theta=0.0
% INFO    : Bus 11	: V=1.082, theta=-14.39 -> V=1.0, theta=0.0
% INFO    : Bus 12	: V=1.057, theta=-15.24 -> V=1.0, theta=0.0
% INFO    : Bus 13	: V=1.071, theta=-15.24 -> V=1.0, theta=0.0
% INFO    : Bus 14	: V=1.042, theta=-16.13 -> V=1.0, theta=0.0
% INFO    : Bus 15	: V=1.038, theta=-16.22 -> V=1.0, theta=0.0
% INFO    : Bus 16	: V=1.045, theta=-15.83 -> V=1.0, theta=0.0
% INFO    : Bus 17	: V=1.04, theta=-16.14 -> V=1.0, theta=0.0
% INFO    : Bus 18	: V=1.028, theta=-16.82 -> V=1.0, theta=0.0
% INFO    : Bus 19	: V=1.026, theta=-17.0 -> V=1.0, theta=0.0
% INFO    : Bus 20	: V=1.03, theta=-16.8 -> V=1.0, theta=0.0
% INFO    : Bus 21	: V=1.033, theta=-16.42 -> V=1.0, theta=0.0
% INFO    : Bus 22	: V=1.033, theta=-16.41 -> V=1.0, theta=0.0
% INFO    : Bus 23	: V=1.027, theta=-16.61 -> V=1.0, theta=0.0
% INFO    : Bus 24	: V=1.021, theta=-16.78 -> V=1.0, theta=0.0
% INFO    : Bus 25	: V=1.017, theta=-16.35 -> V=1.0, theta=0.0
% INFO    : Bus 26	: V=1.0, theta=-16.77 -> V=1.0, theta=0.0
% INFO    : Bus 27	: V=1.023, theta=-15.82 -> V=1.0, theta=0.0
% INFO    : Bus 28	: V=1.007, theta=-11.97 -> V=1.0, theta=0.0
% INFO    : Bus 29	: V=1.003, theta=-17.06 -> V=1.0, theta=0.0
% INFO    : Bus 30	: V=0.992, theta=-17.94 -> V=1.0, theta=0.0
% INFO    : 
% INFO    : === Generator Setpoint Replacement Notes ===
% INFO    : Gen at bus 1	: Pg=260.2, Qg=-16.1 -> Pg=135.5, Qg=5.0
% INFO    : Gen at bus 1	: Vg=1.06 -> Vg=1.0
% INFO    : Gen at bus 2	: Pg=40.0, Qg=50.0 -> Pg=46.0, Qg=3.0
% INFO    : Gen at bus 2	: Vg=1.045 -> Vg=1.0
% INFO    : Gen at bus 5	: Pg=0.0, Qg=37.0 -> Pg=0.0, Qg=0.0
% INFO    : Gen at bus 5	: Vg=1.01 -> Vg=1.0
% INFO    : Gen at bus 8	: Pg=0.0, Qg=37.3 -> Pg=0.0, Qg=15.0
% INFO    : Gen at bus 8	: Vg=1.01 -> Vg=1.0
% INFO    : Gen at bus 11	: Pg=0.0, Qg=16.2 -> Pg=0.0, Qg=9.0
% INFO    : Gen at bus 11	: Vg=1.082 -> Vg=1.0
% INFO    : Gen at bus 13	: Pg=0.0, Qg=10.6 -> Pg=0.0, Qg=9.0
% INFO    : Gen at bus 13	: Vg=1.071 -> Vg=1.0
% INFO    : 
% INFO    : === Writing Matpower Case File Notes ===