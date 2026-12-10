% Industrial Network, see: `Harmonic Optimal Power Flow with Transformer
% Excitation` by F. Geth and T. Van Acker, pg. 8, § IV.B.

function mpc = industrial_network
mpc.version = '2';
mpc.baseMVA =  100.00;

%% bus data
%	bus_id	type    Pd      Qd	    Gs	    Bs	    area	Vm	    Va	    baseKV  zone	Vmax	Vmin
mpc.bus = [
    0       4       0.000   0.000   0.00    0.00    1       1.00    0.00    155.0   1       1.00    1.00;
    1       1       0.000   0.000   0.00    0.00    1       1.00    0.00    155.0   1       1.06    0.94;
    2       1       50.00   15.88   0.00    0.00    1       1.00	0.00    35.4    1       1.06    0.94;
    3       1       0.000   0.000   0.00    0.00    1       1.00    0.00    35.4    1       1.06    0.94;
    4       1       12.60   4.001   0.00    6.00    1       1.00	0.00    10.0    1       1.06    0.94;
    5       1       0.000   0.000   0.00    0.00    1       1.00    0.00    10.0    1       1.06    0.94;
    6       1       1.420   0.000   0.00    0.40    1       1.00	0.00    0.69    1       1.10    0.90;
    7       1       0.000   0.000   0.00    0.00    1       1.00    0.00    0.69    1       1.10    0.90;
    8       1       0.050   0.040   0.00    0.00    1       1.00	0.00    0.40    1       1.10    0.90;
];

%% bus harmonic data 
%column_names%  nh_1    nh_3    nh_5    nh_7    nh_9    nh_13   standard
mpc.bus_harmonics = [
                1.000   0.0000  0.0000  0.0000  0.0000  0.0000  'Clean Bus'; % 0
                1.000   0.0000  0.0000  0.0000  0.0000  0.0000  'IEC61000-3-6:2008';        % 1
                1.000   0.0000  0.0000  0.0000  0.0000  0.0000  'IEC61000-2-4:2002, Cl. 2'; % 2
                1.000   0.0000  0.0000  0.0000  0.0000  0.0000  'IEC61000-2-4:2002, Cl. 2'; % 3
                1.000   0.0000  0.0000  0.0000  0.0000  0.0000  'IEC61000-2-4:2002, Cl. 2'; % 4
                1.000   0.0000  0.0000  0.0000  0.0000  0.0000  'IEC61000-2-4:2002, Cl. 2'; % 5
                1.000   0.0000  0.4500  0.2500  0.0000  0.0800  'IEC61000-2-4:2002, Cl. 2'; % 6
                1.000   0.0000  0.0000  0.0000  0.0000  0.0000  'IEC61000-2-4:2002, Cl. 2'; % 7
                1.000   0.2000  0.1000  0.0500  0.0600  0.0000  'IEC61000-2-4:2002, Cl. 2'; % 8
]

%% branch data
%   f_bus	t_bus	r	        x	        b	        rateA	rateB	rateC	ratio	angle	status	angmin	angmax
mpc.branch = [ 
    0       1       0.002377982 0.047559635 0.00000     1000    1000    1000    1       0       1       -60     60; % Ssc=2.1e9, XRr=20     
    2       3       0.00060     0.00053     0.02513     125     1000    1000    1       0       1       -60     60; 
    4       5       0.00013     0.000085    0.002780    31.5    100     100     1       0       1       -60     60;
    6       7       0.000045    0.0000298   0.000973    2.5     100     100     1       0       1       -60     60;
];

%% filter data
%column_names%  bus     a/p    
mpc.filter = [
                6       'a'     
];

%% generator data
%   bus     Pg      Qg      Qmax    Qmin    Vg      mBase   status  Pmax    Pmin
mpc.gen = [
    0       0.0     0.0     100.00  -100.00 1.05    100.0   1       100.00  0;
];
mpc.gencost = [
	2	    0.0	    0.0	    3	    0.0     1.0     0.0;
];

%% transformer data
% gsh is the core-loss conductance in pu on the 100 MVA system base. Up to
% v0.2 it held the percent values (0.07752, 0.01420, 0.00270, 0.00100), i.e.,
% about 9 MW of core loss, against 0.03 MW of losses in the paper's slack power.
%column_names%  f_bus   t_bus   xsc     gsh     r1      r2      vg      gnd1    gnd2    re1     xe1     re2         xe2         rateA
mpc.xfmr = [
                1       2       0.13    0.0007752 0.00211 0.00211 'Yd11'  0       0       0.0     0.0     0.0         0.0         125; 
                3       4       0.0229  0.0001420 0.00030 0.00030 'Yy0'   0       0       0.0     0.0     0.0         0.0         31.5;
                5       6       0.0107  0.0000270 0.00070 0.00070 'Dy11'  0       1       0.0     0.0     0.0000046   0.0000063   2.5;
                7       8       0.0002  0.0000100 0.00005 0.00005 'Dz0'   0       1       0.0     0.0     0.000025    0.000013    0.25; 
];