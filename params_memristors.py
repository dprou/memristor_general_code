#Parameters (params.py)



#!/usr/bin/python

from numpy import pi, sin
import numpy as np
import datetime
now = datetime.datetime.now()

dict_params_mem_JART={
	'a0'	: 4.81951e-5,
	# # a1 		= 1.03685
	'a2'	: 1.03685,
	'a3'	: 0.34567,
	'b0' 	: 7.0526e-4,
	'b1'	: 4.2383e-5,
	'c0'	: 4.0041,
	'c1'	: 2.8646,
	'c2' 	: 4.2125,
	'c3'	: 1.4134,
	'd0' 	: 6.6103,
	'd1' 	: 1.4524,
	'd2' 	: 7.4235,
	'd3'	: 4.0585,
	'f0' 	: 6.326e-4,
	'f1' 	: 1.4711,
	'f2' 	: 0.5199,
	'f3' 	: 1.561,
	#
	# # *************Positive Imem parameters*************
	#
	'g0'	: 4.84e-3,
	'g1'	: 0.1353,
	'h0' 	: 5.548,
	'h1' 	: 6.8648,
	'h2' 	: 51.586,
	'h3'	: 0.36,
	'j0' 	: 1.054,
	'k0'	: 1.0526,
	#
	# # *****************************************************************
	# # 	# *************Physical parameters**************************
	# # *****************************************************************
	#*******************
	# Series Resistance*
	#*******************
	'RTiOx' : 650,  		# series resistance of the TiOx layer [Ohm] from [100:200000];
	'R0'	: 719.2437,  	# line resistance for a current of 0 A [Ohm]
	'aline'	: 3.92e-3,  	# temperature coefficient of the lines [1/K]
	'Rthl'	: 90471.47,  	# thermal resistance of the lines [W/K]

	# #****************************************
	# # Resistance of HfO2 layer subregions****
	# #****************************************
	'ld'	 : 0.4e-9,  		# length of the disc region [m] from [0.1:5];
	'zv0'	 : 2.0, 			# oxygen vacancy charge number
	'elem_ch': 1.602e-19,  	# elementary charge [C]
	'mun'	 : 4e-6, 		# electron mobility [m^2/Vs] from [1e-6:1e-5];
	'radi' 	 : 45e-9, 			# radius of the filament area [m] 	from [5e-9:100e-9];

	#
	# #****************************************
	# # Temperature****
	# #****************************************
	'T0' 	 			: 293,			# ambient temperature [K]
	'Rth0'	 			: 15.72e6,  # thermal resistance of the Hafnium Oxide [K/W] from [1e6:20e6];
	'Rtheff_scaling'	: 0.27,  	# scaling factor for gradual RESET	 from [0.1:1];							%
	#
	# #*********************
	# # Electrical field****
	# #*********************
	#
	# # ld 		= 0.4e-9;  		# length of the disc region [m] 	from [0.1:5];
	'lc'	: 3e-9,			# length of disc and plug			from [2:5];							%
	#
	#
	# #****************
	# # γ parameter****
	# #****************
	'alpha'	: 0.25e-9,  	# ion hopping distance [m]    		from [0.1e-9:1e-9]
	# 'DWa'		= elem_ch*1.35			# activation energy [eV]  			from [0.8:1.5];
	#
	# #*********************
	# # Window Function****
	# #*********************
	'Ndmin'	 : 0.008,  		# minimum oxygen vacancy concentration in the disc [10^26/m^3]  from [0.0001:100];			%
	'Ndmax'  : 20,  			# maximum oxygen vacancy concentration in the disc[10^26/m^3] 	from [0.001:1100];				%
	#
	'Npp'	 : 20,  			# oxygen vacancy concentration in the plug [10^26/m^3] 			from [0.001:100];					%
	'v0'	 : 2e13,  		# attemp frequenzy [Hz] from [1e10:1e14];					%
	# # ny0		= 2e13;  % from [1e10:1e14];					% attemp frequenzy [Hz]
	# # v0		= 0.9
	'kB'	 : 1.3807e-23,  	# Boltzman's constant  [VAs/K]


	# 'Vmem'	: [-0.1, -0.2, -0.5, -0.8,  -1],    # Values of input voltage

	'Ron'				: 1600,		    # Ron Resistance of memristor
	'Roff'				: 60000,		# Roff Resistance of memristor
	##################################################################
	########## Simulation parameters of the memristor ################
	##################################################################
	'Ndinitial1'	:1.0
	,			# initial oxygen vacancy concentration in the disc [10^26/m^3
	'Ndinitial2'	: 0.15,
	'Ndstep'	: 10000,			# time of Nd array;
	# 'Polarity'			: '+-',		# Up or Down, where Up means that the + pole is on the left and Down means that the - pole is on the right
	'Polarity'		: 1,		# 1 or -1, where 1 means +- and -1 means -+

	'Mem': '1',
	'mempos': '2',			# position of the memristor at the branch, 1 is first in respect of the Vin, 2 is second in respect of the Vin,

	}

dict_params_mem_NbO2={
	'A'			: 5.02e-15, 		# lateral area of the device
	'd'			: 8.0e-9, 			# NbO2 film thickness
	'Rthins'	: 1.27e6, 			# effective thermal resistance of the device insulating state
	'Rthmet'	: 1.27e6,#1.91e6,  			# effective thermal resistance of the device metalic state 1.91e6,
	'Tc'		: 1070.0, 			# Motel metal-insulator transition temperature
	'a0'		: 0.12, 				# fitting parameter
	'c'			: 1.008,				# parameter to compensate tge effect of a nonlinear term of the current density j
	'sigma0'	: 1.55e4, 			# material constant
	'omega'		: 2.5e-6,			# material constant
	'Ea'		: 0.301, 			# material constant
	'kB'	 	: 8.62e-5,  		# Boltzman's constant  [VAs/K]
	'Cth'		: 1.0e-16,			# thermal capacitance
	'Tamb'		: 300.0, 				# ambient temperature
	'g'			: 0.986, 					#0.986,
	##################################################################
	########## Simulation parameters of the memristor ################
	##################################################################
	'Tmin'		: 300.0,
	'Tmax'		: 3000.0,
	'Tstep'		: 1000,
	'Tinitial1'	: 310.0,
	'Tinitial2'	: 310.0,
	'R_Ser'		:False,
	'Rs'		: 700.0,  # Resistance in series or in parallel with the memristor
	'Tsweep'	: True,
	'Polarity'			: 'Up',		# Up or Down, where Up means that the + pole is on the left and Down means that the - pole is on the right

	'Mem': '1',
	'mempos': '2',			# position of the memristor at the branch, 1 is first in respect of the Vin, 2 is second in respect of the Vin,
	}

dict_params_mem_VOx={
	'g0'		: 9.852e-6, 		# coefficient, measured in units Ω· V^−1 · s^=1
	'g1'		: 3.28e-2, 			# coefficient, measured in units Ω· V^−1 · s^=1
	'gc'		: 9.4562e-7, 			# memristor switching threshold voltage.
	'xs'		: 300,
	'xa'		: 100,
	'Cc'		: 7e-16,		#7e-16,
	'k'			: 6.6244,
	'Rp'		: 16e3,
	'Rs'		: 400,

	'xmin'		: 300.1,  			# lower limit of Memristance
	'xmax'		: 9e2, 			# upper limit of Memristance
	'xstep'		: 1,
	'xinitial1'	: 301,
	'xinitial2'	: 302,

	'Parallel_Resistance': True,
	'Polarity'			: 'Up',		# Up or Down, where Up means that the + pole is on the left and Down means that the - pole is on the right
	'Mem': '1',
	'mempos': '1',			# position of the memristor at the branch, 1 is first in respect of the Vin, 2 is second in respect of the Vin,
	'xsweep'			: True,

}



dict_params_mem_Pershin={
	'a'			: 1e5, 		# coefficient, measured in units Ω· V^−1 · s^=1
	'b'			: 1e6, 			# coefficient, measured in units Ω· V^−1 · s^=1
	'Vt'		: 0.8, 			# memristor switching threshold voltage.
	'Mon'		: 2e3,  			# lower limit of Memristance
	'Moff'		: 10e3, 			# upper limit of Memristance
	'Mstep'		: 30,
	'Minitial1'	: 10.1e3,
	'Minitial2'	: 2.1e3,

	'Polarity'			: 'Up',		# Up or Down, where Up means that the + pole is on the left and Down means that the - pole is on the right

	'Mem': '1',
	'mempos': '1',			# position of the memristor at the branch, 1 is first in respect of the Vin, 2 is second in respect of the Vin,
}

dict_params_mem_Stanford={
	'a0'		: 0.25e-9, 		# Atomic hoppic distance, [m]
	'Eag'		: 0.6,		# Activation energy for vacancy generation [eV]
	'Ear'		: 1.5,			# Activation energy for vacancy RECOMBINATION [eV]
	'kB'		: 1.38e-23, 	# Boltzman's constant  [J/K]
	'q'			: 1.602e-19,  	# elementary charge [C]
	'l'			: 12e-9,		# Oxide thickness 	[m]
	'I0'		: 1000e-6,  	# i-v fitting parameter [A]
	'g0'		: 0.25e-9,  	# i-v fitting parameter [m]
	'V0'		: 0.25,  		# i-v fitting parameter [V]
	'vel0'		: 10,  		# Gab dynamics fitting parameter [m/s]
	'gamma0'	: 16,  		# Gab dynamics fitting parameter
	'g1'		: 1.0e-9,  		# Gab dynamics fitting parameter  [m]
	'beta'		: 0.8, 		# Gab dynamics fitting parameter
	'T0'		: 298,  		# Ambient temperature [K]
	'F_min'		: 1.4e9, 		#  minimum field requirement to enhance gap formation, F_min
	'Cth'		: 3.18e-16,		# effective thermal capacitance [J/K]
	'tauth'		: 2.3e-10,  		# effective thermal time constant [s]
	'Rth'		: 2.1e3,			# Thermal resistance K/W
	'gmin'		: 0.2e-9,		# Min gap distance 	[m]
	'gmax'		: 1.78e-9,		# Max gap distance 	[m]
	'gstep'		: 30,
	'ginitial1'	: 0.2e-9,
	'ginitial2'	: 0.1e-9,

	'Polarity'			: 'Up',		# Up or Down, where Up means that the + pole is on the left and Down means that the - pole is on the right

	'Mem': '1',
	'mempos': '1',			# position of the memristor at the branch, 1 is first in respect of the Vin, 2 is second in respect of the Vin,
}


dict_params_mem_TiO2 = {
	'p'			: 2,
	'Ron'		: 1690,
	'Roff'		: 14410,
	'D'			: 10e-9,
	'mun'		: 1e-14,
	'Mmin'		: 1690,  			# lower limit of Memristance
	'Mmax'		: 14410, 			# upper limit of Memristance
	'Mstep'		: 100,
	'Minitial1'	: 14410,
	'Minitial2'	: 14410,
	'Polarity'	: 'Up',		# Up or Down, where Up means that the + pole is on the left and Down means that the - pole is on the right
	'Mem'		: '1',
	'mempos'	: '1',			# position of the memristor at the branch, 1 is first in respect of the Vin, 2 is second in respect of the Vin,


}