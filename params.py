#Parameters (params.py)



#!/usr/bin/python

from numpy import pi, sin
import numpy as np
import datetime

now = datetime.datetime.now()

dict_params_system = {
	'system' :  'Memristor',	# Memristor, M-CNN, CNN, Bridge, Branch
}

dict_params_mem={
	'memristor': 'Stanford',				# JART, NbOx, Pershin, Stanford, VOx
	# #*******************
	# # Input Voltage*****
	# #*******************
	'timedependent'	: True,				# for timedependent input voltages
	'Ampl' 			: 2.1, 				# Amplitude of the Input Voltage
	'freq'			:1e0, # [10, 100, 1000, 10000, 100000],			# Amplitude of the Input Voltage
	# # Vmem 	= Vmemr(t, Ampl, freq)
}

dict_params_CNN={
	'system'	: 'CNN',	# Memristor, M-CNN, CNN
	'noisy'		: False,
	'cell'		: 'deterministic', 	# noisy/deterministic means that the state of the cell is a stochastic/determinstic variable
	'synapses'	: 'deterministic', 	# noisy/deterministic means that the weight of the synapses is a stochastic/determinstic variable
	'outputFunc': 'NbO2', 	# StanNonLin, ReLu, sigmoid, elu, NbO2
	'D'			: 0.0,
	'a00'		: 1,# 3.e-4, #5e-4,#1e-1, 			# coefficient, measured in units Ω· V^−1 · s^=1 5e-4                    real values 10e-4
	'C'			: 1e-7, #1e-5,#1e-6,#1e-6,# [1e-6, 1e-8,1e-9, 1e-10,1e-11], #[1e-11, 1e-9, 1e-7], 			# Capacitance of the C
	'Vsat'		: 0.5, # 0.5, 			# memristor switching threshold voltage.
	'Ry'		: 1,#1e3,  			# Resistance of the outout part
	'z'			: 0*(-12e-4), 			# Factor of the threshold stepsize 4e-4 0*2.1e-3* -1.6e-4, -4.5e-4
	'gln'		: 1,#1e-3,
	'Vxinitial1' : 1,
	'Vxinitial2' : 1,
	'R'			: 1e3,  # Resistance of the CNN without memristor
	'Rs'		: 300.0,  # Resistance in series or in parallel with the memristor
	'R_Ser'		: False,
	'R_Paral'	: False,
	'Vmin'		: -1.6,
	'Vmax'		: 1.6,
	'Vstep'		: 400,
	'isoCNN'	: False,
	'task'		: 'Standard',
	'NumbOfCel' : '2',
	'nb'		: 0,#[0,7],#[0,7,8],#8, #
	'ib0' 		: 0.,#0*1.4e-3,			#1.2e-3,
	'ib' 		: -0.8e-4*0,
	'ia' 		: 0.0,
	'color'		: -1,
}

dict_input_parameters={
'plot_St_dStdt': True,
'plot_solution' : False,
'plot_DRM'		: False,
}

dict_params_basic_elements={
	'R'		: 1000,			# Resistance
	'C'		: 1500e-15,
	'C1'	: 150e-15,
	'C2'	: 230e-15,
	'C3'	: 150e-15,
	'C4'	: 230e-15,
}

dict_params_bridge={
'bridgeCir' 		: False,			# Study the bridge dynamics or not
'idealMemristors'	: True,
'NumberOfMemristors': '2',			# 2 or 4
'Case'				: 'c',
# 'Polarity'			: 'Up',		# Up or Down, where Up means that the + pole is on the left and Down means that the - pole is on the right
'Vinform'			: 'DC',         # Form of the Input Voltage, AC/DC, if AC chose the form of Vin, if DC choose values, see in 'Vin'
# 'Vinsin'			: np.sin(np.logspace(-12, -4,1000)),
# 'same_polarity'		: True,		# Polaroties of the memristors
'oposi_posit'		: True,			# Positions of the memristors
'Resistance'		: 1/(2e-8),			# Resistance of bridge
'Ron'				: 1600,		    # Ron Resistance of memristor
'Roff'				: 60000,		# Roff Resistance of memristor
'Vmeminitial'		:  1.6 * (1600/( 1600+1000)), #Vin * (dict_params_bridge['Ron']/( dict_params_bridge['Ron']+dict_params_bridge['Resistance'])),
# 'Vmeminitial'		:  dict_params_bridge['Ron']/( dict_params_bridge['Ron'] + dict_params_bridge['Resistance'] ) ,				#np.sin(),
'Vin'				:1.6,#[-1.6, -0.4, 0.4, 1.6], # 'pulse0', 	# 'pulse0', # [1.5, -1.5],#'pulse0', #np.linspace(-1.8,1.8, 430),#'sin', # pulse [-1.6, -0.4, 0.4, 1.6], #'sin', #[-1.6, -0.4, 0.4, 1.6], #np.linspace(-1.8,1.8,9),#[-1.8, 1.8], #[ -1.8, -1.5, 0.1, 1.2, 1.90], # np.linspace(-1.8,1.8,1000), #-1.8,#[ -1.8, -1.5, 0.1, 0.2, 0.30],#-10.900,# -1.8,#
# 'Vin'				:[-1.6, -0.4, 0.4, 1.6], # 'pulse0', 	# 'pulse0', # [1.5, -1.5],#'pulse0', #np.linspace(-1.8,1.8, 430),#'sin', # pulse [-1.6, -0.4, 0.4, 1.6], #'sin', #[-1.6, -0.4, 0.4, 1.6], #np.linspace(-1.8,1.8,9),#[-1.8, 1.8], #[ -1.8, -1.5, 0.1, 1.2, 1.90], # np.linspace(-1.8,1.8,1000), #-1.8,#[ -1.8, -1.5, 0.1, 0.2, 0.30],#-10.900,# -1.8,#
# 'Mem'				: 2,			# 2 or 4 depending on the memristor
'freq'				: 1e4, #np.arange(9.0e6, 1.1e7,1e4),#[1.0e4, 1.0e3],#  np.arange(1.0e2, 1.0e3, 10)[1.0e4, 1.0e3],
'Ampl' 				: 1.8, 			# Amplitude of the Input Voltage
}


dict_params_branch={
'NumberOfMemristors': '1',
'NumberOfBranches'	: '2',
'identicalPolarity'	: True,
# 'Polarity'			: 'Up',		# Up or Down, where Up means that the + pole is on the left and Down means that the - pole is on the right
'mempos'			: '1',
'Vinform'			: 'DC',         # Form of the Input Voltage, AC/DC, if AC chose the form of Vin, if DC choose values, see in 'Vin'
'Resistance'		: 1000,			# Resistance of bridge
'identical'			: False,
'Vmeminitial'		: 1.6 * (1600/( 1600+1000)),#  1.6 * (1600/( 1600+1000)), #Vin * (dict_params_bridge['Ron']/( dict_params_bridge['Ron']+dict_params_bridge['Resistance'])),
# 'Vmeminitial'		:  dict_params_bridge['Ron']/( dict_params_bridge['Ron'] + dict_params_bridge['Resistance'] ) ,				#np.sin(),
'Vin'				: 1.6, # 'pulse0', 	# 'pulse0', # [1.5, -1.5],#'pulse0', #np.linspace(-1.8,1.8, 430),#'sin', # pulse [-1.6, -0.4, 0.4, 1.6], #'sin', #[-1.6, -0.4, 0.4, 1.6], #np.linspace(-1.8,1.8,9),#[-1.8, 1.8], #[ -1.8, -1.5, 0.1, 1.2, 1.90], # np.linspace(-1.8,1.8,1000), #-1.8,#[ -1.8, -1.5, 0.1, 0.2, 0.30],#-10.900,# -1.8,#
# 'Vin'				:[-1.6, -0.4, 0.4, 1.6], # 'pulse0', 	# 'pulse0', # [1.5, -1.5],#'pulse0', #np.linspace(-1.8,1.8, 430),#'sin', # pulse [-1.6, -0.4, 0.4, 1.6], #'sin', #[-1.6, -0.4, 0.4, 1.6], #np.linspace(-1.8,1.8,9),#[-1.8, 1.8], #[ -1.8, -1.5, 0.1, 1.2, 1.90], # np.linspace(-1.8,1.8,1000), #-1.8,#[ -1.8, -1.5, 0.1, 0.2, 0.30],#-10.900,# -1.8,#
# 'Mem'				: 2,			# 2 or 4 depending on the memristor
'freq'				: 1e4, #np.arange(9.0e6, 1.1e7,1e4),#[1.0e4, 1.0e3],#  np.arange(1.0e2, 1.0e3, 10)[1.0e4, 1.0e3],
'Ampl' 				: 1.8, 			# Amplitude of the Input Voltage
}


dict_simulation_oscillator={
'single_cell'	: False,
'double_cell'	: True,
'coupled'		: False,
'bifdiag'		: False,
'er'			: 1e-3,
'Rb' 			: 50e3,
'Rline'			: 1e4, #np.arange(1e4,4e5, 1e4),
'Rc' 			: 11e4,
# 'Ib'			: 150e-6,
'Vb'			: 8.0,
'C'				: 1500e-15,
'C1'			: 150e-15,
'C2'			: 230e-15,
'C3'			: 150e-15,
'C4'			: 230e-15,
'Vc1initial'	: 0.01,
'Xmem1initial'	: 301,
'Vc2initial'	: 0.02,
'Xmem2initial'	: 302,
'Vc3initial'	: 0.03,
'Xmem3initial'	: 303,
'Vc4initial'	: 0.04,
'Xmem4initial'	: 304,
}


dict_simulation_params={
# 'idenyinit'	:True,
'solution'	: 'numerical', # symbolic   numerical
'tmin'		: 0.00,			# minimum time of simulations;
'tmax' 		:  1e1,#	10/dict_params_mem['freq'],	#4e-3, # 1e-6,#		# maximum time of simulations;
'logtmin'	: -17,			# minimum time of simulations in log scale;
'logtmax'	:1,			# maximum time of simulations in log scale;

# if dict_params_mem['dict_params_system']=='Memristor':
'tstep' 	: 100000,		# time step  of simulations;
'tstep_brid': 100,		# time step  of simulations for the bridge;
# elif dict_params_mem['dict_params_system']=='Bridge':
# 	'tstep' 	: 100,
}