#Library (Lib.py)


#

#!/usr/bin/python
from numpy import pi, sin
import numpy as np
import sympy
from sympy import solve, nroots, I
from sympy.abc import q
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider, Button, RadioButtons
from scipy.signal import sawtooth
from scipy.signal import square
import scipy.optimize as optimize
from scipy.optimize import fsolve
from scipy.optimize import root
from scipy.integrate import odeint, solve_ivp
from scipy.special import comb
from scipy import signal
import math
import Memristors
from Memristors import JART_Simplified, NbO2_Mott_Simplified, Pershin_model
import params
from params import dict_params_mem, dict_simulation_params, dict_params_mem_JART, dict_input_parameters, dict_params_bridge, dict_params_mem_NbO2, dict_params_mem_Pershin, dict_params_system
import time
import CNN
from CNN import CNN
# from mpmath import findroot
# from sympy import I, limit
# from sympy.solvers import solveset
# from sympy.solvers import solve
# from sympy import Symbol, Function, nsolve
# from sympy import sin, cos, exp
# import mpmath
# mpmath.mp.dps = 25
# timedependent=False

if dict_params_mem['memristor'] == 'JART':
	# print(JART_Simplified)
	memristor = JART_Simplified(dict_params_mem_JART)
	# dict_params_memristor = dict_params_mem_JART
	# print(dict_params_memristor)
	# print(memristor.oxygenVacancyConcetrationODE())
elif dict_params_mem['memristor'] == 'NbOx':
	memristor = NbO2_Mott_Simplified(dict_params_mem_NbO2)
	# dict_params_memristor = dict_params_mem_NbO2

elif dict_params_mem['memristor'] == 'Pershin':
	memristor = Pershin_model(dict_params_mem_Pershin)

def smoothstep(x, x_min=0, x_max=1, N=1):
	x = np.clip((x - x_min) / (x_max - x_min), 0, 1)

	result = 0
	for n in range(0, N + 1):
		 result += comb(N + n, n) * comb(2 * N + 1, N - n) * (-x) ** n

	result *= x ** (N + 1)

	return result




def odetosolveMem(t, y, dict_params_mem, dict_params_memristor, dict_params_bridge):
	# Vmem = np.sin(t)
	# Vmem  = 0.4
	# if not np.isnan(oxygenVacancyConcetrationODE(t, y, dict_params_mem, dict_params_bridge)['dydt']):
	# print(ImemPolarity(Vmem, y, dict_params_mem, dict_params_bridge))
	# print(dict_params_mem['memristor'])
	# print(dict_params_mem_JART)
	# if dict_params_mem['memristor']=='JART':
	# 	# print(dict_params_mem['memristor'])
	# 	# print(Memristors.JART_Simplified.Vmemr(0.01, dict_params_mem, dict_params_mem_JART))
	#
	# 	# print('sasf')						oxygenVacancyConcetrationODE
	# 	dydt = memristor.oxygenVacancyConcetrationODE(t, y, dict_params_mem, dict_params_memristor, dict_params_bridge)['dydt']
	# elif dict_params_mem['memristor']=='NbOx':
	# 	dydt = memristor.TemperatureStateEquation(t, y, dict_params_mem,  dict_params_memristor, dict_params_bridge)['dydt']
	# elif dict_params_mem['memristor']=='Pershin':
	# 	dydt = memristor.StateEquation(t, y, dict_params_mem,  dict_params_memristor, dict_params_bridge)['dydt']

	dydt = memristor.StateEquation(t, y, dict_params_mem,  dict_params_memristor, dict_params_bridge)['dydt']
	return dydt


def odetosolveCNN(t, y, dict_params_CNN):
	# Vmem = np.sin(t)
	# Vmem  = 0.4
	# if not np.isnan(oxygenVacancyConcetrationODE(t, y, dict_params_mem, dict_params_bridge)['dydt']):
	# print(ImemPolarity(Vmem, y, dict_params_mem, dict_params_bridge))
	# print(dict_params_mem['memristor'])
	# print(dict_params_mem_JART)
	if dict_params_system['system'] == 'CNN':
		dydt = CNN.CellStateODE(t, y, dict_params_CNN)['dydt']
	if dict_params_system['system']=='M-CNN':
		dydt = CNN.CellStateODE(t, y, dict_params_CNN)['dydt']

	return dydt



def solutionODE(t, tmin, tmax, yinitial, dict_params_mem, dict_params_memristor, dict_params_bridge, dict_params_CNN, dict_params_system):
	# Vmem = np.sin(t)
	# Vmem  = 0.4

	if dict_params_system['system']=='CNN':
		sol = solve_ivp(odetosolveCNN, [tmin, tmax], [yinitial], method='LSODA', t_eval=t, args=(dict_params_CNN), rtol=1e-9)  # LSODA  max_step=1./(1000*dict_params_mem['freq']), , max_step=1./(10*dict_params_mem['freq'])
	elif dict_params_system['system']=='Memristor':
		sol = solve_ivp(odetosolveMem, [tmin, tmax], [yinitial], method='LSODA', t_eval=t, args=(dict_params_mem, dict_params_memristor, dict_params_bridge), rtol=1e-9)  # LSODA  max_step=1./(1000*dict_params_mem['freq']), , max_step=1./(10*dict_params_mem['freq'])
	elif dict_params_system['system']=='M-CNN':
		sol = solve_ivp(odetosolveMem, [tmin, tmax], [yinitial], method='LSODA', t_eval=t, args=(dict_params_mem, dict_params_memristor, dict_params_bridge), rtol=1e-9)  # LSODA  max_step=1./(1000*dict_params_mem['freq']), , max_step=1./(10*dict_params_mem['freq'])
	elif dict_params_system['system']=='Bridge':
		sol = solve_ivp(odetosolveMem, [tmin, tmax], [yinitial], method='LSODA', t_eval=t, args=(dict_params_mem, dict_params_memristor, dict_params_bridge), rtol=1e-9)  # LSODA  max_step=1./(1000*dict_params_mem['freq']), , max_step=1./(10*dict_params_mem['freq'])

	# print(dict_params_mem_JART)

	# print(sol.y)
	if sol.success:
		if dict_params_mem['memristor'] == 'JART':
			sol.y[sol.y<dict_params_memristor['Ndmin']]=dict_params_memristor['Ndmin']+0.0001
			sol.y[sol.y>dict_params_memristor['Ndmax']]=dict_params_memristor['Ndmax']-0.0001
		return sol





def SolverVolat(y,  x, dict_params_mem_NbO2):
	# print(Vmem)
	"""y is the variable for which we will solve the equation, for a NbOx memristor we need to solve the equation in respect of temperature or voltage depending on the input
	so y = Vmem and x = Temperature
	or y = Temperature and x = Vmem
	"""
	eq = memristor.TemperatureStateEquationdydt(y, x, dict_params_mem_NbO2)

	return eq




def solutionEqVolatileMem(x, dict_params_mem_NbO2):
	ini = dict_params_mem_NbO2['Tinitial1']

	soleq =  optimize.root(SolverVolat, ini, args=(x, dict_params_mem_NbO2), tol=1e-16, method='lm')
	# print(soleq)
	if soleq.success == True:
		# print(soleq)
		# print(soleq.x)
		# print('x=',soleq.x)
		if not soleq.x==None:

			# print(soleq.x)
			# time.sleep(10)

			return soleq.x













def SolverVmem(Vmem, Nd, dict_params_mem, dict_params_bridge):
	# print(Vmem)

	# 		Imemristor  = -Imem(-Vmem, Nd, dict_params_mem)
	Imemristor  = 	ImemPolarity(Vmem, Nd, dict_params_mem, dict_params_bridge)
	# if dict_params_bridge['Mem']==2:
	# 	# print('Mem2')
	# 	Vmem=Vmem
	# 	# Imemristor  = Imem(Vmem, Nd, dict_params_mem)
	# 	# print('Imemristor2=',Imemristor)
	# #
	# elif dict_params_bridge['Mem']==4:
	# 	# print('Mem4')
	#
	# 	if dict_params_bridge['same_polarity']:
	# 		Vmem=Vmem
	# # 		Imemristor  = Imem(Vmem, Nd, dict_params_mem)
	# 	else:
	# 		Vmem=-Vmem

	if not math.isnan(Imemristor):
		# print('Imemristor4=',Imemristor)

		eq = Vmem - dict_params_bridge['Vin'] + Imemristor*dict_params_bridge['Resistance']
		return eq
		# print('Imemristor4=',Imemristor)



def solutionEq(Nd, dict_params_mem, dict_params_bridge, dict_simulation_params):
	# Vmem = np.sin(t)
	# Vmem  = 0.4
	# print(Nd)
	# time.sleep(0.1)
	# print(Nd)
	ini = dict_params_bridge['Vmeminitial']
	soleq =  optimize.root(SolverVmem, ini, args=(Nd, dict_params_mem, dict_params_bridge), tol=1e-7, method='hybr')

	# print(dict_params_bridge['Mem'])
	if soleq.success == True:
		# print(soleq)
		# print('x=',soleq.x)
		if not soleq.x==None:

			# print(soleq.x)
			# time.sleep(10)
			return soleq.x
	else:
		print('αι γαμησου')


