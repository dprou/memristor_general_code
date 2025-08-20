#Library (Lib.py)


#

#!/usr/bin/python
from numpy import pi, sin
import numpy as np
# import scipy.optimize as optimize
from scipy.optimize import fsolve
from scipy.optimize import root
from scipy.integrate import odeint, solve_ivp
from scipy.special import comb
from scipy import signal
import math
import Memristors
from Memristors import JART_Simplified, NbO2_Mott_Simplified, Pershin_model, Stanford_model, VOx
import params
import params_memristors
from params import dict_params_mem, dict_simulation_params, dict_input_parameters, dict_params_bridge, dict_params_system, dict_params_CNN
from params_memristors import  dict_params_mem_JART, dict_params_mem_Pershin, dict_params_mem_NbO2,  dict_params_mem_VOx
# import Bridge
import time
# import CNN
# from CNN import CNN
# import Bridge
# # import sdeint
# import brainpy as bp
# from jitcsde import y, jitcsde
# import symengine
# bp.__version__
# from mpmath import findroot
# from sympy import I, limit
# from sympy.solvers import solveset
# from sympy.solvers import solve
# from sympy import Symbol, Function, nsolve
# from sympy import sin, cos, exp
# import mpmath
# mpmath.mp.dps = 25
# timedependent=False
#


#
# if not dict_params_bridge['bridgeCir']:
# 	if dict_params_mem['memristor'] == 'JART':
# 		# print(JART_Simplified)
# 		memristor = JART_Simplified(dict_params_mem_JART)
# 		# dict_params_memristor = dict_params_mem_JART
# 		# print(dict_params_memristor)
# 		# print(memristor.oxygenVacancyConcetrationODE())
# 	elif dict_params_mem['memristor'] == 'NbOx':
# 		memristor = NbO2_Mott_Simplified(dict_params_mem_NbO2)
#
# 	elif dict_params_mem['memristor'] == 'VOx':
# 		memristor = VOx(dict_params_mem_VOx)
#
# 	elif dict_params_mem['memristor'] == 'Stanford':
# 		memristor = Stanford_model(dict_params_mem_Stanford)
# 		# dict_params_memristor = dict_params_mem_NbO2
#
# 	elif dict_params_mem['memristor'] == 'Pershin':
# 		memristor = Pershin_model(dict_params_mem_Pershin)
#
# elif dict_params_bridge['bridgeCir'] and dict_params_bridge['NumberOfMemristors']=='2':
# 	if dict_params_bridge['idealMemristors']:
# 		if dict_params_mem['memristor'] == 'JART':
# 			# print(dict_params_mem_JART['Mem'])
# 			memristor1 = JART_Simplified(dict_params_mem_JART)
# 			dict_params_mem_JART.update({'Mem': '2'})
# 			memristor2 = JART_Simplified(dict_params_mem_JART)
# 			# print(dict_params_mem_JART['Mem'])
# 			# print(memristor1.Mem)
# 			# print(memristor2.Mem)
#
# 		# dict_params_memristor = dict_params_mem_JART
# 		# print(dict_params_memristor)
# 		# print(memristor.oxygenVacancyConcetrationODE())
# 		elif dict_params_mem['memristor'] == 'NbOx':
# 			memristor1 = NbO2_Mott_Simplified(dict_params_mem_NbO2)
# 			dict_params_mem_NbO2.update({'Mem': '2'})
# 			memristor2 = NbO2_Mott_Simplified(dict_params_mem_NbO2)
# 		# dict_params_memristor = dict_params_mem_NbO2
#
# 		elif dict_params_mem['memristor'] == 'Pershin':
# 			memristor1 = Pershin_model(dict_params_mem_Pershin)
# 			dict_params_mem_NbO2.update({'Mem': '2'})
# 			memristor2 = Pershin_model(dict_params_mem_Pershin)
# 			# memristor = Pershin_model(dict_params_mem_Pershin)
#
# if dict_params_bridge['bridgeCir']:
# 	bridge = Bridge.Bridge(dict_params_bridge)
# print(memristor1)
if dict_params_system['system']=='CNN' or dict_params_system['system']=='M-CNN':

	cnn = CNN(dict_params_CNN)
	# print('malaka', cnn.nb)


# cnn = CNN(dict_params_CNN)
def smoothstep(x, x_min=0, x_max=1, N=1):
	x = np.clip((x - x_min) / (x_max - x_min), 0, 1)

	result = 0
	for n in range(0, N + 1):
		result += comb(N + n, n) * comb(2 * N + 1, N - n) * (-x) ** n

	result *= x ** (N + 1)

	return result

def Vmemr(t, dict_params_mem, dict_params_memristor):
	if dict_params_mem['timedependent'] and dict_params_bridge['bridgeCir']== False:
		# print('hello', dict_params_mem['Ampl'] * np.sin(2.0 * np.pi * dict_params_mem['freq'] * 2))
		# print(t, np.sin(2.0 * np.pi * dict_params_mem['freq'] * t))
		# print(t,  dict_params_mem['Ampl'] * np.sin(2.0 * np.pi * dict_params_mem['freq'] * t))
		# print(dict_params_mem['freq'])
		return dict_params_mem['Ampl'] * np.sin(2.0 * np.pi * dict_params_mem['freq'] * t)
	# signal.square(  dict_params_mem['freq']*t )

	# np.sin(2*np.pi*dict_params_mem['freq']*t)
	else:
		if dict_params_bridge['bridgeCir']:
			# Vmem = bridge.solutionEq(y, dict_params_mem, dict_params_mem_JART, dict_params_bridge)
			Vmem = bridge.solutionEq(t, y, dict_params_mem,  dict_params_mem_JART, dict_params_bridge)
			return Vmem
		else:
			return dict_params_memristor['Vmem']

	# # print('hallo')
		# # print(Vmem)
		# # if dict_params_bridge['Mem']==2:
		# # 	Vmem=Vmem
		# # 	# print('Vmem2=',Vmem)
		# # 	# time.sleep(0.1)
		# # elif dict_params_bridge['Mem']==4:
		# # 	Vmem=-Vmem
		# # 	# print('Vmem4=',Vmem)
		# # 	# time.sleep(0.1)
		#
		# # print(Vmem)
		# else:
		# 	# print('hallo2')
		# 	Vmem = Vmemr(t, dict_params_mem, dict_params_mem_JART)
		# 	# print(Vmem)
		# 	if isinstance(Vmem, list):
		# 		Vmem = np.array(Vmem)
		# if Vmem == None:
		# 	# print('hallo')
		# 	Vmem = dict_params_bridge['Vmeminitial']
		# # print(Vmem)
		# # Vmem = 4
		# #
		# # #
		# if dict_params_bridge['bridgeCir']:
		# 	if dict_params_bridge['Mem'] == 2:
		# 		Vmem = Vmem
		# 	if dict_params_bridge['Mem'] == 4:
		# 		# Vmem = -Vmem
		# 		if dict_params_bridge['same_polarity']:
		# 			Vmem = Vmem
		# 		else:
		# 			Vmem = -Vmem




def odetosolveMem(t, y, dict_params_mem, dict_params_memristor, memristor):
	# Vmem = np.sin(t)
	if dict_params_mem['timedependent']:
		# print('hello', dict_params_mem['Ampl'] * np.sin(2.0 * np.pi * dict_params_mem['freq'] * t))
		# Vmem = dict_params_mem['Ampl'] * np.sin(2.0 * np.pi * dict_params_mem['freq'] * t)
		Vmem = Vmemr(t, dict_params_mem, dict_params_memristor)
		# Vmem =100*t
		# print(t,Vmem)

		# time.sleep(0.1)
	# signal.square(  dict_params_mem['freq']*t )
	# np.sin(2*np.pi*dict_params_mem['freq']*t)

	# Vmem  = Vmemr(t, dict_params_mem, dict_params_memristor)
	# print(' sa',Vmem)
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
	if Vmem != None:
		# if dict_params_bridge['NumberOfMemristors']=='1':
		# 				  StateEquation(self, t, y, Vmem)
		# print(memristor)
		dydt = memristor.StateEquation(t, y, Vmem)['dydt']
		return dydt

def OdeBridge(t, y, dict_params_mem, dict_params_memristor, dict_params_bridge):

	if dict_params_bridge['bridgeCir'] and dict_params_bridge['Vinform']=='DC':
			# Vmem = bridge.solutionEq(y, dict_params_mem, dict_params_mem_JART, dict_params_bridge)
		Vmem = bridge.solutionEq(t, y, dict_params_mem,  dict_params_memristor, dict_params_bridge)
		# print('Vmem=', Vmem)
		# time.sleep(2)
	elif dict_params_bridge['bridgeCir'] and dict_params_bridge['Vinform']!='DC':
			# print('Hallo', dict_params_bridge)
		Vin = bridge.VinForm(t, dict_params_bridge)
			# print(Vin)
		if dict_params_bridge['Vmeminitial']==0:
			dict_params_bridge.update({'Vmeminitial': Vin*( dict_params_bridge['Ron']/( dict_params_bridge['Ron'] + dict_params_bridge['Resistance'] ) )} )
				# print('hallo')
			# Vmem = bridge.solutionEq(y, dict_params_mem, dict_params_mem_JART, dict_params_bridge)
		Vmem = bridge.solutionEq(t, y, dict_params_mem,  dict_params_memristor, dict_params_bridge)
		dict_params_bridge.update({'Vmeminitial': Vmem})

	# print(Vmem)
	# 	time.sleep(2)
	else:
		Vmem= dict_params_memristor['Vmem']

	if dict_params_bridge['NumberOfMemristors'] == '2':
	# print('s')
	# 	print('Vin', dict_params_bridge['Vin'])
	# 	print('Vin=',dict_params_bridge['Vin'],'Vmem=',Vmem,'y=',y, 't=', t )
		# time.sleep(0.05)
		if dict_params_memristor['Mem'] == '1':

			dydt = memristor1.StateEquation(t, y, Vmem, dict_params_memristor)['dydt']
		elif dict_params_memristor['Mem'] == '2':
			dydt = memristor2.StateEquation(t, y, Vmem, dict_params_memristor)['dydt']

		return dydt

	elif dict_params_bridge['NumberOfMemristors'] == '4':
# print('s')
		if dict_params_memristor['Mem'] == '1':
			dydt = memristor1.StateEquation(t, y[0], Vmem, dict_params_memristor)['dydt']
		elif dict_params_memristor['Mem'] == '2':
			dydt = memristor2.StateEquation(t, y[1], Vmem, dict_params_memristor)['dydt']
		elif dict_params_memristor['Mem'] == '3':
			dydt = memristor3.StateEquation(t, y[2], Vmem, dict_params_memristor)['dydt']
		elif dict_params_memristor['Mem'] == '4':
			dydt = memristor4.StateEquation(t, y[3], Vmem, dict_params_memristor)['dydt']

		return dydt



def OdeBranch(t, y, branch, memristor):

	if branch.Vinform == 'DC':
			# Vmem = bridge.solutionEq(y, dict_params_mem, dict_params_mem_JART, dict_params_bridge)
		V = branch.solutionEq(t, y, y)
		# print('Vmem=', Vmem)
		# time.sleep(2)
	elif  branch.Vinform !='DC':
			# print('Hallo', dict_params_bridge)
		Vin = branch.VinForm(t)
		if branch.ini == 0.0:
			branch.ini = Vin*( memristor.Ron/memristor.Ron + branch.Resistance )

		V = branch.solutionEq(t, y)
		branch.ini = Vmem

	# print(Vmem)
	# 	time.sleep(2)
	else:
		Vmem = memristor.Vmem


	if branch.NumberOfMemristors == '1' and hasattr(branch.element2, 'mempos'):
		# if memristor.Polarity == '+-':
		Vmem = memristor.Polarity*V
		# elif memristor.Polarity == '-+':
			# Vmem = -V


	elif branch.NumberOfMemristors == '1' and hasattr(branch.element1, 'mempos'):
		# if branch.element2.Polarity == '+-':
		# 	Vmem = self.Vin - V
		# elif branch.element2.Polarity == '-+':
		# 	Vmem = self.Vin + V
		Vmem = self.Vin - memristor.Polarity * V
	elif branch.NumberOfMemristors == '2':
		  # Voltage dropped accross element 1

		V2 = V  # Voltage dropped accross element 2

		if branch.element1.Polarity == '+-' and branch.element2.Polarity == '+-':
			Vmem1 = Vin - V
			Vmem2 = V
		elif branch.element1.Polarity == '-+' and branch.element2.Polarity == '+-':
			Vmem1 = - (Vin - V )
			Vmem2 = V
		elif branch.element1.Polarity == '+-' and branch.element2.Polarity == '-+':
			Vmem1 = Vin - V
			Vmem2 = -V
		elif branch.element1.Polarity == '-+' and branch.element2.Polarity == '-+':
			Vmem1 = -(Vin - V)
			Vmem2 = -V





	if branch.NumberOfMemristors == '1' and hasattr(branch.element1, 'mempos'):
	# print('s')
	# 	print('Vin', dict_params_bridge['Vin'])
	# 	print('Vin=',dict_params_bridge['Vin'],'Vmem=',Vmem,'y=',y, 't=', t )
		# time.sleep(0.05)
		dydt = branch.element1.StateEquation(t, y, Vmem)['dydt']

	elif branch.NumberOfMemristors == '1' and hasattr(branch.element2, 'mempos'):

		dydt = branch.element2.StateEquation(t, y, Vmem)['dydt']

	elif self.NumberOfMemristors == '2':
		dy1dt = branch.element1.StateEquation(t, y, Vmem1)['dydt']
		dy2dt = branch.element2.StateEquation(t, y, Vmem2)['dydt']

		dydt = [dy1dt, dy2dt]

	return dydt



# t, y, State, dict_params_mem, dict_params_memristor
def odetosolveCNN(t, y, State, memristor, cnn):
	# Vmem = np.sin(t)
	# print('cnn.isoCNN', cnn.isoCNN)
	# Vmem  = 0.4
	# if not np.isnan(oxygenVacancyConcetrationODE(t, y, dict_params_mem, dict_params_bridge)['dydt']):
	# print(ImemPolarity(Vmem, y, dict_params_mem, dict_params_bridge))
	# print(dict_params_mem['memristor'])
	# print(dict_params_mem_JART)
	if dict_params_system['system'] == 'CNN' and cnn.isoCNN:
		# print('ad')
		dydt = cnn.CellStateODE(t, y,  State, memristor)['dydt']
		return dydt
	elif dict_params_system['system'] == 'CNN' and cnn.isoCNN==False:
		iw1 = 1*0
		iw2 = -1*0
		iw3 = 1*0
		iw4 = -1*0
		a11 = 1.
		a22 = 1.
		a33 = 1.
		a44 = 1.
		a12 = 1.
		a14 = -1.
		a21 = -1.
		a23 = 1.
		a32 = 1.
		a34 = -1.
		a41 = -1
		a43 = 1.
		# ini = 301
		# print(ini)
		# state1 = cnn.solutionEq(t, y[0], ini)
		# state2 = cnn.solutionEq(t, y[1], ini)
		# print(state1)
		dy1dt =( - y[0]/cnn.R + a11 * cnn.outputF(y[0], y[4])  + a12 * cnn.outputF(y[1], y[5]) + a14 * cnn.outputF(y[3], y[7]) + iw1 ) / cnn.C
		dy2dt = (- y[1] /cnn.R + a22 * cnn.outputF(y[1], y[5])  + a21 * cnn.outputF(y[0], y[4]) + a23 * cnn.outputF(y[2], y[6]) + iw2) / cnn.C
		# print(t, y[2], y[0])
		dy3dt = (- y[2] / cnn.R + a33 * cnn.outputF(y[2], y[6]) + a32 * cnn.outputF(y[1], y[5])+ a34 * cnn.outputF(y[3], y[7]) + iw3) / cnn.C
		dy4dt = (- y[3] / cnn.R + a44 * cnn.outputF(y[3], y[7]) + a43 * cnn.outputF(y[2], y[6]) + a41 * cnn.outputF(y[0], y[4]) + iw4) / cnn.C
		# print(t, y[2], y[0])
		dy5dt = memristor.StateEquation(t, y[4], y[0])['dydt']
		dy6dt = memristor.StateEquation(t, y[5], y[1])['dydt']
		dy7dt = memristor.StateEquation(t, y[6], y[2])['dydt']
		dy8dt = memristor.StateEquation(t, y[7], y[3])['dydt']
		# print('hallo')
		return [dy1dt, dy2dt, dy3dt, dy4dt, dy5dt, dy6dt, dy7dt, dy8dt]
	# if dict_params_system['system'] == 'CNN':
	# 	# print('ad') CellStateODE(self, t, y, State, memristor)
	# 	dydt = cnn.CellStateODE(t, y,  State, memristor)['dydt']
	# 	return dydt
	if dict_params_system['system']=='M-CNN':
		# print('add')
								# t, y,  State, dict_params_mem, dict_params_memristor
		if cnn.R_Ser:
			Vm = y[0]/(1+memristor.conductance(y[1])*cnn.Rs)
		else:
			Vm = y[0]
		# Vm = y[0] *( memristor.conductance(State)  /(memristor.conductance(State)*self.Rs+1))/( memristor.conductance(y[1]))
		dy1dt = cnn.CellStateODE(t, y[0], y[1], memristor)['dydt']
		dy2dt = memristor.TemperatureStateEquationdydt( Vm,  y[1])
		# print(dydt)
		# G =	cnn.CellStateODE(t, y, 0, dict_params_mem, dict_params_memristor)['G']
		# G = (memristor.conductance(y[1]) * (1 + memristor.conductance(y[1]) * self.Rs)) / ( memristor.conductance(y[1]) * self.Rs + 1)

		return [dy1dt, dy2dt]



# def odetosolveCNN(t, y, State, memristor, cnn):
# 	# Vmem = np.sin(t)
# 	# Vmem  = 0.4
# 	# if not np.isnan(oxygenVacancyConcetrationODE(t, y, dict_params_mem, dict_params_bridge)['dydt']):
# 	# print(ImemPolarity(Vmem, y, dict_params_mem, dict_params_bridge))
# 	# print(dict_params_mem['memristor'])
# 	# print(dict_params_mem_JART)
#
# 	if dict_params_system['system'] == 'CNN' and cnn.isoCNN:
# 		# print('ad') CellStateODE(self, t, y, State, memristor)
# 		dydt = cnn.CellStateODE(t, y,  State, memristor)['dydt']
# 		return dydt
# 	elif dict_params_system['system'] == 'CNN' and cnn.isoCNN==False:
# 		iw1 = 0
# 		iw2 = 0
# 		a11 = 1
# 		a22 = 1
# 		a12 = 1
# 		a21 = 1
# 		ini = 501
# 		print(ini)
# 		state1 = cnn.solutionEq(t, y[0], ini)
# 		state2 = cnn.solutionEq(t, y[1], ini)
# 		dy1dt =( - y[0]/cnn.R + a11 * cnn.outputF(y[0], state1) + a12 * cnn.outputF(y[1], state2) + iw1 ) / cnn.C
# 		dy2dt = (- y[1] / cnn.R + a22 * cnn.outputF(y[1], state2) + a21 * cnn.outputF(y[0], state1) + iw2) / cnn.C
# 		print('hallo')
# 		return [dy1dt, dy2dt]
# 	if dict_params_system['system']=='M-CNN':
# 		# print('add')
# 								# t, y,  State, dict_params_mem, dict_params_memristor
# 		if cnn.R_Ser:
# 			Vm = y[0]/(1+memristor.conductance(y[1])*cnn.Rs)
# 		else:
# 			Vm = y[0]
# 		# Vm = y[0] *( memristor.conductance(State)  /(memristor.conductance(State)*self.Rs+1))/( memristor.conductance(y[1]))
# 		dy1dt = cnn.CellStateODE(t, y[0], y[1], memristor)['dydt']
# 		dy2dt = memristor.TemperatureStateEquationdydt( Vm,  y[1])
# 		# print(dydt)
# 		# G =	cnn.CellStateODE(t, y, 0, dict_params_mem, dict_params_memristor)['G']
# 		# G = (memristor.conductance(y[1]) * (1 + memristor.conductance(y[1]) * self.Rs)) / ( memristor.conductance(y[1]) * self.Rs + 1)
#
# 		return [dy1dt, dy2dt]




def sigma(x, t, cnn):
	# print(cnn.__dict__)
	# print(cnn.noisy)
	# print(cnn.noisy)
	if cnn.synapses=='noisy' and cnn.cell=='noisy':
		sigma1 = np.sqrt(2 * cnn.D)
		sigma2 = np.sqrt(2 * cnn.D)
		return [sigma1, sigma2]
	elif cnn.synapses == 'noisy' and cnn.cell == 'deterministic':
		sigma = np.sqrt(2 * cnn.D)
		# print(sigma)
		return np.diag([sigma, 0])
	elif cnn.synapses == 'deterministic' and cnn.cell == 'noisy':
		sigma = np.sqrt(2 * cnn.D)
		return [0, sigma]
	else:
		return [0,0]


def solutionODE(t, tmin, tmax, yinitial, dict_params_mem, dict_params_memristor, dict_params_bridge, memristor=0, cnn=0, branch = 0):
	# Vmem = np.sin(t)
	# Vmem  = 0.4
	# print(dict_params_mem)
	# print('gamiesai', cnn.nb)

	# print(yinitial)
	# print('CNN', cnn.isoCNN)
	if dict_params_system['system']=='Memristor':
		# print(t)
		if dict_params_mem['memristor'] == 'Stanford':
			# print('ksad')
			sol = solve_ivp(odetosolveMem, [tmin, tmax], [yinitial], method='LSODA', t_eval=t, args=(dict_params_mem, dict_params_memristor, memristor), rtol=1e-13, max_step=1./(1000*dict_params_mem['freq']))  # LSODA  max_step=1./(1000*dict_params_mem['freq']), , max_step=1./(10*dict_params_mem['freq'])
		else:
			sol = solve_ivp(odetosolveMem, [tmin, tmax], [yinitial], method='LSODA', t_eval=t,
							args=(dict_params_mem, dict_params_memristor, memristor), rtol=1e-14)

		# print(sol.t, sol.y)
		# time.sleep(0.001)
	elif dict_params_system['system']=='CNN':
		# print('CNN')
		if cnn.isoCNN:
			sol = solve_ivp(odetosolveCNN, [tmin, tmax], [yinitial], method='LSODA', t_eval=t, args=(0.0, memristor, cnn), rtol=1e-11)  # LSODA  max_step=1./(1000*dict_params_mem['freq']), , max_step=1./(10*dict_params_mem['freq'])

		elif cnn.isoCNN==False:
			print(yinitial)
			sol = solve_ivp(odetosolveCNN, [tmin, tmax], yinitial, method='LSODA', t_eval=t, args=(0.0, memristor, cnn), rtol=1e-5)
	elif dict_params_system['system']=='M-CNN':
		# yinitial=[yinitial1, yinitial2]
		# print('hs', tmax)
		if cnn.noisy == False:

			sol = solve_ivp(odetosolveCNN, [tmin, tmax], yinitial, method='LSODA', t_eval=t, args=(0, memristor, cnn), rtol=1e-9)  # LSODA  max_step=1./(1000*dict_params_mem['freq']), , max_step=1./(10*dict_params_mem['freq'])

		################################# Noisy CNNs   #################################
		################################# Check the Julia Code #################################

		elif cnn.noisy == True and cnn.synapse == 'noisy' and cnn.cell == 'deterministic':

			print('Go to Julia')
			sys.exit()

	elif dict_params_system['system']=='Bridge':
		sol = solve_ivp(OdeBridge, [tmin, tmax], [yinitial], method='LSODA', t_eval=t, args=(dict_params_mem, dict_params_memristor, dict_params_bridge), rtol=1e-9, atol=1e-6) # LSODA  max_step=1./(1000*dict_params_mem['freq']), , max_step=1./(10*dict_params_mem['freq'])

	elif dict_params_system['system']=='Branch':
		sol = solve_ivp(OdeBranch, [tmin, tmax], [yinitial], method='LSODA', t_eval=t, args=(branch, memristor), rtol=1e-9, atol=1e-6)
	# print(dict_params_mem_JART) OdeBranch(t, y, branch, memristor)
	# print(sol)
	# print('hallo', dict_params_bridge['Vin'])

	if sol.success:
		# print(sol.y)
		if dict_params_mem['memristor'] == 'Stanford':
			# sol.y = np.clip(sol.y,dict_params_memristor['gmin'], dict_params_memristor['gmax'])
			sol.y[sol.y < dict_params_memristor['gmin']] = dict_params_memristor['gmin']
			sol.y[sol.y > dict_params_memristor['gmax']] = dict_params_memristor['gmax']
		if dict_params_mem['memristor'] == 'JART':
			sol.y[sol.y<dict_params_memristor['Ndmin']]=dict_params_memristor['Ndmin']+0.0001
			sol.y[sol.y>dict_params_memristor['Ndmax']]=dict_params_memristor['Ndmax']-0.0001
		return sol
	else:
		print('false',sol.y)
def noisySDEsolver(t, dict_simulation_params, memristor=0, cnn=0):
	dt = .00001  # Time step.
	n = int(dict_simulation_params['tmax'] / dt)  # Number of time steps.
	v_x = np.ones(n)
	T = np.linspace(310.0,310.0,n)
	sqrtdt = np.sqrt(dt)
	sigma = np.sqrt(2 * cnn.D)
	for i in range(n - 1):
		# print(cnn.CellStateODE(t, v_x[i], T[i], memristor)['dydt'])
		v_x[i + 1] = cnn.CellStateODE(t, v_x[i], T[i], memristor)['dydt'] + sqrtdt *sigma* np.random.normal(0.0, 1.0)

		Vm = v_x[i] / (1 + memristor.conductance(T[i]) * cnn.Rs)
		T[i + 1] = memristor.TemperatureStateEquationdydt( Vm,  T[i])
	return [v_x,T]
	# sol = sdeint.itoint(odetosolveCNN, cnn.sigma, yinitial, t)
	# print(odetosolveCNN, sigma)
	# integral = bp.sdeint(f, 0.9, method='srk1w1')
	# print(integral)
	# sol = bp.IntegratorRunner(integral,	monitors=['x', 'y'],inits=[yinitial],dt=0.001 )
	# sol.run(50.)
def noisy(t, yinitial, memristor=0, cnn=0):

	# dxdt = lambda x, t, y: cnn.CellStateODE(t, x, y, memristor)['dydt']
	# dydt = lambda y, t, x: memristor.TemperatureStateEquationdydt(x / (1 + memristor.conductance(y) * cnn.Rs), y)
	# f = bp.JointEq(dx, dy)
	# f = [dxdt, dydt]
	ρ = 28
	σ = 10
	β = symengine.Rational(8, 3)
	p = 0.1

	f = [
		σ * (y[1] - y[0]),
		y(0) * (ρ - y(2)) - y(1),
		y(0) * y(1) - β * y(2)
	]

	g = [p * x(i) for i in range(3)]
	# f = [cnn.CellStateODE(t, x, y, memristor)['dydt'],
	# 	 memristor.TemperatureStateEquationdydt(x / (1 + memristor.conductance(y) * cnn.Rs), y)]
	# g = sigma(cnn)
	# print(sigma)
	SDE = jitcsde(f, g)

	initial_state = numpy.random.random(3)
	SDE.set_initial_value(yinitial, 0.0)

	data = []
	tim = []
	for time in numpy.linspace(dict_simulation_params['tmin'], dict_simulation_params['tmax'],
							   dict_simulation_params['tstep']):
		data.append(SDE.integrate(time))
		# print(SDE.integrate(time))
		# print(SDE.integrate(time)[0],SDE.integrate(time)[1],SDE.integrate(time)[2])
		tim.append(time)
	numpy.savetxt("timeseries.dat", data)
	x = [item[0] for item in data]
	y = [item[1] for item in data]
	return [x, y]
	# f = bp.JointEq(dxdt, dydt)
	#
	# system = bp.sdeint(f,g,
	# 				   intg_type=bp.integrators.ITO_SDE,
	# 				   wiener_type=bp.integrators.SCALAR_WIENER,
	# 				   method='milstein')
	# # , JAX_TRACEBACK_FILTERING='OFF'
	# runner = bp.IntegratorRunner(
	# 	system, monitors=['x', 'y'], inits=yinitial, dt=0.1
	# )
	# runner.run(50.)
	# return [runner.mon.x[:, 0], runner.mon.y[:, 0]]

def odetosolveNoisyCNN(x, t, memristor, cnn):
	# Vmem = np.sin(t)
	# Vmem  = 0.4
	# if not np.isnan(oxygenVacancyConcetrationODE(t, y, dict_params_mem, dict_params_bridge)['dydt']):
	# print(ImemPolarity(Vmem, y, dict_params_mem, dict_params_bridge))
	# print(dict_params_mem['memristor'])
	# print(dict_params_mem_JART)
	if dict_params_system['system']=='M-CNN':
		# print('add')
								# t, y,  State, dict_params_mem, dict_params_memristor
		Vm = x[0]/(1+memristor.conductance(x[1])*cnn.Rs)
		# Vm = y[0] *( memristor.conductance(State)  /(memristor.conductance(State)*self.Rs+1))/( memristor.conductance(y[1]))
		dy1dt = cnn.CellStateODE(t, x[0], x[1], memristor)['dydt']
		# print(dy1dt)
		dy2dt = memristor.TemperatureStateEquationdydt( Vm,  x[1])
		# print(dydt)
		return [dy1dt, dy2dt]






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

#
#
# print()
# def solutionEq(state, dict_params_mem, dict_params_memristor, dict_params_bridge):
# 		# Vmem = np.sin(t)
# 		# Vmem  = 0.4
# 		# print(Nd)
# 		# time.sleep(0.1)
# 		# print(Nd)
# 	if dict_params_bridge['bridgeCir']:
# 		ini = dict_params_bridge['Vmeminitial']
# 		soleq = optimize.root(bridge.SolverVmem, ini, args=(state, dict_params_mem, dict_params_memristor, dict_params_bridge), tol=1e-7, method='hybr')
#
# 		# print(dict_params_bridge['Mem'])
# 	if soleq.success == True:
# 			# print(soleq)
# 			# print('x=',soleq.x)
# 		if not soleq.x == None:
# 				# print(soleq.x)
# 				# time.sleep(10)
# 			return soleq.x
# 	else:
# 		print('αι γαμησου')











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










# def solutionEq(Nd, dict_params_mem, dict_params_bridge, dict_simulation_params):
# 	# Vmem = np.sin(t)
# 	# Vmem  = 0.4
# 	# print(Nd)
# 	# time.sleep(0.1)
# 	# print(Nd)
# 	ini = dict_params_bridge['Vmeminitial']
# 	soleq =  optimize.root(SolverVmem, ini, args=(Nd, dict_params_mem, dict_params_bridge), tol=1e-7, method='hybr')
#
# 	# print(dict_params_bridge['Mem'])
# 	if soleq.success == True:
# 		# print(soleq)
# 		# print('x=',soleq.x)
# 		if not soleq.x==None:
#
# 			# print(soleq.x)
# 			# time.sleep(10)
# 			return soleq.x
# 	else:
# 		print('αι γαμησου')
#
#
