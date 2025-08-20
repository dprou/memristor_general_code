## @package Memristors library
#  Documentation for this module.
#
#  authors: Dimitris Prousalis,

#!/usr/bin/python
# from __future__ import division
# from __future__ import print_function

import sys
import gc
import inspect
from typing import Tuple, Optional, Union, Any
import sympy as sy
import numpy as np
from sympy import series
from scipy.special import comb
#cimport numpy as np
#cimport cython
# import networkx as nx
# from scipy.signal import sawtooth
# from scipy.signal import square
# from scipy.stats import cauchy
# from scipy.integrate import solve_ivp

#import matplotlib
# import matplotlib.pyplot as plt
import datetime
import time

# from sim_pll import setup

import params
import params_memristors
from params import dict_params_mem, dict_simulation_params, dict_input_parameters, dict_params_bridge, dict_params_system,dict_params_CNN
from params_memristors import  dict_params_mem_JART, dict_params_mem_Pershin, dict_params_mem_NbO2,  dict_params_mem_VOx


# import Lib
# from Lib import Vmemr
# import LibDP
# from LibDP import Vmemr, solutionEq
# import Bridge
# from Bridge import Bridge
''' Enable automatic carbage collector '''
gc.enable()
np.seterr('raise')

# %%cython --annotate -c=-O3 -c=-march=native

'''Memristors library
authors: Dimitris Prousalis,
'''


def stepfunc(x):
	if x <= 0:
		return -1
	else:
		return 1

def smoothstep(x, x_min, x_max, N=10):
	x = np.clip((x - x_min) / (x_max - x_min), 0, 1)

	result = 0
	for n in range(0, N + 1):
		result += comb(N + n, n) * comb(2 * N + 1, N - n) * (-x) ** n

	result *= x ** (N + 1)

	return result

def smoothclamp(x, mi, mx):
	return mi + (mx-mi)*(lambda t: np.where(t < 0 , 0, np.where( t <= 1 , 3*t**2-2*t**3, 1 ) ) )( (x-mi)/(mx-mi) )



# if dict_params_bridge['bridgeCir']:
# 	bridge = Bridge(dict_params_bridge)



class JART_Simplified:
	"""A memristor class.

	Attributes:
		memristor_id: the oscillator's identity
			"""
	def __init__(self, dict_params_mem_JART: dict):
		"""
		Args:
			memristor_id: the memristor's identity (not yet)
			dict_params_mem_JART: memristor related properties and parameters
			dict_net: network related properties and parameters (not yet)
		"""
		self.a0 = dict_params_mem_JART['a0']
		self.a2 = dict_params_mem_JART['a2']
		self.a3 = dict_params_mem_JART['a3']
		self.b0 = dict_params_mem_JART['b0']
		self.b1 = dict_params_mem_JART['b1']
		self.c0 = dict_params_mem_JART['c0']
		self.c1 = dict_params_mem_JART['c1']
		self.c2 = dict_params_mem_JART['c2']
		self.c3 = dict_params_mem_JART['c3']
		self.d0 = dict_params_mem_JART['d0']
		self.d1 = dict_params_mem_JART['d1']
		self.d2 = dict_params_mem_JART['d2']
		self.d3 = dict_params_mem_JART['d3']
		self.f0 = dict_params_mem_JART['f0']
		self.f1 = dict_params_mem_JART['f1']
		self.f2 = dict_params_mem_JART['f2']
		self.f3 = dict_params_mem_JART['f3']
		# # *************Positive Imem parameters*************
		#
		self.g0 = dict_params_mem_JART['g0']
		self.g1 = dict_params_mem_JART['g1']
		self.h0 = dict_params_mem_JART['h0']
		self.h1 = dict_params_mem_JART['h1']
		self.h2 = dict_params_mem_JART['h2']
		self.h3 = dict_params_mem_JART['h3']
		self.j0 = dict_params_mem_JART['j0']
		self.k0 = dict_params_mem_JART['k0']
		#
		# # *****************************************************************
		# # 	# *************Physical parameters**************************
		# # *****************************************************************
		# *******************
		# Series Resistance*
		# *******************
		self.RTiOx	= dict_params_mem_JART['RTiOx']
		self.R0		= dict_params_mem_JART['R0']
		self.aline	= dict_params_mem_JART['aline']
		self.Rthl	= dict_params_mem_JART['Rthl']

		# #****************************************
		# # Resistance of HfO2 layer subregions****
		# #****************************************
		self.ld		= dict_params_mem_JART['ld']
		self.zv0	= dict_params_mem_JART['zv0']
		self.elem_ch= dict_params_mem_JART['elem_ch']
		self.mun	= dict_params_mem_JART['mun']
		self.radi	= dict_params_mem_JART['radi']

		#
		# #****************************************
		# # Temperature****
		# #****************************************
		self.T0 			= dict_params_mem_JART['T0']
		self.Rth0 			= dict_params_mem_JART['Rth0']
		self.Rtheff_scaling = dict_params_mem_JART['Rtheff_scaling']
		#
		# #*********************
		# # Electrical field****
		# #*********************
		self.lc = dict_params_mem_JART['lc']
		#
		#
		# #****************
		# # γ parameter****
		# #****************
		self.alpha = dict_params_mem_JART['alpha']
		#
		# #*********************
		# # Window Function****
		# #*********************
		self.Ndmin = dict_params_mem_JART['Ndmin']
		self.Ndmax = dict_params_mem_JART['Ndmax']
		#
		self.Npp = dict_params_mem_JART['Npp']
		self.v0  = dict_params_mem_JART['v0']
		self.kB = dict_params_mem_JART['kB']

		# self.Vmem = dict_params_mem_JART['Vmem']
		self.Mem = dict_params_mem_JART['Mem']
		self.mempos = dict_params_mem_JART['mempos']
		self.Polarity = dict_params_mem_JART['Polarity']
		self.Ndinitial1 = dict_params_mem_JART['Ndinitial1']
		self.Ndinitial2 = dict_params_mem_JART['Ndinitial2']
		self.Ndstep = dict_params_mem_JART['Ndstep']
		# print(dict_params_mem_JART)

	# def Vmemr(self, t, dict_params_mem, dict_params_mem_JART):
	# 	if dict_params_mem['timedependent'] == True:
	# 		return 0. + dict_params_mem['Ampl'] * np.sin(2 * np.pi * dict_params_mem['freq'] * t)
	# 	# signal.square(  dict_params_mem['freq']*t )
	# 	# np.sin(2*np.pi*dict_params_mem['freq']*t)
	# 	else:
	# 		return dict_params_mem_JART['Vmem']

	def ResistanceS(self, Imem):
	# def ResistanceS(self, Imem, dict_params_mem_JART):
		# return dict_params_mem_JART['RTiOx'] + dict_params_mem_JART['R0'] * (1.0 + dict_params_mem_JART['aline'] * dict_params_mem_JART['R0'] * (Imem ** 2) * dict_params_mem_JART['Rthl'])
		return self.RTiOx + self.R0 * (1.0 + self.aline * self.R0 * (Imem ** 2) * self.Rthl)

	def Temperature(self, Imem, Vc, Rth):
		# return Imem * Vc * Rth + dict_params_mem_JART['T0']
		return Imem * Vc * Rth + self.T0

	def Esr(self, Vmem, Vd, Vc):
		if Vmem <= 0:
			# return Vd / dict_params_mem_JART['ld']
			return Vd / self.ld
		if Vmem > 0:
			# return Vc / dict_params_mem_JART['lc']
			return Vc /  self.lc

	def Imem(self, Vmem, Nd):


		if Vmem != None:
			if (isinstance(Nd, np.ndarray) and len(Nd) > 1) or isinstance(Nd, list):
				if Vmem <= 0:
					a1 = self.a0*np.exp(-self.a2/self.a3)
					# a1 = dict_params_mem_JART['a0'] * np.exp(-dict_params_mem_JART['a2'] / dict_params_mem_JART['a3'])  # a1           = a0*np.exp(-a2/a3)
					param1 = (Vem + self.a2)/self.a3
					# param1 = (Vmem + dict_params_mem_JART['a2']) / dict_params_mem_JART['a3']  # param1       = (Vmem + a2)/a3
					A = (self.a1 + self.a0)/(1.0 + np.exp(-param1) ) - self.a0
					# A = (a1 + dict_params_mem_JART['a0']) / (1.0 + np.exp(-param1)) - dict_params_mem_JART['a0']  # A            = (a1 + a0)/(1.0 + np.exp(-param1) ) - a0

					param2 =  ( self.c2*np.exp( -Vmem/self.c3 ) + self.c1*Vmem - self.c0 )/np.asarray(Nd)
					# param2 = (dict_params_mem_JART['c2'] * np.exp(-Vmem / dict_params_mem_JART['c3']) + dict_params_mem_JART['c1'] * Vmem -  dict_params_mem_JART['c0']) / np.asarray(Nd)  # param2       = ( c2*np.exp( -Vmem/c3 ) + c1*Vmem - c0 )/np.asarray(Nd)

					ExpParam1 = self.d2*np.exp( -Vmem/self.d3) + self.d1*Vmem - self.d0
					# ExpParam1 = dict_params_mem_JART['d2'] * np.exp(-Vmem / dict_params_mem_JART['d3']) + dict_params_mem_JART['d1'] * Vmem - dict_params_mem_JART['d0']  # ExpParam1    = d2*np.exp( -Vmem/d3) + d1*Vmem-d0

					# ExpParam2 = dict_params_mem_JART['f0'] + (dict_params_mem_JART['f1'] - dict_params_mem_JART['f0']) /( 1.0 + (-Vmem / dict_params_mem_JART['f2']) ** dict_params_mem_JART['f3'])  # ExpParam2    = f0 + ( f1-f0 )/( 1.0 + ( -Vmem/f2 )**f3 )
					ExpParam2 = self.f0 + (self.f1 - self.f0) / (1.0 + (-Vmem / self.f2) **self.f3)

					Bdenominator = (1.0 + param2 ** ExpParam1) ** ExpParam2

					# print(-A - (dict_params_mem_JART['b1']*(1.0-np.exp(-Vmem) ) - dict_params_mem_JART['b0']*Vmem)/Bdenominator)
					return -A - ( self.b1*(1.0-np.exp(-Vmem) ) - self.b0*Vmem)/Bdenominator
					# return -A - (dict_params_mem_JART['b1'] * (1.0 - np.exp(-Vmem)) - dict_params_mem_JART['b0'] * Vmem) / Bdenominator  # -A - (b1*(1.0-np.exp(-Vmem) ) - b0*Vmem)/Bdenominator

				elif Vmem > 0:
					numerator = self.g0 * (np.exp(-self.g1 * Vmem) - 1.0)
					# numerator = dict_params_mem_JART['g0'] * ( np.exp(-dict_params_mem_JART['g1'] * Vmem) - 1.0)  # numerator   = g0*(np.exp(-g1*Vmem) - 1.0 )
					# denominator = 1.0 + ( dict_params_mem_JART['h0'] + dict_params_mem_JART['h1'] * Vmem + dict_params_mem_JART['h2'] * np.exp(-dict_params_mem_JART['h3'] * Vmem) ) * (np.abs(Nd) / dict_params_mem_JART['Ndmin']) ** (-dict_params_mem_JART['j0'])  # denominator = 1.0 + ( h0 + h1*Vmem + h2*np.exp(-h3*Vmem ) )*( Nd/Ndmin )**(-j0)
					denominator = 1.0 + (self.h0 + self.h1 * Vmem + self.h2 * np.exp(-self.h3 * Vmem)) * (np.abs(Nd)  / self.Ndmin) ** (-self.j0)
					
					return -numerator /(denominator**(1.0 /self.k0))


			# return	( -A - (dict_params_mem_JART['b1']*(1.0-np.exp(-Vmem) ) - dict_params_mem_JART['b0']*Vmem)/Bdenominator  )*smoothstep(-Vmem, N=7)	 -numerator/(denominator**(1/dict_params_mem_JART['k0']) )*smoothstep(Vmem, N=7)
			else:
				# if Nd<0.5*dict_params_mem_JART['Ndmin']:
				# 	# print('Hallo idiot')
				# 	# print('min',Nd)
				# # 	# pass
				# 	Nd = dict_params_mem_JART['Ndmin']+0.001
				# 	# print(Nd)
				# if Nd>1*dict_params_mem_JART['Ndmax']	:
				# 	print('Hallo idiot')
				# 	# print('max',Nd)
				# 	# pass
				# 	Nd = 1*dict_params_mem_JART['Ndmax']-10
				# print(Nd)
				# return 0.5*(dict_params_mem_JART['Ndmin']+dict_params_mem_JART['Ndmax'])

				if not isinstance(Vmem, list):
					# print(Vmem)
					# print('hello you')
					# Vem=np.array(Vmem)
					# print(type(Nd))
					if Vmem <= 0:
						a1 = self.a0 * np.exp(-self.a2 / self.a3)
						# a1 = dict_params_mem_JART['a0'] * np.exp(-dict_params_mem_JART['a2'] / dict_params_mem_JART['a3'])  # a1           = a0*np.exp(-a2/a3)
						param1 = (Vmem + self.a2) / self.a3
						# param1 = (Vmem + dict_params_mem_JART['a2']) / dict_params_mem_JART['a3']  # param1       = (Vmem + a2)/a3
						A = (a1 + self.a0) / (1.0 + np.exp(-param1)) - self.a0
						# A = (a1 + dict_params_mem_JART['a0']) / (1.0 + np.exp(-param1)) - dict_params_mem_JART['a0']  # A            = (a1 + a0)/(1.0 + np.exp(-param1) ) - a0

						param2 = (self.c2 * np.exp(-Vmem / self.c3) + self.c1 * Vmem - self.c0) / np.asarray(Nd)
						# param2 = (dict_params_mem_JART['c2'] * np.exp(-Vmem / dict_params_mem_JART['c3']) + dict_params_mem_JART['c1'] * Vmem -  dict_params_mem_JART['c0']) / np.asarray(Nd)  # param2       = ( c2*np.exp( -Vmem/c3 ) + c1*Vmem - c0 )/np.asarray(Nd)

						ExpParam1 = self.d2 * np.exp(-Vmem / self.d3) + self.d1 * Vmem - self.d0
						# ExpParam1 = dict_params_mem_JART['d2'] * np.exp(-Vmem / dict_params_mem_JART['d3']) + dict_params_mem_JART['d1'] * Vmem - dict_params_mem_JART['d0']  # ExpParam1    = d2*np.exp( -Vmem/d3) + d1*Vmem-d0

						# ExpParam2 = dict_params_mem_JART['f0'] + (dict_params_mem_JART['f1'] - dict_params_mem_JART['f0']) /( 1.0 + (-Vmem / dict_params_mem_JART['f2']) ** dict_params_mem_JART['f3'])  # ExpParam2    = f0 + ( f1-f0 )/( 1.0 + ( -Vmem/f2 )**f3 )
						ExpParam2 = self.f0 + (self.f1 - self.f0) / (1.0 + (-Vmem / self.f2) ** self.f3)

						Bdenominator = (1.0 + param2 ** ExpParam1) ** ExpParam2

						# print(-A - (dict_params_mem_JART['b1']*(1.0-np.exp(-Vmem) ) - dict_params_mem_JART['b0']*Vmem)/Bdenominator)
						return -A - (self.b1 * (1.0 - np.exp(-Vmem)) - self.b0 * Vmem) / Bdenominator
					# print(ExpParam2)
					elif Vmem > 0:
						# numerator   = dict_params_mem_JART['g0']*(np.exp(-dict_params_mem_JART['g1']*Vmem*smoothstep(Vmem, N=7) ) - 1.0 ) 													# numerator   = g0*(np.exp(-g1*Vmem) - 1.0 )
						# numerator = dict_params_mem_JART['g0'] * (np.exp(-dict_params_mem_JART['g1'] * Vmem) - 1.0)  # numerator   = g0*(np.exp(-g1*Vmem) - 1.0 )
						numerator = self.g0 * (np.exp(-self.g1 * Vmem) - 1.0)
						# numerator = dict_params_mem_JART['g0'] * ( np.exp(-dict_params_mem_JART['g1'] * Vmem) - 1.0)  # numerator   = g0*(np.exp(-g1*Vmem) - 1.0 )
						# denominator = 1.0 + ( dict_params_mem_JART['h0'] + dict_params_mem_JART['h1'] * Vmem + dict_params_mem_JART['h2'] * np.exp(-dict_params_mem_JART['h3'] * Vmem) ) * (np.abs(Nd) / dict_params_mem_JART['Ndmin']) ** (-dict_params_mem_JART['j0'])  # denominator = 1.0 + ( h0 + h1*Vmem + h2*np.exp(-h3*Vmem ) )*( Nd/Ndmin )**(-j0)
						# print(Nd)
						denominator = 1.0 + (self.h0 + self.h1 * Vmem + self.h2 * np.exp(-self.h3 * Vmem)) * ((Nd) / self.Ndmin) ** (-self.j0)

						return -numerator /(denominator**(1.0 /self.k0))

	def F1(self, Nd, Vmem):
		# if Nd<dict_params_mem_JART['Ndmin']:
		# 	# print('Hallo idiot')
		# 	# print('min',Nd)
		# # 	# pass
		# 	Nd = dict_params_mem_JART['Ndmin']+0.001
		# 	# print(Nd)
		# if Nd>dict_params_mem_JART['Ndmax']	:
		# 	# print('Hallo idiot')
		# 	# print('max',Nd)
		# 	# pass
		# 	N = dict_params_mem_JART['Ndmax']-0.001
		if Vmem > 0:
			# print('s')
			# print( 1-(dict_params_mem_JART['Ndmin']/Nd)**10)
			# return 1 - (dict_params_mem_JART['Ndmin'] / Nd) ** 10  # 1-(Ndmin/Nd)**10
			return 1-(self.Ndmin/Nd)**10
		elif Vmem < 0:
			# print( 1-(Nd/dict_params_mem_JART['Ndmax'])**10)
			# return 1 - (Nd / dict_params_mem_JART['Ndmax']) ** 10  # 1-(Nd/Ndmax)**10
			return 1-(Nd/self.Ndmax)**10
		elif Vmem == 0:
			return 0

	def fgamma(self, gamma):
		apr = False

		if apr:
			return 1 + (gamma ** 2) / 2 + (gamma ** 4) / 24 + (gamma ** 6) / 80
		else:

			# if gamma>1:
			# 	print('Gamma becomes larger than one')
			#
			#
			# 	gamma=1
			# 	# print(gamma)
			# elif gamma<1e-153:
			# 	print('Gamma becomes really small')
			# 	gamma =0
			undersqrt = 1.0 - gamma ** 2
			# print(undersqrt, np.sqrt(undersqrt), gamma)
			# if undersqrt==1.0:
			# 	print('asasad')

			return np.sqrt(undersqrt) + gamma * np.arcsin(gamma)

	def ImemPolarity( self, Vmem, Nd):
		# if self.Polarity == 'Up':
		Vmem= self.Polarity*Vmem
		# print('Vmem=',Vmem,'Imem=', self.Imem(Vmem, Nd), self.Polarity)
		return self.Polarity*self.Imem(Vmem, Nd)
		# else:
		# 	Vmem=-Vmem
		# 	return -self.Imem(Vmem, Nd)


	def conductance(self, Nd, Vmem):
		# print(Temperature)
		if self.ImemPolarity(Vmem, Nd)!=0:
			memristance = Vmem/self.ImemPolarity(Vmem, Nd)
		# print(Temperature)
		# s0		= dict_params_mem_NbO2['sigma0']*p.exp(expo)
		# beta	= dict_params_mem_NbO2['omega']*np.sqrt(self.Vmemr(t, dict_params_mem, dict_params_mem_NbO2))
		# print(param*np.exp(expo))
			return 1.0/memristance

	def Resistance(self, Nd, Vmem):
		# print(Temperature)
		if self.ImemPolarity(Vmem, Nd)!=0:
			memristance = Vmem/self.ImemPolarity(Vmem, Nd)
			# print()
			# print(memristance, Nd, Vmem, self.ImemPolarity(Vmem, Nd))
			# time.sleep(2)

		# print(Temperature)
		# s0		= dict_params_mem_NbO2['sigma0']*p.exp(expo)
		# beta	= dict_params_mem_NbO2['omega']*np.sqrt(self.Vmemr(t, dict_params_mem, dict_params_mem_NbO2))
		# print(param*np.exp(expo))
			return memristance


	def StateEquation(self, t, y, Vmem):
	# def oxygenVacancyConcetrationODE(self, t, y, dict_params_mem, dict_params_mem_JART,  dict_params_bridge):
	# 	if y < dict_params_mem_JART['Ndmin']:
		if y < self.Ndmin:
			y = self.Ndmin
		# print(y)
		if y > 1 * self.Ndmax:
			y = self.Ndmax
		# print(y)
		# print(y, Vmem, t)
		# time.sleep(0.01)
		# *******************
		# Input Voltage*****
		# *******************
		# if self.Polarity == 'Up':
		# 	Vmem= Vmem
		# else:
		# 	Vmem=-Vmem

		# if dict_params_mem_JART['Polarity'] == 'Up':
		# 	Vmem = Vmem
		#
		# 	# print('hello')
		# elif dict_params_mem_JART['Polarity'] == 'Down':
		# 	# print('hallo')
		# 	Vmem = -Vmem

		# ****************************************
		# Resistance of HfO2 layer subregions****
		# ****************************************

		# Asur = np.pi * dict_params_mem_JART['radi'] ** 2

		Asur = np.pi * (self.radi)**2

		# ****************************************
		# Temperature****
		# ****************************************
		# print('Vmem=', Vmem)
		if Vmem <= 0:
			# Rth = dict_params_mem_JART['Rth0']
			Rth = self.Rth0
		if Vmem > 0:
			# Rth = dict_params_mem_JART['Rth0'] * dict_params_mem_JART['Rtheff_scaling']

			Rth = self.Rth0 *self.Rtheff_scaling
		# Rth = dict_params_mem_JART['Rth0']*smoothstep(-Vmem, N=17) +	dict_params_mem_JART['Rth0'] * dict_params_mem_JART['Rtheff_scaling']*smoothstep(Vmem, N=17)
		# ****************
		# γ parameter****
		# ****************
		# DWa = dict_params_mem_JART['elem_ch'] * 1.35  # activation energy [eV]  			from [0.8:1.5];

		DWa = self.elem_ch * 1.35  # activation energy [eV]  			from [0.8:1.5];

	# print(Imem(Vmem, y, dict_params_mem_JART) )
		# if np.isnan(Imem(Vmem, y, dict_params_mem_JART)):
		# 	return {'dydt': np.nan}
		# Imem(self, Vmem, Nd, dict_params_mem_JART)
		# Imem =
		# ImemPolarity(Vmem, y, dict_params_mem_JART, dict_params_bridge)
		# if not np.isnan(self.Imem( Vmem, y) ):
		Imemristor = self.ImemPolarity(Vmem, y)
		if not np.isnan(Imemristor):
			# print('dd')			Vmem, Nd, dict_params_mem_JART
			if (isinstance(y, np.ndarray) and len(y) > 1) or isinstance(y, list):
				# print(y)

				y = np.array(y)
				cond = np.zeros(len(y))
				dydt = np.zeros(len(y))
				# print(cond)
				if Vmem > 0:
					# cond[(y < dict_params_mem_JART['Ndmin'])] = 1
					cond[(y < self.Ndmin)] = 1

				elif Vmem < 0:
					# cond[(y > dict_params_mem_JART['Ndmax'])] = 1
					cond[(y > self.Ndmax)] = 1

				# cond[(((y < dict_params_mem_JART['Ndmin']) and (Vmem > 0)) or ((y > dict_params_mem_JART['Ndmax']) and (Vmem < 0)))]=1
				# print(cond)
				y = np.array(y)
				dydt[cond == 1] = 0
				# Imemristor = self.Imem(Vmem, y)
				Rs = ResistanceS(Imemristor)
				Vc = Vmem - Imemristor * Rs

				# Rd = dict_params_mem_JART['ld'] / (	dict_params_mem_JART['zv0'] * dict_params_mem_JART['elem_ch'] * Asur * y * dict_params_mem_JART['mun'] * 1e26)  # Rd			= ld/(zv0*elem_ch*Asur*y*mun*1e26)
				Rd = self.ld / (self.zv0 * self.elem_ch * Asur * y * self.mun * 1e26)
				Vd = Imemristor * Rd
				Es_r = Esr(Vmem, Vd, Vc)

				# gamma = (dict_params_mem_JART['elem_ch'] * dict_params_mem_JART['zv0'] * dict_params_mem_JART['alpha'] * Es_r) / (DWa * np.pi)  # gamma		= (elem_ch*zv0*alpha*Es_r)/(DWa*np.pi)
				gamma = (self.elem_ch * self.zv0 * self.alpha * Es_r) / (DWa * np.pi)
				fgam = fgamma(gamma)
				Temper = Temperature(Imemristor, Vc, Rth)
				F1param = F1(y, Vmem)
				# print(type(F1param))

				# Vd = Imemristor * Rd

				# Cv0 = 1.0e26 * (y + dict_params_mem_JART['Npp']) / 2.0  # Cv0			= 1.0e26*(y+ Npp)/2.0
				Cv0 = 1.0e26 * (y + self.Npp) / 2.0
				# parameters = dict_params_mem_JART['alpha'] * dict_params_mem_JART['v0'] / dict_params_mem_JART['ld']  # parameters 	= alpha*v0/ld
				parameters = self.alpha *self.v0 /self.ld
				# paramet = (DWa * gamma * np.pi) / (	2 * dict_params_mem_JART['kB'] * Temper)  # paramet		= (DWa*gamma*np.pi)/(2*kB*Temper)
				paramet = (DWa * gamma * np.pi) / (	2 * self.kB* Temper)  # paramet		= (DWa*gamma*np.pi)/(2*kB*Temper)

				# print(Vmem)
				sinh = True
				# print('Cv0[cond==0]=',Cv0[cond==0])
				# print('dydt=',dydt)
				# print('Imemristor=', Imemristor)
				# print('Es_r=',Es_r)
				# print('Temper=',Temper)
				# print('Rs=',Rs)
				# print('Rd=',Rd)
				# print('Vd=',Vd)
				# print('γ=',gamma)
				# print('parameters=',parameters)
				# print('F1param=',F1param)
				# print('expParamet=',expParamet)
				# print('Nd=',y)
				# print('paramet=',paramet)
				if sinh:
					print('sinh=')
					dydt = - parameters * Cv0 * F1param * np.exp(-expParamet) * 2.0 * math.sinh(paramet) / 1.0e26
				else:
					print('No_sinh')
					# expParametwithousinh1 = DWa * (fgam - gamma * np.pi / 2.0) / (dict_params_mem_JART['kB'] * Temper)
					# expParametwithousinh2 = DWa * (fgam + gamma * np.pi / 2.0) / (dict_params_mem_JART['kB'] * Temper)
					expParametwithousinh1 = DWa * (fgam - gamma * np.pi / 2.0) / (self.kB * Temper)
					expParametwithousinh2 = DWa * (fgam + gamma * np.pi / 2.0) / (self.kB * Temper)
					# print('expParametwithousinh1[cond==0]=',expParametwithousinh1)
					# print('expParametwithousinh2[cond==0]=',expParametwithousinh2)
					dydt[cond == 0] = - parameters * Cv0[cond == 0] * F1param[cond == 0] * (np.exp(-expParametwithousinh1[cond == 0]) - np.exp(-expParametwithousinh2[cond == 0])) / 1.0e26

			else:
				# if ((y < dict_params_mem_JART['Ndmin']) and (Vmem > 0)) or ((y > dict_params_mem_JART['Ndmax']) and (Vmem < 0)):
				if ((y < self.Ndmin) and (Vmem > 0)) or ((y >self.Ndmax) and (Vmem < 0)):
					# Imemristor = Imem(Vmem, y)
					# Imemristor  = ImemPolarity(Vmem, y, dict_params_mem_JART, dict_params_bridge)

					print('Geia')
					# if dict_params_bridge['Mem']==2:
					# 	# print('Mem2')
					# 	Imemristor  = Imem(Vmem, y, dict_params_mem_JART)
					# 	# print('Imemristor2=',Imemristor)
					#
					# elif dict_params_bridge['Mem']==4:
					# 	# print('Mem4')
					# 	# Vmem=-Vmem
					# 	if dict_params_bridge['same_polarity']:
					# 		Imemristor  = Imem(Vmem, y, dict_params_mem_JART)
					# 	else:
					# 		Imemristor  = -Imem(-Vmem, y, dict_params_mem_JART)
					dydt = [0]

				else:

					# Imemristor = self.Imem(Vmem, y)

					Rs = self.ResistanceS(Imemristor)

					# Rs			= ResistanceS(RTiOx, R0, aline, Imemristor, Rthl)
					Vc = Vmem - Imemristor * Rs

					# Rd = dict_params_mem_JART['ld'] / (								dict_params_mem_JART['zv0'] * dict_params_mem_JART['elem_ch'] * Asur * y * dict_params_mem_JART[
					# 		'mun'] * 1e26)  # Rd			= ld/(zv0*elem_ch*Asur*y*mun*1e26)
					Rd = self.ld / (self.zv0 * self.elem_ch * Asur * y * self.mun * 1e26)
					# print('sad')
					Vd = Imemristor * Rd
					Es_r = self.Esr(Vmem, Vd, Vc)
					# if Vc<1e-270:
					# 	Vc=0
					# # gamma = (dict_params_mem_JART['elem_ch'] * dict_params_mem_JART['zv0'] * dict_params_mem_JART['alpha'] * Es_r) / (DWa * np.pi)  # gamma		= (elem_ch*zv0*alpha*Es_r)/(DWa*np.pi)
					gamma = (self.elem_ch * self.zv0 * self.alpha * Es_r) / (DWa * np.pi)

					# print(Vd, Vc, Es_r,gamma, DWa)
					if gamma <1e-151:
						gamma ==0
					fgam = self.fgamma(gamma)
					Temper = self.Temperature(Imemristor, Vc, Rth)
					F1param = self.F1(y, Vmem)
					# print(type(F1param))

					# Vd			= Imemristor*Rd

					# Cv0 = 1.0e26 * (y + dict_params_mem_JART['Npp']) / 2.0  # Cv0			= 1.0e26*(y+ Npp)/2.0
					# parameters = dict_params_mem_JART['alpha'] * dict_params_mem_JART['v0'] / dict_params_mem_JART['ld']  # parameters 	= alpha*v0/ld
					# paramet = (DWa * gamma * np.pi) / (	2 * dict_params_mem_JART['kB'] * Temper)  # paramet		= (DWa*gamma*np.pi)/(2*kB*Temper)
					# print(Vmem)
					Cv0 = 1.0e26 * (y + self.Npp) / 2.0
					# parameters = dict_params_mem_JART['alpha'] * dict_params_mem_JART['v0'] / dict_params_mem_JART['ld']  # parameters 	= alpha*v0/ld
					parameters = self.alpha * self.v0 / self.ld
					# paramet = (DWa * gamma * np.pi) / (	2 * dict_params_mem_JART['kB'] * Temper)  # paramet		= (DWa*gamma*np.pi)/(2*kB*Temper)
					paramet = (DWa * gamma * np.pi) / (2 * self.kB * Temper)  # paramet		= (DWa*gamma*np.pi)/(2*kB*Temper)
					sinh = False

					if sinh:
						# print('Go to hell')
						dydt = - parameters * Cv0 * F1param * np.exp(-expParamet) * 2.0 * math.sinh(paramet) / 1.0e26
					else:
						# print('Go to paradise')

						# expParametwithousinh1 = DWa * (fgam - gamma * np.pi / 2.0) / (dict_params_mem_JART['kB'] * Temper)
						# expParametwithousinh2 = DWa * (fgam + gamma * np.pi / 2.0) / (dict_params_mem_JART['kB'] * Temper)
						expParametwithousinh1 = DWa * (fgam - gamma * np.pi / 2.0) / (self.kB * Temper)
						expParametwithousinh2 = DWa * (fgam + gamma * np.pi / 2.0) / (self.kB * Temper)
						# print('parameters=', parameters)
						# print('F1param=', F1param)
						# print('expParametwithousinh1=', expParametwithousinh1)
						# print('DWa=', DWa)
						# print('fgam=', fgam)
						# print('gamma=', gamma)
						# print('Temper=', Temper)
						# if  -dict_params_bridge['Ampl']<Vmem <  dict_params_bridge['Ampl']:
							# print('Temper=', Temper)
						# if Vmem > dict_params_bridge['Ampl'] or Vmem <- dict_params_bridge['Ampl']:
						# print(dict_params_bridge['Vin'])
						# vin = bridge.VinForm(t, dict_params_bridge)
						# if (dict_params_system['system'] == 'Bridge' and ( (vin>0.0 and Vmem > vin) or (vin< 0.0 and Vmem <  vin))) or (
						# 		dict_params_system['system'] == 'Memristor' and (Vmem > dict_params_mem['Ampl'] or Vmem < - dict_params_mem['Ampl'])):
						# 	print('Τί φάση;')
						# 	print('Ampl=', dict_params_bridge['Vin'])
						# 	print('Vmem=', Vmem)
						# 	print('Temper=', Temper)
						# 	print('expParametwithousinh1=', expParametwithousinh1)
						if expParametwithousinh1<-7e3 or expParametwithousinh2<-7e3:
							print('expParametwithousinh1=', expParametwithousinh1)
							print('expParametwithousinh2=', expParametwithousinh2)
							# print('DWa=', DWa)
							print('fgam=', fgam)
							print('gamma=', gamma)
							print('Temper=', Temper)
							print('Vmem=', Vmem)
							print('Imemristor=', Imemristor)
						# print('F1param=', F1param)
						# print('parameters=', parameters)
						if np.exp(-expParametwithousinh1) - np.exp(-expParametwithousinh2)<-1e283:
							print(' np.exp(-expParametwithousinh1) - np.exp(-expParametwithousinh2)=',  np.exp(-expParametwithousinh1) - np.exp(-expParametwithousinh2))
							print('expParametwithousinh1=', expParametwithousinh1)
							print('expParametwithousinh2=', expParametwithousinh2)
							print('Vmem=', Vmem)
							print('Temper=', Temper)

						dydt = - parameters * Cv0 * F1param * ( np.exp(-expParametwithousinh1) - np.exp(-expParametwithousinh2)) / 1.0e26

			# print('dydt=',dydt)
			# print('Imemristor=', Imemristor)
			# print('Es_r=',Es_r)
			# print('Temper=',Temper)
			# print('Rs=',Rs)
			# print('Rd=',Rd)
			# print('Vd=',Vd)
			# print('γ=',gamma)
			# print('parameters=',parameters)
			# print('F1param=',F1param)
			# print('expParamet=',expParamet)
			# print('Nd=',y)
			# print('paramet=',paramet)
			return {'dydt': np.array(dydt), 'Imem': np.array(Imemristor), 'Tempe': Temper}









class NbO2_Mott_Simplified:
	def __init__(self, dict_params_mem_NbO2: dict):
		"""
		Args:
			memristor_id: the memristor's identity (not yet)
			dict_params_mem_NbO2: memristor related properties and parameters
			dict_net: network related properties and parameters (not yet)
		"""

		self.a0 	= dict_params_mem_NbO2['a0']
		self.A 		= dict_params_mem_NbO2['A']
		self.d 		= dict_params_mem_NbO2['d']
		self.Rthins = dict_params_mem_NbO2['Rthins']
		self.Rthmet = dict_params_mem_NbO2['Rthmet']
		self.Tc 	= dict_params_mem_NbO2['Tc']
		self.c 		= dict_params_mem_NbO2['c']
		self.sigma0 = dict_params_mem_NbO2['sigma0']
		self.omega	= dict_params_mem_NbO2['omega']
		self.Ea 	= dict_params_mem_NbO2['Ea']
		self.kB 	= dict_params_mem_NbO2['kB']
		self.Cth 	= dict_params_mem_NbO2['Cth']
		self.Tamb 	= dict_params_mem_NbO2['Tamb']
		self.g		= dict_params_mem_NbO2['g']
		self.R_Ser 	= dict_params_mem_NbO2['R_Ser']
		self.Rs		= dict_params_mem_NbO2['Rs']

		self.Mem = dict_params_mem_NbO2['Mem']
		self.mempos = dict_params_mem_NbO2['mempos']
		self.Polarity = dict_params_mem_NbO2['Polarity']
		self.Tinitial1 = dict_params_mem_NbO2['Tinitial1']
		self.Tinitial2 = dict_params_mem_NbO2['Tinitial2']
		self.Tstep = dict_params_mem_NbO2['Tstep']
		self.Tmax = dict_params_mem_NbO2['Tmax']
		self.Tmin = dict_params_mem_NbO2['Tmin']



	# def Vmemr(self, t, dict_params_mem, dict_params_mem_NbO2):
	# 	if dict_params_mem['timedependent'] == True:
	# 		return 0. + dict_params_mem['Ampl'] * np.sin(2 * np.pi * dict_params_mem['freq'] * t)
	# 	# signal.square(  dict_params_mem['freq']*t )
	# 	# np.sin(2*np.pi*dict_params_mem['freq']*t)
	# 	else:
	# 		return dict_params_mem_NbO2['Vmem']

	def Rth(self, Temperature):
		exponential=False
		if exponential:
			exp1 = -10.0*( self.Tc - Temperature )
			exp2 = -10.0 *( Temperature - self.Tc )
			print(exp1)
			print(-10.0 *( Temperature - self.Tc ) )
			print(exp2)
			print('hello', np.exp( exp2))

			RthTemp = self.Rthins/( 1.0 + np.exp( exp1) ) + self.Rthmet/( 1.0 + np.exp( exp2) )
			return RthTemp
		else:
			if dict_simulation_params['solution'] == 'numerical':

				if Temperature<=self.Tc:
					return self.Rthins
				elif Temperature>self.Tc:
					return self.Rthmet
			elif dict_simulation_params['solution'] == 'symbolic':
				return self.Rthins



	def conductance(self, Temperature):
		# print(Temperature)
		expo	= -self.g*self.Ea/(2.0*self.kB*Temperature)
		# print(Temperature)
		# s0		= dict_params_mem_NbO2['sigma0']*p.exp(expo)
		# beta	= dict_params_mem_NbO2['omega']*np.sqrt(self.Vmemr(t, dict_params_mem, dict_params_mem_NbO2))
		param	= self.sigma0*(  ( 2.0*self.a0 + 1.0 )*self.c*self.A  )/( 2.0*self.d )
		# print(param*np.exp(expo))
		# print(expo)

		# return param*np.exp(expo)
		if dict_simulation_params['solution']=='numerical':
			return param*np.exp(expo)
		elif dict_simulation_params['solution']=='symbolic':
			return param*sy.exp(expo)
			# print(series(sy.exp(expo),expo,0,3))
			# return param*(series(sy.exp(expo),expo,0,3))


	def Resistance(self, Temperature, Vmem=1):
		# print(Temperature)
		expo	= -self.g*self.Ea/(2.0*self.kB*Temperature)
		# print(Temperature)
		# s0		= dict_params_mem_NbO2['sigma0']*p.exp(expo)
		# beta	= dict_params_mem_NbO2['omega']*np.sqrt(self.Vmemr(t, dict_params_mem, dict_params_mem_NbO2))
		param	= self.sigma0*(  ( 2.0*self.a0 + 1.0 )*self.c*self.A  )/( 2.0*self.d )
		# print(param*np.exp(expo))
		return 1/(param*np.exp(expo) )


	def StateEquation(self, t, y, Vmem):

		Imemristor = self.conductance(y)*Vmem
		dydt = ( self.conductance(y)*Vmem*Vmem )/self.Cth - ( y - self.Tamb )/( self.Rth(y)*self.Cth  )
		# dydt = ( self.conductance(y)*Vmem )/self.Cth - ( y - self.Tamb )/( self.Rth(y)*self.Cth  )

		# print(dydt)
		return {'dydt': np.array(dydt), 'Imem': np.array(Imemristor)}

	def TemperatureStateEquationdydt(self, y,  x):

		# y = Vmem
		# x = Temp
		# dydt = (self.conductance(Temp, dict_params_mem_NbO2) * Vmem * Vmem) / dict_params_mem_NbO2['Cth'] - ( Temp - dict_params_mem_NbO2['Tamb']) / (  self.Rth(Temp, dict_params_mem_NbO2) * dict_params_mem_NbO2['Cth'])
		if self.R_Ser:
			conductance = self.conductance(x)/(1 + self.conductance(x)*self.Rs)**2
			dydt = (conductance * y * y) / self.Cth - (x - self.Tamb) / (self.Rth(x) * self.Cth)
			# Linear
			# dydt = (conductance * y ) / self.Cth - (x - self.Tamb) / (self.Rth(x) * self.Cth)

		# print(x - self.Tamb)
		else:
			dydt = (self.conductance(x) * y*y) / self.Cth - (x - self.Tamb) / (self.Rth(x) * self.Cth)
			# dydt = (self.conductance(x) * y ) / self.Cth - ( x - self.Tamb) / (  self.Rth(x) * self.Cth)
			# print(x,y)
		return dydt

	def Vmemristor_Temp_input_Equil(self, Temperature):
		# sqt = np.array( ( Temperature - self.Tamb ) / ( self.Rth(Temperature) * self.conductance(Temperature) ), dtype=np.float64 )
		sqt = (Temperature - self.Tamb) / (self.Rth(Temperature) * self.conductance(Temperature))
		# print(Temperature - self.Tamb, Temperature, self.Rth(Temperature), self.conductance(Temperature),sqt )
		# print(type(sqt))
		if sqt<0:
			print(sqt, Temperature)
		negative = -np.sqrt(sqt )
		# negative = -sqt
		# positive =  np.sqrt( ( Temperature - self.Tamb ) / ( self.Rth(Temperature) * self.conductance(Temperature) ) )
		positive = np.sqrt(sqt )
		# positive = sqt
		return {'pos':positive, 'neg':negative}





class VOx:
	def __init__(self, dict_params_mem_VOx: dict):
		"""
		Args:
			memristor_id: the memristor's identity (not yet)
			dict_params_mem_VOx: memristor related properties and parameters
			dict_net: network related properties and parameters (not yet)
		"""

		self.g0 				= dict_params_mem_VOx['g0']
		self.g1 				= dict_params_mem_VOx['g1']
		self.gc 				= dict_params_mem_VOx['gc']
		self.xa 				= dict_params_mem_VOx['xa']
		self.xs 				= dict_params_mem_VOx['xs']
		self.Cc 				= dict_params_mem_VOx['Cc']
		self.k 					= dict_params_mem_VOx['k']
		self.Rp 				= dict_params_mem_VOx['Rp']
		self.Rs					= dict_params_mem_VOx['Rs']
		self.Parallel_Resistance= dict_params_mem_VOx['Parallel_Resistance']

	def parameter(self, y):
		if y<=300.0:
			y=300.0001
		return -(2.0*self.xa)/( y-self.xs )
	def Cx(self, y):
		if self.parameter(y) < -20.0:
			expon = 0
		#
		elif self.parameter(y) > -20.0:
			expon = np.exp(self.parameter(y))
		# param=(2.0*dict_params_mem_VOx['xa'])/( y-dict_params_mem_VOx['xs'] )
		Cx = self.Cc*(1.0 - expon *(1.0 - self.parameter(y) - self.k*(1.0/4.0)*(self.parameter(y)*self.parameter(y)) ) )
		# Cx =dict_params_mem_VOx['Cc']
		return Cx

	def conductance(self, y):
		if self.Parallel_Resistance== False:
			if self.parameter(y)<-20.0:
				expon = 0
			#
			elif self.parameter(y)>-20.0:
				expon= self.g1*np.exp(self.parameter(y))
			# param =- (2.0 * dict_params_mem_VOx['xa']) / (y - dict_params_mem_VOx['xs'])
			# if param < -20.0:
			# 	print(param)
			# 	A = 0.0
			# elif param > -20.0:
			# 	A = dict_params_mem_VOx['g1'] * np.exp(param)
			# Gx = dict_params_mem_VOx['g0'] + dict_params_mem_VOx['g1'] *np.exp(self.parameter(y, dict_params_mem_VOx))
			# print(param )
			# Gx = dict_params_mem_VOx['g0'] + dict_params_mem_VOx['g1'] *np.exp(param)

			Gx = self.g0 + expon



			return Gx

		elif self.Parallel_Resistance== True:
			if self.parameter(y)<-20.0:
				expon = 0
			#
			elif self.parameter(y)>-20.0:
				expon= np.exp(self.parameter(y))
			# param 	= (2.0 * dict_params_mem_VOx['xa']) / (y - dict_params_mem_VOx['xs'])
			Gx 	  	= self.g0 + self.g1* expon
			Gp		= 1.0/( self.Rp )
			GxRs	= self.Rs + 1.0/( Gx +Gp )

			return 1.0/GxRs


	def Resistance(self, y, Vmem=1):
		if self.Parallel_Resistance== False:
			if self.parameter(y)<-20.0:
				expon = 0
			#
			elif self.parameter(y)>-20.0:
				expon= self.g1 *np.exp(self.parameter(y))
			# param =- (2.0 * dict_params_mem_VOx['xa']) / (y - dict_params_mem_VOx['xs'])
			# if param < -20.0:
			# 	print(param)
			# 	A = 0.0
			# elif param > -20.0:
			# 	A = dict_params_mem_VOx['g1'] * np.exp(param)
			# Gx = dict_params_mem_VOx['g0'] + dict_params_mem_VOx['g1'] *np.exp(self.parameter(y, dict_params_mem_VOx))
			# print(param )
			# Gx = dict_params_mem_VOx['g0'] + dict_params_mem_VOx['g1'] *np.exp(param)

			Gx = self.g0 + expon



			return 1/Gx

		elif self.Parallel_Resistance== True:
			if self.parameter(y)<-20.0:
				expon = 0
			#
			elif self.parameter(y)>-20.0:
				expon= np.exp(self.parameter(y))
			# param 	= (2.0 * dict_params_mem_VOx['xa']) / (y - dict_params_mem_VOx['xs'])
			Gx 	  	= self.g0 + self.g1 * expon
			Gp		= 1.0/( self.Rp )
			GxRs	= self.Rs + 1.0/( Gx +Gp)

			return GxRs



	def StateEquation(self, t, y, Vmem):
		# print('hell',t)
		# time.sleep(1)
		if self.Parallel_Resistance == False:
			Imemristor = self.conductance(y) * Vmem
			dydt = ( self.conductance(y)*Vmem*Vmem - self.gc*( y - self.xs ) ) /self.Cx( y)
			# print(self.parameter(y, dict_params_mem_VOx),y, self.conductance( y, dict_params_mem_VOx), np.exp(-self.parameter(y, dict_params_mem_VOx)) )

			return {'dydt': np.array(dydt), 'Imem': np.array(Imemristor)}

		elif self.Parallel_Resistance == True:
			# param = (2.0 * dict_params_mem_VOx['xa']) / (y - dict_params_mem_VOx['xs'])

			# print(y, t)
			if self.parameter(y) < -20.0:
				expon = 0
			#
			elif self.parameter(y) > -20.0:
				expon = np.exp(self.parameter(y))
			# param 	= (2.0 * dict_params_mem_VOx['xa']) / (y - dict_params_mem_VOx['xs'])
			Gx = self.g0 + self.g1* expon
			Gp = 1.0 / (self.Rp)
			memduct = 1.0/( 1.0 + self.Rs*( Gx + Gp )  )
			Imemristor = self.conductance(y) * Vmem

			dydt = (  memduct*memduct*Vmem*Vmem*Gx - self.gc*( y - self.xs ) ) /self.Cx( y)

			return {'dydt': np.array(dydt), 'Imem': np.array(Imemristor)}


	def Vmemristor_input_Equil(self, x):
		if self.parameter(x) < -20.0:
			expon = 0
		#
		elif self.parameter(x) > -20.0:
			expon = np.exp(self.parameter(x))
		# param 	= (2.0 * dict_params_mem_VOx['xa']) / (y - dict_params_mem_VOx['xs'])
		Gp = 1.0 / (self.Rp)
		Gx = self.g0 + self.g1 * expon
		numer=self.gc*(x - self.xs)
		memduct = (1.0 + self.Rs* (Gx + Gp))
		negative = - np.sqrt( numer/Gx )*memduct
		positive =  np.sqrt( numer/Gx )*memduct
		return {'pos':positive, 'neg':negative}




class Pershin_model:
	def __init__(self, dict_params_mem_Pershin: dict):
		self.b = dict_params_mem_Pershin['b']
		self.a = dict_params_mem_Pershin['a']
		self.Vt = dict_params_mem_Pershin['Vt']



	def memristor_function(self, dict_params_mem_Pershin, dict_params_bridge, dict_simulation_params):
		if dict_params_bridge['bdict_params_mem_VOxridgeCir']:


			Vmem = bridge.solutionEq(y, t, dict_params_mem, dict_params_mem_NbO2, dict_params_bridge)
			# print(Vmem)
		else:
			Vmem = Vmemr(t, dict_params_mem, dict_params_mem_NbO2)
			# print(Vmem)
			if isinstance(Vmem, list):
				Vmem = np.array(Vmem)
		if Vmem == None:
			# print('hallo')
			Vmem = dict_params_bridge['Vmeminitial']

		f = -dict_params_mem_Pershin['b']*Vmem



	def conductance(self, state, dict_params_mem_Pershin):

		return 1.0/state

	def Resistance(self, state, Vmem=1):

		return state

	def StateEquation(self, t, y, Vmem, dict_params_mem_Pershin):

		# if dict_params_bridge['bridgeCir']:
		# 	Vmem = solutionEq(y, t, dict_params_mem, dict_params_mem_Pershin, dict_params_bridge)
		# 	# print(Vmem)
		# else:
		# 	Vmem = Vmemr(t, dict_params_mem, dict_params_mem_Pershin)
		# 	# print(Vmem)
		# 	if isinstance(Vmem, list):
		# 		Vmem = np.array(Vmem)
		# if Vmem == None:
		# 	# print('hallo')
		# 	Vmem = dict_params_bridge['Vmeminitial']


		f = -dict_params_mem_Pershin['b']*Vmem + 0.5*( dict_params_mem_Pershin['b'] - dict_params_mem_Pershin['a'] )*( np.abs(Vmem + dict_params_mem_Pershin['Vt'] ) - np.abs(Vmem - dict_params_mem_Pershin['Vt'] )  )

		Imemristor = self.conductance(y, dict_params_mem_Pershin)*Vmem

		dydt = f*( stepfunc(Vmem)*stepfunc(self.conductance(y, dict_params_mem_Pershin)-dict_params_mem_Pershin['Mon']) + stepfunc(-Vmem)*stepfunc(dict_params_mem_Pershin['Moff'] - self.conductance(y, dict_params_mem_Pershin)) )

		return {'dydt': np.array(dydt), 'Imem': np.array(Imemristor)}




class Stanford_model:
	def __init__(self, dict_params_mem_Stanford: dict):

		self.a0 = dict_params_mem_Stanford['a0']
		self.Eag = dict_params_mem_Stanford['Eag']
		self.q = dict_params_mem_Stanford['q']
		self.l = dict_params_mem_Stanford['l']
		self.I0 = dict_params_mem_Stanford['I0']
		self.g0 = dict_params_mem_Stanford['g0']
		self.g1 = dict_params_mem_Stanford['g1']
		self.V0 = dict_params_mem_Stanford['V0']
		self.vel0 = dict_params_mem_Stanford['vel0']
		self.beta = dict_params_mem_Stanford['beta']
		self.gamma0 = dict_params_mem_Stanford['gamma0']
		self.Ea = dict_params_mem_Stanford['Ear']
		self.kB = dict_params_mem_Stanford['kB']
		self.Cth = dict_params_mem_Stanford['Cth']
		self.T0 = dict_params_mem_Stanford['T0']
		self.Rth = dict_params_mem_Stanford['Rth']
		self.F_min = dict_params_mem_Stanford['F_min']
		self.ginitial1 = dict_params_mem_Stanford['ginitial1']
		self.ginitial2 = dict_params_mem_Stanford['ginitial2']
		self.gmin = dict_params_mem_Stanford['gmin']
		self.gmax = dict_params_mem_Stanford['gmax']
		self.gstep = dict_params_mem_Stanford['gstep']


	def Temperature(self, Vmem, Imemristor):
		return self.T0 + np.abs(Vmem*Imemristor*self.Rth)
		# return dict_params_mem_Stanford['T0'] + Vmem * Vmem*dict_params_mem_Stanford['Cth'] / (dict_params_mem_Stanford['k'])

	def smoothstep(x, x_min=0, x_max=1, N=1):
		x = np.clip((x - x_min) / (x_max - x_min), 0, 1)

		result = 0
		for n in range(0, N + 1):
			result += comb(N + n, n) * comb(2 * N + 1, N - n) * (-x) ** n

		result *= x ** (N + 1)

		return result

	def gamma(self, y, Vmem):
		if Vmem < 0:
			gamma_ini = 16
		else:
			gamma_ini = self.gamma0
		return gamma_ini- self.beta*( ( y/self.g1 )**3 )

	def conductance(self, state):

		return 1.0/state

	def Resistance(self, state, Vmem=1):

		return state

	def Imemristor(self, Vmem, state):
		return self.I0 * np.exp(-state / self.g0) * np.sinh(Vmem / self.V0)

	# def Imemristor(self, Vmem, state):
	# 	MAX_EXP = 700  # Max value for exp to avoid overflow
	# 	MIN_VAL = 1e-10  # Small value to avoid underflow
	#
	# 	# Clamp the inputs to prevent extreme values
	# 	safe_exp_input = np.clip(-state / self.g0, -MAX_EXP, MAX_EXP)
	# 	safe_sinh_input = np.clip(Vmem / self.V0, -MAX_EXP, MAX_EXP)
	#
	# 	safe_exp = np.exp(safe_exp_input)  # Compute exp safely
	# 	safe_sinh = np.sinh(safe_sinh_input)  # Compute sinh safely
	#
	# 	# Avoid underflow by directly scaling the result
	# 	result = self.I0 * safe_exp * safe_sinh
	#
	# 	# Ensure the result is above a minimum threshold
	# 	if result < MIN_VAL:
	# 		result = MIN_VAL
	#
	# 	return result

	def StateEquation(self, t, y, Vmem):
		if y < self.gmin:
			y = self.gmin
			# print('WHAT?',y)
		# print(y)
		if y > self.gmax:
			y = self.gmax
		# y = np.clip(y, self.gmin, self.gmax)
		# y_clamped = min(max(y, self.gmin), self.gmax)  # clamp y between gmin and gmax
		# gamma = self.gamma(y_clamped, Vmem)
		gamma = self.gamma(y, Vmem)
		if gamma*np.abs(Vmem/self.l) < self.F_min:
			# print('hal')
			gamma = 0
		# print(state)
		# print(y, Vmem, t)
		# time.sleep(0.1)
		# print(gamma)
		# print(type(y))
		# print(-y/self.g0)
		Imemristor = self.Imemristor(Vmem, y)
		Temp = self.Temperature(Vmem, Imemristor)
		# Imemristor = self.Imemristor(Vmem, y_clamped)
		# Temp = self.Temperature(Vmem, Imemristor)
		param1 = (self.q*self.Eag)/(self.kB*Temp)
		# exp12 = dict_params_mem_Stanford['q'] * dict_params_mem_Stanford['Eag'] / (dict_params_mem_Stanford['kb'] * Temp)
		param2 = (Vmem*self.q*self.a0*gamma)/(self.l*self.kB*Temp)
		# print(param1)
		# param2=
		# print(gamma)
		# dydt = - dict_params_mem_Stanford['v0']*( np.exp(-exp1*dict_params_mem_Stanford['Eag'])*np.exp(exp2) - np.exp(-exp1*dict_params_mem_Stanford['Ear'])*np.exp(-exp2)  )
		# dydt = - dict_params_mem_Stanford['v0']*( np.exp(-exp1*dict_params_mem_Stanford['Eag'])*np.exp(exp2) - np.exp(-exp1*dict_params_mem_Stanford['Ear'])*np.exp(-exp2)  )
		# dydt2 = Vmem*Imemristor/dict_params_mem_Stanford['Cth'] - (y[1]- dict_params_mem_Stanford['T0'])/dict_params_mem_Stanford['tauth']
		# dydtpre = - self.vel0* np.exp(-param1)*np.sinh(param2)
		dydt = - self.vel0 * np.exp(-param1) * np.sinh(param2)
		# buffer = 1e-10  # smooth transition zone width

		# Original derivative
		# dydt = dydtpre
		#
		# # Add soft repelling effect near boundaries
		# repel_low = -np.abs(dydtpre) * smoothstep(self.gmin - y, 0, buffer, N=2)
		# repel_high = np.abs(dydtpre) * smoothstep(y - self.gmax, 0, buffer, N=2)
		#
		# # Adjust dydt with smooth corrections
		# dydt += repel_low + repel_high
		return {'dydt': np.array(dydt), 'Imem': np.array(Imemristor)}

	# def StateEquation(self, t, y, Vmem):
	# 	# Ensure y stays within bounds
	# 	if y < self.gmin:
	# 		y = self.gmin
	# 	if y > self.gmax:
	# 		y = self.gmax
	#
	# 	# Calculate gamma, Imemristor, and Temperature
	# 	gamma = self.gamma(y, Vmem)
	# 	Imemristor = self.Imemristor(Vmem, y)
	# 	Temp = self.Temperature(Vmem, Imemristor)
	#
	# 	param1 = (self.q * self.Eag) / (self.kB * Temp)
	# 	param2 = (Vmem * self.q * self.a0 * gamma) / (self.l * self.kB * Temp)
	#
	# 	# Clip param2 to prevent overflow in np.sinh
	# 	MAX_SINH_ARG = 700
	# 	param2_clipped = np.clip(param2, -MAX_SINH_ARG, MAX_SINH_ARG)
	#
	# 	# Calculate dydt using the clipped param2
	# 	dydt = -self.vel0 * np.exp(-param1) * np.sinh(param2_clipped)
	#
	# 	return {'dydt': np.array(dydt), 'Imem': np.array(Imemristor)}
	# def StateEquation(self, t, y, Vmem):
	# 	# Ensure y stays within the bounds after every calculation step
	# 	y = np.clip(y, self.gmin, self.gmax)
	#
	# 	# Calculate gamma, Imemristor, and Temperature
	# 	gamma = self.gamma(y, Vmem)
	# 	Imemristor = self.Imemristor(Vmem, y)
	# 	Temp = self.Temperature(Vmem, Imemristor)
	#
	# 	param1 = (self.q * self.Eag) / (self.kB * Temp)
	# 	param2 = (Vmem * self.q * self.a0 * gamma) / (self.l * self.kB * Temp)
	#
	# 	# Clip param2 to prevent overflow in np.sinh
	# 	MAX_SINH_ARG = 700  # Set a threshold to avoid overflow in sinh
	# 	param2_clipped = np.clip(param2, -MAX_SINH_ARG, MAX_SINH_ARG)
	#
	# 	# Calculate dydt using the clipped param2
	# 	dydt = -self.vel0 * np.exp(-param1) * np.sinh(param2_clipped)
	#
	# 	# Ensure dydt is within bounds as well (if applicable)
	# 	dydt = np.clip(dydt, self.gmin, self.gmax)
	#
	# 	return {'dydt': np.array(dydt), 'Imem': np.array(Imemristor)}

class TiO2_model:
	def __init__(self, dict_params_mem_TiO2: dict):
		self.Roff 		= dict_params_mem_TiO2['Roff']
		self.Ron 		= dict_params_mem_TiO2['Ron']
		self.D 			= dict_params_mem_TiO2['D']
		self.mun		= dict_params_mem_TiO2['mun']
		self.p			= dict_params_mem_TiO2['p']
		self.Mem 		= dict_params_mem_TiO2['Mem']
		self.mempos 	= dict_params_mem_TiO2['mempos']
		self.Polarity 	= dict_params_mem_TiO2['Polarity']
		self.Minitial1 	= dict_params_mem_TiO2['Minitial1']
		self.Minitial2 	= dict_params_mem_TiO2['Minitial2']
		self.Mstep 		= dict_params_mem_TiO2['Mstep']
		self.Mmax 		= dict_params_mem_TiO2['Mmax']
		self.Mmin 		= dict_params_mem_TiO2['Mmin']


	def window_function(self, state):

		f = 1 - ( 2.0*state/self.D - 1.0)**(2*self.p)

		return f


	def conductance(self, state):

		return self.Ron*state/self.D + self.Roff*( 1.0 - state/self.D)

	def Resistance(self, state):

		return 1/self.conductance(state)

	def StateEquation(self, t, y, Vmem):


		Imemristor = self.conductance(y)*Vmem

		dydt = self.mun*self.Ron*Imemristor*self.window_function(y)

		return {'dydt': np.array(dydt), 'Imem': np.array(Imemristor)}








#
# if dict_params_mem['memristor'] == 'VOx':
# 	memristor = VOx(dict_params_mem_VOx)
# 	dict_params_memristor = dict_params_mem_VOx
# 	# print(dict_params_memristor)
# 	dict_params_memristor.update({'yinitial1': dict_params_mem_VOx['xinitial1']})
# 	dict_params_memristor.update({'yinitial2': dict_params_mem_VOx['xinitial2']})
# 	if  dict_params_mem_VOx['xsweep']:
# 		xline = np.linspace(dict_params_memristor['xmin'], dict_params_memristor['xmax'], dict_params_memristor['xstep'])
# 		imemxpos=[];imemxneg=[]; vxpos= []; vxneg=[];
#
#
# for i in range(len(xline)):
# 	plt.plot(xline[i], memristor.Vmemristor_input_Equil(xline[i], dict_params_mem_VOx)['pos'],'+')
#
#
# plt.show()