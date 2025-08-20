#Code for Plotting for the memristor's dynamics

#!/usr/bin/python
import params
import params_memristors
from params import dict_params_mem, dict_simulation_params, dict_input_parameters, dict_params_bridge, dict_params_system, dict_params_CNN
from params_memristors import  dict_params_mem_JART, dict_params_mem_Pershin, dict_params_mem_NbO2,  dict_params_mem_VOx, dict_params_mem_TiO2, dict_params_mem_Stanford
# import Lib
# from Lib import solutionODE, solutionEq
import LibDP
from LibDP import Vmemr, solutionODE
import Memristors
from Memristors import JART_Simplified, NbO2_Mott_Simplified, Pershin_model, Stanford_model, VOx,TiO2_model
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
import datetime
now = datetime.datetime.now()
# from mpmath import findroot
# from sympy import I, limit
# from sympy.solvers import solveset
# from sympy.solvers import solve
# from sympy import Symbol, Function, nsolve
# from sympy import sin, cos, exp
# import mpmath
# mpmath.mp.dps = 25
if dict_params_mem['memristor'] == 'JART':
	memristor = JART_Simplified(dict_params_mem_JART)
	dict_params_memristor = dict_params_mem_JART
	memristor.yinitial1 = memristor.Ndinitial1
	memristor.yinitial2 = memristor.Ndinitial2
	memristor.xmin 		= memristor.Ndmin
	memristor.xmax	 	= memristor.Ndmax
	# dict_params_memristor.update({'yinitial1': dict_params_mem_JART['Ndinitial1']})
	# dict_params_memristor.update({'yinitial2': dict_params_mem_JART['Ndinitial2']})
	Ndline = np.logspace(np.log10(memristor.Ndmin), np.log10(memristor.Ndmax), memristor.Ndstep)  # Ndline	= np.logspace(np.log10(Ndmin), np.log10(Ndmax), Ndstep)
	# t 		= np.logspace(dict_simulation_params['logtmin'], dict_simulation_params['logtmax'], timestep )
	t = np.linspace(dict_simulation_params['tmin'], dict_simulation_params['tmax'], dict_simulation_params['tstep'])

elif dict_params_mem['memristor'] == 'NbOx':
	memristor = NbO2_Mott_Simplified(dict_params_mem_NbO2)
	dict_params_memristor = dict_params_mem_NbO2
	# print(dict_params_memristor, memristor.A)
	memristor.yinitial1 = memristor.Tinitial1
	memristor.yinitial2 = memristor.Tinitial2
	# dict_params_memristor.update({'yinitial1': dict_params_mem_NbO2['Tinitial1']})
	# dict_params_memristor.update({'yinitial2': dict_params_mem_NbO2['Tinitial2']})
	Τline = np.linspace(memristor.Tmin, memristor.Tmax, memristor.Tstep)  # Τline	= np.logspace(np.log10(Ndmin), np.log10(Ndmax), Ndstep)
	t = np.linspace(dict_simulation_params['tmin'], dict_simulation_params['tmax'], dict_simulation_params['tstep'])

	if  dict_params_mem_NbO2['Tsweep']:
		Tx = Τline
		imemxpos=[];imemxneg=[]; vxpos= []; vxneg=[];

# t 		= np.linspace(dict_simulation_params['tmin'], dict_simulation_params['tmax'], dict_simulation_params['tstep'] )
# Τline	= np.logspace(dict_params_mem_NbO2['Τmin'], dict_params_mem_NbO2['Τmax'], dict_params_mem_NbO2['Tstep'])  # Τline	= np.logspace(np.log10(Ndmin), np.log10(Ndmax), Ndstep)
elif dict_params_mem['memristor'] == 'Pershin':
	memristor = Pershin_model(dict_params_mem_Pershin)
	dict_params_memristor = dict_params_mem_Pershin
	# print(dict_params_memristor)
	memristor.yinitial1 = memristor.Minitial1
	memristor.yinitial2 = memristor.Minitial2
	# dict_params_memristor.update({'yinitial1': dict_params_mem_Pershin['Minitial1']})
	# dict_params_memristor.update({'yinitial2': dict_params_mem_Pershin['Minitial2']})
	Mline = np.linspace(memristor.Mon, memristor.Moff,memristor.Mstep)  # Τline	= np.logspace(np.log10(Ndmin), np.log10(Ndmax), Ndstep)
	t = np.linspace(dict_simulation_params['tmin'], dict_simulation_params['tmax'], dict_simulation_params['tstep'])


elif dict_params_mem['memristor'] == 'Stanford':
	memristor = Stanford_model(dict_params_mem_Stanford)
	dict_params_memristor = dict_params_mem_Stanford
	# print(dict_params_memristor)
	memristor.yinitial1 = memristor.ginitial1
	memristor.yinitial2 = memristor.ginitial2
	memristor.xmin = memristor.gmin
	memristor.xmax = memristor.gmax
	memristor.xstep= memristor.gstep
	# dict_params_memristor.update({'yinitial1': dict_params_mem_Pershin['Minitial1']})
	# dict_params_memristor.update({'yinitial2': dict_params_mem_Pershin['Minitial2']})
	# Mline = np.linspace(memristor.Mon, memristor.Moff,memristor.Mstep)  # Τline	= np.logspace(np.log10(Ndmin), np.log10(Ndmax), Ndstep)



elif dict_params_mem['memristor'] == 'VOx':
	memristor = VOx(dict_params_mem_VOx)
	dict_params_memristor = dict_params_mem_VOx
	# print(dict_params_memristor)
	memristor.yinitial1 = memristor.xinitial1
	memristor.yinitial2 = memristor.xinitial2
	# dict_params_memristor.update({'yinitial2': dict_params_mem_VOx['xinitial2']})
	if  dict_params_mem_VOx['xsweep']:
		xline = np.linspace(dict_params_memristor['xmin'], dict_params_memristor['xmax'], dict_params_memristor['xstep'])
		imemxpos=[];imemxneg=[]; vxpos= []; vxneg=[];


# t 		= np.linspace(dict_simulation_params['tmin'], dict_simulation_params['tmax'], dict_simulation_params['tstep'] )
# Τline	= np.logspace(dict_params_mem_NbO2['Τmin'], dict_params_mem_NbO2['Τmax'], dict_params_mem_NbO2['Tstep'])  # Τline	= np.logspace(np.log10(Ndmin), np.log10(Ndmax), Ndstep)

elif dict_params_mem['memristor'] == 'Stanford':
	memristor = Stanford_model(dict_params_mem_Stanford)
	dict_params_memristor = dict_params_mem_Stanford
	# print(dict_params_memristor)
	memristor.yinitial1 = memristor.ginitial1
	memristor.yinitial2 = memristor.ginitial2
	gline = np.linspace(dict_params_memristor['gmin'], dict_params_memristor['gmax'], dict_params_memristor['gstep'])


elif dict_params_mem['memristor'] == 'TOx':
	memristor = TiO2_model(dict_params_mem_TiO2)
	dict_params_memristor = dict_params_mem_TiO2
	# print(dict_params_memristor)
	memristor.yinitial1 = memristor.Minitial1
	memristor.yinitial2 = memristor.Minitial2

t 		= np.linspace(dict_simulation_params['tmin'], dict_simulation_params['tmax'], dict_simulation_params['tstep'] )
# print(dict_params_memristor)
# print()
# for i in range(len(xline)):
#
# print(t, len(t))
# 	plt.plot(xline[i],  memristor.memductunce( xline[i], dict_params_mem_VOx), '+')
# break
####################################################################################################################################################################################
if dict_input_parameters['plot_St_dStdt']:
	if isinstance( dict_params_mem['freq'], list):
		j=0
		freq=dict_params_mem['freq']
		# print(dict_params_mem['freq'])
		for k in dict_params_mem['freq']:
			dict_params_mem.update({'freq': k})

			solution = solutionODE(t, dict_simulation_params['tmin'], dict_simulation_params['tmax'],  memristor.yinitial1, dict_params_mem, dict_params_memristor, dict_params_bridge, memristor)
			print(solution.y[:][0])
			imem=[]

			for i in range(len(solution.t)):
				# if dict_params_mem['memristor']=='JART':
				# 	imem.append(memristor.oxygenVacancyConcetrationODE(solution.t[i], solution.y[0][i], dict_params_mem, dict_params_memristor, dict_params_bridge)['Imem'])
				# elif dict_params_mem['memristor']=='NbOx':
				# 	imem.append(memristor.TemperatureStateEquation(solution.t[i], solution.y[0][i], dict_params_mem, dict_params_memristor,  dict_params_bridge )['Imem']   )
				# elif dict_params_mem['memristor']=='Pershin':
				# 	imem.append(memristor.StateEquation(solution.t[i], solution.y[0][i], dict_params_mem, dict_params_memristor,  dict_params_bridge )['Imem']   )
				imem.append(memristor.StateEquation(solution.t[i], solution.y[0][i], Vmemr( solution.t[i], dict_params_mem, dict_params_memristor ), dict_params_memristor)['Imem'])
	else:
		freq=0
		# print(dict_params_mem['Vmem'])
		# print('t', t, len(t))
		solution = solutionODE(t, dict_simulation_params['tmin'], dict_simulation_params['tmax'], memristor.yinitial1,
							   dict_params_mem, dict_params_memristor, dict_params_bridge, memristor)
		print(solution)
		# print(len(solution.t))
		# print(oxygenVacancyConcetrationODE(solution.t, solution.y[0], dict_params_mem, dict_params_bridge)['Imem'])
		imem=[]
		for i in range(len(solution.t)):
			# if dict_params_mem['memristor'] == 'JART':
			# 	imem.append(memristor.oxygenVacancyConcetrationODE(solution.t[i], solution.y[0][i], dict_params_mem, dict_params_memristor, dict_params_bridge)['Imem'])
			# elif dict_params_mem['memristor'] == 'NbOx':
			# 	imem.append(memristor.TemperatureStateEquation(solution.t[i], solution.y[0][i], dict_params_mem, dict_params_memristor, dict_params_bridge)['Imem'])
			# # imem.append(memristor.oxygenVacancyConcetrationODE(solution.t[i], solution.y[0][i], dict_params_mem, dict_params_memristor, dict_params_bridge)['Imem'])
			# elif dict_params_mem['memristor'] == 'Pershin':
			# 	imem.append(memristor.StateEquation(solution.t[i], solution.y[0][i], dict_params_mem, dict_params_memristor, dict_params_bridge)['Imem'])
			imem.append(memristor.StateEquation(solution.t[i], solution.y[0][i], Vmemr( solution.t[i], dict_params_mem, dict_params_memristor ) )['Imem'])
			# print('k', solution.y[0][i])

	if dict_params_mem['memristor']=='NbOx':
		if dict_params_mem_NbO2['Tsweep']:
		# if isinstance( dict_params_mem['freq'], list)
			for i in range(len(Tx)):
				imempos = memristor.conductance(Tx[i]) * memristor.Vmemristor_Temp_input_Equil(Tx[i])['pos']
				imemneg = memristor.conductance(Tx[i]) * memristor.Vmemristor_Temp_input_Equil(Tx[i])['neg']
				vxpos.append(memristor.Vmemristor_Temp_input_Equil(Tx[i])['pos']+imempos*0)
				vxneg.append(memristor.Vmemristor_Temp_input_Equil(Tx[i])['neg']+imemneg*0)
				imemxpos.append(memristor.conductance(Tx[i]) * memristor.Vmemristor_Temp_input_Equil(Tx[i])['pos'])
				imemxneg.append(memristor.conductance(Tx[i]) * memristor.Vmemristor_Temp_input_Equil(Tx[i])['neg'])
			data = np.array([vxpos, vxneg,imemxpos, imemxneg]).transpose()
			np.savetxt('results/I-V.csv', data, fmt="%10.16f", delimiter=",")
	elif dict_params_mem['memristor']=='VOx':
		if dict_params_mem_VOx['xsweep']:
		# if isinstance( dict_params_mem['freq'], list)
			for i in range(len(xline)):

				vxpos.append(memristor.Vmemristor_input_Equil(xline[i], dict_params_mem_VOx)['pos'])
				vxneg.append(memristor.Vmemristor_input_Equil(xline[i], dict_params_mem_VOx)['neg'])
				imemxpos.append(memristor.conductance(xline[i], dict_params_mem_VOx) * memristor.Vmemristor_input_Equil(xline[i], dict_params_mem_VOx)['pos'])
				imemxneg.append(memristor.conductance(xline[i], dict_params_mem_VOx) * memristor.Vmemristor_input_Equil(xline[i], dict_params_mem_VOx)['neg'])

			# vmem1.append(solutionEq(solution.y[i], dict_params_mem, dict_params_bridge))
# print(imem)
#####################################################Bridge###############################################################################################################################

if dict_input_parameters['plot_DRM']:
	x = np.linspace(memristor.xmin, memristor.xmax, memristor.xstep)


colorbar  = ['red', 'green', 'blue','yellow', 'black', 'purple', 'magenta' ]

# ADD PLOTS
####################################################################################################################################################################################
axis_color  = 'lightgoldenrodyellow'


####################################################################################################################################################################################
''' All plots in latex mode '''
from matplotlib import rc
plt.rc('text', usetex=True)
plt.rc('font', family='sans-serif')

plt.rcParams['agg.path.chunksize'] = 10000

''' STYLEPACKS '''
titlefont = {
  'family' : 'serif',
  'color'  : 'black',
  'weight' : 'normal',
  'size'   : 39,
  }

labelfont = {
  'family' : 'sans-serif',
  # 'color'  : 'black',
  'weight' : 'normal',
  'style'  : 'normal',
  'size'   : 36,
  }

annotationfont = {
  'family' : 'monospace',
  'color'  : (0, 0.27, 0.08),
  'weight' : 'normal',
  'size'   : 14,
  }

# plot parameter
axisLabel = 80;
titleLabel= 60;
ticksize  = 70
labelsize = 70
labelpad  = 30
dpi_val   = 150;
figwidth  = 40;
figheight = 20;
dpi_value = 300;




# xmin = 0.0
# xmax = 3.0
#
# print(Vmemr( solution.t[:], dict_params_mem, dict_params_memristor ) )
# vbar= [1, 4, 16, 128]
# colorbar=['blue','green','orange','purple']
if dict_params_bridge['bridgeCir']==False:
	if dict_input_parameters['plot_St_dStdt']:
		fig1         = plt.figure(figsize=(figwidth,figheight))
		ax1          = fig1.add_subplot(111)
		# plt.title(r'Phase portrait of $Nd(t)$',fontsize=36)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
		plt.title(r'Current-Voltage characteristic',fontsize=titleLabel)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));

		plt.grid()
		# ax.set_xlim(xmin, xmax)
		if dict_params_mem['memristor'] == 'NbOx':
			# plt.xlabel(r'$I_{M}[A]$',fontsize=axisLabel,labelpad=-5)
			plt.xlabel(r'$V_{M}[V]$', fontsize=axisLabel, labelpad=-5)
		else:
			plt.xlabel(r'$V_{M}[V]$', fontsize=axisLabel, labelpad=-5)
		# plt.ylabel(r'$\frac{dNd}{Nd}$',rotation=0, fontsize=85, labelpad=30)
		if dict_params_mem['memristor'] == 'NbOx':
			plt.ylabel(r'$V_{M}[V]$',rotation=90, fontsize=axisLabel, labelpad=labelpad)
		else:
			plt.ylabel(r'$V_{M}[V]$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
			# plt.ylabel(r'$I_{M}[A]$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
		ax1.tick_params(axis='both', which='major', labelsize=ticksize, pad=1)
		# ax.set_xlim(0.0, 5.0)
		if dict_params_mem['memristor'] == 'JART' or dict_params_mem['memristor'] == 'Stanford':
			plt.yscale('log',base=10)
			# print('d')
		# print(oxygenVacancyConcetrationODE(1.0, t, -0.5))
		if isinstance( freq, list):
			j=0
			# print(dict_params_mem['freq'])
			for k in freq:
				dict_params_mem.update({'freq': k})
				# print(dict_params_mem['freq'])
				if dict_params_mem['memristor']=='JART' or dict_params_mem['memristor'] == 'Stanford':
					[imemvsvmem] = ax1.plot(Vmemr(solution.t, dict_params_mem, dict_params_memristor), np.abs(imem), '-', color=colorbar[j], label='$V_{M}=$%.2f sin(2$\pi\cdot$%.1ft)' %(dict_params_mem['Ampl'], k ))#,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
				else:
					[imemvsvmem] = ax1.plot(Vmemr(solution.t, dict_params_mem, dict_params_memristor), np.abs(imem), '-', linewidth = 2, color=colorbar[j], label='$V_{M}=$%.2f sin(2$\pi\cdot$%.1ft)' %(dict_params_mem['Ampl'], k ))#,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
				j=j+1
		else:
			if dict_params_mem['memristor'] == 'JART' or dict_params_mem['memristor'] == 'Stanford':
				[imemvsvmem] = ax1.plot(Vmemr(solution.t, dict_params_mem, dict_params_memristor), np.abs(imem), '-', color='red', label='$V_{M}=$%.2f sin(2$\pi\cdot$%.1ft)' % (dict_params_mem['Ampl'], dict_params_mem['freq']))  # ,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])

			else:
				# [imemvsvmem] = ax1.plot(imem, Vmemr(solution.t, dict_params_mem, dict_params_memristor), '-', color='red', label='$V_{M}=$%.2f sin(2$\pi\cdot$%.1ft)' %(dict_params_mem['Ampl'], dict_params_mem['freq']))#,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])

				[imemvsvmem] = ax1.plot(Vmemr(solution.t, dict_params_mem, dict_params_memristor), (imem), '-', linewidth = 2, color='red', label='$V_{M}=$%.2f sin(2$\pi\cdot$%.1ft)' %(dict_params_mem['Ampl'], dict_params_mem['freq']))#,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
		if dict_params_mem['memristor'] == 'NbOx' and dict_params_mem_NbO2['Tsweep']:
		# if :
			[imemvsvmempos] = ax1.plot(vxpos, imemxpos, '-', color=colorbar[1],  label='Temperature sweep', linewidth = 2)  # ,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
			[imemvsvmemneg] = ax1.plot(vxneg, imemxneg, '-', color=colorbar[1], linewidth = 2)
		# if :
		# 	[imemvsvmempos] = ax1.plot(imemxpos, vxpos, '-', color=colorbar[1], label='Temperature sweep')  # ,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
		# 	[imemvsvmemneg] = ax1.plot(imemxneg, vxneg, '-', color=colorbar[1])
		elif dict_params_mem['memristor'] == 'VOx' and dict_params_memristor['xsweep']:
			[imemvsvmempos] = ax1.plot(vxpos, imemxpos, '-', color=colorbar[1],
									   label='xsweep')  # ,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
			[imemvsvmemneg] = ax1.plot(vxneg, imemxneg, '-', color=colorbar[1])

		ax1.legend(loc='best', prop=labelfont)

		# ax1.legend(bbox_to_anchor=(0.7415,0.75), prop=labelfont)
		# plt.legend(fontsize=25)
		plt.savefig('Plots/I-V_%d_%d_%d.pdf' %(now.year, now.month, now.day), dpi=dpi_value)
		plt.savefig('Plots/I-V_%d_%d_%d.svg' %(now.year, now.month, now.day), dpi=dpi_value)
		plt.savefig('Plots/I-V_%d_%d_%d.png' %(now.year, now.month, now.day), dpi=dpi_value)


		fig2         = plt.figure(figsize=(figwidth,figheight))
		ax2          = fig2.add_subplot(111)
		# plt.title(r'Phase portrait of $Nd(t)$',fontsize=36)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
		if dict_params_mem['memristor'] == 'JART':
			plt.title(r'Time series of oxygen vacancies', fontsize=titleLabel)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
			plt.ylabel(r'$N_{d}$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
			label = 'disc oxygen vacancy concentration $N_{d}$'
		elif dict_params_mem['memristor'] == 'NbOx':
			# print('l')
			plt.title(r'Time series of Temperature (NbOx)',fontsize=titleLabel)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
			plt.ylabel(r'$T$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
			label ='Temperature T'
			# print(label)
		elif dict_params_mem['memristor'] == 'VOx':
			# print('l')
			plt.title(r'Time series of state (VOx)',fontsize=titleLabel)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
			plt.ylabel(r'$x$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
			label ='State x'
			# print(label)
		elif dict_params_mem['memristor'] == 'Pershin':
			plt.title(r'Time series of Memristance (Pershin)',fontsize=titleLabel)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
			plt.ylabel(r'$M$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
			label = 'Memristance M'

		elif dict_params_mem['memristor'] == 'Stanford':
			plt.title(r'Time series of gap growth',
					  fontsize=titleLabel)  # \cdot$%2.4E Hz' %(w/(2.0*np.pi)));
			plt.ylabel(r'$g$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
			label = 'gap growth g'
		# plt.title(r'digital case for $\omega=2\pi$, INV=%.4f, v=%d'%(INV,v),fontsize=36)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));

		plt.grid()
		plt.xlabel(r'$t$',fontsize=axisLabel,labelpad=-5)

		ax2.tick_params(axis='both', which='major', labelsize=ticksize, pad=1)


		# plt.yscale('log',base=10)
		# #
		# #

		[Ndtime1] = ax2.plot(solution.t, solution.y[:][0], '+', label = label)#,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
		# [Ndtime1] = ax2.plot(solution.t, memristor.Resistance(solution.y[:][0]), 'o', label = 'Memristance M')#,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])

		# [Ndtime2] = ax2.plot(solution.t, Vmemr(solution.t, dict_params_mem, dict_params_memristor), 'o', label = 'Vmemr')#,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
		# [Ndtime2] = ax2.plot(solution.t, imem, 'o', label = 'Imemr')#,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])

		# for i in range(len(solution.y[0])):
		# 	plt.plot(solution.t[i], oxygenVacancyConcetrationODE(solution.t[i], solution.y[i][0], dict_params_mem, dict_params_bridge)['Tempe'], '+', 'g')#,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])

		 # Vmemr(solution.t, dict_params_mem)

		ax2.legend(loc='best', prop=labelfont)

		# ax1.legend(bbox_to_anchor=(0.7415,0.75), prop=labelfont)
		# plt.legend(fontsize=25)
		plt.savefig('Plots/TimeSerNd_%d_%d_%d.pdf' %(now.year, now.month, now.day), dpi=dpi_value)
		plt.savefig('Plots/TimeSerNd_%d_%d_%d.svg' %(now.year, now.month, now.day), dpi=dpi_value)
		plt.savefig('Plots/TimeSerNd_%d_%d_%d.png' %(now.year, now.month, now.day), dpi=dpi_value)

	if dict_params_mem['memristor'] == 'NbOx':
		if dict_params_mem_NbO2['Tsweep']:
			fig3 = plt.figure(figsize=(figwidth, figheight))
			ax3 = fig3.add_subplot(111)
			# plt.title(r'Phase portrait of $Nd(t)$',fontsize=36)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
			plt.title(r'Current-Voltage characteristic (Temperature Sweep)', fontsize=titleLabel)  # \cdot$%2.4E Hz' %(w/(2.0*np.pi)));

			plt.grid()
			# ax.set_xlim(xmin, xmax)
			plt.xlabel(r'$V_{M}[V]$', fontsize=axisLabel, labelpad=-5)
			# plt.ylabel(r'$\frac{dNd}{Nd}$',rotation=0, fontsize=85, labelpad=30)
			plt.ylabel(r'$I_{M}[A]$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
			ax3.tick_params(axis='both', which='major', labelsize=ticksize, pad=1)
			# ax.set_xlim(0.0, 5.0)
			# [imemvsvmempos] = ax3.plot(imemxpos, vxpos, '-', color=colorbar[0],
			# 						   label='Temperature sweep')  # ,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
			# [imemvsvmemneg] = ax3.plot( imemxneg, vxneg, '-', color=colorbar[0])
			[imemvsvmempos] = ax3.plot(vxpos, imemxpos, '-', color=colorbar[0],  label='Temperature sweep')  # ,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
			[imemvsvmemneg] = ax3.plot(vxneg, imemxneg, '-', color=colorbar[0])

			# fig4 = plt.figure(figsize=(figwidth, figheight))
			# ax4 = fig4.add_subplot(111)
			# # plt.title(r'Phase portrait of $Nd(t)$',fontsize=36)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
			# plt.title(r'Phase Plane',
			# 		  fontsize=titleLabel)  # \cdot$%2.4E Hz' %(w/(2.0*np.pi)));
			#
			# plt.grid()
			# # ax.set_xlim(xmin, xmax)
			# plt.xlabel(r'$V_{M}[V]$', fontsize=axisLabel, labelpad=-5)
			# # plt.ylabel(r'$\frac{dNd}{Nd}$',rotation=0, fontsize=85, labelpad=30)
			# plt.ylabel(r'$\dot{V}$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
			# ax3.tick_params(axis='both', which='major', labelsize=ticksize, pad=1)
			# # ax.set_xlim(0.0, 5.0)
			# # [imemvsvmempos] = ax3.plot(imemxpos, vxpos, '-', color=colorbar[0],
			# # 						   label='Temperature sweep')  # ,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
			# # [imemvsvmemneg] = ax3.plot( imemxneg, vxneg, '-', color=colorbar[0])
			# [imemvsvmempos] = ax3.plot(vxpos, imemxpos, '-', color=colorbar[0],
			# 						   label='Temperature sweep')  # ,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
			# [imemvsvmemneg] = ax3.plot(vxneg, imemxneg, '-', color=colorbar[0])
	elif dict_params_mem['memristor'] == 'VOx':
		if dict_params_mem_VOx['xsweep']:
			# print('lasd')
			fig3 = plt.figure(figsize=(figwidth, figheight))
			ax3 = fig3.add_subplot(111)
					# plt.title(r'Phase portrait of $Nd(t)$',fontsize=36)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
			plt.title(r'Current-Voltage characteristic (x Sweep)',
							  fontsize=titleLabel)  # \cdot$%2.4E Hz' %(w/(2.0*np.pi)));

			plt.grid()
					# ax.set_xlim(xmin, xmax)
			plt.xlabel(r'$V_{M}[V]$', fontsize=axisLabel, labelpad=-5)
					# plt.ylabel(r'$\frac{dNd}{Nd}$',rotation=0, fontsize=85, labelpad=30)
			plt.ylabel(r'$I_{M}[A]$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
			ax3.tick_params(axis='both', which='major', labelsize=ticksize, pad=1)
					# ax.set_xlim(0.0, 5.0)
			[imemvsvmempos] = ax3.plot(vxpos, imemxpos, '-', color=colorbar[1],
											   label='Temperature sweep')  # ,  color=colorbar[i], label='Vmem=%.4f'%Vmemr()[i])
			[imemvsvmemneg] = ax3.plot(vxneg, imemxneg, '-', color=colorbar[1])

		ax3.legend(loc='best', prop=labelfont)
		plt.savefig('Plots/xsweep_%d_%d_%d.pdf' %(now.year, now.month, now.day), dpi=dpi_value)
		plt.savefig('Plots/xsweep_%d_%d_%d.svg' %(now.year, now.month, now.day), dpi=dpi_value)
		plt.savefig('Plots/xsweep_%d_%d_%d.png' %(now.year, now.month, now.day), dpi=dpi_value)
#
#
if dict_input_parameters['plot_DRM']:
	fig4         = plt.figure(figsize=(figwidth,figheight))
	ax4          = fig4.add_subplot(111)
	# plt.title(r'Phase portrait of $Nd(t)$',fontsize=36)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
	# if dict_params_mem['memristor'] == 'JART':
	# 	plt.title(r'Time series of oxygen vacancies', fontsize=titleLabel)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
	# 	plt.ylabel(r'$N_{d}$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
	# 	label = 'disc oxygen vacancy concentration $N_{d}$'
	# elif dict_params_mem['memristor'] == 'NbOx':
	# 	# print('l')
	# 	plt.title(r'Time series of Temperature (NbOx)',fontsize=titleLabel)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
	# 	plt.ylabel(r'$T$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
	# 	label ='Temperature T'
	# 	# print(label)
	# elif dict_params_mem['memristor'] == 'VOx':
	# 	# print('l')
	# 	plt.title(r'Time series of state (VOx)',fontsize=titleLabel)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
	# 	plt.ylabel(r'$x$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
	# 	label ='State x'
	# 	# print(label)
	# elif dict_params_mem['memristor'] == 'Pershin':
	# 	plt.title(r'Time series of Memristance (Pershin)',fontsize=titleLabel)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));
	# 	plt.ylabel(r'$M$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
	# 	label = 'Memristance M'
	#
	# elif dict_params_mem['memristor'] == 'Stanford':
	# 	plt.title(r'Time series of gap growth',
	# 			  fontsize=titleLabel)  # \cdot$%2.4E Hz' %(w/(2.0*np.pi)));
	# 	plt.ylabel(r'$g$', rotation=90, fontsize=axisLabel, labelpad=labelpad)
	# 	label = 'gap growth g'
	# plt.title(r'digital case for $\omega=2\pi$, INV=%.4f, v=%d'%(INV,v),fontsize=36)#\cdot$%2.4E Hz' %(w/(2.0*np.pi)));

	plt.grid()
	plt.xlabel(r'$t$',fontsize=axisLabel,labelpad=-5)

	ax4.tick_params(axis='both', which='major', labelsize=ticksize, pad=1)
	Vm = np.linspace(-2.3, 2.3, 30)
	for i in range(len(Vm)):
		xs = []
		ys = []
		for j in range(len(x)):
			result = memristor.StateEquation(0, x[j], Vm[i])
			xs.append(x[j])
			ys.append(result['dydt'])
		ax4.plot(xs, ys, label=f"Vmem={Vm[i]:.4f}")


	ax4.legend(loc='best', prop=labelfont)

	# ax1.legend(bbox_to_anchor=(0.7415,0.75), prop=labelfont)
	# plt.legend(fontsize=25)
	# plt.savefig('Plots/TimeSerNd_%d_%d_%d.pdf' %(now.year, now.month, now.day), dpi=dpi_value)
	# plt.savefig('Plots/TimeSerNd_%d_%d_%d.svg' %(now.year, now.month, now.day), dpi=dpi_value)
	# plt.savefig('Plots/TimeSerNd_%d_%d_%d.png' %(now.year, now.month, now.day), dpi=dpi_value)



# ax.legend()
# ax1.legend()
# ax2.legend()
# ax3.legend()
# ax4.legend()It
# ax5.legend()
plt.show()
