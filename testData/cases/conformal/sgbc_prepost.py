# %%
import numpy as np
from numpy.fft import *
import matplotlib.pyplot as plt
import scipy.constants
from skrf.media import Freespace
from skrf.frequency import Frequency


import sys, os
sys.path.append(os.path.join(os.path.dirname(__file__), '../../../', 'src_pyWrapper'))
SEMBA_EXE = '../../../build-rls/bin/semba-fdtd'

from pyWrapper import *

# %% Generate excitation and visualize
dt = 1e-12
w0 = 0.1e-9    # ~ 2 GHz bandwidth
t0 = 10*w0
t = np.arange(0, t0+20*w0, dt)
f = np.exp( -np.power(t-t0,2)/ w0**2 )

plt.figure()
plt.plot(t,f)

data = np.zeros((len(t), 2))
data[:,0] = t
data[:,1] = f
np.savetxt('gauss.exc', data)
 
fq = fftfreq(len(t))/dt
F = fft(f)
F = F[fq>=0]
fq = fq[fq>=0]
Fmax = np.max(np.abs(F))
Fcut = Fmax / np.sqrt(2.0)
idx = (np.abs(np.abs(F) - Fcut)).argmin()

plt.figure()
plt.plot(fq, np.abs(F),'.-')
plt.axvline(x = fq[idx], color = 'r')
plt.xlim(0,5e9)
plt.ylim(1e-9, 1e6)
plt.yscale('log')

plt.grid()

# %% Run solver
fn = 'shieldingEffectiveness.fdtd.json'
solver = FDTD(input_filename = fn, path_to_exe=SEMBA_EXE)
solver.cleanUp()
solver.run()

# %% Postprocess
back = Probe(solver.getSolvedProbeFolders("back")[0])
front = Probe(solver.getSolvedProbeFolders("front")[0])
# plt.plot(back['time'], back['incident'], label='incident')    
# plt.plot(back['time'],  back['field'], label='back')
# plt.legend()
# plt.xlim(0,3e-9)


t = back['time']
dt = t[1] - t[0]
fq  = fftfreq(len(t))/dt
INC = fft(back['incident'])
BACK  = fft(back['field'])
S21 = BACK/INC

fmin = 8e6
fmax = 1e9
idx_min = (np.abs(fq - fmin)).argmin()
idx_max = (np.abs(fq - fmax)).argmin()
f = fq[idx_min:idx_max]
fdtd_s21 = S21[idx_min:idx_max]

freq = Frequency.from_f(f, unit='Hz')
air =  Freespace(freq)

sigma = 100
width = 10e-3

mat_ep_r = (1+sigma/(1j*freq.w*scipy.constants.epsilon_0))
conductive_material = Freespace(freq, ep_r=mat_ep_r)

slab = air.thru() ** conductive_material.line(width, unit='m') ** air.thru()
# %%

plt.figure()
plt.plot(f, 20*np.log10(np.abs(fdtd_s21)),'.-', label='FDTD')
plt.plot(f, 20*np.log10(np.abs(slab.s[:,0,1])),'--', label='Analytical')
plt.xlim(fmin,fmax)
plt.grid(which='both')
plt.xscale('log')
plt.legend()

# %%
t = back['time']

plt.figure()
plt.plot(t, front['incident'], label="incident")
plt.plot(t, back['field'], '.',label="transmitted")
plt.plot(t, front['field'], label="reflected")
plt.grid(which='both')
plt.xlim(0,3e-9)
plt.legend()
# %%
