#%%
import numpy as np
import matplotlib.pyplot as plt
import json

import sys, os
sys.path.append(os.path.join(os.path.dirname(__file__), '../../../', 'src_pyWrapper'))
SEMBA_EXE = '../../../build-rls/bin/semba-fdtd'
OUTPUTS_FOLDER = '../../outputs/'

from pyWrapper import *



#####################################################
# %% Generate excitation and visualize
dt = 1.5e-11
tf = 300e-9
tc = 150e-9
f = 1e8
A = 10

k = 6e7
def sigmoid(z, z0, k):
    return 1/(1 + np.exp(-k*(z-z0)))

def sigmoid_integral(z_init,z_end,z0,k):
    return np.log(1+np.exp(k*(z_end-z0)))/k - np.log(1+np.exp(k*(z_init-z0)))/k

t = np.arange(0, tf, dt)
e = np.zeros(len(t))

for i, tv in enumerate(t):
    e[i] = sigmoid(tv, tc, k)
 
plt.figure()
plt.plot(t*1e9,e)
plt.xlabel('Time (ns)')

data = np.zeros((len(t), 2))
data[:,0] = t
data[:,1] = e
np.savetxt('source.exc', data)


#####################################################
# %% Run solver
fn = 'capacitor_fractional_conformal.fdtd.json'
solver = FDTD(input_filename = fn, path_to_exe=SEMBA_EXE)
solver.cleanUp()
solver.run()
probe_names = solver.getSolvedProbeFolders("Point_probe")
p_conf = Probe(list(filter(lambda x: '_Ez_' in x, probe_names))[0])

# %%
fn = 'capacitor_fractional_staircased.fdtd.json'
solver = FDTD(input_filename = fn, path_to_exe=SEMBA_EXE)
solver.cleanUp()
solver.run()
probe_names = solver.getSolvedProbeFolders("Point_probe")
p_sc = Probe(list(filter(lambda x: '_Ez_' in x, probe_names))[0])
#####################################################
# %% Plot results
dx = 10e-3
nx = 10
nprime = 2
nz = 1
eps = 8.85e-12

Q_conf = sigmoid_integral(0, 0.3e-6, tc, k)
Q_sc = sigmoid_integral(0, 0.3e-6, tc, k)

idx = p_conf['field'].size-1
E_conf = np.abs(p_conf['field'][idx])
C_conf = Q_conf/(E_conf*0.75*dx)

idx = p_sc['field'].size-1
E_sc = np.abs(p_sc['field'][idx])
C_sc = Q_sc/(E_sc*1*dx)

A = (nx*dx)**2
C_th = eps*A/(0.75*dx)


# k=2e8
print('C_conf:', C_conf)
print('C_sc:', C_sc)
print('C_th:', C_th)
print('e_conf(%):', 100*(C_conf-C_th)/C_th)
print('e_sc(%):', 100*(C_sc-C_th)/C_th)


