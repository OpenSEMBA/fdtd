# %%
from os import environ as env
from sys import platform
import numpy as np
from numpy.fft import *
import matplotlib.pyplot as plt
from skrf.media import Freespace
from skrf.frequency import Frequency
import pandas as pd

import sys, os
sys.path.append(os.path.join(os.path.dirname(__file__), '../../../', 'src_pyWrapper'))
SEMBA_EXE = '../../../build-rls/bin/semba-fdtd'

from pyWrapper import *


if platform == "linux" or platform == "linux2":
    sys_name = "linux/"
    env["SPICE_SCRIPTS"] = "./"
elif platform == "win32":
    sys_name = "windows/"
    env["SPICE_SCRIPTS"] = "./"

def R_sheet(sigma, L, theta, thickness, width):
    return L/(np.cos(np.deg2rad(theta))*sigma*width*thickness)

def generateGaussExcitation():
    dt = 0.8e-12
    w0 = 0.1e-9 
    t0 = 10*w0
    t = np.arange(0, t0+200*w0, dt)
    f = np.exp( -np.power(t-t0,2)/ w0**2 )

    data = np.zeros((len(t), 2))
    data[:,0] = t
    data[:,1] = f
    np.savetxt('gauss.exc', data)

def generateSoftRamp():
    t0 = 0.1e-6
    tf = 400.0e-9
    dt = 1e-11
    s = 27.0e-6
    t = np.arange(0,tf,dt)
    f = np.exp(-(t-t0)**2/(2*s**2))*(t<=t0) + 1.0*(t>t0)
    data = np.zeros((len(t), 2))
    data[:,0] = t
    data[:,1] = f
    np.savetxt('softRamp.exc', data)
    plt.figure()
    plt.plot(data[:,0], data[:,1],'.')
    # plt.xscale('log')
    plt.grid()

def generateSlowRamp():
    t0 = 5e-9
    t1 = 25e-9
    tf = 500e-9
    dt = 1e-12
    slope = 1/(t1-t0)

    t = np.arange(0, tf, dt)
    data = np.zeros((len(t), 2))
    data[:,0] = t
    for i in range(len(t)):
        if t[i] <= t0:
            data[i,1] = 0.0
        elif (t[i] >= t0 and t[i] <= t1):
            data[i,1] = (t[i]-t0)*slope
        elif t[i] > t1:
            data[i,1] = 1.0

    np.savetxt('./ramp_slow.exc', data)

    plt.figure()
    plt.plot(data[:,0], data[:,1],'.')
    # plt.xscale('log')
    plt.grid()

def generateGaussExcitationAndShow():
    dt = 0.1e-12
    w0 = 0.1e-9    # ~ 2 GHz bandwidth
    t0 = 5*w0
    t = np.arange(0, t0+200*w0, dt)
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

# %% 
generateGaussExcitation()
# %% 
generateGaussExcitationAndShow()
# %% 
generateSoftRamp()

# %% discrete fourier transforms
def transform(p):
    exc_file = solver.getExcitationFile("gauss")[0]
    exc = pd.read_csv(exc_file, sep="\\s+")
    exc = exc.rename(columns={exc.columns[0]: "time", exc.columns[1]: "V"})
    new_freqs = np.geomspace(1e3, 1e8, num=2000)
    Vexc = exc["V"].to_numpy()
    texc = exc["time"].to_numpy()
    dt_exc = texc[1] - texc[0]
    Vfexc = dt_exc * np.array(
        [np.sum(Vexc * np.exp(-1j * 2 * np.pi * f * texc)) for f in new_freqs]
    )
    Ibulk_conf = p["current"].to_numpy()
    tbulk_conf = p["time"].to_numpy()
    dt_bulk_conf = tbulk_conf[1] - tbulk_conf[0]
    Ifbulk_conf = dt_bulk_conf * np.array(
        [
            np.sum(Ibulk_conf * np.exp(-1j * 2 * np.pi * f * tbulk_conf))
            for f in new_freqs
        ]
    )
    return Vfexc, Ifbulk_conf

# %%
def compareR(th, V, I, msh):
    R_th = R_sheet(sigma = 20, L = 216e-3, theta = th, thickness = 2.0e-3, width = 120e-3)
    z =np.abs(V / I)
    # plt.figure()
    # plt.plot(new_freqs, (z-50.0/6),'.-', label='Z')
    # plt.hlines(R_th, 1e3, 1e7, 'r', label='DC value')
    # plt.grid(which='both')
    # plt.xscale('log')
    # plt.legend()

    print(th, msh, z[0]-50.0/6, R_th, 100*((z[0]-50.0/6)-R_th)/R_th)

# %% Run solver
print('angle mesher r_sim      r_th        e(%)')
for th in [60]:
    fn = 'cPlane_'+str(th)+'_sc.fdtd.json'
    # fn = 'lossyPlaneResistance_salva_corrections.fdtd.json'
    solver = FDTD(input_filename = fn, path_to_exe=SEMBA_EXE)
    solver.cleanUp()
    solver.run()
    p = Probe(solver.getSolvedProbeFolders("Bulk probe")[0])

    V, I = transform(p)
    compareR(60, V, I, 'sc')

    fn = 'cPlane_'+str(th)+'.fdtd.json'
    # fn = 'lossyPlaneResistance_salva_corrections.fdtd.json'
    solver = FDTD(input_filename = fn, path_to_exe=SEMBA_EXE)
    solver.cleanUp()
    solver.run()
    p = Probe(solver.getSolvedProbeFolders("Bulk probe")[0])

    V, I = transform(p)
    compareR(60, V, I, 'conf')

# %%
fn = 'cPlane_20.fdtd.json'
# fn = 'lossyPlaneResistance_salva_corrections.fdtd.json'
solver = FDTD(input_filename = fn, path_to_exe=SEMBA_EXE, flags=[''])
solver.cleanUp()
solver.run()
p = Probe(solver.getSolvedProbeFolders("Bulk probe")[0])

V, I = transform(p)
compareR(20, V, I, 'conf')


# %% Postprocess

plt.figure()
plt.plot(fV, np.abs(V),'.-', label='V')
plt.plot(f, np.abs(I),'.-', label='I')
plt.xlim(fmin,fmax)
plt.grid(which='both')
plt.xscale('log')
plt.legend()
# %% Postprocess
# %%
# assert np.all(inside_surface['field'] == 0.0)

# %%
print(R_sheet(sigma = 20, L = 216e-3, theta = 20, thickness = 2.0e-3, width = 120e-3))
print(R_sheet(sigma = 20, L = 216e-3, theta = 40, thickness = 2.0e-3, width = 120e-3))
print(R_sheet(sigma = 20, L = 216e-3, theta = 60, thickness = 2.0e-3, width = 120e-3))
print(R_sheet(sigma = 20, L = 216e-3, theta = 80, thickness = 2.0e-3, width = 120e-3))

# %%
