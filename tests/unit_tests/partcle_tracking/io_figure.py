import numpy as np
import astropy.units as u
from astropy.time import Time
import pandas as pd
import matplotlib.pyplot as plt
from nexoclom2 import SSObject
from nexoclom2.particle_tracking.coordinate_conversions import frame_rotation
from nexoclom2.solarsystem.load_kernels import SpiceKernels
import spiceypy as spice

result = pd.read_pickle('Io_test.pkl')
io = SSObject('Io')
jupiter = SSObject('Jupiter')
time = Time('2026-10-19T00:00:00.000')

phi = np.linspace(0, 2*np.pi, 361)
xc, yc = np.cos(phi), np.sin(phi)

x, y, z = io.X(time, frame='SOLARFIXED').to(jupiter.unit)
runtimes = np.arange(0, 3600*20, 3600)*u.s
runtimes[0] = 1*u.s
times = time - runtimes[::-1]
X_obj = io.X(times, frame='JUPITERSOLARFIXED').to(jupiter.unit)
phi_io = io.subsolar_longitude(times)
ang = phi_io - io.subsolar_longitude(time)

# Rotate into Jupiter frame
kernels = SpiceKernels('Io')
times_et = spice.str2et(times.iso)
R = np.zeros((len(times_et), 3, 3))

for i, et in enumerate(times_et):
    R[i,:,:] = spice.axisar([0,0,1], ang[i].to(u.rad).value)

X = io.X(time, frame='JUPITERSOLARFIXED').to(jupiter.unit)

fig, ax = plt.subplots(1, 2, figsize=(10, 5))
ax[0].set_aspect('equal')
ax[1].set_aspect('equal')
for i in range(250):
    q = (result.packet_number == i) & (result.frac > 0)
    ax[0].plot(result.loc[q, 'x'], result.loc[q, 'y'], linewidth=1, color='red')
    
    X0 = np.column_stack([result[q].x, result[q].y, result[q].z])*jupiter.unit
    # X0 = X0 - X[np.newaxis, :]
    # X1 = X1 + X_obj
    
    X1 = np.zeros_like(X0)
    for j in range(3):
        X1[:,j] = np.sum(R[:,j,:]*X0, axis=1)

    ax[1].plot(X1[:,0], X1[:,1], linewidth=1, color='red')
    
ax[0].set_xlim((-10, 7))
ax[0].set_ylim((-7, 8.5))
ax[1].set_xlim((-10, 7))
ax[1].set_ylim((-7, 8.5))

ax[0].fill_between(xc, yc, -yc, color='gray')
ax[0].plot(xc*io.a.value, yc*io.a.value, color='black')
ax[0].scatter(x.value, y.value, c='yellow', zorder=10)
ax[0].set_xlabel('Distance Toward Sun (R$_J$)')
ax[0].set_ylabel('Distance Toward Dawn (R$_J$)')
ax[0].set_title('Io-fixed Frame')

ax[1].fill_between(xc, yc, -yc, color='gray')
ax[1].plot(xc*io.a.value, yc*io.a.value, color='black')
ax[1].scatter(X_obj[:,0].value, X_obj[:,1].value, c='yellow', zorder=10)
ax[1].set_xlabel('Distance Toward Sun (R$_J$)')
ax[1].set_ylabel('Distance Toward Dawn (R$_J$)')
ax[1].set_title('Io-fixed Frame')

ax[0].text(-12, 8, 'a', size='x-large')
ax[1].text(-12, 8, 'b', size='x-large')

fig.suptitle('Sodium Streamlines')
fig.savefig('Io_streamlines_2panel.png')
plt.close()

fig, ax = plt.subplots(figsize=(5, 5))
ax.set_aspect('equal')
for i in range(250):
    q = (result.packet_number == i) & (result.frac > 0)
    ax.plot(result.loc[q, 'x'], result.loc[q, 'y'], linewidth=1, color='red')

ax.set_xlim((-10, 10))
ax.set_ylim((-10, 10))

ax.fill_between(xc, yc, -yc, color='gray')
ax.plot(xc*io.a.value, yc*io.a.value, color='black')
ax.scatter(x.value, y.value, c='yellow', zorder=10)
ax.set_xlabel('Distance Toward Sun (R$_J$)')
ax.set_ylabel('Distance Toward Dawn (R$_J$)')
ax.set_title('Na Trajectories Relative to Io')
fig.savefig('Io_streamlines.png')
plt.close()
