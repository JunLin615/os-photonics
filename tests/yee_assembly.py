"""Installed synthetic transient assembly and independent SI thermal matrix."""
import json
import math
import subprocess
import sys

import numpy as np
from os_photonics import yee_assembly, yee_volume, yee_stack

cmd = [sys.executable,"-BI","-m","os_photonics.yee_assembly"]
job = json.loads(subprocess.check_output(cmd+["--example"]))
out = json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode()))
assert out["status"]=="computed"
first,second,dark = out["intervals"]
assert dark["mapping"]["mapped_W"]==0
assert dark["start"]["cell_K"][0]>second["start"]["cell_K"][0]>out["endpoint"]["cell_K"][0]>300
assert second["bins"][1]["terminal"]["status"]=="computed"

# Construct an independent, dense backward-Euler solve in temperature rise.
grid = job["grid"]
n = math.prod(grid["shape"])
dx = grid["spacing_m"]
volume = math.prod(dx)
k = np.array(grid["k_W_mK"])
storage = np.array(grid["capacity_J_m3K"])*volume
G = np.zeros((n,n))
for p in np.ndindex(*grid["shape"]):
    i = np.ravel_multi_index(p,grid["shape"],order="F")
    for axis in range(3):
        if p[axis]+1==grid["shape"][axis]:
            if axis==2:
                G[i,i] += 2*k[i]*volume/dx[axis]**2
            continue
        j = i+math.prod(grid["shape"][:axis])
        conductance = 2*volume/(dx[axis]**2*(1/k[i]+1/k[j]))
        G[i,i] += conductance
        G[j,j] += conductance
        G[i,j] = G[j,i] = -conductance
rise = np.zeros(n)
for row in out["intervals"]:
    dt = row["end_s"]-row["start"]["time_s"]
    m = row["mapping"]
    watts = np.asarray(m["grid"]["generation_W_m3"])*volume
    np.testing.assert_allclose(watts.sum(),m["mapped_W"],rtol=1e-13)
    np.testing.assert_allclose(m["source_W"],m["mapped_W"]+m["unassigned_W"]+
                               m["vacuum_W"]+m["balance_W"],rtol=1e-13)
    rise = np.linalg.solve(np.diag(storage/dt)+G,watts+storage*rise/dt)
    np.testing.assert_allclose(rise,np.asarray(row["thermal"]["temperature_K"])-300,atol=2e-10,rtol=1e-10)
    ledger = row["thermal"]["intervals"][0]
    assert abs(ledger["input_J"]-dt*m["mapped_W"])<1e-26 and abs(ledger["imbalance_J"])<1e-25
    print(m["mapped_W"],m["mapped_voxel_W"],ledger["imbalance_J"],rise.max())

# With x,y constrained, the volume average of epsilon_zz is the mean top
# displacement divided by height. Integrate the two triangular faces exactly.
motion = np.asarray(second["start"]["mechanics"]["result"]["displacement_m"])
for i in (0,1):
    top = motion[np.array([6,6,7,9,10,10])+i,2].mean()/50e-9
    strain = second["start"]["mechanics"]["cell_strain"][i][2][2]
    assert strain>0
    np.testing.assert_allclose(strain,top,rtol=1e-12)
    er = second["bins"][0]["cells"][i]["epsilon_r"][2][2]
    np.testing.assert_allclose(er,1.7+.01*(second["start"]["cell_K"][i]-300)+80*top,rtol=1e-13)

# Freeze start temperature, remove strain transfer alone, compare the actual scattered response.
b = job["bins"][0]
control = dict(b,cell_laws=[dict(l,depsilon_per_strain=0) for l in b["cell_laws"]])
cold = yee_assembly.transient(**dict(job,bins=[control],times_s=[0,1e-7],
            power_scale=[[.8]],initial_K=second["start"]["temperature_K"],mechanics=None))
delta = cold["intervals"][0]["mapping"]["vacuum_W"]-second["bins"][0]["power"]["vacuum_W"]
print("strain-off minus on W",delta)
assert abs(delta)>1e-17

# Add a passive pole. Thermal box covers half of the first cell only, no support.
cells = [dict(b["case"]["cells"][0],lorentz=[dict(omega_rad_s=3e15,gamma_s_inv=5e14,
         delta_epsilon=.4)]),b["case"]["cells"][1]]
bank = yee_stack.freeze(**dict(b["case"],cells=cells))
v = yee_volume.resolve(bank=bank,weights=b["weights"],first=job["first"],shape=job["shape"])
partial = dict(frame="bench",shape=[1,1,1],origin_m=[25e-9]*2+[125e-9],spacing_m=[25e-9,50e-9,50e-9])
m = yee_volume.project(volume=v,grid=partial,bandwidth_Hz=1e14,repetition_Hz=1e8,include_cells=True)
np.testing.assert_allclose(m["voxel_W"],sum(v["cell_heat_J_Hz"])*1e22,rtol=1e-12)
np.testing.assert_allclose(m["cell_coverage"],[.5,0],rtol=1e-12)
np.testing.assert_allclose(m["mapped_W"],v["cell_heat_J_Hz"][0]*.5e22,rtol=1e-12)
clipped = dict(grid,origin_m=[-81e-9,-83e-9,150e-9])
assert yee_assembly.transient(**dict(job,grid=clipped))["status"]=="incomplete_coverage"
with np.testing.assert_raises(ValueError):
    yee_assembly.transient(**dict(job,mechanics=None))
assert yee_assembly.transient(**dict(job,initial_K=365))["status"]=="outside_temperature_range"
