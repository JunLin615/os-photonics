"""Synthetic hot transfer, in-flight modulation, independent ODE and retained failures."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from numpy.testing import assert_allclose as close
from scipy.constants import h, c, e
from scipy.integrate import solve_ivp
from scipy.signal import lfilter

from os_photonics import patch_feedback as p


def rotation(t):
    return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])


job = p.example()
dt = job["step_s"]/2
w = 1.2e9
h0 = p.response(temperature_K=[301.,302.,303.], offset_rad_s=[w], **job)
z = np.exp(1j*w*dt)
launch = np.array([[.6,.7j],[.7j,.6]])
collect = rotation(np.arctan2(.6,.8))
with TemporaryDirectory() as root:
    d = Path(root)/"checkpoints"
    assert p.write(d, pairs=1, **job)["status"] == "paused"
    result = p.resume(d, **job)
assert result["status"] == "computed"
energy = result["energy"]
steps = [s["ledger"] for s in result["history"]]
N = len(steps)
T = np.array([s["external"]["used_K"] for s in steps])-300
generation = np.zeros(N)
for i, paths in enumerate(job["guides"]):
    line = job["case"]["lines"][i]
    left, right = [(.1,-.3),(-.2,.2)][i]
    data = [s["lines"][i]["ports"] for s in steps]
    outgoing = np.array([r["outgoing_sqrt_W"] for r in data])@[1,1j]
    returning = np.array([r["arrival_sqrt_W"] for r in data])@[1,1j]
    drive = np.array([rotation(t*left)@launch@x for t,x in zip(T[:,0],outgoing)])
    waves = np.zeros_like(drive)
    diagonal = []
    for j,path in enumerate(paths):
        timing = path["timing"]
        m = len(path["length_m"])
        fraction = timing["delay_s"]/dt-m
        a = (1-fraction)/(1+fraction)
        pole = complex(*timing["poles"][0])
        factor = np.exp(1j*timing["phase_rad"])*(1-pole)/(1-pole.conjugate())
        f = z**m*(a+z)/(1+a*z)*(z-pole.conjugate())/(1-pole*z)*factor
        x = drive[:,j]
        for k in range(m):
            # Each delayed launch crosses this cell at a different temperature.
            node = 1 if k < m-1 else 2
            def gain(t):
                return np.exp(.04*(-.5*(1+k+.08*t)+.9j*t))
            f *= gain(1+node)
            x = np.r_[0., x[:-1]*gain(T[:-1,node])]
        diagonal.append(f)
        waves[:,j] = factor*lfilter([-pole.conjugate(),1],[1,-pole],lfilter([a,1],[1,a],x))
    expected = rotation(3*right)@collect@np.diag(diagonal)@rotation(left)@launch
    close(np.array(h0[i][0]["transfer"])@[1,1j],expected,rtol=1e-12)
    actual = np.array([rotation(right*t)@collect@x for t,x in zip(T[:,2],waves)])
    close(returning, actual*np.exp(1j*line["external"]["phase_rad"]), atol=1e-17)
    absorbed = np.array([s["receiver"]["absorbed_by_line_W"][i] for s in steps])
    generation += absorbed*line["wavelength_nm"]*1e-9*job["quantum_efficiency"][i]*e/(h*c)

# Integrate current in nA, voltage in V, accumulated load and work in aJ,
# and external rise in K on a unit interval for each half step.
state = np.zeros(10)
errors = []
for g, row in zip(generation,steps):
    sources = np.zeros(3)
    for q in row["circuit"]:
        sources[0] += q["launch_W"]
        sources[2] += q["collect_W"]
        for cells in q["segment_W"]:
            sources[1] += sum(cells[:-1])
            sources[2] += cells[-1]
    def derivative(t,y):
        i,v = y[0]*1e-9,y[1]
        def thermal(nodes,heat):
            a,b,d = nodes
            power = sources+np.array([b-a, a+d-2*b, b-d])*1e-5
            power[2] += heat-d*1e-6
            return power/1e-14
        averaged = thermal(y[4:7],row["electric"]["terminal_J"]/dt)
        continuous = thermal(y[7:],(.65-v)*i)
        return dt*np.r_[(g-i)*1e9/3e-10,(i-v/2e6)/1.5e-16,v*v/2e6*1e18,
                        i*v*1e18,averaged,continuous]
    state = solve_ivp(derivative,[0,1],state,rtol=1e-11,atol=1e-13).y[:,-1]
    close(row["external"]["end_K"],300+state[4:7],rtol=1e-13)
    errors.append(max(abs(state[4:7]-state[7:])))
    close(row["electric"]["end_V"],state[1],rtol=1e-10)
    close(row["input_J"],dt*(sum(s["mapped_W"] for s in row["lines"])-.65*g))
close([energy["load_J"],energy["work_J"]],state[2:4]*1e-18,rtol=1e-10)
close(energy["carrier_J"],.65*state[0]*3e-19,rtol=1e-10)
close(energy["capacitor_J"],.5*1.5e-16*state[1]**2,rtol=1e-10)
for k in ("path","external","electrical","carrier"):
    close(energy[k+"_residual_J"],0,atol=3e-27)
close(energy["residual_J"],energy["balance_J"],atol=3e-27)
print("synthetic",energy,result["charge"],state,"continuous heat discrepancy K",max(errors))
assert max(errors)>3e-11  # retain failure against continuous heat at 1e-13 relative

bad = dict(job,window=[[-1,-1,-1],[1,1,2]],max_omitted_W=0)
failed = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.patch_feedback"],
                                             input=json.dumps(bad).encode()))
assert failed["status"]=="outside_window_budget" and failed["energy"]["carrier_J"]==0
assert p.solve(**dict(job,case=dict(job["case"],rtol=1e-14)))["status"]=="unresolved_optical"
assert p.solve(**dict(job,carrier_J_C=.001))["status"]=="outside_collection_voltage"
assert p.solve(**dict(job,valid_K=[290.,300.01]))["status"]=="outside_network_temperature"
