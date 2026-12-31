"""Independent delayed-wave, distributed heat, and carrier ledgers."""
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

import numpy as np
from numpy.testing import assert_allclose as close
from scipy.signal import lfilter
from scipy.constants import h, c, e

from os_photonics import patch_circuit as p


job = p.example()
with TemporaryDirectory() as directory:
    path = Path(directory)/"circuit"
    assert p.write(path, pairs=1, **job)["status"] == "paused"
    run = p.resume(path, **job)
assert run["status"] == "computed"
energy = run["energy"]
dt = job["step_s"]/2
steps = run["history"]
N = len(steps)
generated = np.zeros(N)
for i, row in enumerate(job["guides"]):
    line = job["case"]["lines"][i]
    ports = [s["ledger"]["lines"][i]["ports"] for s in steps]
    data = [s["ledger"]["circuit"][i] for s in steps]
    a = np.array([v["outgoing_sqrt_W"] for v in ports])@[1, 1j]
    b = np.array([v["arrival_sqrt_W"] for v in ports])@[1, 1j]
    # Independent analytical mixer coefficients for the synthetic two-port.
    launched = a@np.array([[.6,.7j],[.7j,.6]])
    close([v["launch_W"] for v in data], .15*np.sum(abs(a)**2, axis=1))
    returning = np.zeros_like(a)
    dc = []
    for j, path in enumerate(row):
        delay = path["timing"]
        t = delay["delay_s"]/dt
        m = int(t)
        x = launched[:, j]
        depth = np.cumsum([0]+[.04*(k+1) for k in range(m)])
        for k in range(m):
            w = abs(np.r_[np.zeros(k), x][:N])**2
            close([v["segment_W"][j][k] for v in data],
                  w*(np.exp(-depth[k])-np.exp(-depth[k+1])))
        u = np.r_[np.zeros(m), x][:N]*np.exp(-depth[-1]/2)
        d = (1-(t-m))/(1+(t-m))
        u = lfilter([d, 1], [1, d], u)
        dc.append(np.exp(1j*delay["phase_rad"]-depth[-1]/2))
        phase = delay["phase_rad"] + line["external"]["phase_rad"]
        for pole in delay["poles"]:
            z = complex(*pole)
            u = lfilter([-z.conjugate(), 1], [1, -z], u)
            phase += 2*np.angle(1-z)
        returning[:, j] = u*np.exp(1j*phase)
    rotation = np.array([[.8,-.6],[.6,.8]])
    close(b, returning@rotation.T, atol=2e-17)
    response, = p.response(paths=row, launch=job["launch"][i], collect=job["collect"][i],
                           step_s=job["step_s"], offset_rad_s=[0])
    close(np.array(response["transfer"])@[1,1j],
          rotation@np.diag(dc)@np.array([[.6,.7j],[.7j,.6]]))
    absorbed = np.array([s["ledger"]["receiver"]["absorbed_by_line_W"][i] for s in steps])
    generated += dt*absorbed*line["wavelength_nm"]*1e-9/(h*c)*job["quantum_efficiency"][i]*e

tau = job["collection_s"]
for n in range(1, N+1):
    surv = np.exp(-np.arange(n+1)*dt/tau)
    remaining = generated[:n][::-1]@(-np.diff(surv))*tau/dt
    released = dt*sum(s["ledger"]["receiver"]["mean_current_A"] for s in steps[:n])
    close(generated[:n].sum(), remaining+released, rtol=1e-13)
close(energy["path_residual_J"], 0, atol=2e-28)
close(energy["residual_J"], energy["balance_J"]+energy["thermal_residual_J"], atol=2e-28)

net = p.thermal(run, initial_K=[300,300,300], capacity_J_K=[1e-14]*3,
                edges_W_K=[[0,1,1e-5],[1,2,1e-5]], sink_W_K=[0,0,0], bath_K=300,
                launch_nodes=[0,0], collect_nodes=[2,2],
                segment_nodes=[[[1,2],[1,1,2]],[[1,1,2],[1,2]]])
T = np.array(net["history"][-1]["end_K"])
close(1e-14*sum(T-300), energy["guide_J"]+energy["junction_J"], rtol=1e-12)
print("synthetic", run["charge"], T, energy)
for key, value in (("launch", [[[1,0],[.01,0]],[[0,0],[1,0]]]), ("quantum_efficiency", 1.1)):
    wrong = deepcopy(job)
    wrong[key][0] = value
    with np.testing.assert_raises(ValueError):
        p.solve(**wrong)

bad = dict(job, window=[[-1,-1,-1],[1,1,2]], max_omitted_W=0)
negative = json.loads(subprocess.check_output([sys.executable, "-BI", "-m", "os_photonics.patch_circuit"],
                                             input=json.dumps(bad).encode()))
assert negative["status"] == "outside_window_budget"
assert negative["failed"]["ledger"]["receiver"]["omitted_W"] > 0
assert negative["charge"]["released_C"] == 0
assert p.solve(**dict(job, case=dict(job["case"], rtol=1e-14)))["status"] == "unresolved_optical"
