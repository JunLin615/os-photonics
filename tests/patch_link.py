"""External transfer functions, receiver enthalpy and optical back action."""
from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from numpy.testing import assert_allclose as close
from scipy.signal import lfilter

from os_photonics import patch_link as link


def verify(job,run):
    dt = job["step_s"]/2
    steps = run["history"]
    n = len(steps)
    energy = run["energy"]
    # Recompute all arrivals as direct IIR filtering of the output records.
    for i,row in enumerate(job["paths"]):
        ports = [step["ledger"]["lines"][i]["ports"] for step in steps]
        for j,path in enumerate(row):
            out = np.array([p["outgoing_sqrt_W"][j] for p in ports])@[1,1j]
            arrival = np.array([p["arrival_sqrt_W"][j] for p in ports])@[1,1j]
            d = path["delay_s"]/dt
            m = int(d)
            u = np.r_[np.zeros(m),out][:n]
            if d>m:
                a = (1-(d-m))/(1+(d-m))
                u = lfilter([a,1],[1,a],u)
            e = energy["paths"][i][j]
            def norm(x):
                return dt*np.vdot(x,x).real
            close(norm(out)-norm(u),e["fifo_J"]+e["fractional_J"],atol=2e-28)
            phase = path["phase_rad"]+job["case"]["lines"][i]["external"]["phase_rad"]
            for pair in path["poles"]:
                p = complex(*pair)
                u = lfilter([-p.conjugate(),1],[1,-p],u)
                phase += 2*np.angle(1-p)
            close(arrival,u*np.exp(1j*phase),atol=2e-17,rtol=0)
            close(norm(out)-norm(u),sum(e.values()),atol=2e-28)
    close(energy["path_residual_J"],0,atol=2e-28)
    close(energy["residual_J"],energy["balance_J"]+energy["thermal_residual_J"],atol=2e-28)
    assert energy["in_flight_J"]>0 and energy["dispersive_J"]>0
    # Isolated receiver prism. Average the four vertices of each equal-volume tetrahedron.
    final = np.array(steps[-1]["end_K"])
    tets = steps[-1]["mechanics"]["request"]["tetrahedra"][-6:]
    enthalpy = (final[tets]-300).mean()*40*34*40*1e-27*1.1e6
    close(enthalpy,energy["receiver_mapped_J"],rtol=1e-11)
    for step in steps:
        q = step["ledger"]["receiver"]
        close(sum(q["absorbed_by_line_W"]),q["mapped_W"]+q["omitted_W"],atol=1e-20)
    assert steps[-1]["ledger"]["receiver"]["mapped_W"]>0
    print("synthetic J",energy,"receiver peak K",final[tets].max())


job = link.example()
with TemporaryDirectory() as tmp:
    path = Path(tmp)/"archive"
    paused = link.write(path,pairs=2,**job)
    assert paused["status"]=="paused" and paused["energy"]["dispersive_J"]>0
    run = link.resume(path,**job)
    assert run["status"]=="computed"
    verify(job,run)
    changed = deepcopy(job["intervals"][:1])
    changed[0]["drives_sqrt_W"][0][0] = [0,.003]
    fresh = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.patch_link"],
            input=json.dumps(dict(job,intervals=changed)).encode()))
    replay = link.redrive(path,intervals=changed)
    assert fresh["status"]==replay["status"]=="computed"
    close(fresh["state"]["node_K"],replay["state"]["node_K"],atol=1e-10,rtol=0)

vacuum = deepcopy(job)
vacuum["intervals"] = vacuum["intervals"][:1]
for line in vacuum["case"]["lines"]:
    line["indices"][-1] = [1,0]
# Keep the receiver physically transparent even under roundoff in temperature.
vacuum["laws"][-1].update(dn_per_K=0.,dk_per_K=0.,dn_per_Pa=0.)
other = link.solve(**vacuum)
assert other["status"]=="computed"
first = run["history"][0]["ledger"]
bare = other["history"][0]["ledger"]
assert bare["receiver"]["mapped_W"]==0
plate = first["mapped_W"]-first["receiver"]["mapped_W"]
print("plate W with receiver / vacuum",plate,bare["mapped_W"])
assert abs(plate-bare["mapped_W"])>1e-10
cropped = link.solve(**dict(job,window=[[-1,-1,-1],[1,1,2]],max_omitted_W=0))
assert cropped["status"]=="outside_window_budget"
receiver = cropped["failed"]["ledger"]["receiver"]
close(receiver["omitted_W"],first["receiver"]["mapped_W"])
assert receiver["mapped_W"]==0
for change in (dict(delay_s=1e-12),dict(poles=[[1.,0.]])):
    bad = deepcopy(job)
    bad["paths"][0][0].update(change)
    try:
        link.solve(**bad)
        raise AssertionError("invalid path accepted")
    except ValueError:
        pass

# Check dispersion derivatives against local phase differences and a pure delay.
path = job["paths"][0][0]
dw = 1e6
a,b,c = link.response(path=path,step_s=job["step_s"],offset_rad_s=[-dw,0,dw])
phase = np.angle(np.array([v["transfer"] for v in (a,b,c)])@[1,1j])
close(phase[1],path["phase_rad"],atol=1e-15)
close((phase[2]-phase[0])/(2*dw),b["group_delay_s"],rtol=1e-6)
close(np.diff(phase,n=2)[0]/dw**2,b["gdd_s2"],rtol=1e-6)
for d in (5e-10,6.25e-10):
    pure, = link.response(path=dict(path,poles=[],delay_s=d),step_s=job["step_s"],offset_rad_s=[0])
    close(pure["group_delay_s"],d,atol=1e-23)
    assert pure["gdd_s2"]==0
