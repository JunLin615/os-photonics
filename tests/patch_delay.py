"""Causal return, independent block system, optical and thermal conservation."""
from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from numpy.testing import assert_allclose as close
from scipy.linalg import block_diag, sqrtm

from os_photonics import patch_delay as delay, patch_motion


def unpack(x):
    return np.asarray(x)@[1,1j]


def direct(directory,run,job):
    # Solve the whole trajectory simultaneously at the archived temperatures.
    # Independent matrix square roots and one off-diagonal shift per line.
    n = len(run["history"])
    for j,line in enumerate(job["case"]["lines"]):
        ext = line["external"]
        R = unpack(ext["return_matrix"])
        I = np.eye(len(R))
        U = sqrtm(I-R@R.conj().T)
        V = sqrtm(I-R.conj().T@R)
        S,d,actual = [],[],[]
        for i,step in enumerate(run["history"]):
            saved = patch_motion.read(directory/f"{i//2:09}.zip",i%2,line=j)
            fine = saved["results"][0]["fine"]
            bank = fine["bank"]
            S.append(unpack(bank["scattering"]))
            d.append(unpack(job["intervals"][step["segment"]]["drives_sqrt_W"][j]))
            actual.append(step["ledger"]["lines"][j]["ports"])
            E = unpack(bank["response_V_m_sqrt_W"])@unpack(actual[-1]["incoming_sqrt_W"])
            close(E,unpack(fine["edge_E_V_m"]),atol=1e-9)
        shift = np.eye(n,k=-2*job["delay_steps"])*np.exp(1j*ext["phase_rad"])
        A = np.eye(n*len(R))-np.kron(shift,R)@block_diag(*S)
        a = np.linalg.solve(A,(d@U.T).ravel()).reshape(n,-1)
        b = np.einsum("ijk,ik->ij",S,a)
        reflected = shift@b@V.T-d@R.conj()
        for field,x in (("incoming",a),("outgoing",b),("reflected",reflected)):
            close(unpack([p[field+"_sqrt_W"] for p in actual]),x,atol=2e-17)


job = delay.example()
with TemporaryDirectory() as tmp:
    path = Path(tmp)/"first"
    cut = delay.write(path,pairs=job["delay_steps"],**job)
    assert cut["status"]=="paused" and cut["state"]["segment"]==1
    assert cut["energy"]["in_flight_J"]>0
    assert all(l["ports"]["arrival_W"]==0 for step in cut["history"] for l in step["ledger"]["lines"])
    changed = deepcopy(job)
    changed["intervals"][0]["drives_sqrt_W"][0] = [[0,0],[.004,.002]]
    try:
        delay.resume(path,**changed)
        raise AssertionError("changed restart accepted")
    except ValueError:
        pass
    run = delay.resume(path,**job)
    assert run["status"]=="computed"
    direct(path,run,job)
    saved = path/"000000004.zip"   # dark source, nonzero return
    data = patch_motion.read(saved,0,line=0)
    sample = delay.probe(saved,0,0,cells=[[0,0,-2],[0,0,-3]])
    fields = {tuple([*pos,j]):e for (pos,j),e in zip(
        data["edges"],unpack(data["results"][0]["fine"]["edge_E_V_m"]))}
    common = []
    for (pos,j),e in zip(sample["edges"],unpack(sample["fine"]["edge_E_V_m"])):
        if (*pos,j) in fields:
            close(e,fields[(*pos,j)],rtol=1e-10)
            common.append(e)
    assert len(common)==4 and abs(common[0])>0
    print("vacuum probe V/m",sample["fine"]["total"]["E_V_m"][0],sample["max_change"])
    last = run["history"][-1]["ledger"]
    assert last["mapped_W"]>0 and sum(l["source_W"] for l in last["lines"])==0
    for step in run["history"]:
        q = step["ledger"]
        close(q["imbalance_J"],0,atol=1e-26)
        close(q["conjugacy_W_K"],0,atol=1e-17)
        for line in q["lines"]:
            close(line["balance_W"],0,atol=2e-14)
    e = run["energy"]
    close(e["in_flight_J"],e["flight_change_J"],atol=1e-28)
    close(e["residual_J"],e["balance_J"]+e["thermal_residual_J"],atol=1e-28)
    print("synthetic J",e,"dark mapped W",last["mapped_W"])
    changed["intervals"] = changed["intervals"][:2]
    replay = delay.redrive(path,intervals=changed["intervals"],destination=Path(tmp)/"other")
    cli = subprocess.check_output([sys.executable,"-BI","-m","os_photonics.patch_delay"],
                                  input=json.dumps(changed).encode())
    fresh = json.loads(cli)
    assert fresh["status"]==replay["status"]=="computed"
    for x,y in zip(fresh["history"],replay["history"]):
        close(x["end_K"],y["end_K"],rtol=0,atol=1e-11)
        close(x["power_W"],y["power_W"],atol=1e-21)
    peak = max(replay["state"]["node_K"])
    old = max(run["history"][len(replay["history"])-1]["end_K"])
    print("peak K at 2 ns old/new",old,peak)
    assert abs(peak-old)>.01

# Change the window first at fixed pitch. Next change pitch with no crop.
for h in (40,30,25):
    full = delay.example()
    del full["window"]
    full["case"]["pitch_nm"] = h
    full["intervals"] = full["intervals"][:1]
    full["intervals"][0]["steps"] = 1
    trial = delay.solve(**full)
    assert trial["status"]=="computed" and trial["energy"]["omitted_J"]==0
    first = trial["history"][0]["ledger"]
    print(trial["sampling"],first["mapped_W"])
    if h==40:
        crop = run["history"][0]["ledger"]
        close(first["mapped_W"],crop["mapped_W"]+crop["omitted_W"],atol=0)
        print("cropped W",crop["mapped_W"],crop["omitted_W"])
assert delay.solve(**dict(job,max_omitted_W=0))["status"]=="outside_window_budget"
assert delay.solve(**dict(job,tolerance_K=1e-5))["status"]=="unresolved_time"
