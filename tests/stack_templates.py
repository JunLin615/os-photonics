"""Two binary templates, differing pitches, out-of-tree rerun and data damage."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from os_photonics import stack_experiment as study, stack_store, workflow


def pairs(a):
    return np.stack((a.real,a.imag),axis=-1).tolist()


with TemporaryDirectory() as tmp:
    root = Path(tmp)
    directory = root/"run"
    job = study.example()
    ports,files,dense = {},{},{}
    for j,(name,pitch) in enumerate(zip(["a","b"],[[30,40],[17,19]])):
        path = root/name
        shape = [1024,1024] if not j else [10,9]
        meta = dict(source="synthetic",phase="exp(-iwt)",basis=["x","y"],index=14,
                    wavelength_nm=550,phase_rad=.7+j,lower_nm=[-1,-2],pitch_nm=pitch)
        digest = sha256()
        with path.open("xb") as handle:
            crop = []
            for x in range(shape[0]):
                row = np.zeros((shape[1],2,2),dtype="<c16")
                row[:,0,j] = (x+1)*.01+1j*(np.arange(shape[1])+1)
                row[:,1,1-j] = (-1)**j*row[:,0,j]/377
                if x<10:
                    crop.append(row[:9].copy())
                digest.update(row)
                handle.write(row.tobytes())
        files[name] = str(path)
        ports[name] = dict(meta,shape=shape,sha256=digest.hexdigest())
        e,h = np.stack(crop).transpose(2,3,0,1)
        dense[name] = dict(meta,E_V_s_m=pairs(e),H_A_s_m=pairs(h))
    args = dict(line=0,plane=0,mixture="p",ports=ports,strip_cells=2)
    step = dict(id="probe",receiver="camera",call="stack_templates.project",
                templates=dict(a="a",b="b"),arguments=args)
    job["analysis"]["steps"].append(step)
    cmd = [sys.executable,"-BI","-m","os_photonics.stack_experiment",str(directory),
           "--templates",json.dumps(files)]
    out = json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode()))
    got = out["analysis"]["results"]["probe"]
    camera = directory/"camera"
    ref = stack_store.external(camera,line=0,plane=0,mixture="p",ports=dense)
    assert got["rank"]==ref["rank"]==2
    for arm in ("signal","reference"):
        for k in ("coefficients","projected_J_Hz","complement_J_Hz"):
            np.testing.assert_allclose(got[arm][k],ref[arm][k],rtol=1e-10)
    replay = json.loads(subprocess.check_output(cmd+["--replay"]))
    print(got["signal"],replay)
    assert replay["matches"] and replay["analysis"]=="identical"
    with np.testing.assert_raises(ValueError):
        workflow.bound(dict(camera=camera),steps=[step])
    with open(files["a"],"r+b") as f:
        f.seek(-1,2)
        f.write(b"X")
    with np.testing.assert_raises_regex(ValueError,"digest"):
        workflow.bound(dict(files,camera=camera),steps=[step])
    with (directory/"request.json").open("a") as f:
        f.write(" ")
    with np.testing.assert_raises_regex(ValueError,"changed experiment"):
        study.replay(directory,files)
