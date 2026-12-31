"""Restart across processes. Compare the tiled detector with a whole-window E x H*."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from os_photonics import receiver_store as store, workflow, yee_remote

cmd = [sys.executable, "-BI", "-m", "os_photonics.receiver_store"]
flow = [sys.executable, "-BI", "-m", "os_photonics.workflow"]
job = json.loads(subprocess.check_output(flow+["--example","receiver"]))
case = job["steps"][0]["arguments"]
result = json.loads(subprocess.check_output(flow,input=json.dumps(job).encode()))
assert result["status"] == "completed"
wide, core, port = result["results"]
assert wide["samples"] == 725 and core["samples"] == 110
print(result)
case["planes"].append(dict(axis="x",index=-30,first=[0,-1],shape=[6,7]))
with TemporaryDirectory() as tmp:
    path = Path(tmp)/"archive"
    def cli(action, **opts):
        return json.loads(subprocess.check_output(cmd+[action,path],input=json.dumps(opts).encode()))
    assert cli("prepare", **case)["tiles"] == 7
    part = cli("resume", limit=2)
    assert not part["complete"] and part["remaining"] == 5
    first = path/"0-0-0.tile"
    before = first.stat().st_ino
    try:
        store.resume(path,max_bytes=part["bytes"])
    except ValueError as exc:
        assert "max_bytes" in str(exc)
    else:
        raise AssertionError("budget")
    assert not (path/"complete").exists()
    finished = store.resume(path)
    assert finished["written"] == 5 and finished["complete"]
    assert first.stat().st_ino == before
    assert sum(p.stat().st_size for p in path.iterdir()) == finished["bytes"]
    audit = cli("replay")
    assert audit["matches"] and audit["checked"] == 7
    print(finished["bytes"],audit)
    _, read = yee_remote.prepare(**case["remote"])
    for p, args, saved in [(0,{},wide),(0,job["steps"][2]["arguments"],core),(1,{},None)]:
        value = cli("detect",**dict(args,plane=p))
        flux = value["signed_J_Hz"]
        if saved:
            assert flux == saved["signed_J_Hz"]
        fields = read(**value["window"])
        def pair(raw):
            a,b = np.moveaxis(np.asarray(raw),-1,0)
            return a+1j*b
        for key in ["signal","reference"]:
            e, h = [pair(fields[key][k]) for k in ("E_V_s_m","H_A_s_m")]
            scalar = np.vdot(h[1],e[0])-np.vdot(h[0],e[1])
            exact = 2*scalar.real*(case["remote"]["pitch_nm"]*1e-9)**2
            assert abs(exact-flux[key]) < 1e-11*abs(exact), (exact,flux)
        assert abs(flux["signal"]-sum(flux[k] for k in
                   ("reference","scattered","interference"))) < abs(flux["signal"])*1e-13
    assert flux["signal"] < 0
    other = Path(tmp)/"port"
    store.write(other, **dict(case, tile_shape=[15,9]))
    projection = cli("project",template=str(other), plane=0, template_plane=0, channel="reference")
    fields = read(**case["planes"][0])
    reference = yee_remote.receive(window=fields,pitch_nm=case["remote"]["pitch_nm"],
                                   ports={"blank":fields["reference"]})
    for k in ("signal","reference"):
        a = complex(*reference[k]["channels"]["blank"]["amplitude"])
        for output in (port,projection):
            b = complex(*output["channels"][k]["amplitude"])
            assert abs(a-b) < 1e-11*abs(a)
    print(projection)
    for damage in [(path/"0-0-1.tile").read_bytes(),b"bad"]:
        first.write_bytes(damage)
        assert store.detect(path,plane=1) == value
        for check in (lambda:store.detect(path,plane=0),lambda:store.resume(path)):
            try:
                check()
            except ValueError:
                pass
            else:
                raise AssertionError("wrong or corrupted tile accepted")
