"""One material discretization per batch, detached receivers, optional minimal reader."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from os_photonics import current_store as cs, receiver_store as rs, workflow, yee_remote, yee_current
from os_photonics.yee3d import EPS, C

mini = sys.argv[1] if len(sys.argv)>1 else sys.executable
cmd = [sys.executable,"-BI","-m","os_photonics.current_store"]
job = json.loads(subprocess.check_output(cmd+["--example"]))
remote = job["remote"]
# Coincidence must not erase the impressed reference or double count the induced term.
remote["drives"][0]["ijk"] = [1,1,32]
planes = [dict(axis="x",index=-20,first=[0,31],shape=[3,5]),
          dict(axis="z",index=67,first=[-12,-10],shape=[8,7])]


def rejects(call):
    try:
        call()
    except ValueError:
        return
    raise AssertionError("expected rejection")


with TemporaryDirectory() as tmp:
    root = Path(tmp)/"currents"
    dest = Path(tmp)/"new"
    def cli(action,**opts):
        return json.loads(subprocess.check_output(cmd+[action,root],input=json.dumps(opts).encode()))
    size = cli("prepare",**job)["bytes"]
    rejects(lambda:cs.resume(root,max_bytes=size))
    with patch.object(yee_current,"_inputs",wraps=yee_current._inputs) as setup:
        result = cs.resume(root,limit=2)
        assert setup.call_count == 1 and result["remaining"] == 1
    first = root/"0.line"
    inode = first.stat().st_ino
    result = cli("resume")
    assert result["written"]==1 and result["complete"] and first.stat().st_ino==inode
    assert result["status"]==["computed","computed","outside_common_band"]
    assert result["bytes"] == sum(p.stat().st_size for p in root.iterdir())
    print(result)
    rejects(lambda:cs.restore(root,line=2))
    for i,w in enumerate([550,600]):
        item = cs.read(root,line=i)
        state = item["state"]
        dt = item["summary"]["dt_s"]
        angle = np.pi*C*dt/(w*1e-9)
        direct = complex(*state["direct"][0])
        history = remote["drives"][0]["J_A_m2"]
        J = sum(dt*j*np.exp(1j*(2*k+1)*angle) for k,j in enumerate(history))
        assert abs(-1j*EPS*2*np.sin(angle)/dt*direct-J)<abs(J)*1e-13
        summary,read = yee_remote.prepare(**remote,wavelength_nm=w)
        with patch.object(yee_current,"_inputs",side_effect=AssertionError):
            recovered,window = cs.restore(root,line=i)
            assert summary==recovered and all(read(**p)==window(**p) for p in planes)
    part = cli("receive",line=0,destination=str(dest),planes=planes,tile_shape=[4,4],limit=1)
    assert not part["complete"]
    root.rename(root.with_name("moved"))
    with patch.object(yee_current,"_inputs",side_effect=AssertionError):
        assert rs.resume(dest)["complete"]
    assert rs.replay(dest)["matches"]
    aliases = {"saved":str(dest)}
    job = dict(steps=[dict(id="det",call="receiver_store.detect",receiver="saved",arguments=dict(plane=1)),
                      dict(id="port",call="receiver_store.project",receiver="saved",template="saved",
                           arguments=dict(plane=0,template_plane=0,channel="reference"))])
    result = json.loads(subprocess.check_output(
        [mini,"-BI","-m","os_photonics.workflow","--receivers",json.dumps(aliases)],
        input=json.dumps(job).encode()))
    assert result == workflow.bound(aliases,**job)
    assert rs.detect(dest,plane=1)==result["results"]["det"]
    rejects(lambda:workflow.solve(**job))
    rejects(lambda:workflow.bound({"det":str(dest)},**job))
    print(result)
    root.with_name("moved").rename(root)
    first.write_bytes((root/"1.line").read_bytes())
    rejects(lambda:cs.restore(root,line=0))
    first.write_bytes(b"damaged")
    rejects(lambda:cs.resume(root))
    assert cs.read(root,line=1)==item
    assert json.loads(subprocess.check_output(
        [mini,*cmd[1:],"read",root],input=b'{"line":1}'))==item
