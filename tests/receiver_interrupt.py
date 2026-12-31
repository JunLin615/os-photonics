"""Interrupt tile publication in a child process and consume with a minimal reader."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics import receiver_store as rs, workflow

reader = sys.argv[1] if len(sys.argv) > 1 else sys.executable
child = """
import os, sys
from os_photonics import receiver_store as rs
from pathlib import Path
root = Path(sys.argv[1])
link = os.link
def interrupt(src, dest):
    if Path(dest) == root/"0-0-2.tile":
        os._exit(91)
    link(src, dest)
os.link = interrupt
rs.resume(root)
"""
with TemporaryDirectory() as tmp:
    path = Path(tmp)/"store"
    case = workflow.example("receiver")["steps"][0]["arguments"]
    case["planes"][0].update(first=[-32,-28],shape=[65,57])
    case["tile_shape"] = [16,16]
    assert rs.prepare(path,**case)["tiles"] == 20
    assert subprocess.run([sys.executable,"-BI","-c",child,path]).returncode == 91
    assert len(list(path.glob("*.tile"))) == 2 and not (path/"complete").exists()
    out = rs.resume(path)
    assert out["written"] == 18 and out["complete"]
    print(out["bytes"],out["written"],len(list(path.glob(".writing-*"))))
    for f, args in [("detect",dict(plane=0)),
                    ("project",dict(plane=0,template_plane=0,channel="reference",template=str(path)))]:
        cmd = [reader,"-BI","-m","os_photonics.receiver_store",f,path]
        data = json.loads(subprocess.check_output(cmd,input=json.dumps(args).encode()))
        assert data == getattr(rs,f)(path,**args)
        print(data)
