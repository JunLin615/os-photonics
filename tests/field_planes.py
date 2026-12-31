"""Partial intermediate propagation across worker processes and copied directories."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from shutil import copytree
import json
import subprocess
import sys
from os_photonics import aperture_tiles, field_archive, field_resume
from os_photonics.utilities import guide

path = guide("aperture_path")["example"]
path["steps"][-1]["shape"] = [3,4]
source = (json.dumps(dict(first=[0,0],**{k:path["plane"].pop(k)[0] for k in ("ex","ey")}))+"\r\n").encode()
path["steps"][-1].pop("mask",None)
lines = [json.dumps(dict(first=[j,i],mask=[[.7,0]]*min(2,3-i)))+"\n"
         for j in range(3) for i in (0,2)]
path["steps"].insert(1,dict(frame=dict(origin_nm=[0,0,1600],u=[1,0,0],v=[0,1,0]),
                            shape=[2,3],dx_nm=120,dy_nm=120))
with TemporaryDirectory() as d:
    a,b,out = (Path(d)/s for s in ("one","two","result.zip"))
    field_resume.prepare(a,path=path,source_shape=[1,1],tile_shape=[2,2],strip_columns=2,
                         illumination=iter([source]),screens={1:iter(lines)})
    assert field_resume.resume(a,cache_planes=True,strip_limit=7)==dict(
        reused=0,computed=0,remaining=4,strips_reused=0,strips_computed=7)
    copytree(a,b)
    worker = """from os_photonics import field_resume
import json,sys
print(json.dumps(field_resume.resume(sys.argv[1],cache_planes=True,limit=1)))"""
    report = json.loads(subprocess.check_output([sys.executable,"-I","-c",worker,b]))
    assert report==dict(reused=0,computed=1,remaining=3,strips_reused=7,strips_computed=3)
    with patch.object(aperture_tiles,"_path",wraps=aperture_tiles._path) as solve:
        assert field_resume.resume(b,cache_planes=True)==dict(
            reused=1,computed=3,remaining=0,strips_reused=10,strips_computed=0)
        assert solve.call_count==3
    manifest = field_resume.assemble(b,out)
    assert all(r["upstream"] for r in manifest["tile_runtimes"])
    checks = list(field_archive.replay(out))
    assert len(checks)==4 and all(r["matches"] for r in checks)
    for bad in [(a/"1-0-2.strip").read_bytes(),b"bad\nbytes"]:
        (a/"1-0-0.strip").write_bytes(bad)
        try:
            field_resume.resume(a,cache_planes=True)
        except ValueError as exc:
            assert "mismatch" in str(exc)
        else:
            raise AssertionError("bad strip accepted")
