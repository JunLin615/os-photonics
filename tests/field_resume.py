"""Transfer after one tile, finish elsewhere and verify no duplicate solves."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from shutil import copytree
import json
from zipfile import ZipFile
from os_photonics import aperture_tiles, field_archive, field_resume
from os_photonics.utilities import guide

path = guide("aperture_path")["example"]
path["steps"][-1]["shape"] = [3,4]
source = (json.dumps(dict(first=[0,0],**{k:path["plane"].pop(k)[0] for k in ("ex","ey")}))+"\r\n").encode()
path["steps"][-1].pop("mask",None)
lines = [json.dumps(dict(first=[j,i],mask=[[.7,0]]*min(2,3-i)))+"\n"
         for j in range(3) for i in (0,2)]
with TemporaryDirectory() as d:
    a,b,out = (Path(d)/s for s in ("one","two","result.zip"))
    field_resume.prepare(a,path=path,source_shape=[1,1],tile_shape=[2,2],strip_columns=2,
                         illumination=iter([source]),screens={1:iter(lines)})
    assert field_resume.resume(a,limit=1)==dict(reused=0,computed=1,remaining=3)
    copytree(a,b)
    with patch.object(aperture_tiles,"_tile",wraps=aperture_tiles._tile) as solve:
        assert field_resume.resume(b)==dict(reused=1,computed=3,remaining=0)
        assert field_resume.resume(b)["reused"]==4
        assert solve.call_count==3
    manifest=field_resume.assemble(b,out)
    assert len(manifest["tile_runtime_indices"])==4
    with ZipFile(out) as z:
        assert z.read("source.jsonl")==source
        assert z.read("screen-1.jsonl")=="".join(lines).encode()
    checks=list(field_archive.replay(out))
    assert len(checks)==4 and all(r["matches"] for r in checks)
    with (b/"0-0.tile").open("ab") as f:
        f.write(b" ")
    try:
        field_resume.resume(b)
    except ValueError as exc:
        assert "digest" in str(exc)
    else:
        raise AssertionError("corrupt partial accepted")
