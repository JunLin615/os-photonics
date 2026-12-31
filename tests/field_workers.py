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

def prepare(root):
    field_resume.prepare(root,path=path,source_shape=[1,1],tile_shape=[2,2],strip_columns=2,
                         illumination=iter([source]),screens={1:iter(lines)})
    report = field_resume.resume(root,cache_planes=True,strip_limit=7)
    assert report["strips_computed"]==7


def check(root):
    for i in range(2):
        worker = root.parent/str(i)
        copytree(root,worker)
        done = field_resume.resume(worker,cache_planes=True,shard=[i,2])
        assert done==dict(reused=0,computed=2,remaining=2,shard_remaining=0,
                          strips_reused=7,strips_computed=3)
    workers = [root.parent/str(i) for i in range(2)]
    assert field_resume.collect(root,workers)==dict(copied=4,duplicates=0)
    assert field_resume.collect(root,workers)==dict(copied=0,duplicates=4)
    out = root.parent/"result.zip"
    manifest = field_resume.assemble(root,out)
    checks = list(field_archive.replay(out))
    print("worker replay",manifest["tile_runtimes"],[x["matches"] for x in checks])
    assert len(checks)==4
    return all(x["matches"] for x in checks)


if __name__=="__main__":
    with TemporaryDirectory() as d:
        root = Path(d)/"job"
        if len(sys.argv)==2:
            prepare(Path(sys.argv[1]))
        else:
            prepare(root)
            assert check(root)

            out = root.parent/"paged.zip"
            manifest = field_resume.assemble(root,out,page_size=3)
            assert "tile_runtime_indices" not in manifest
            reports = list(field_archive.replay(out,tolerances={}))
            assert len(reports)==4 and all(r["worker"]==manifest["tile_runtimes"][0]
                                           and r["matches"] for r in reports)
