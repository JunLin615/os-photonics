"""Count shared input every time, isolate oversized cases, preserve failed lines."""
from os_photonics import aperture_tiles, archive, utilities
from tempfile import TemporaryDirectory
from pathlib import Path
from zipfile import ZipFile
import json
import subprocess
import sys

with TemporaryDirectory() as tmp:
    path = utilities.guide("aperture_path")["example"]
    path["steps"][-1]["shape"] = [3,5]
    name = Path(tmp)/"tiles.zip"
    aperture_tiles.write(name,path=path,tile_shape=[2,2],reuse=True,share_paths=True)
    with ZipFile(name) as z:
        boundary, = [m for m in z.namelist() if m.startswith("paths/")]
        sizes = [len(z.read("1.json"))]+[len(z.read(f"{i}.json"))+len(z.read(boundary)) for i in range(2,8)]
        m = len(z.read("manifest.json"))
    assert not archive.plan(name,max_bytes=m-1,max_rows=1)["batches"]
    cmd = [sys.executable,"-BI","-m","os_photonics.archive"]
    plan = json.loads(subprocess.check_output(cmd+["plan",str(name),"--max-bytes",
                      str(m+max(sizes)*2),"--max-rows","2"]))
    batches = plan["batches"]
    print([(b["first"],b["last"],b["bytes"]) for b in batches])
    assert sum(b["bytes"]-m for b in batches)==sum(sizes)
    reports = []
    for b in batches:
        reports.extend(archive.replay(name,atol=0,rtol=0,batch=b))
    assert [r["line"] for r in reports]==list(range(1,8)) and all(r["ok"] for r in reports)
    b = batches[1]
    assert len(subprocess.check_output(cmd+["replay",str(name),"--atol","0","--rtol","0",
               "--batch",json.dumps(b)]).splitlines())==2
    budget = archive.plan(name,max_bytes=m+max(sizes)-1,max_rows=6)
    assert budget["blocked"] and budget["batches"]
    for change in (dict(bytes=b["bytes"]-1),dict(manifest_sha256="changed")):
        try:
            next(archive.replay(name,atol=0,rtol=0,batch=dict(b,**change)))
        except ValueError:
            pass
        else:
            raise AssertionError(change)
    bad = Path(tmp)/"bad.zip"
    archive.write(bad,["{"],source="synthetic")
    batch, = archive.plan(bad,max_bytes=1000000,max_rows=1)["batches"]
    assert next(archive.replay(bad,atol=0,rtol=0,batch=batch))["outcome"]=="no_record"
