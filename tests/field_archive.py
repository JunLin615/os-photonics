"""Discard original streams, replay and independently read a cross-tile window."""
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import json
import subprocess
import sys
from os_photonics import field_archive, aperture_path
from os_photonics.utilities import guide

reader = Path(__file__).resolve().parents[1]/"examples/read_tiles.py"
path = guide("aperture_path")["example"]
path["steps"][-1].update(shape=[3,4],mask=[[[.7,0]]*3]*3)
ref = aperture_path.solve(**path)["steps"][-1]
source = json.dumps(dict(first=[0,0],**{k:path["plane"].pop(k)[0] for k in ("ex","ey")}))+"\r\n"
mask = path["steps"][-1].pop("mask")
with TemporaryDirectory() as folder:
    name = Path(folder)/"strips.zip"
    lines = (json.dumps(dict(first=[j,i],mask=row[i:i+2]))+"\n" for j,row in enumerate(mask)
             for i in (0,2))
    manifest = field_archive.write(name,path=path,source_shape=[1,1],tile_shape=[2,2],strip_columns=2,
                                   illumination=iter([source.encode()]),screens={1:lines})
    assert len(manifest["entries"])==4
    with ZipFile(name) as z:
        assert z.read("source.jsonl")==source.encode()
    checks = list(field_archive.replay(name))
    assert len(checks)==4 and all(c["matches"] for c in checks)
    raw = subprocess.check_output([sys.executable,"-I","-S",reader,name,"--first","1","1","--shape","2","3"])
    assert json.loads(raw)["fields"]["ex"]==[row[1:] for row in ref["plane"]["ex"][1:]]
    broken = name.with_name("changed.zip")
    with ZipFile(name) as a, ZipFile(broken,"x") as b:
        for k in a.namelist():
            data = a.read(k)
            b.writestr(k,data.replace(b"0.7",b"0.6") if k=="screen-1.jsonl" else data)
    try:
        list(field_archive.replay(broken))
    except ValueError as exc:
        assert "strip digest" in str(exc)
    else:
        raise AssertionError("changed screen accepted")
