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

    paged = name.with_name("paged.zip")
    manifest = field_archive.write(paged,path=path,source_shape=[1,1],tile_shape=[2,2],
        strip_columns=2,illumination=[source],screens={1:[
            json.dumps(dict(first=[j,i],mask=row[i:i+2]))+"\n"
            for j,row in enumerate(mask) for i in (0,2)]},page_size=3)
    assert "entries" not in manifest and [p["count"] for p in manifest["pages"]]==[3,1]
    assert list(field_archive.replay(paged))==checks
    command = [sys.executable,"-IS",reader,paged,"--first","1","1","--shape","2","3"]
    assert subprocess.check_output(command)==raw
    bad = name.with_name("bad-page.zip")
    with ZipFile(paged) as a, ZipFile(bad,"x") as b:
        for k in a.namelist():
            b.writestr(k,a.read(k)+(b" " if k=="index/1.json" else b""))
    command[3] = bad
    failed = subprocess.run(command,capture_output=True)
    assert failed.returncode and b"index digest mismatch" in failed.stderr

    # A damaged disjoint page must be skipped only on explicit request.
    one = [sys.executable,"-IS",reader,bad,"--first","0","0","--shape","1","1"]
    assert subprocess.run(one,capture_output=True).returncode
    assert json.loads(subprocess.check_output(one+["--seek"]))["fields"]["ex"]==[[ref["plane"]["ex"][0][0]]]
    assert subprocess.run(command+["--seek"],capture_output=True).returncode
    last = [sys.executable,"-IS",reader,paged,"--first","2","2","--shape","1","2"]
    for mode in ([],["--stream"]):
        assert subprocess.check_output(last+mode)==subprocess.check_output(last+mode+["--seek"])
    for y in range(3):
        for x in range(4):
            window = [*last[:5],str(y),str(x),"--shape",str(3-y),str(4-x)]
            assert subprocess.check_output(window)==subprocess.check_output(window+["--seek"])
