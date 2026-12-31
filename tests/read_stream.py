"""Disjoint trusted archives, reordered JSON keys and streaming coverage proof."""
import json, subprocess, sys
from pathlib import Path
from tempfile import TemporaryDirectory
from os_photonics import aperture_tiles, aperture_path
from os_photonics.utilities import guide

path = guide("aperture_path")["example"]
path["steps"][-1]["shape"] = [6,7]
expected = aperture_path.solve(**path)["steps"][-1]["plane"]["ex"]
reader = Path(__file__).resolve().parents[1]/"examples"/"read_tiles.py"
def read(files,*flags):
    cmd = [sys.executable,"-IS",str(reader),*files,"--first","1","2","--shape","4","5","--stream",*flags]
    result = subprocess.run(cmd,capture_output=True,text=True)
    rows = [json.loads(s) for s in result.stdout.splitlines()]
    if result.returncode:
        assert not rows or rows[-1].get("status")!="complete"
        return result.stderr
    assert rows.pop()==dict(status="complete",windows=9)
    return rows
with TemporaryDirectory() as folder:
    files = [str(Path(folder)/f"{i}.zip") for i in range(3)]
    for i,name in enumerate(files):
        job = dict(reversed(list(path.items()))) if i==1 else path
        aperture_tiles.write(name,path=job,tile_shape=[2,2],tile_rows=[i,i+1],share_paths=i!=0)
    assert "mixed paths" in read(files)
    rows = read(files[::-1],"--canonical")
    assert len(set(r["canonical_sha256"] for r in rows))==1
    assert len(set(r["tiles"][0]["path_sha256"] for r in rows))==2
    points = {}
    for row in rows:
        y,x = row["first"]
        for j,line in enumerate(row["fields"]["ex"]):
            for i,z in enumerate(line):
                points[y+j,x+i] = z
    assert points=={(j,i):expected[j][i] for j in range(1,5) for i in range(2,7)}
    assert "incomplete" in read(files[:2],"--canonical")
    assert "overlapping" in read([files[0],files[1],files[0]],"--canonical")
    print(len(rows),len(points))
