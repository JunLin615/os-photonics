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

    # Fractional rectangular contacts, independent E cross H integration.
    ref = aperture_path.solve(**path)["steps"][-1]
    step = path["steps"][-1]
    def power(j,i):
        ex,ey = [complex(*ref["plane"][k][j][i]) for k in ("ex","ey")]
        hx,hy = [complex(*ref["H_A_m"][k][j][i]) for k in ("x","y")]
        return .5*(ex*hy.conjugate()-ey*hx.conjugate()).real*step["dx_nm"]*step["dy_nm"]*1e-18
    channels = [dict(id="all",rows=[1,5],columns=[2,7],A_W=.3),
                dict(id="small",rows=[1.5,3],columns=[3,4.25],A_W=.45)]
    def detect(names):
        return subprocess.run([sys.executable,"-IS",reader,*names,"--canonical",
            "--first","1","2","--shape","4","5","--detect","-"],
            input=json.dumps(channels),capture_output=True,text=True)
    result = json.loads(detect(files).stdout)
    assert result==json.loads(detect(files[::-1]).stdout)
    assert result["windows"]==9
    from math import isclose
    for r,w in zip(result["channels"],[sum(power(j,i) for j,i in points),
            .5*power(1,3)+.125*power(1,4)+power(2,3)+.25*power(2,4)]):
        assert isclose(r["power_W"],w,rel_tol=1e-13)
        assert isclose(r["current_A"],w*r["A_W"],rel_tol=1e-13)
    print(result["channels"])
    for names in (files[:-1],files+[files[0]]):
        failed = detect(names)
        assert failed.returncode and not failed.stdout
