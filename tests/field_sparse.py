"""One sparse ZIP for tilted, noncommensurate active areas and selective re-reading."""
import json
from math import isclose
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from os_photonics import aperture_tiles, aperture_path
from os_photonics.utilities import guide

reader = Path(__file__).resolve().parents[1]/"examples/read_tiles.py"
path = guide("aperture_path")["example"]
step = path["steps"][-1]
step["frame"]["v"] = [0,.8,.6]
step["detector"].update(shape=[2,3],center_nm=[55,-18],pitch_nm=[173.6,121.3],active_nm=[120,80])
ref = aperture_path.solve(**path)["steps"][-1]["detector"]
pixels = [[1,2],[0,0],[0,1]]

def read(name,*flags,fail=False):
    p = subprocess.run([sys.executable,"-IS",reader,name,"--pixels",*flags],capture_output=True,text=True)
    if fail:
        assert p.returncode and not p.stdout
        return p.stderr
    assert not p.returncode,p.stderr
    return json.loads(p.stdout)

with TemporaryDirectory() as folder:
    for fine in (True,False):
        name = Path(folder)/f"{fine}.zip"
        manifest = aperture_tiles.write_pixels(name,path=path,pixels=pixels,A_W=.52,
                                               fine=fine,tile_shape=[3,2])
        result = read(name)
        assert result["windows"]==len(manifest["tiles"])==(12 if fine else 3)
        assert [r["pixel"] for r in result["channels"]]==pixels
        for (j,i),r in zip(pixels,result["channels"]):
            w = ref["pixel_W"][j][i]-(0 if fine else ref["pixel_change_W"][j][i])
            assert isclose(r["current_A"],.52*w,rel_tol=1e-13)
        print(fine,result["windows"],[r["current_A"] for r in result["channels"]])
        assert "missing" in read(name,"--pixel","1","1",fail=True)
        damaged = name.with_suffix(".bad.zip")
        with ZipFile(name) as src, ZipFile(damaged,"x") as dst:
            assert json.loads(src.read("job.json"))["path"]==path
            for key in src.namelist():
                dst.writestr(key,src.read(key)+(b" " if key=="pixels/0,0/0,0.json" else b""))
        assert "digest mismatch" in read(damaged,fail=True)
        subset = read(damaged,"--pixel","0","1","--pixel","1","2","--responsivity",".31")
        assert [r["pixel"] for r in subset["channels"]]==pixels[::-2]
        for r,orig in zip(subset["channels"],result["channels"][::-2]):
            assert r["power_W"]==orig["power_W"]
            assert isclose(r["current_A"],.31*orig["power_W"],rel_tol=1e-15)
