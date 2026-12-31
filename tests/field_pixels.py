"""Stream selected active pixels across tilted tile boundaries and dead gaps."""
import json
from math import isclose
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics import aperture_tiles, aperture_path
from os_photonics.utilities import guide

reader = Path(__file__).resolve().parents[1]/"examples/read_tiles.py"
path = guide("aperture_path")["example"]
step = path["steps"][-1]
step["frame"]["v"] = [0,.8,.6]
spec = step["detector"]
spec.update(shape=[2,3],center_nm=[55,-18],pitch_nm=[180,120],active_nm=[120,80])
ref = aperture_path.solve(**path)["steps"][-1]["detector"]
pixels = [[1,2],[0,0],[0,1]]
with TemporaryDirectory() as folder:
    for fine in (True,False):
        job = aperture_tiles.detector_grid(path,pixels=pixels,A_W=.52,fine=fine)
        name = Path(folder)/f"{fine}.zip"
        aperture_tiles.write(name,path=job["path"],tile_shape=[3,5],share_paths=True)
        result = json.loads(subprocess.check_output([sys.executable,"-IS",reader,name,
            "--first","0","0","--shape",*map(str,job["shape"]),"--detect","-"],
            input=json.dumps(job["channels"]),text=True))
        print(job["shape"],result["windows"],result["channels"][0]["current_A"])
        for (j,i),r in zip(pixels,result["channels"]):
            w = ref["pixel_W"][j][i]-(0 if fine else ref["pixel_change_W"][j][i])
            assert isclose(r["current_A"],.52*w,rel_tol=1e-13)
spec["pitch_nm"][1] += 1
try:
    aperture_tiles.detector_grid(path,pixels=pixels,A_W=.52)
except ValueError as exc:
    assert "whole subcells" in str(exc)
else:
    raise AssertionError

# Two incommensurate pitches. Keep only active cells in each archive.
spec["pitch_nm"][0] = 173.6
ref = aperture_path.solve(**path)["steps"][-1]["detector"]
with TemporaryDirectory() as folder:
    for fine in (True,False):
        jobs = aperture_tiles.detector_windows(path,pixels=pixels,A_W=.52,fine=fine)
        seen = []
        for job in jobs:
            j,i = job["pixel"]
            seen.append([j,i])
            name = Path(folder)/f"{fine}-{j}-{i}.zip"
            aperture_tiles.write(name,path=job["path"],tile_shape=[3,3],share_paths=True)
            result = json.loads(subprocess.check_output([sys.executable,"-IS",reader,name,
                "--first","0","0","--shape",*map(str,job["shape"]),"--detect","-"],
                input=json.dumps(job["channels"]),text=True))
            channel, = result["channels"]
            assert channel["id"]==f"{j},{i}"
            w = ref["pixel_W"][j][i]-(0 if fine else ref["pixel_change_W"][j][i])
            assert isclose(channel["current_A"],.52*w,rel_tol=1e-13)
            print(job["pixel"],job["center_nm"],channel["current_A"])
        assert seen==pixels
