"""Off-axis nonintegral pitches, clipped windows, one detector and exact replay."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics import aperture_path, aperture_tiles, archive
from os_photonics.utilities import guide

path = guide("aperture_path")["example"]
path["steps"][-1].update(shape=[4,5],dx_nm=70.1,dy_nm=54.3)
path["steps"][-1]["frame"]["v"] = [0,.8,.6]
q = aperture_path.solve(**path)["steps"][-1]
with TemporaryDirectory() as folder:
    name = Path(folder)/"tiles.zip"
    m = aperture_tiles.write(name,path=path,tile_shape=[3,2])
    assert len(m["entries"]) == 6 and all(e["ok"] for e in m["entries"])
    count = 0
    for e in m["entries"]:
        record = archive.read(name,e["id"])
        r = record["result"]
        j,i = r["first"]
        ny,nx = r["shape"]
        count += nx*ny
        for a,b in [(q["plane"]["ex"],r["plane"]["ex"]),(q["H_A_m"]["y"],r["H_A_m"]["y"]),
                    (q["flux_z_W_m2"],r["flux_z_W_m2"])]:
            assert b == [row[i:i+nx] for row in a[j:j+ny]]
        if i or j:
            assert "detector" not in r
        else:
            assert r["detector"] == q["detector"]
    assert count == 20 and all(row["ok"] for row in archive.replay(name,atol=0,rtol=0))
    assert json.loads(subprocess.check_output([sys.executable,"-I","-m","os_photonics.aperture_tiles"],
           input=json.dumps(record["input"]["arguments"]),text=True)) == r
