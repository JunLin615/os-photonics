import json
import subprocess
import sys
from os_photonics.port_report import solve

e = [[1, 0], [0, 0]]
q = dict(task="portfit", phase="exp(-iwt)", wave_unit="sqrt(W/m)", wavelength_nm=500,
         channels=["L", "R"], reference_planes_nm=[0, 0],
         trials=[dict(id="a", incident=e, outgoing=e)],
         holdout=[dict(id="b", incident=e[::-1], outgoing=e)])
args = dict(request=q, calibration="synthetic", radii=dict(a=[0, 0], b=[0, 0]),
            modes=[], margin=1e-10)
r = solve(**args)
cli = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.port_report"],
                              input=json.dumps(args).encode())
assert json.loads(cli) == r
if r["status"] != "missing_dependency":
    assert r["training"]["status"] == "unresolved" and r["status"] == "excluded"
    assert r["joint"]["ids"] == ["a", "b"]
