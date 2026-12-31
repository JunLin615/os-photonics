"""Synthetic calibrated common-clock lot transfer on a native dispersive plate."""
from copy import deepcopy
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys

import numpy as np
from os_photonics import film_lots, space_paths as sp

# Reuse the independent native project and its delayed envelope history.
data = run_path(str(Path(__file__).with_name("space_comb.py")))
options = deepcopy(data["job"])
windows = options.pop("windows")
film = options.pop("film")
del film["process"]
exposure = dict(film=film, feedback=options)
cal = dict(wavelengths_nm=[600, 603], responsivity_A_W=[2., .5], phase_rad=[0., .8],
           plane="combiner", source="synthetic phase calibration")
model = dict(source="synthetic detector", dark_A=1e-7, observations=[], comb=cal)
meter = dict(clock_s=[0, 1], offset_A=[[0, 0]]*2, inverse_gain=[[1, 1]]*2)
lot = dict(center=dict(process=dict(batch=dict(scale=1.0005)), bath_shift_K=0.),
           axis=[["process", "batch", "scale", .0005]], knots=[-1., 1.])
rows = []
for split, i in (("hot", 1), ("system", 2), ("blind", 2)):
    rows.append(dict(id=split, split=split, lot="A", receiver="D", clock_s=.5,
                     exposure="witness" if split == "hot" else "part",
                     detector=dict(plane="combiner", analyzers=windows[i]["analyzers"]),
                     gate_s=windows[i]["gate_s"], interval_A=[0., .01], error_A=1e-9,
                     source="synthetic", kind="target" if split == "system" else "synthetic"))
job = dict(models=dict(D=model), meters=dict(D=meter), lots=dict(A=lot), max_cells=1,
           exposures=dict(witness=exposure, part=deepcopy(exposure)), records=rows)

# Direct quadrature with analytic plate coefficients and independent detector phases.
expected = {}
for row in rows[:2]:
    lo, hi = row["gate_s"]
    time = np.linspace(lo, hi, 200000, endpoint=False)+(hi-lo)/400000
    field = np.zeros_like(time, complex)
    for k, wave in enumerate(cal["wavelengths_nm"]):
        n = 1200/wave
        r = (n-1)/(n+1)
        for order in (1, 3):
            delay = (.048+.012*order*2*n)/sp.C
            phase = 2*np.pi*(.048+.012*order*n-time*sp.C)*1e6/wave
            amp = np.interp(time-delay, data["times"], data["emitted"][:, 4*k], left=0)
            amp[(time >= delay) & (time < delay+data["times"][0])] = data["emitted"][0, 4*k]
            optical = .8*(-1j)**k*(1-r*r)*r**(order-1)*np.exp(1j*phase)*amp
            field += optical*np.sqrt(cal["responsivity_A_W"][k])*np.exp(1j*cal["phase_rad"][k])
    expected[row["id"]] = (np.mean(abs(field)**2)+model["dark_A"])*(hi-lo)
truth = expected["hot"]/1e-12
rows[0]["interval_A"] = [truth-5e-9, truth+5e-9]
validation = expected["system"]/5e-13
rows[-1]["interval_A"] = [validation-1e-8, validation+1e-8]
report = film_lots.solve(**job)
assert report["status"] == "conditional"
assert report["posterior"][0][1] < -.75
for key, charge in expected.items():
    node = report["tables"][key]["comb_nodes"][0]
    np.testing.assert_allclose(node["charge_C"], charge, atol=0., rtol=2e-5)
    np.testing.assert_allclose(sum(node["carrier_C"])+node["beat_C"]+node["dark_C"],
                               node["charge_C"], atol=1e-29, rtol=0.)
    assert abs(node["beat_C"]) > 1e-19
    print(key, node["charge_C"], charge, node["beat_C"])
assert report["bands"]["blind"]["check"] == "inside"
rows[-1]["interval_A"] = [1., 2.]
other = json.loads(subprocess.check_output([sys.executable, "-BI", "-m", "os_photonics.film_lots"],
                                           input=json.dumps(job), text=True))
assert other["bands"]["blind"]["check"] == "outside"
assert other["cells"] == report["cells"] and other["posterior"] == report["posterior"]
assert other["bands"]["system"] == report["bands"]["system"]
print(report["posterior"][0], report["bands"]["system"]["charge_C"])
cal["wavelengths_nm"].reverse()
with np.testing.assert_raises_regex(ValueError, "wavelength order"):
    film_lots.solve(**job)
