"""Fixed decimal cases. A tighter sufficient bound cannot prove distinction."""
import json
from pathlib import Path
from os_photonics.isopower import compare

rows = json.loads((Path(__file__).resolve().parents[1]/"examples/isopower.json").read_text())
assert len(rows) == 2
for row in rows:
    assert compare(**row)["witness"]
    shifted = compare(**dict(row, light=dict(row["light"], wavelength_nm="532.001")))
    assert shifted["status"] == "same" and shifted["matched"] and not shifted["witness"]
tight = compare(**dict(row, limits=dict(row["limits"], amplitude="1e-6")))
assert not tight["matched"] and tight["status"] == "opposite"
weak = compare(**dict(row, limits=dict(row["limits"], force_floor_N="3e-22")))
assert weak["status"] == "unresolved" and not weak["witness"]
