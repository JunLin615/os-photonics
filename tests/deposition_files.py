"""Two-sided deposition, shared H drift and local additions."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from os_photonics import solve
from os_photonics.deposition import import_batch, site_map
from os_photonics.site_pupil import reflected_pupil

root = Path(__file__).resolve().parents[1] / "examples"
spec = json.loads((root / "batch.json").read_text())
spec["back_layers"] = [spec["layers"][0]]
spec["conditions"].update(substrate_n=1.5, substrate_thickness_nm=1e6, coherence=0)
with TemporaryDirectory() as folder:
    path = Path(folder) / "map.csv"
    front = (root / "thickness.csv").read_text().strip() + "\n"
    path.write_text(front + "center,0,0,3,2,H,145\nedge,2,0,1,2,H,160\n")
    batch = import_batch(spec, root / "constants.csv", path)
    path.write_text(front)
    try:
        import_batch(spec, root / "constants.csv", path)
    except ValueError as exc:
        assert "incomplete" in str(exc)
    else:
        raise AssertionError("missing rear layers accepted")
sites = site_map(batch)
assert sites["material_ids"] == ["H", "L", "H"]
assert sites["points"][1]["delta_nm"] == [-75, 0, 10]
try:
    reflected_pupil(batch, sites={}, surface_center_mm=[0,0], power_W=1, focal_length_m=.1,
                    x_m=[0], y_m=[0], source="synthetic")
except ValueError as exc:
    assert "semi-infinite" in str(exc)
else:
    raise AssertionError("rear optic silently lost")
batch["scenarios"][0]["material_relative"] = {"H": .1}
results = solve(batch)["result"]["scenarios"][0]["samples"]
for row, expected in zip(results, [[165, 200, 160], [90, 200, 175]]):
    assert row["thickness_nm"] == expected
    front = [dict(layer, thickness_nm=d) for layer,d in zip(batch["layers"], expected)]
    rear = [dict(batch["back_layers"][0], thickness_nm=expected[-1])]
    actual = solve(dict(spec["conditions"], task="backside", layers=front, back_layers=rear))
    assert abs(actual["result"]["R"] - row["R"]) < 1e-12
