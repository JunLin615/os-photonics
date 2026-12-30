"""Force signs with only spectral support and a centroid bound. #1110 comment 8231241152."""
from decimal import Decimal
from pathlib import Path
import json
from flint import ctx, arb
from os_photonics.radial_band import force_band
from os_photonics.radial_enclosure import enclose


def trial(record, width):
    def model(q):
        args = dict(record["light"], **q)
        controls = []
        for sign in (-1, 0, 1):
            wave = str(Decimal("532")+sign*Decimal(width))
            controls.append(enclose(**dict(args, wavelength_nm=wave))["force_N"])
        bounds = []
        for count in (8, 12):
            result = force_band(**args, radius_half_nm=0, wavelength_half_nm=width,
                                disk_nm=".1", count=count, centroid_half_nm=".0002")
            for field in ("centered_N", "centroid_N"):
                assert result[field].overlaps(controls[1])
                assert result[field].overlaps((controls[0]+controls[2])/2)
            bounds.append(result)
        return dict(controls=controls, bounds=bounds)

    def opposite(a, b):
        floor = arb("1e-28")
        return bool((a > floor and b < -floor) or (b > floor and a < -floor))

    rows = list(map(model, record["models"]))
    tests = {k: [opposite(*(r["bounds"][i][k] for r in rows)) for i in (0, 1)]
             for k in ("force_N", "centered_N", "centroid_N")}
    return dict(half_nm=width, opposite=tests, rows=rows)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    with ctx.workprec(224):
        for i, record in enumerate(json.loads(path.read_text())):
            for width in (".001", ".01", ".05"):
                print(json.dumps(dict(pair=i, **trial(record, width)), default=str), flush=True)
