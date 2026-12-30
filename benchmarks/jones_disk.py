"""Unknown mean coherence on a disk. #1110 comment 8235397224."""
from fractions import Fraction
import json
import sys
import numpy as np
from os_photonics.jones_probe import segmented
from jones_probe import setup, KEYS, SHIFT

DISKS = [(0j, 1), (.5-.25j, .25), (.5-.25j, 1/1024)]


def reference(r, w):
    held, read = setup(r, w, reader=True)
    samples = [[read(np.r_[v[:2], phase*v[2:]]) for phase in (1, -1, 1j, -1j)]
               for v in held]
    return held, samples


def settings(row, key, inputs):
    info = row["checks"][key]
    return dict(squared_norm=2, times_s=row["times_s"][:16],
                anchors=[(t, y, Fraction(e)) for t, y, e in info["anchors"]],
                power_ratio=row["ratio"], readings=info["readings"],
                errors=list(map(Fraction, info["errors"])), curvature=2*info["error"],
                inputs=inputs)


def trial(row, data):
    inputs, samples = data
    for key, tol in zip(KEYS, SHIFT):
        args = settings(row, key, inputs)
        for center, radius in DISKS:
            for method, size in (("disk", radius), ("center", 0)):
                result = segmented(**args, coherence=(center.real, center.imag),
                                   coherence_radius=size)
                for i, estimate in enumerate(result["predictions"]):
                    a, b, c, d = [p[key] for p in samples[i]]
                    slope = complex(a-b, c-d)/2
                    mid = (a+b)/2+(slope.conjugate()*center).real
                    lo, hi = mid-radius*abs(slope), mid+radius*abs(slope)
                    value, error = estimate["value"], estimate["error"]
                    sign = int(value > error+tol)-int(value < -error-tol)
                    yield dict(radius_nm=row["table"]["radius_nm"], segments=row["segments"],
                               fixed=row["fixed"], ratio=row["ratio"], scale=row["scale"],
                               radius=radius, state=i, quantity=key, method=method,
                               value=value, error=error, reference=[lo, hi],
                               covered=bool(value-error-tol <= lo and hi <= value+error+tol),
                               sign=sign, wrong=bool(sign == 1 and lo < -tol or
                                                     sign == -1 and hi > tol))


if __name__ == "__main__":
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        if item["status"] == "overlap":
            print(json.dumps(item))
        elif item["forward_fraction"] == [.5, .5]:
            r, w = (item["table"][k] for k in ("radius_nm", "wavelength_nm"))
            if (r, w) not in cache:
                cache[r, w] = reference(r, w)
            for record in trial(item, cache[r, w]):
                print(json.dumps(record, allow_nan=False))
