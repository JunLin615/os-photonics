"""Fixed complex arm gains shared across probes and queries. #1110 comment 8235524924."""
import json
import numpy as np
from os_photonics.jones_probe import states
from jones_disk import setup, KEYS, SHIFT, settings, segmented
from jones_amplitudes import MEAN
from jones_shutter import study

GAIN = np.repeat([1.125j, .75-.125j], 2)
HALF = 1/32


def reference(read, v):
    phase = MEAN/abs(MEAN)
    left, right = [read(np.r_[v[:2], sign*phase*v[2:]]) for sign in (1, -1)]
    p = (1+abs(MEAN))/2
    return {k: p*left[k]+(1-p)*right[k] for k in KEYS}


def trial(r, w):
    true, held, _, _ = setup(r, w)
    _, read = setup(r, w, reader=True)
    form = {k: GAIN.conj()[:, None]*a*GAIN for k, a in true.items()}
    skew = {k: float(np.max(abs(a-a.conj().T))) for k, a in form.items()}
    form = {k: (a+a.conj().T)/2 for k, a in form.items()}
    probes = [read(GAIN*v) for v in states(squared_norm=2)]
    data = form, held, [read(GAIN*v) for v in held], probes
    targets = {h: [reference(read, GAIN*v*np.repeat([1+h, 1-h], 2)) for v in held]
               for h in (0, HALF)}
    for fixed in (True, False):
        for row in study(r, w, data, 8, fixed):
            if row["forward_fraction"] != [.5, .5]:
                continue
            for key, tol in zip(KEYS, SHIFT):
                args = settings(row, key, held)
                args.update(coherence=(MEAN.real, MEAN.imag))
                for method, extra in (("same", {}), ("relative", {"arm_amplitudes": [(1-HALF, 1+HALF)]*2}),
                                      ("twice", {"inputs": [GAIN*v for v in held]})):
                    pred = segmented(**dict(args, **extra))
                    for i, estimate in enumerate(pred["predictions"]):
                        value, error = estimate["value"], estimate["error"]
                        sign = int(value > error+tol)-int(value < -error-tol)
                        for h, refs in targets.items():
                            ref = refs[i][key]
                            yield dict(radius_nm=r, wavelength_nm=w, fixed=fixed, ratio=row["ratio"],
                                       scale=row["scale"], half=h, state=i, quantity=key, method=method,
                                       skew=skew[key], matrix=row["checks"][key]["matrix"], value=value, error=error,
                                       reference=ref, covered=bool(abs(value-ref) <= error+tol),
                                       sign=sign, wrong=bool(sign*ref < -tol))


if __name__ == "__main__":
    for geometry in ((142.08, 532), (161, 488)):
        for record in trial(*geometry):
            print(json.dumps(record, allow_nan=False))
