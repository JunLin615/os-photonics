"""Sideband floor over nonuniform angular rules. #1110 comment 8238236543."""
import json
import numpy as np
from os_photonics.sideband_forms import roll_floor
from jones_gram import projected, VIEWS, session, rotated
from jones_fourfold_grid import BASE, reference, material, phase_bounds, SHIFT, CAP


def trial(forms, refs, gap):
    for count, a, ref in zip((12, 20), forms, refs):
        target = phase_bounds(ref, np.pi, .4)[0, 3]
        high = target+min(CAP[3], .05*abs(target))
        for spread in (0, .01, .05, .1, .25, .5, 1., None):
            for pieces in (16, 64):
                result = roll_floor(a[:, 3], np.pi, .4, spread=spread,
                                    pieces=pieces, iterations=48)
                w = np.array(result["weights"])
                np.testing.assert_allclose(w.sum(), 1, atol=1e-13, rtol=0)
                assert w.min() >= -1e-14
                if spread is not None:
                    for axis in w.reshape(2, -1):
                        assert abs(axis-axis.mean()).max() <= spread*axis.mean()+1e-14
                check = phase_bounds(w@a[:, 3]@w, np.pi, .4)[0]
                assert result["lower_W"] <= check+1e-30 <= result["upper_W"]+2e-30
                yield dict(result, count=count, spread=spread, pieces=pieces,
                           ref_W=target, cap_W=high, heat_gap_W=float(gap),
                           checked_W=float(check), status="excluded" if
                           result["lower_W"] > high and gap <= SHIFT[2] else "unresolved")


if __name__ == "__main__":
    with session() as worker:
        grids = [[rotated(worker, axis, x, period*j/16) for j in range(16)]
                 for axis, x, period in VIEWS]
    for item in trial(projected(grids), *reference(BASE, material, start=1)):
        print(json.dumps(item, allow_nan=False))
