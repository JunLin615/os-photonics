"""Relax the actual timed probe readings without fixing the residuals. #1110 comment 8236327127."""
from fractions import Fraction as F
import json
import sys
import numpy as np
from os_photonics.jones_probe import _deltas, _functional, _span, states
from jones_gain import setup, disturbed, KEYS, SHIFT
from jones_gain_cone import lower, LOW, HIGH, spin_constraints


def model(row, data):
    _, held, _, probes = data
    r = F(row["ratio"])
    dmax = HIGH-r*LOW
    amax, bmin, bmax = dmax/LOW, r*LOW/HIGH, r*HIGH/LOW
    bounds = [(F(0), dmax)]+[(F(0), amax), (bmin, bmax)]*15+[(F(-1), F(1))]*64
    one, d, *basis = np.array(np.eye(len(bounds)+1, dtype=int).tolist(), dtype=object)*F(1)
    ab = list(zip(basis[:30:2], basis[1:30:2]))
    constraints = []
    for a, _ in ab:
        constraints.extend([a*HIGH-d, d-a*LOW])

    forms = {}
    for j, key in enumerate(KEYS):
        args = disturbed(row, key, held, probes, .07, None)
        _, _, _, _, _, delta, err = _deltas(args["readings"], args["errors"], args["times_s"],
                                            r, args["anchors"], args["curvature"])
        if key == "net_W" and delta[0] <= err[0]:
            raise ValueError("positive denominator not established")
        # D*f0 is the true first difference. For i>0,
        # D*fi = (D/gi)*true_difference_i + (r*hi/gi)*D*f0.
        slack = basis[30+16*j:46+16*j]
        signals = [delta[0]*one+err[0]*slack[0]]
        for i, (a, b) in enumerate(ab, 1):
            radius = amax*err[i]+bmax*err[0]
            signals.append(a*delta[i]+b*delta[0]+radius*slack[i])
        forms[key] = np.array(signals)

    def read(key, v):
        weights = _functional(v)
        return np.array([weights[i] for i in range(16)])@forms[key]/2

    return read, constraints, bounds, d


def rotation_constraints(read, d):
    # C3 splits the two circular characters. Their axial quadratic
    # responses are invariant under any common transverse rotation.
    for v in states(squared_norm=2):
        w = np.array([-v[1], v[0], -v[3], v[2]])
        for key, tol in zip(KEYS, SHIFT):
            delta = read(key, v)-read(key, w)
            yield 2*F(tol)*d+delta
            yield 2*F(tol)*d-delta


def original_point(row, data):
    """Embed the known synthetic truth in the relaxation for validation only."""
    _, held, _, probes = data
    r, change = F(row["ratio"]), F(56, 1000)
    gains = [1+(-1)**i*change for i in range(16)]
    pilots = [1-(-1)**i*change for i in range(9)]
    point = []
    for key in KEYS:
        args = disturbed(row, key, held, probes, .07, None)
        knots, _, times, _, _, delta, err = _deltas(args["readings"], args["errors"], args["times_s"],
                                                     r, args["anchors"], args["curvature"])
        if not point:
            anchors = []
            for t in times:
                j, p = _span(knots, t)
                anchors.append(r*((1-p)*pilots[j]+p*pilots[j+1]))
            d = gains[0]-anchors[0]
            point = [F(1), d]
            for h, g in zip(anchors[1:], gains[1:]):
                point.extend([d/g, h/g])
        point.append((d*F(probes[0][key])-delta[0])/err[0])
        for i in range(1, 16):
            a, b = point[2*i:2*i+2]
            radius = ((HIGH-r*LOW)*err[i]+r*HIGH*err[0])/LOW
            point.append((d*F(probes[i][key])-a*delta[i]-b*delta[0])/radius)
    return point


def trial(row, data, *, rotation=False):
    read, constraints, bounds, d = model(row, data)
    physical = list(spin_constraints(row["table"]["wavelength_nm"], read, d))
    if rotation:
        constraints.extend(rotation_constraints(read, d))
        point = original_point(row, data)
        assert len(point) == len(bounds)+1
        assert all(lo <= v <= hi for v, (lo, hi) in zip(point[1:], bounds))
        assert all(a@point >= 0 for a in constraints+physical)
    _, held, refs, _ = data
    for i, v in enumerate(held):
        force = read("axial_N", v)
        ref = refs[i]["axial_N"]
        for method, extra in (("gains", []), ("spin", physical)):
            results = [lower(constraints+extra, sign*force-F(SHIFT[0])*d, bounds) for sign in (1, -1)]
            signs = [sign for sign, a in zip((1, -1), results) if a["status"] == "excluded"]
            sign = signs[0] if len(signs) == 1 else 0
            if rotation:
                method = "rotation" if method == "gains" else "rotation_spin"
            yield dict(radius_nm=row["table"]["radius_nm"], fixed=row["fixed"], scale=row["scale"],
                       method=method, state=i, reference_N=ref, sign=sign, conflict=len(signs) == 2,
                       wrong=bool(sign*ref < -SHIFT[0]), positive=results[0], negative=results[1])


if __name__ == "__main__":
    # #1110 comment 8236351226
    if sys.argv[1:] not in ([], ["--rotation"]):
        sys.exit("expected --rotation or no argument")
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        if item["segments"] == 8 and item["ratio"] == .875 and item["forward_fraction"] == [.5, .5]:
            r, w = (item["table"][k] for k in ("radius_nm", "wavelength_nm"))
            if (r, w) not in cache:
                cache[r, w] = setup(r, w)
            for record in trial(item, cache[r, w], rotation=bool(sys.argv[1:])):
                print(json.dumps(record, allow_nan=False))
