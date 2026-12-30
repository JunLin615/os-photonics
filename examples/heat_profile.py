"""Mix full and half-width source profiles. #7 registration 8232254685."""
import json
import sys
import numpy as np
from heat_clock import boxes, entries, L, MODES, DELAYS, response, q
from check_inscribed import columns
from os_photonics.readout_sign import table, replay
from os_photonics.source_hull import separate
from os_photonics.source_minimum import minimize

BUDGET = 1e-12


def witness(vertices, problem, count, nominal, tail, fine, remainder, f):
    """Search on binary64 interpolation, replay the mixture as exact fractions."""
    left, right = vertices
    args = dict(problem, matrix=(1-f)*left+f*right)
    fit = minimize(**args, inset=1e-5, reserve=1e-10)
    if "fractions" not in fit:
        return dict(status="unresolved", reason=fit["reason"])
    p = list(map(q, np.maximum(0., fit["fractions"])))
    mass = sum(p)
    x = [v/mass for v in p]

    def dot(row, values):
        return sum(q(a)*b for a, b in zip(row, values))

    def mix(a, b):
        return (1-q(f))*dot(a, x)+q(f)*dot(b, x)

    budget = sum(abs(a-q(b)) for a, b in zip(x, problem["base"]))
    if budget > q(problem["limit"]):
        return dict(status="unresolved", reason="movement")
    for i in range(count):
        lo, hi = problem["bands"][i]
        if not q(lo) <= mix(left[i], right[i]) <= q(hi):
            return dict(status="unresolved", reason="training")
    projection = mix(left[-1], right[-1])
    ref = list(map(q, nominal))
    error = max(abs(mix(a, b)-dot(a, ref))+dot(t, ref)+dot(t, x)
                for a, b, t in zip(left[count:-1], right[count:-1], tail))
    check = max(abs(mix(a, b)-dot(a, ref))+dot(t, ref)+dot(t, x)
                for a, b, t in zip(*fine, remainder))
    ok = projection < -q(1e-12) and max(error, check) <= q(BUDGET)
    return dict(status="opposite" if ok else "unresolved", fractions=list(map(str, x)),
                signed_K=str(projection), error_K=str(error), refined_K=str(check))


def cases(record, grouped=False):
    total = record["total_W"]
    for train, mode, j, pair in entries(record):
        full = record["target"]
        half = dict(full, widths_m=np.array(full["widths_m"])/2)
        small, obs = columns(dict(record, target=half))

        def matrices(target, order):
            src, regions = boxes(target, j == 6)
            data = [response(length_m=L, conductivity_W_mK=1., capacity_J_m3K=1e6,
                             time_s=t*1e6*L*L, duration_s=.008*1e6*L*L, sources_m=src,
                             receivers_m=regions[:4], order=order) for t in DELAYS]
            return tuple(total*np.vstack([r[k] for r in data]) for k in ("response_K_W", "tail_K_W"))

        a, e = matrices(full, 32)
        b, eb = matrices(half, 32)
        c, h = matrices(full, 40)
        d, hd = matrices(half, 40)
        np.testing.assert_array_equal(e, eb)
        np.testing.assert_array_equal(h, hd)
        for k, center in enumerate(pair):
            nominal = center/total
            signed = np.sign(mode@center)*total
            problem = table(training=train[1:], targets=record["training"][1:], tolerance=1e-9,
                            base=np.array(full["deposited_W"])/total,
                            limit=np.nextafter(record["relative_l1"]+1e-9, np.inf),
                            transfer_K=a, tails_K=e, reference=nominal, budget_K=BUDGET,
                            signed_projection_K=signed*mode, weak_K=1e-12)
            args = {key: problem[key] for key in ("base", "limit")}
            vertices = np.array([problem["matrix"], np.vstack([small[1:], b, signed*obs[j]])])
            bands = np.array(problem["bands"])
            bands[-1, 0] = min(bands[-1, 0], vertices[:, -1].min())
            if grouped:
                joint = dict(matrix=np.hstack(vertices).tolist(), bands=bands.tolist(), **args)
                yield dict(problem=joint, reference=np.r_[nominal, np.zeros_like(nominal)],
                           tails_K=np.hstack([e, eb]), rows=len(train)-1, budget_K=BUDGET,
                           profiles=2), np.hstack([c, d]), np.hstack([h, hd]), j, k
                continue
            keep = [*range(len(train)-1), -1]
            blind = separate(vertices=vertices[:, keep], bands=bands[keep], **args)
            joint = separate(vertices=vertices, bands=bands, **args)
            # The other original endpoint still fits all training rows.
            # Replay with zero-valued detector rows for the blind control.
            zero = np.zeros_like(e)
            dummy = dict(problem, matrix=np.vstack([train[1:], zero, signed*mode]))
            signal, _ = replay(problem=dummy, fractions=pair[1-k]/total, rows=len(train)-1,
                               reference=nominal, tails_K=zero, budget_K=0.)
            assert signal < -q(1e-12) and blind["status"] == "unresolved"
            trials = []
            if joint["status"] != "excluded":
                for f in (.25, .5, .75, 1.):
                    fit = witness(vertices, problem, len(train)-1, nominal, e, (c, d), h, f)
                    trials.append(dict(fraction=f, **fit))
            yield dict(pair=record["pair"], weights=record["weights"], axis=record["axis"],
                       n=record["n"], mode=MODES[j+5], endpoint=k, blind=blind, joint=joint,
                       blind_signed_K=str(signal),
                       changed_training=max(abs(small@nominal-record["training"])),
                       changed_K=max(abs((b-a)@nominal)+2*e@nominal), trials=trials)


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in cases(row):
            print(json.dumps(result, allow_nan=False), flush=True)
