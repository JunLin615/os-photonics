"""Robust gain disks from synthetic #7 slit geometry. Comment 8231981843."""
from decimal import Decimal, localcontext
import json
from pathlib import Path
import numpy as np
from flint import acb, arb, ctx
from scipy.optimize import minimize

from os_photonics.radial_enclosure import enclose
from os_photonics.slit_geometry import replay, _pair
from os_photonics.slit_edge_range import envelope, pixel


def receivers(case, item, model, shift):
    center = Decimal(case["center_shift_deg"])
    half = Decimal(".5")+Decimal(case["half_change_deg"])
    for k, reading in enumerate(item["scan"]["readings"]):
        for j, key in enumerate(("S1", "S2")):
            points, pad = pixel(model, channel=key, center_deg=str(center+Decimal(str(reading["angle_deg"]))),
                                half_deg=str(half), center_error_deg=shift, half_error_deg=0,
                                weights=[tuple(map(str, z)) for z in case["weights"][k][j]],
                                slope=(0, ".35"))
            yield key, k, _pair(item["visible"][k][j]), points[::2], pad
    for j, key in enumerate(("forward", "backward")):
        points, pad = envelope(model, limits_deg=(4, 10), errors_deg=(shift, shift),
                               sign=(-1)**j, linear=("-.35", "-.12") if j else (".35", ".12"),
                               quadratic=(0, ".11"))
        yield key, 0, _pair(item["annular"][j]), points, pad


def certify(disks):
    """A proposed common point in smaller disks or a separator for larger disks."""
    keys, centers, radii, pads = zip(*disks)
    for key, radius in zip(keys, radii):
        if radius < 0:
            return dict(status="excluded", negative=key, radius=str(radius))
    z = np.array([complex(c) for c in centers])
    xy = np.column_stack([z.real-1, z.imag])*1e4
    r = np.array(list(map(float, radii)))*1e4
    p = np.array(list(map(float, pads)))*1e4

    def search(radii):
        def margins(v):
            return radii**2-np.sum((xy-v[:2])**2, axis=1)-v[2]
        start = np.zeros(3)
        start[2] = margins(start).min()
        return minimize(lambda v: -v[2], start, method="SLSQP",
                        jac=lambda v: [0., 0., -1.],
                        constraints=dict(type="ineq", fun=margins,
                                         jac=lambda v: np.column_stack((2*(xy-v[:2]), -np.ones(len(r))))),
                        options=dict(ftol=1e-12, maxiter=100))

    x, y, _ = search(r-p).x
    candidate = [str(1+x/1e4), str(y/1e4)]
    g = acb(*candidate)
    slack = [radius-pad-abs(c-g) for c, radius, pad in zip(centers, radii, pads)]
    if all(s >= 0 for s in slack):
        return dict(status="robust", gain=candidate, margin=str(min(s.lower() for s in slack)))

    # Pairwise disjoint necessary disks are already a separating certificate.
    distances = abs(z[:, None]-z)
    gap = 1e4*distances-(r[:, None]+r)
    i, j = np.unravel_index(np.argmax(gap), gap.shape)
    separation = abs(centers[i]-centers[j])-radii[i]-radii[j]
    if separation > 0:
        return dict(status="excluded", pair=[keys[i], keys[j]], gap=str(separation))

    # For nonnegative multipliers every feasible gain makes the weighted
    # sum of squared residuals nonpositive. Minimize that sum analytically.
    fit = search(r)
    weights = getattr(fit, "multipliers", None)
    if weights is not None and np.isfinite(weights).all():
        active = [(i, str(w)) for i, w in enumerate(weights) if w > 1e-10]
        if active:
            center = sum(arb(w)*centers[i] for i, w in active)/sum(arb(w) for _, w in active)
            loss = sum(arb(w)*(abs(centers[i]-center)**2-radii[i]**2) for i, w in active)
            if loss > 0:
                return dict(status="excluded", dual=[(keys[i], w) for i, w in active],
                            minimum=str(loss))
    return dict(status="unresolved")


def prepare(case):
    if replay(**case)["status"] != "within":
        raise ValueError("invalid nominal data")
    models = [enclose(radius_nm=case["radius_nm"], wavelength_nm=532, core=case["index"],
                      edge=case["index"], counter=tuple(map(str, item["counter"])),
                      irradiance_W_m2=1000, order=10, steps=20, degree=64, bits=224)
              for item in case["exposures"]]
    return models


def constraints(case, models, rho, shift):
    groups = [{} for _ in range(4)]
    for i, (item, model) in enumerate(zip(case["exposures"], models)):
        for key, k, y, points, pad in receivers(case, item, model, shift):
            if not abs(y) > 0:
                raise ArithmeticError("zero reading")
            band = "visible" if key in ("S1", "S2") else "ring"
            for group, label in zip(groups, ("all", band, key, f"{i}.{key}")):
                disks = group.setdefault(label, [("gain", acb(1), arb(".001")-arb(rho), arb(0))])
                for j, z in enumerate(points):
                    disks.append((f"{i}.{key}.{k}.{j}", z/y,
                                  arb(".0000999")/abs(y)-arb(rho), pad/abs(y)))
    return groups


def trial(case):
    models = prepare(case)
    for rho in ("0", "1e-6", "1e-5", "3e-5", "5e-5", "2e-5", "4e-5"):
        shift = str(100*Decimal(rho))
        groups = constraints(case, models, rho, shift)
        for group in groups:
            yield dict(rho=rho, shift_deg=shift, gains=len(group),
                       certificates={k: certify(v) for k, v in group.items()})


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/slit_geometry.json"
    with ctx.workprec(224), localcontext() as context:
        context.prec = 100
        for result in trial(json.loads(path.read_text())):
            print(json.dumps(result, allow_nan=False), flush=True)
