"""Restore the original three moments exactly. #1110 comment 8236406110."""
from fractions import Fraction as F
from pathlib import Path
import json
from flint import arb, ctx
from scipy.optimize import linprog
from os_photonics.line_metamer import moments, spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_readback import render_force
from os_photonics.line_uniform import average, response, restore, transferred
from os_photonics.split_exposure import shared


def study(request):
    frame, pair = request["frame"], request["alternatives"]
    spectra = [spectrum(**s) for s in pair["spectra"]]
    target = moments(spectra[0])
    assert target == moments(spectra[1])
    _, m, v, w = target
    fit = shared(channels=[frame[k] for k in ("linear", "quadratic", "cubic")],
                 red_pairs=[[x, x] for x in ((1+m)/2, v, (1+w)/2)],
                 alpha=frame["alpha"], nominal_counts=pair["nominal_counts"])
    assert fit["status"] == "compatible"
    points = sorted(set().union(*spectra))
    basis = prepare(**request["setup"])
    for h in map(F, ("0", ".0001", ".0005", ".001", ".002", ".005", ".01", ".02", ".05")):
        vertices = restore(points, target, h)
        columns = [transferred(moments({t: F(1)}), h) for t in points]
        matrix = [list(map(float, row)) for row in zip(*columns)]
        for g in map(F, ("0", ".001", ".002")):
            for k, model in enumerate(basis):
                poly = response(model["coefficients_N"], pair["mixing"], pair["bias"])
                unit = {t: average(poly, t, h, g) for t in points}
                values = [sum(arb(str(w))*unit[t] for t, w in vertex.items())+
                          arb(0, model["remainder_N"]) for vertex in vertices]
                result = dict(h=str(h), g=str(g), profile=k, vertices=len(vertices),
                              calibration=fit["status"], witnesses=[], lp=[])
                for direction in (1, -1):
                    lp = linprog([direction*float(unit[t])*1e26 for t in points], A_eq=matrix,
                                 b_eq=list(map(float, target)), method="highs",
                                 options=dict(primal_feasibility_tolerance=1e-10))
                    if not values:
                        result["lp"].append(dict(status=lp.status))
                        continue
                    i = min(range(len(values)), key=lambda j: direction*float(values[j]))
                    error = abs(direction*lp.fun*1e-26-float(values[i])) if lp.success else None
                    result["lp"].append(dict(status=lp.status, error_N=error,
                                             matched=error is not None and error <= 1e-31))
                    result["witnesses"].append({str(t): str(w) for t, w in vertices[i].items()})
                if values:
                    low = min(x.lower() for x in values)
                    high = max(x.upper() for x in values)
                    result["range_N"] = low.union(high).str(more=True)
                    ordered = sorted(values, key=float)
                    text, signs = render_force([ordered[0], ordered[-1]], arb(frame["floor_N"]))
                    result.update(force_N=text, signs=signs)
                yield result


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row, allow_nan=False))
