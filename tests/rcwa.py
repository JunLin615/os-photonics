"""Synthetic RCWA controls, including independent time and space stencils."""
import cmath
import math

from os_photonics import solve, rcwa
from os_photonics.utilities import guide

example = guide("rcwa")["example"]
cases = solve({"task":"examples"})
for pol in "sp":
    def run(**extra):
        return rcwa.solve(**dict(example, polarization=pol, **extra))

    film = solve(dict(cases["film"], polarization=pol))["result"]
    layers = [dict(thickness_nm=d, segments=[[900,[2,.3]]]) for d in (12,68)]
    result = run(layers=layers, wavelength_nm=532, substrate_n=1.5, angle_deg=45,
                 samples=[dict(layer=0,local_nm=12), dict(layer=1,local_nm=0)])["fine"]
    for key in "RTA":
        assert abs(result[key]-film[key]) < 1e-12
    assert abs(result["fields"][0]["flux"]-result["fields"][1]["flux"]) < 1e-12
    reflected = next(o for o in result["orders"] if o["side"]=="R" and not o["m"])
    sign = -1 if pol=="p" else 1
    assert abs(complex(*reflected["amplitude"])-sign*complex(*film["r"])) < 1e-12

    layers = example["layers"]+[dict(thickness_nm=200,segments=[[530,1.7],[370,1]])]
    a = run(layers=layers, tolerance=1e-12)
    assert a["status"]=="unresolved"
    b = run(layers=[dict(l,shift_nm=225) for l in layers])
    assert abs(a["fine"]["balance_error"]) < 1e-12
    for x,y in zip(a["fine"]["orders"], b["fine"]["orders"]):
        assert abs(complex(*x["amplitude"])*cmath.exp(-.5j*math.pi*x["m"])
                   -complex(*y["amplitude"])) < 1e-12

    for method in ("harmonic","yee2d"):
        independent = solve(dict(cases[method],polarization=pol))["result"]
        dev = independent["equivalent_device"]
        period = dev["period_nm"]
        assert dev["fill"]==.5 and not dev["shift_nm"]
        layer = dict(thickness_nm=dev["thickness_nm"],
                     segments=[[period/4,1],[period/2,dev["ridge_n"]],[period/4,1]])
        exact = run(layers=[layer], wavelength_nm=dev["wavelength_nm"], period_nm=period,
                    angle_deg=dev.get("angle_deg",0), harmonics=[8,14], samples=[])
        ref = independent.get("fine",independent)
        fine = exact["fine"]
        diff = [abs(fine["A"]-ref["A"])]
        for order in fine["orders"]:
            other = next(o for o in ref["orders"] if o["m"]==order["m"])
            q = abs(order["kz_over_k0"])/math.cos(math.radians(exact["angle_deg"]))
            amp = complex(*order["amplitude"])*math.sqrt(q if pol=="p" else 1/q)
            if pol=="p" and order["side"]=="R":
                amp *= -1
            diff.append(abs(amp-complex(*other[order["side"].lower()])))
            diff.append(abs(order["power"]-other[order["side"]]))
        print(method, pol, independent.get("status"), exact["max_change"], max(diff))
        assert max(diff)<.025

for invalid in (dict(harmonics=[0,2]),dict(layers=[dict(thickness_nm=3,segments=[[899,1]])]),
                dict(samples=[dict(layer=0,local_nm=151)])):
    try:
        run(**invalid)
    except ValueError:
        continue
    raise AssertionError(invalid)
