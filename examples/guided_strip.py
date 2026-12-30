"""Synthetic spatial comparison for the shared-gain balanced port."""
from math import cosh, isclose, sinh, sqrt
from scipy.integrate import quad
from os_photonics import session
from os_photonics.guided_strip import guided_strip, _thermal
from os_photonics.patch_fringe import patch_fringe, patch_fringe_box
from patch_observable import guided_model, guided_sensor, rectangle
from patch_fringe import forward


L = 1e-4
BASE = dict(width_m=L, depth_m=L, probe_m=[0, L], flux_W_m2=.25/L**2,
            pressure_Pa=.75/299792458/L**2, conductivity_W_mK=100,
            E_Pa=1e6, alpha_per_K=1.5e-8)
WIDTHS = (5/8, 9/16)


def control():
    for x in (1e-8, .1, 1, 5, 20, 100):
        k, r = x/L, x/L/sqrt(2)
        def integrand(u):
            return sinh(k*L*u)/cosh(k*L)*cosh(r*L*u)/cosh(r*L)/x
        v = quad(integrand, 0, 1, epsabs=1e-15)[0]*L**2
        assert isclose(_thermal(k, L), v, rel_tol=1e-12)
    assert guided_strip(**BASE, strip_m=[0, L], modes=2)["opd_m"]["joint"] == 0
    # An interior strip plus its complement must give a piston.
    parts = [guided_strip(**dict(BASE, probe_m=[.1*L, .75*L]), strip_m=[a*L, b*L], modes=200)
             for a, b in ((0, .3), (.3, .8), (.8, 1))]
    for name in ("heat", "force", "joint"):
        assert abs(sum(v["opd_m"][name] for v in parts)) < 1e-24
    for w in WIDTHS:
        low = guided_strip(**BASE, strip_m=[0, w*L], modes=300)
        high = guided_strip(**BASE, strip_m=[0, w*L], modes=50000)
        for name in high["opd_m"]:
            assert abs(low["opd_m"][name]-high["opd_m"][name]) <= low["tail_m"][name]+high["tail_m"][name]
        print(w, high)
        yield high


def coarse_box(run):
    model, length, left, right = guided_model(run)
    sensor = guided_sensor(model, left, right)
    sensor["absolute_error"] = dict(heat_per_W=[.25*abs(v) for v in sensor["heat_per_W"]],
                                    force_per_N=[[.25*abs(v) for v in row] for row in sensor["force_per_N"]])
    return patch_fringe_box(source="synthetic strip control", sensitivity=sensor,
                            footprint=rectangle(0, WIDTHS[0]*L, L), retained=rectangle(0, WIDTHS[1]*L, L),
                            flux_W_m2=[BASE["flux_W_m2"]]*4, traction_Pa=[[0, 0, BASE["pressure_Pa"]]]*4,
                            wavelength_nm=633, bias_turns=0, pump_gain=[.9, 1.1])


def study(run):
    ref = list(control())
    box = coarse_box(run)
    def coverage(paths, delta):
        checks = []
        for key, value in zip(("full", "retained"), paths):
            a, b = box["opd_intervals_m"][key]
            checks.append(a <= value[0] <= value[1] <= b)
        a, b = box["fringe"]["shared_delta"]
        return checks+[a <= delta[0] <= delta[1] <= b]

    intervals = [(r["opd_m"]["joint"]-r["tail_m"]["joint"], r["opd_m"]["joint"]+r["tail_m"]["joint"])
                 for r in ref]
    # Both paths are negative in the first half fringe. At fixed gain,
    # sin² decreases with path, so extrema lie at opposite corners.
    corners = [patch_fringe(full_opd_m=intervals[0][i], retained_opd_m=intervals[1][1-i],
                            wavelength_nm=633, bias_turns=0, pump_gain=[.9, 1.1])["shared_delta"]
               for i in range(2)]
    delta = [corners[1][0], corners[0][1]]
    print("Continuum", delta, coverage(intervals, delta))
    assert all(coverage(intervals, delta))
    for n, expected in ((2, 0), (4, 4), (6, 4), (8, 6)):
        evaluate = forward(run, n)
        paths = [evaluate(w, 1) for w in WIDTHS]
        errors = []
        for d, r in zip(paths, ref):
            row = {}
            for k in d:
                v, tail = r["opd_m"][k], r["tail_m"][k]
                diff = abs(d[k]-v)
                row[k] = (diff+tail)/(abs(v)-tail)
                assert row[k] <= .05 or (diff-tail)/(abs(v)+tail) > .05
            errors.append(row)
        passes = sum(v <= .05 for row in errors for v in row.values())
        assert passes == expected
        fringe = patch_fringe(full_opd_m=paths[0]["joint"], retained_opd_m=paths[1]["joint"],
                              wavelength_nm=633, bias_turns=0, pump_gain=[.9, 1.1])
        checks = coverage([(d["joint"],)*2 for d in paths], fringe["shared_delta"])
        assert all(checks)
        print(n, "of six", passes, "upper relative errors", errors,
              "delta", fringe["shared_delta"], "coverage", checks, flush=True)


if __name__ == "__main__":
    with session() as run:
        study(run)
