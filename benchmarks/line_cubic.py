"""Equal first and second moments, distinct force signs. #1110 comment 8232056102."""
from fractions import Fraction
from pathlib import Path
import json
from flint import arb, ctx
import numpy as np
from os_photonics.line_monitor import prepare, replay
from os_photonics.line_band import _value_slope
from os_photonics.spherical_layers import standing


def spectra():
    m, u = Fraction(-4, 1000), Fraction(23696, 100000)
    for s in (-1, 1):
        x = (m-s*u)/(1-s*m)
        p = (m-x)/(s-x)
        assert p*s+(1-p)*x == m and p+(1-p)*x*x == u
        yield s, x, p, (m, u, p*s+(1-p)*x**3)


def frames():
    rng = np.random.default_rng(61533)
    dark = np.array([23., 31.])
    for s, x, p, (m, u, v) in spectra():
        for n in (10**6, 10**9):
            for j in range(16):
                data = []
                for fraction in ((1+m)/2, u, (1+v)/2):
                    light = rng.poisson(dark+n*np.array([float(fraction), float(1-fraction)])).tolist()
                    blank = rng.poisson(10*dark).tolist()
                    data.append(dict(counts=light, dark_counts=blank))
                for e in (0., .001):
                    channels = [dict(c, dark_duration_ratio=10, efficiency_error=e,
                                     red_gain=[1-e, 1+e], split_error=e/10, stationary=True,
                                     stable_dark=True, linear_poisson=True, unsaturated=True,
                                     power_response=True) for c in data]
                    frame = dict(source="synthetic spectral twins", kind="synthetic", alpha=.005,
                                 same_spectrum=True, calibrated_support=True, linear=channels[0],
                                 quadratic=channels[1], cubic=channels[2], floor_N="1e-28")
                    yield dict(s=s, x=str(x), p=str(p), moments=list(map(str, (m, u, v))),
                               n=n, draw=j, error=e, frame=frame)


def layer(args, t, n):
    x = float(t)*.05

    def index(key):
        return complex(*map(float, args[key]))+x*complex(*map(float, args[key+"_per_nm"]))

    core, edge = index("core"), index("edge")
    return standing(wavelength_nm=532+x, radii_nm=142.08*np.linspace(.5, 1, n+1),
                    indices=core+(edge-core)*np.r_[0., (np.arange(n)+.5)/n],
                    order=16, nodes=28, angles_deg=[90], spin=1,
                    counter=1j*np.exp(1j*(.1+6*x)), irradiance_W_m2=1000)["axial_N"]


def verify(args, basis, s, x, p):
    a, b = [_value_slope(basis["coefficients_N"], arb(str(t)))[0] for t in (s, x)]
    force = arb(str(p))*a+(1-arb(str(p)))*b+arb(0, basis["remainder_N"])
    levels = [float(p)*layer(args, s, n)+float(1-p)*layer(args, x, n) for n in (64, 128, 256)]
    low, high = [(4*y-z)/3 for z, y in zip(levels, levels[1:])]
    error = max(abs(low-high), abs(high-float(force)))
    assert abs(force) > arb("1e-28")
    return dict(force_N=force, layers_N=levels, error_N=error, agreement=bool(error <= 1e-28))


def rows(include_basis=False):
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    for i, pair in enumerate(json.loads(path.read_text())):
        for dispersion in (False, True):
            band = dict(pair["light"], half_nm=".05", disk_nm=".3", count=16,
                        core_per_nm=["-.0001", ".00001"] if dispersion else [0, 0],
                        edge_per_nm=["-.00015", "-.00001"] if dispersion else [0, 0],
                        offset_rad=".1", slopes_rad_nm=[6])
            del band["counter"]
            setup = dict(models=pair["models"], band=band)
            basis = prepare(**setup)
            controls = {s: [verify(dict(band, **model), b, s, x, p)
                            for model, b in zip(pair["models"], basis)] for s, x, p, _ in spectra()}
            for row in frames():
                out = replay(basis=basis, **row["frame"])
                limits = out["limits"]
                covered = all(lo <= arb(v) <= hi for (lo, hi), v in zip(
                    [limits["normalized_mean"], limits["second"], limits["third"]], row["moments"]))
                check = controls[row["s"]]
                truth = [r["force_N"] for r in check]
                yield dict(row, **({"basis": basis} if include_basis else {}), pair=i, dispersion=dispersion, setup=setup, result=out,
                           controls=check, truth=[1 if v > 0 else -1 for v in truth],
                           covered=bool(covered), force_covered=all(arb(v).contains(t)
                               for v, t in zip(out["force_N"], truth)))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in rows():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
