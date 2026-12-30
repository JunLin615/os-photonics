"""Asymmetric spectra at small RMS width. #1110 comment 8231911433."""
from decimal import Decimal
from pathlib import Path
import json
import sys
import numpy as np
from flint import arb, ctx
from os_photonics.spherical_layers import standing

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_band import control, status


def point(args, t):
    x = str(Decimal(".05")*t)
    exact = control(args, x)*(arb(".1")+6*arb(x)).cos()

    def index(key):
        return complex(*map(float, args[key]))+float(x)*complex(*map(float, args[key+"_per_nm"]))

    core, edge = index("core"), index("edge")
    values = []
    for n in (64, 128, 256):
        indices = core+(edge-core)*np.r_[0., (np.arange(n)+.5)/n]
        field = 1j*np.exp(1j*(.1+6*float(x)))
        result = standing(wavelength_nm=532+float(x), radii_nm=142.08*np.linspace(.5, 1, n+1),
                          indices=indices, order=16, nodes=28, angles_deg=[90], spin=1,
                          counter=field, irradiance_W_m2=1000)
        values.append(result["axial_N"])
    a, b, c = values
    low, high = (4*b-a)/3, (4*c-b)/3
    return dict(t=str(t), direct_N=exact, layers_N=values, coarse_N=low, fine_N=high)


def rows():
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    for i, pair in enumerate(json.loads(path.read_text())):
        for dispersion in (False, True):
            cfg = dict(pair["light"], core_per_nm=["-.0001", ".00001"] if dispersion else [0, 0],
                       edge_per_nm=["-.00015", "-.00001"] if dispersion else [0, 0])
            del cfg["counter"]
            cfg.update(offset_rad=".1", slope_rad_nm=6)
            inputs = [dict(cfg, **model) for model in pair["models"]]
            for sign in (-1, 1):
                end = [point(args, Decimal(sign)) for args in inputs]
                for d in (".15", ".24"):
                    other = [point(args, -sign*Decimal(d)) for args in inputs]
                    for shift in ("-.004", ".004"):
                        p = (arb(d)+sign*arb(shift))/(1+arb(d))
                        rms = arb(".05")*(p+(1-p)*arb(d)**2).sqrt()
                        assert rms < arb(".020" if d == ".15" else ".025")
                        direct = [p*a["direct_N"]+(1-p)*b["direct_N"] for a, b in zip(end, other)]
                        levels = [[float(p)*a[key]+float(1-p)*b[key] for a, b in zip(end, other)]
                                  for key in ("coarse_N", "fine_N")]
                        error = max(max(abs(a-b), abs(b-float(v))) for a, b, v in zip(*levels, direct))
                        yield dict(pair=i, dispersion=dispersion, inputs=inputs, sign=sign, d=d,
                                   mean=shift, end_weight=p, rms_nm=rms, end=end, other=other,
                                   direct_N=direct, extrapolated_N=levels, error_N=error,
                                   status=status(direct), agreement=bool(error <= 1e-28))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in rows():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
