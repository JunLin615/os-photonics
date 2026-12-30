"""Known two-line spectra, common and independent phase changes. #1110 comment 8232256323."""
from decimal import Decimal
from itertools import product
from pathlib import Path
import json
import sys
from flint import arb, ctx
from os_photonics.line_monitor import prepare
from os_photonics.line_extrema import extrema
from os_photonics.line_band import _value_slope

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_band import status
from line_cubic import spectra


def quadratures(model, t, weight):
    nominal = _value_slope(model["coefficients_N"], t)[0]+arb(0, model["remainder_N"])
    phase = arb(".1")+arb(".3")*t
    return weight*nominal, -weight*nominal*phase.tan()


def bracket(lines, mode):
    def resolved(width):
        return status([extrema(lines_N=r, error_rad=str(width))[mode] for r in lines]) != "unresolved"
    lo, hi = Decimal(0), Decimal(".2")
    assert resolved(lo)
    if resolved(hi):
        return [str(hi), None]
    while hi-lo > Decimal("1e-6"):
        mid = (lo+hi)/2
        if resolved(mid):
            lo = mid
        else:
            hi = mid
    return [str(lo), str(hi)]


def rows():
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
            for s, x, p, _ in spectra():
                t, u, w = [arb(str(v)) for v in (s, x, p)]
                lines = [[quadratures(b, t, w), quadratures(b, u, 1-w)] for b in basis]
                modes = ["common_N", "independent_N"]
                limits = {m: bracket(lines, m) for m in modes}
                for width in (".02", ".04", ".05", ".08"):
                    bounds = [extrema(lines_N=r, error_rad=width) for r in lines]
                    signs = {m: status([b[m] for b in bounds]) for m in ["nominal_N"]+modes}
                    checks = []
                    for shifts in product([-arb(width), arb(width)], repeat=2):
                        values = [sum(a*d.cos()+b*d.sin() for (a, b), d in zip(row, shifts))
                                  for row in lines]
                        assert all(b["independent_N"].overlaps(v) for b, v in zip(bounds, values))
                        checks.append(dict(shifts=shifts, values=values, relation=status(values)))
                    yield dict(pair=i, dispersion=dispersion, s=s, x=str(x), p=str(p),
                               setup=setup, width=width, bounds=bounds, signs=signs,
                               limits_rad=limits, checks=checks)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in rows():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
