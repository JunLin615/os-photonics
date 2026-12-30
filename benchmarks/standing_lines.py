"""Power exchange across spectral lines. #1110 comment 8231449787."""
from decimal import Decimal
from pathlib import Path
import json
import numpy as np
from flint import arb, ctx
from os_photonics.radial_enclosure import enclose
from os_photonics.standing_lines import force, power_ratios
from drive_imbalance import classify


def basis(model, light, half):
    def line(sign):
        wave = str(Decimal(532)+sign*Decimal(half))
        return [enclose(**model, **dict(light, irradiance_W_m2=500,
                                        wavelength_nm=wave, counter=[0, q]))["force_N"]
                for q in (0, 1)]
    return [line(-1), line(1)]


def rows(pair, half, rng):
    bases = [basis(q, pair["light"], half) for q in pair["models"]]

    def score(ratios):
        values = [force(basis=b, ratios=ratios) for b in bases]
        return dict(ratios=ratios, force_N=values, status=classify(*values))

    for p in ("0", ".001", ".01", ".1", ".5"):
        for sign in (-1, 1):
            yield dict(p=p, sign=sign, **score([1+sign*arb(p), 1-sign*arb(p)]))
    for n in (10**10, 5*10**11):
        for j in range(16):
            args = dict(counts=rng.poisson(n, (2, 2)).tolist(),
                        relative_gain=[".999999", "1.000001"], alpha=".005", zero_dark=True,
                        independent_poisson=True, simultaneous=True, unsaturated=True,
                        power_calibrated=True)
            report = power_ratios(**args)
            if report["status"] != "bounded":
                yield dict(n=n, draw=j, query=args, status="unresolved")
                continue
            ratios = report["ratios"]
            yield dict(n=n, draw=j, query=args, covered=all(x.contains(1) for x in ratios),
                       **score(ratios))


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    rng = np.random.default_rng(61523)
    with ctx.workprec(224):
        for i, pair in enumerate(json.loads(path.read_text())):
            for width in (".001", ".01", ".05"):
                for row in rows(pair, width, rng):
                    print(json.dumps(dict(pair=i, half_nm=width, **row), default=str), flush=True)
