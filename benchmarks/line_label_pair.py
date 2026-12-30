"""Equal-dose record swaps can be unidentifiable. #1110 comment 8235857791."""
from fractions import Fraction as F
from pathlib import Path
import json
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_readback import render_force


def raw_law(delta, half, physical, record_order):
    """Exact parameters for i*exp(i*signal), exp(i*pilot), and balanced counts."""
    def block(side):
        data = []
        for offset, sign in zip(delta, (side, -side)):
            pilot = sign*F(".2")
            signal = pilot+offset+half*sign
            data.append(dict(signal_offset_rad=str(signal), pilot_rad=str(pilot),
                             photons=5*10**9, pilot_photons=5*10**9, dark_per_arm=5))
        return data

    gates = [block(s) for s in physical]
    return [gates[i] for i in record_order]


def study(models):
    for i, pair in enumerate(models):
        setup = dict(radius_nm="142.08", models=pair["models"],
                     lines=[dict(wavelength_nm=w, irradiance_W_m2=500) for w in ("531.95", "532.05")])
        basis = prepare(**setup)
        for offsets in (("0", "0"), (".1", "0"), (".3", "0"), (".6", "0"), ("0", "-.3")):
            delta = list(map(F, offsets))
            for width in (".02", ".2"):
                half = F(width)
                laws, cases = [], []
                for physical, order in (((-1, 1), (0, 1)), ((1, -1), (1, 0))):
                    laws.append(raw_law(delta, half, physical, order))
                    # The power ratio equals one. Only the interference term survives.
                    response = [sum(arb(w)*arb(str(d+side*sign*half)).cos()
                                    for w, side in zip((".9", ".1"), physical))
                                for d, sign in zip(delta, (1, -1))]
                    values = [sum(b*s for (a, b), s in zip(row, response)) for row in basis]
                    text, signs = render_force(values, arb("1e-28"))
                    cases.append(dict(physical=physical, record_order=order, force_N=text, signs=signs))
                assert laws[0] == laws[1]
                products = [a*b for a, b in zip(*(c["signs"] for c in cases))]
                yield dict(pair=i, delta=offsets, half=width, raw_law=laws[0], cases=cases,
                           comparison=[{-1: "opposite", 0: "unresolved", 1: "same"}[p] for p in products],
                           worst_error_lower_bound=[.5 if p < 0 else None for p in products])


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    with ctx.workprec(224):
        for result in study(json.loads(path.read_text())):
            print(json.dumps(result, allow_nan=False))
