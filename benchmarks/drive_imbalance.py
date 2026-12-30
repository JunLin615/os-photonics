"""Field ratio uncertainty at a weak standing force. #1110 comment 8231403442."""
from decimal import Decimal
from pathlib import Path
import json
from flint import arb, ctx
from os_photonics.radial_enclosure import enclose


def classify(left, right):
    floor = arb("1e-28")
    if (left > floor and right < -floor) or (right > floor and left < -floor):
        return "opposite"
    if (left > floor and right > floor) or (right < -floor and left < -floor):
        return "same"
    return "unresolved"


def study(pair, radius):
    def prepare(model):
        def force(ratio):
            drive = dict(pair["light"], radius_nm=radius, counter=[0, ratio])
            return enclose(**model, **drive)["force_N"]
        a, b = force(0), force(1)
        if not a > 0:
            raise ArithmeticError("unresolved traveling pressure")
        ratio = b/(2*a)
        root = ratio+(1+ratio**2).sqrt()
        for q in (".99999", "1.00001"):
            predicted = a*(1-arb(q)**2)+b*arb(q)
            assert force(q).overlaps(predicted)
        return a, b, root

    data = list(map(prepare, pair["models"]))
    for width in ("1e-7", "1e-6", "1e-5", "1e-4"):
        low, high = [arb(str(1+sign*Decimal(width))) for sign in (-1, 1)]
        ratio = low.union(high)
        sine = arb(".1").cos().union(arb(1))
        values = [a*(1-ratio**2)+b*ratio*sine for a, b, _ in data]
        edges = []
        for v in (low, high):
            y = [a*(1-v**2)+b*v for a, b, _ in data]
            edges.append(dict(forces_N=y, status=classify(*y)))
        yield dict(radius_nm=radius, width=width, basis=data, ranges_N=values,
                   status=classify(*values), edges=edges)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    with ctx.workprec(224):
        for i, pair in enumerate(json.loads(path.read_text())):
            for radius in ("142.08", "142.0799", "142.0801"):
                for item in study(pair, radius):
                    print(json.dumps(dict(pair=i, **item), default=str), flush=True)
