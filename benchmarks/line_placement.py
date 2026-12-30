"""Discrete wavelength standard placement, #1110 comment 8238468951."""
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx
from os_photonics.line_monitor import prepare
from os_photonics.line_registration import placement, standards
from os_photonics.line_uniform import response


def study(request):
    setup, options = request["setup"], request["alternatives"]
    model = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))[0]
    kernels = [response(model[key], options["mixing"], options["bias"])
               for key in ("coefficients_N", "quadrature_N")]
    floor = request["frame"]["floor_N"]
    candidates = [F(i, 4) for i in range(-4, 5)]
    for panels in (256, 1024):
        for e in ("1e-8", "5e-8", "1e-7"):
            for b in ("1e-7", "1e-6", "1e-5", "1e-4"):
                case = dict(cosine=kernels[0], sine=kernels[1], remainder_N=model["remainder_N"],
                            transition=".001", radius_rad=".001", panels=panels, error=e, curvature=b)
                result = placement(candidates=candidates, floor_N=floor, **case)
                edges = set(result["edges"])
                lengths = []
                for mask in range(128):
                    path = [0, *(j+1 for j in range(7) if mask & (1 << j)), 8]
                    if all(edge in edges for edge in zip(path, path[1:])):
                        lengths.append(len(path))
                if lengths:
                    assert min(lengths) == len(result["anchors"])
                    check = standards(anchors=result["anchors"], **case)
                    assert check["local_N"] <= arb(floor)
                else:
                    assert result["status"] == "unresolved"
                yield dict(panels=panels, error=e, curvature=b, passing=len(lengths), **result)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
