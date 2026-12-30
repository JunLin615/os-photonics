"""Independent spectral calibration references, #1110 comment 8238411879."""
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx
from os_photonics.line_monitor import prepare
from os_photonics.line_registration import standards
from os_photonics.line_uniform import response


def study(request):
    setup, options = request["setup"], request["alternatives"]
    model = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))[0]
    kernels = [response(model[key], options["mixing"], options["bias"])
               for key in ("coefficients_N", "quadrature_N")]
    floor = arb(request["frame"]["floor_N"])
    for panels in (256, 1024):
        for anchors in ([-1, 1], [-1, 0, 1], [-1, "-.01", 0, ".01", 1]):
            for e in ("1e-8", "5e-8", "1e-7"):
                for b in ("1e-7", "1e-6", "1e-5", "1e-4"):
                    out = standards(cosine=kernels[0], sine=kernels[1], remainder_N=model["remainder_N"],
                                    transition=".001", radius_rad=".001", panels=panels,
                                    anchors=anchors, error=e, curvature=b)
                    width = {2: F(2), 3: F(1), 5: F(".99")}[len(anchors)]
                    assert out["max_shift"] == F(e)+F(b)*width**2/8
                    assert out["local_N"] <= out["global_N"]
                    yield dict(panels=panels, anchors=anchors, error=e, curvature=b,
                               local_ok=out["local_N"] <= floor, global_ok=out["global_N"] <= floor,
                               **{k: str(v) for k, v in out.items()})


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
