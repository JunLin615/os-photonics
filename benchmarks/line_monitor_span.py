"""Monitor sufficiency at arbitrary readings, #1110 comment 8238121652."""
import json
from pathlib import Path

from flint import arb, ctx

from os_photonics.line_monitor import prepare
from os_photonics.line_monitor_span import half_gap, _truncate
from os_photonics.line_uniform import response


def controls(kernels, degrees, radius, bound):
    # Pointwise checks including the transition boundaries. Directly
    # evaluate the discarded response and retained power coefficients.
    g = arb(".001")
    for sign in (-1, 0, 1):
        phase = sign*arb(radius)
        full = [a*phase.cos()+b*phase.sin() for a, b in zip(*kernels)]
        kept = [_truncate(p, d)[0] for p, d in zip(full, degrees)]
        sensitivity = sum(abs(y) for k, p in enumerate(kept) for y in list(p)[1-k:])
        assert sensitivity.lower() <= bound["sensitivity_N"]
        for i in range(-32, 33):
            x = arb(i)/32 if abs(i) != 1 else i*g
            rho = (i > 0)-(i < 0)
            error = (full[0](x)-kept[0](x))+rho*(full[1](x)-kept[1](x))
            assert abs(error).upper() < bound["approximation_N"]


def study(request):
    setup, options = request["setup"], request["alternatives"]
    models = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))
    floor = arb(request["frame"]["floor_N"])
    for i, model in enumerate(models):
        kernels = [response(model[key], options["mixing"], options["bias"])
                   for key in ("coefficients_N", "quadrature_N")]
        for radius in (".001", ".01"):
            for m in range(3, 8):
                for k in range(6):
                    for e in ("0", "1e-8", "1e-6", "1e-4"):
                        bound = half_gap(cosine=kernels[0], sine=kernels[1],
                                         remainder_N=model["remainder_N"], raw_degree=m,
                                         signed_degree=k, radius_rad=radius, half_error=e)
                        if e == "0":
                            controls(kernels, (m, k), radius, bound)
                        ok = bound["half_gap_N"] <= floor
                        yield dict(extension=m > 6 or k > 3, profile=i, radius_rad=radius, raw=m, signed=k, half_error=e,
                                   excludes_opposite=ok, **{k: v.str(more=True) for k, v in bound.items()})


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
