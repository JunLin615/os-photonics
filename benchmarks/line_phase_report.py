"""Check installed phase challenges against the separate study. #1110 comment 8235781976."""
from pathlib import Path
import json
import sys
from flint import arb, ctx
from os_photonics.line_monitor import prepare, replay
from os_photonics.line_report import _compare


def study(request, stream):
    refs = {(r["profile"], r["width"], r["radius_rad"]): r for r in map(json.loads, stream)}
    setup = request["setup"]
    basis = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))
    frame = request["frame"]
    fit = replay(basis=basis, **frame)
    args = dict(frame=frame, basis=basis, bits=224, limits=fit["limits"], **request["alternatives"])
    nominal = _compare(**args)
    for radius in (".001", ".01"):
        for widths in (["0"]*2, [".002"]*2, ["0", ".002"]):
            setting = dict(width_range=widths, phase_radius_rad=radius, slope=".001",
                           bias_range=["-.051", "-.049"], mixing_range=[".249", ".251"])
            report = _compare(**args, kernel_challenge=setting)
            out = report.pop("kernel_challenge")
            assert report == nominal
            for k, profile in enumerate(out["profiles"]):
                for g in widths:
                    ref = refs[k, g, radius]
                    if widths[0] == widths[1]:
                        assert profile["signs"] == ref["signs"]
                    assert all(arb(a).overlaps(arb(b)) for a, b in zip(profile["force_N"], ref["force_N"]))
                    assert arb(profile["shared_difference_N"]).overlaps(arb(ref["difference_N"]))
            yield out


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text()), sys.stdin):
            print(json.dumps(row, allow_nan=False))
