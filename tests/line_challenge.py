"""Replay nominal calibration independently of a local-bias sensitivity request."""
import json
from pathlib import Path
from flint import arb, ctx
from os_photonics.line_monitor import prepare, replay
from os_photonics.line_report import _compare

case = json.loads((Path(__file__).resolve().parents[1]/"examples/line_equal.json").read_text())
with ctx.workprec(224):
    frame = case["frame"]
    basis = prepare(**case["setup"])
    fit = replay(basis=basis, **frame)
    args = dict(frame=frame, basis=basis, bits=224, limits=fit["limits"], **case["alternatives"])
    original = _compare(**args)
    for lo, hi, status in ((".2499", ".2501", "opposite"), (".249", ".251", "unresolved"),
                           (".24", ".26", "unresolved")):
        setting = dict(bias_range=["-.051", "-.049"], mixing_range=[lo, hi])
        result = _compare(**args, kernel_challenge=setting)
        change = result.pop("kernel_challenge")
        assert result == original
        assert result["shared_calibration"]["status"] == "compatible"
        assert change["status"] == "bounded"
        a, b = change["profiles"]
        assert a["status"] == status and b["status"] == "same"
        assert arb(a["shared_difference_N"]) > 0
        assert arb(a["independent_difference_N"]).contains(arb(a["shared_difference_N"]))
    fixed = dict(bias_range=["-.05"]*2, mixing_range=[".249"]*2)
    assert _compare(**args, kernel_challenge=fixed)["kernel_challenge"]["status"] == "bounded"
    finite = dict(setting, slope=".001", mixing_range=[".249", ".251"], width_range=["0", ".001"])
    report = _compare(**args, kernel_challenge=finite)
    assert report.pop("kernel_challenge")["profiles"][0]["signs"] == [-1, 1]
    assert report == original
    for bad in (dict(slope=None, width_range=None), dict(slope=1, width_range="01"),
                dict(slope="-.1", width_range=[0, 1]), dict(bias_range=["-.5", ".2"]), dict(mixing_range=[".2", ".1"]),
                dict(mixing_range=[1, 2]), dict(bias_range=[0]), dict(unknown=True)):
        try:
            _compare(**args, kernel_challenge=dict(setting, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)
