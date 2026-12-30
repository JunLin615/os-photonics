"""Exact constant power witnesses including signed readings."""
from fractions import Fraction as F
from importlib.util import find_spec
from os_photonics.guided_gate_fit import constant_fit
from os_photonics.guided_trace_csv import HEADER, example, evaluate, margins, parse


def run():
    case = example()
    for data in ("0,1,0,800000,0", "0,1,0,-1000,0",
                 "0,1,0,800000,1000\n100,20,0,802000,1000"):
        case["gates_csv"] = HEADER+"\n"+data
        rows = parse(case["gates_csv"])
        fit = constant_fit(rows, [1., 1.], [-.002, .002], F(1))
        assert fit["method"] == "constant" and min(margins(rows, fit)) == 0
        assert min(map(F, fit["power_W"])) >= 0
        report = evaluate(**case)
        if find_spec("flint") is None:
            assert report["status"] == "missing_dependency" and report["dependency"] == "python-flint"
        else:
            assert report["compatibility"]["status"] == "witness"
            assert min(map(F, report["gate_margin_W"])) >= 0
            if len(rows) == 1:
                assert report["gate_margin_W"] == ["0"]
    case["gates_csv"] = HEADER+"\n0,100,0,200000,1000\n10000000,100,0,600000,1000"
    rows = parse(case["gates_csv"])
    assert constant_fit(rows, [1., 1.], [-.002, .002], F(1)) is None
    report = evaluate(**case)
    if all(find_spec(pkg) is not None for pkg in ("flint", "scipy", "numpy")):
        assert report["compatibility"]["status"] == "witness"
    else:
        assert report["status"] == "missing_dependency"


if __name__ == "__main__":
    run()
