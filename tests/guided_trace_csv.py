"""Exact CSV means, signed times, zero budgets and partition conflicts."""
from fractions import Fraction as F
from importlib.util import find_spec
import json
import subprocess
import sys
from os_photonics.guided_trace_csv import HEADER, example, evaluate, margins, parse


def run():
    cmd = [sys.executable, "-I", "-m", "os_photonics.guided_trace_csv"]
    case = example()
    assert json.loads(subprocess.check_output(cmd+["--example"])) == case
    row = evaluate(**case)
    assert json.loads(subprocess.check_output(cmd, input=json.dumps(case), text=True)) == row
    assert row["input"] == case
    for bad in ("", "1,1,1,1", "0,1,-1,0,0", "0,1,1,1.1,0", "0,0,0,0,0"):
        try:
            parse(HEADER+"\n"+bad)
        except ValueError:
            continue
        raise AssertionError(bad)
    fit = dict(time_s=["0", "1"], power_W=["0", "2"], gain="1", offset_W="0")
    data = HEADER+"\n-1,1,0,0,0\n500000000,1000000000,0,1000000,0\n1000000001,1,0,2000000,0"
    assert list(margins(parse(data), fit)) == [0, 0, 0]
    if any(find_spec(x) is None for x in ("numpy", "scipy", "flint")):
        assert row["status"] == "missing_dependency"
        return
    assert row["status"] == "exit" and min(map(F, row["gate_margin_W"])) >= 0
    exact = evaluate(**dict(case, gates_csv=HEADER+"\n0,1,0,800000,0"))
    if "gate_margin_W" in exact:
        assert exact["gate_margin_W"] == ["0"]
    else:
        assert exact["status"] == "unresolved_compatibility" and exact["limit_s"] is None
    case["gates_csv"] = (HEADER+"\n500000000,1000000000,0,1800000,10000"
                         +"\n1500000000,1000000000,0,1800000,10000"
                         +"\n1000000000,2000000000,0,2100000,10000")
    assert evaluate(**case)["status"] == "inconsistent"


if __name__ == "__main__":
    run()
