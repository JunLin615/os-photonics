import json
import subprocess
import sys
from importlib import import_module
from math import log
from os_photonics.utilities import guide


def run(*args, payload=None):
    return json.loads(subprocess.check_output([sys.executable, "-I", "-m", *args],
                                             input=json.dumps(payload), text=True))


for name in ("step_decay", "step_train"):
    case = run("os_photonics", "--python-example", name)
    page = guide(name)
    assert case == page["example"] and "clock_radius" in page["markdown"]
    module = page["module"]
    solve = import_module(module).solve
    for change in ({}, dict(clock_radius=None), dict(readings_K=[0]*len(case["errors_K"])),
                   dict(readings_K=[0, 1]+[0]*(len(case["errors_K"])-2))):
        kw = dict(case, **change)
        row = run(module, payload=kw)
        assert row == solve(**kw)
        if not change:
            lo, hi = row["lifetime_s"]
            assert row["status"] == "compatible" and lo < 5e-9/log(2) < hi
        elif "clock_radius" in change:
            assert row["lifetime_s"] is None
        elif change["readings_K"][1]:
            assert row["status"] == "incompatible"
        else:
            assert row["lifetime_s"] == [0, None]
