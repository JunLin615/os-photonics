"""Unseen amplitude bounds across the installed scan and single-frequency APIs."""
from copy import deepcopy
import json
import subprocess
import sys
from os_photonics.port_scan import solve
from os_photonics.port_report import solve as report
from os_photonics.utilities import guide


def run():
    args = deepcopy(guide("port_scan")["example"])
    for record in args["request"]:
        record["channels"].append("C")
        record["reference_planes_nm"].append(0)
        for trial in record["trials"]+record["holdout"]:
            for key in ("incident", "outgoing"):
                trial[key].append([0, 0])
    args["hidden_channels"] = ["C"]
    for value in (0, .01, 1):
        args["hidden_norms"] = dict.fromkeys(reversed(args["radii"]), value)
        result = solve(**args)
        cli = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.port_scan"],
                                      input=json.dumps(args), text=True)
        assert json.loads(cli) == result
        if result["status"] == "missing_dependency":
            continue
        assert (result["status"] == "excluded") == (value < 1)
        assert all(r["status"] == "unresolved" for r in result["single"])
        assert result["hidden_norms"] == args["hidden_norms"]
    if result["status"] == "missing_dependency":
        return
    links = [dict(parent="b500", child="b501", transfer=[1,0], radius=.05)]
    linked = dict(args, slope_per_Hz=0, hidden_links=links)
    joint = solve(**linked)
    assert joint["status"] == "excluded" and joint["hidden_links"] == links
    assert all(r["status"] == "unresolved" for r in joint["single"])
    cli = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.port_scan"],
                                  input=json.dumps(linked), text=True)
    assert json.loads(cli) == joint
    single = dict(args, request=args["request"][0])
    single.pop("slope_per_Hz")
    for key in ("radii", "hidden_norms"):
        single[key] = {k: v for k, v in args[key].items() if k.endswith("500")}
    assert report(**single)["status"] == "unresolved"
    modes = [{k: dict(incident=[[0, 0], [0, 0], [1, 0]], outgoing=[[0, 0]]*3)
              for k in args["radii"]}]
    for bad in [dict(hidden_channels=["A"]), dict(hidden_channels=["X"]),
                dict(hidden_norms={"unknown": 1}), dict(modes=modes),
                dict(hidden_norms=dict(args["hidden_norms"], b501=-1))]:
        try:
            solve(**dict(args, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)


if __name__ == "__main__":
    run()
