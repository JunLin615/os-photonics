"""Installed volume absorption, independent grid changes and range handling."""
import json
import subprocess
import sys
from math import sqrt
from os_photonics.guided_pump import compare


def check():
    cmd = [sys.executable, "-I", "-m", "os_photonics.guided_pump"]
    sample = subprocess.check_output(cmd+["--example"])
    request = json.loads(sample)
    cli = json.loads(subprocess.check_output(cmd, input=sample))
    assert cli == compare(**request)
    if cli["status"] == "unsupported":
        print(cli["reason"])
        return
    assert abs(cli["absorbed_fractions"]["1"][0]-.15194469044532785) < 1e-12
    for ratio in (.95, 1.75, 3.03):
        case = dict(request, frequency_Hz=ratio*sqrt(1e3)/4e-4)
        result = compare(**case)
        print(ratio, result["status"], result["failed"])
        assert result["status"] == "within_limits"
        ref = compare(**dict(case, coarse=dict(bins=16, slices=16, order=64, quadrature=8)))
        fine, control = [r["refined"]["all"] for r in (result, ref)]
        def check_pair(a, b):
            assert abs(complex(*a)-complex(*b)) <= .01*abs(complex(*b))+1e-9
        check_pair(fine["carrier"], control["carrier"])
        for sign in ("positive", "negative"):
            for key in ("total", "support", "coating"):
                check_pair(fine["corrected"][sign][key], control["corrected"][sign][key])
    for scale, expected in ((2, "unresolved_range"), (32, "out_of_range")):
        r = compare(**dict(request, incident_W=[x*scale for x in request["incident_W"]]))
        assert r["status"] == expected
    assert compare(**dict(request, limits=dict(absolute=0., relative=0.)))["status"] == "unresolved"


if __name__ == "__main__":
    check()
