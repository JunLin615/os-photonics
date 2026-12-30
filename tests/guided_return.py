"""Run installed return with and without optional numerical packages."""
import json
import subprocess
import sys
from os_photonics.guided_return import compare
from os_photonics.utilities import guide


def check():
    info = guide("guided_return")
    assert info["requires_python_packages"] == ["numpy", "scipy"]
    cmd = [sys.executable, "-I", "-m"]
    sample = subprocess.check_output(cmd+["os_photonics", "--python-example", "guided_return"])
    request = json.loads(sample)
    cli = json.loads(subprocess.check_output(cmd+["os_photonics.guided_return"], input=sample))
    assert cli == compare(**request)
    print(cli["status"])
    if cli["status"] == "unsupported":
        return
    assert cli["status"] == "within_limits"
    tight = compare(**dict(request, limits=dict(absolute=0., relative=0.)))
    assert tight["status"] == "unresolved"
    for gain in (5, 10, 100):
        args = dict(request)
        for k in ("heat_W", "force_N"):
            args[k] = [gain*x for x in request[k]]
        out = compare(**args)
        print(gain, out["status"], out["fine"]["peak_rise_K"])
        assert out["status"] == ("unresolved_range" if gain == 5 else "out_of_range")


if __name__ == "__main__":
    check()
