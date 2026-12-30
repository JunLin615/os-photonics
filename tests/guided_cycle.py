"""Offline JSON round trip and separated/overlapping grid comparisons."""
import json
import subprocess
import sys
import tempfile

from os_photonics.guided_cycle import _compare


def check():
    cmd = [sys.executable, "-I", "-m", "os_photonics.guided_cycle"]
    with tempfile.TemporaryDirectory() as directory:
        data = json.loads(subprocess.check_output(cmd+["--example"], cwd=directory))
        for settings in ({}, {"relative": .0001}, {"incident_W": .6, "peak_W": .36}):
            result = json.loads(subprocess.check_output(cmd, input=json.dumps(dict(data, **settings)).encode(),
                                                        cwd=directory))
            print(settings, result["status"], result.get("bands"))
            if "incident_W" in settings:
                assert result["status"] == "unresolved" and "bands" not in result
                assert result["grids"][0]["status"] == "unresolved_range"
                continue
            assert all(b["status"] == ("different" if settings else "within") for b in result["bands"])
            for row in result["grids"]:
                assert row["status"] == "bounded"
                for b in row["bands"]:
                    assert abs(b["error"]-b["alias_error"]-row["motion_error"]-row["index_error"]) < 1e-19
            if not settings:
                original = result["grids"]
            else:
                assert original == result["grids"]
    a = dict(order=1, field=[1., 0.], error=.02)
    b = dict(a, field=[1.1, 0.])
    assert _compare(a, b, 0., .05)["status"] == "different"
    assert _compare(a, b, 0., .10)["status"] == "unresolved"
    assert _compare(a, b, 0., .15)["status"] == "within"


if __name__ == "__main__":
    check()
