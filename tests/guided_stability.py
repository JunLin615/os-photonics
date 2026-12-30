"""Installed report, range failures and a controlled growing case."""
import json
import subprocess
import sys
from os_photonics.guided_stability import assess, example


def check():
    cmd = [sys.executable, "-I", "-m", "os_photonics.guided_stability"]
    request = subprocess.check_output(cmd+["--example"])
    spec = json.loads(request)
    assert spec == example()
    result = json.loads(subprocess.check_output(cmd, input=request))
    assert result == assess(**spec)
    assert result["status"] == "contraction" and not result["artificial_derivative"]
    low, high = result["real_rate_interval_per_s"]
    assert low < -22938.65 < high < 0.
    hot = assess(**dict(spec, source="Synthetic high derivative", incident_W=.04,
                        peak_W=.024, frequency_Hz=.5*1000**.5/4e-4, multiplier=40.))
    assert hot["status"] == "growth" and hot["artificial_derivative"]
    assert hot["real_rate_interval_per_s"] is None
    bad = assess(**dict(spec, incident_W=.6, peak_W=.36, frequency_Hz=1.75*1000**.5/4e-4))
    assert bad["status"] == "unresolved_range" and bad["stage"] == "base"
    for invalid in (dict(source=" "), dict(decision_margin=False), dict(relative_bracket=1.)):
        try:
            assess(**dict(spec, **invalid))
        except ValueError:
            continue
        raise AssertionError(invalid)


if __name__ == "__main__":
    check()
