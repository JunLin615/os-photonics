"""Installed first-order return versus independent time samples."""
from os_photonics.guided_return import compare
from os_photonics.utilities import guide
from guided_coating import build, exact, F0, RATIOS


if __name__ == "__main__":
    for r in RATIOS:
        result = compare(**dict(guide("guided_return")["example"], frequency_Hz=r*F0))
        ref = exact(build(r, 16, 256, 128, 256), 128)
        assert result["status"] == "within_limits"
        values = [complex(*result["fine"][s]["total"]) for s in ("positive", "negative")]
        print(r, result["changes"], values-ref)
        assert (abs(values-ref) <= .01*abs(ref)+1e-9).all()
