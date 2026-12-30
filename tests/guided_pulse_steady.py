"""Verify the steady lower flux floors by independent transfer matrices."""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from os_photonics.guided_ramp_arb import _lower
from os_photonics.guided_pulse_steady import envelope


def run():
    absorbed = run_path(str(Path(__file__).with_name("guided_illuminated.py")))["absorbed"]
    with ctx.workprec(96):
        for n, minimum in product((64, 256), (0, 5, 10, 15, 19)):
            low = arb(minimum)
            floor = _lower(low, n, refine=True, coupled=True, local=[low]*n,
                           phase=True, index_micro=(100, 100), thickness_ppm=5000)
            for depth, sign in product((.995, 1.005), (1, -1)):
                offset = [sign*1e-4*((-1)**i+1j*(-1)**(i//3)) for i in range(n)]
                profile = [minimum+(20-minimum)*(i % 17)/16 for i in range(n)]
                flux = absorbed(profile, depth, offset)
                assert all(x*n >= float(y) for x, y in zip(flux, floor))
    assert envelope(peak_mW=0)["status"] == "unique_steady"
    assert envelope(peak_mW=2000)["status"] == "excluded_in_range"


if __name__ == "__main__":
    run()
