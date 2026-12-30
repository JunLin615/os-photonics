"""Layer-resolved check with a direct transfer matrix, not a scattering kernel."""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from os_photonics.guided_optical_phase import _Slab, thickness_factor
from os_photonics.guided_steady_phase import _upper


def run():
    absorbed = run_path(str(Path(__file__).with_name("guided_illuminated.py")))["absorbed"]
    with ctx.workprec(96):
        for n, minimum, i in product((64, 256), (10, 14, 17), (0, 7, 15)):
            a = Fraction(625*i-5000)
            depth = thickness_factor(_Slab(a, a+625))
            upper = _upper(arb(minimum), n, depth)
            for sign, offset in product((-1, 1), (0, 625)):
                error = [sign*1e-4*((-1)**j+1j*(-1)**(j//3)) for j in range(n)]
                varying = [minimum+(20-minimum)*(j % 17)/16 for j in range(n)]
                for profile in (varying, [20.]*n):
                    flux = absorbed(profile, 1+float(a+offset)/1e6, error)
                    assert all(0 <= x*n <= float(y) for x, y in zip(flux, upper))


if __name__ == "__main__":
    run()
