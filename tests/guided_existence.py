"""Check the pointwise heat rate gain against independent sublayer flux."""
from itertools import product
from runpy import run_path
from pathlib import Path
from flint import arb
from os_photonics.guided_illuminated import existence

absorbed = run_path(str(Path(__file__).with_name("guided_illuminated.py")))["absorbed"]


def run():
    for n in (64, 256):
        args = dict(segments=n, initial_mK=1000, peak_mW=300, rate_per_s=20000)
        row = existence(**args)
        assert row["status"] == "unique_mild"
        assert row["recovery"]["status"] == "unresolved"
        assert existence(**dict(args, peak_mW=0))["half_step_ns"] is None
        high = existence(**dict(args, initial_mK=5000, peak_mW=400, rate_per_s=1000))
        assert high["status"] == "unresolved" and high["recovery"]["conditional_decay"]
        local = float(arb(row["local_per_W_s"]))
        step = row["half_step_ns"]
        assert 0 < step*1e-9*local*.3 <= .5 < (step+1)*1e-9*local*.3
        for depth, sign, delta in product((.995, 1., 1.005), (-1, 1), (.01, 1., 10.)):
            offset = [sign*1e-4*((-1)**i+1j*(-1)**(i//3)) for i in range(n)]
            profile = [20*(i % 17)/16 for i in range(n)]
            other = [t+delta if t <= 10 else t-delta for t in profile]
            a, b = [absorbed(p, depth, offset) for p in (profile, other)]
            capacity = 1.717e-9*depth*.995/n
            assert max(abs(x-y) for x, y in zip(a, b))/(delta*capacity) <= local


if __name__ == "__main__":
    run()
