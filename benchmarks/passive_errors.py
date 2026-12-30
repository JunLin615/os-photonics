"""Known-compatible control and phase-reversed holdout. #7 8234565053."""
import json
import numpy as np
from passive_ports import run
from os_photonics.port_exclusion import exclude


def compare():
    rng = np.random.Generator(np.random.PCG64(615))
    for case in run(include_case=True):
        x, s = case["inputs"], case["matrix"]
        for conflict in (False, True):
            if conflict:
                x[:, -1] = 1j*x[:, -2]
            y = s@x
            if conflict:
                y[:, -1] *= -1

            def random_mode(size):
                t = rng.normal(size=x.shape)+1j*rng.normal(size=x.shape)
                return size*t/np.linalg.norm(t, axis=0)

            dx, dy = random_mode(.099), random_mode(.099)
            obs = dict(incident=x-.8*dx+random_mode(.009), outgoing=y-.8*dy+random_mode(.009),
                       margin=1e-10)
            for shared in (True, False):
                radii = np.full(x.shape[1], .01 if shared else .11)
                r = exclude(**obs, input_radius=radii, output_radius=radii,
                            modes=[(dx, dy)] if shared else [])
                w = r["witness"]
                yield dict(n=case["n"], i=case["i"], conflict=conflict, shared=shared,
                           status=r["status"], gap=None if w is None else w["gap"])


if __name__ == "__main__":
    for row in compare():
        print(json.dumps(row, allow_nan=False))
