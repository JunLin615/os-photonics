"""Varying synthetic passive matrix with shared and independent errors. #7 8235500166."""
import json
import numpy as np
from passive_ports import run
from os_photonics.port_exclusion import exclude


def study():
    rng = np.random.Generator(np.random.PCG64(615))
    for row in run(include_case=True):
        x = row["inputs"].copy()
        x[:, -1] = 1j*x[:, -2]
        f = np.linspace(0., 1., x.shape[1])
        y = row["matrix"]@x*np.exp(.4j*f)

        def draw(scale):
            data = rng.normal(size=x.shape)+1j*rng.normal(size=x.shape)
            return scale*data/np.linalg.norm(data, axis=0)

        dx, dy, ex, ey = draw(.099), draw(.099), draw(.009), draw(.009)
        radii = np.full(len(f), .01)
        for reverse in (False, True):
            truth = y.copy()
            if reverse:
                truth[:, -1] *= -1
            for slope in (0., .4, 4.):
                result = exclude(incident=x-.8*dx+ex, outgoing=truth-.8*dy+ey,
                                 frequency_Hz=(193+f)*1e12, slope_per_Hz=slope*1e-12,
                                 modes=[(dx, dy)], input_radius=radii, output_radius=radii,
                                 margin=1e-10)
                w = result["witness"]
                yield dict(n=row["n"], i=row["i"], slope_per_THz=slope, reverse=reverse,
                           status=result["status"], gap=w["gap"], anchor_Hz=w["anchor_Hz"])


if __name__ == "__main__":
    for record in study():
        print(json.dumps(record, allow_nan=False))
