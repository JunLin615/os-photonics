"""Holdout prediction without using the continuum response."""
import json
from os_photonics.guided_adjoint import guided_modulation
from os_photonics.guided_refine import refine_response
from guided_inertia import RHO, F0, DAMPING
from guided_modulation import model
from guided_modes import integrate


def predict():
    frequencies = [r*F0 for r in (.96, .98, .99, 1.01, 1.02, 1.04)]
    previous = {}
    for n in (2, 4, 8):
        data = model(n)
        result = guided_modulation(**data, frequencies_Hz=frequencies, capacity="consistent",
                                   inertia=dict(density_kg_m3=[RHO], mass_per_s=DAMPING,
                                                stiffness_s=0), first_mode=True)
        for row in result["rows"]:
            hz, mode = row["frequency_Hz"], row["first_mode"]
            total = integrate(row, data["opd_weights"])
            first = integrate(mode, data["opd_weights"])
            d = complex(*mode["denominator_per_s2"])
            current = [(v, m, d) for v, m in zip(total, first)]
            if hz in previous:
                refined = [refine_response(coarse=c, fine=f)
                           for c, f in zip(previous[hz], current)]
                yield dict(divisions=n, frequency_Hz=hz, raw=total,
                           direct=[r["direct"] for r in refined],
                           projected=[r["projected"] for r in refined])
            previous[hz] = current


if __name__ == "__main__":
    print(json.dumps(list(predict()), default=lambda x: [x.real, x.imag], allow_nan=False))
