"""Rotate pump and probe patterns over a complete mechanical doublet."""
from math import pi, sqrt
import numpy as np
from os_physics import solve
from os_photonics.guided_adjoint import guided_modulation
from guided_transverse import build, exact, integrate, F0, FORCE, RHO
from guided_inertia import DAMPING


DRIVES = [r*sqrt(3)*F0 for r in (.97, 1., 1.03)]


def direction(degrees):
    a = np.deg2rad(degrees)
    return np.array([np.cos(a), np.sin(a)])


def case(n, theta, phi, depth=16):
    return build(n, depth, pump=lambda xy: 1+.6*(np.cos(pi*xy) @ direction(theta)),
                 probe=lambda xy: .5*(np.cos(pi*xy) @ direction(phi)))[:2]


def control():
    data, pump = case(4, 31, 31, 4)
    aligned = data["opd_weights"]
    solid = data["structure"]
    ref = solve(dict(solid, kind="solid_modes", modes=4,
                     materials=[dict(m, rho_kg_m3=RHO) for m in solid["materials"]]))
    for ranks in ((1, 2), (3, 4), (3, 2), (True, 4), (0, 1)):
        try:
            guided_modulation(**data, frequencies_Hz=DRIVES, mode_band=ranks)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid or partial cluster")
    for phi in (31, 121):
        data, pump = case(4, 31, phi, 4)
        result = guided_modulation(**data, frequencies_Hz=DRIVES, mode_band=(2, 3))
        errors = []
        for row in result["rows"]:
            w = 2*pi*row["frequency_Hz"]
            shapes = np.array(ref["mode_shapes"])[1:3, data["observe"], 2]
            d = (2*pi*np.array(ref["frequency_Hz"])[1:3])**2-w*w+1j*w*DAMPING
            projected = shapes.T @ ((shapes @ pump)/d)
            value = 2*FORCE*(projected @ data["opd_weights"])
            scale = 2*FORCE*(projected @ aligned)
            errors.append(abs((integrate(row["band"], pump)[1]-value)/scale))
        print("Physics", phi, errors)
        assert max(errors) <= 1e-8


def score(n):
    # Solve once for each basis probe. Linearity supplies the rotated probe.
    basis = [guided_modulation(**case(n, 0, phi)[0], frequencies_Hz=DRIVES,
                               mode_band=(2, 3))["rows"] for phi in (0, 90)]
    pumps = {theta: case(n, theta, theta)[1] for theta in (0, 31, 79)}
    for hz, rows in zip(DRIVES, zip(*basis)):
        full, selected, _ = exact(hz, 48, 1, .15)
        ref = np.array([full, selected])
        assert max(abs(a[0]/b[0]-1) for a, b in zip(exact(hz, 24, 1, .15)[:2], ref)) <= 1e-9
        ref = np.column_stack([ref, ref.sum(axis=1)])
        for theta, pump in pumps.items():
            axes = np.array([[integrate(row, pump), integrate(row["band"], pump)] for row in rows])
            errors = []
            for offset in (0, 90):
                total = np.einsum("i,ijk->jk", direction(theta+offset), axes)
                value = np.column_stack([total, total.sum(axis=1)])
                relative = (value-ref if offset == 0 else value)/ref
                assert np.isfinite(relative).all()
                print(n, hz, theta, offset, relative)
                errors.append(relative)
            yield errors


if __name__ == "__main__":
    control()
    for n in (4, 8, 12):
        errors = abs(np.array(list(score(n))))
        for e, budget in zip(errors.transpose(1, 0, 2, 3), (.05, 1e-8)):
            print("counts", n, budget, (e <= budget).all(axis=2).sum(axis=0),
                  "max", e.max(axis=(0, 2)))
