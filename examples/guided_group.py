"""Predict a rectangular patch holdout from a shared seven-dimensional space."""
import json
import sys
import numpy as np
from os_photonics.guided_adjoint import guided_modulation
from os_photonics.guided_subspace import refine_subspace
from guided_bridge import A, B, PUMP, F0, L, mapped, combine, build


DRIVES = [F0*r for r in (.92, 1.65, 1.75, 2.18, 2.28, 2.95, 3.05)]


def solve_mesh(n, depth, drives=DRIVES):
    data = build(n, depth)[0]
    weights = mapped(data, B)-mapped(data, A)
    powers, forces = mapped(data, PUMP, True)
    data.update(opd_weights=weights.tolist(), source="rectangular seven-mode forecast")
    x, y, z = np.array(data["structure"]["nodes_m"]).T*np.pi/L
    landmarks = [(np.cos(i*x)*np.cos(j*y)*np.cos((k+.5)*z)).tolist()
                 for i, j, k in ((0,0,0), (1,0,0), (0,1,0), (1,1,0), (2,0,0), (0,2,0), (0,0,1))]
    request = dict(power_W=powers.tolist(), force_z_N=forces[:, 2].tolist(), landmarks=landmarks)
    result = guided_modulation(**data, frequencies_Hz=drives, mode_band=(1, 7), band_drive=request)
    print(n, depth, result["rows"][0]["band"]["drive"]["principal_cosines"], file=sys.stderr)
    for row in result["rows"]:
        drive = row["band"]["drive"]
        assert min(drive["principal_cosines"]) >= .85
        d, p = (np.array(drive[key]) for key in ("matrix_per_s2", "load_N_per_sqrt_kg"))
        observed = combine(row["band"], powers, forces)[:2]
        value = drive["readout_per_sqrt_kg"] @ np.linalg.solve(d[0]+1j*d[1], p[0]+1j*p[1])
        assert max(abs(observed-value)) <= 1e-20
        yield drive, combine(row, powers, forces)[:2].tolist()


def predict():
    grids = [solve_mesh(n, depth) for n, depth in ((12, 16), (6, 16), (12, 8), (6, 8))]
    for hz, (f, x, z, b) in zip(DRIVES, zip(*grids)):
        yield dict(hz=hz, raw=f[1], **refine_subspace(fine=f, coarse_xy=x, coarse_z=z, coarse_both=b))


if __name__ == "__main__":
    from contextlib import redirect_stdout
    with redirect_stdout(sys.stderr):
        forecast = list(predict())
    print(json.dumps(forecast, default=lambda x: [x.real, x.imag], allow_nan=False))
