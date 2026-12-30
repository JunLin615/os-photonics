"""Absolute seventh-mode budget. #1110 comment 8229541110."""
import json
import numpy as np
from held_windings import step, references, boundary
from third_mode import BASE, N, MU, COARSE, FINE, STEPS, norm, pair
from os_photonics.vector_shell import _angular


def trial(wave):
    previous = {}
    for i, grid in enumerate((COARSE, FINE)):
        ref, _, green = references(wave, 2, i)
        settings = dict(grid, polar=len(MU))
        args = dict(**dict(BASE, wavelength_nm=wave), **settings, irradiance_W_m2=1000)
        zero = boundary(**args, shell_index=lambda p: np.full(p.shape[:-1], N))
        floor = np.fft.fft(zero["far_nm"], axis=1)[:, 7]/grid["azimuth"]
        _, _, _, m, _, _, basis, _ = _angular(**{k: settings[k] for k in ("order", "polar", "azimuth")})
        selected = np.tile(m == 7, 2)
        for d in STEPS:
            out = boundary(**args, expansion=3, shell_index=lambda p: N+d*step(p, 2))
            coeff = np.r_[out["U_terms_nm"][3], out["V_terms_nm"][3]][selected]
            a = coeff@basis[selected]
            field = np.column_stack(np.split(a, 2))[::grid["azimuth"]]
            fields = dict(fft=ref[d], zero=floor, cubic=field, green=green["far_nm"][-1]*(d/.006)**3)
            powers = {k: 2*np.pi*1e-15*norm(v)**2 for k, v in fields.items()}
            np.testing.assert_allclose(powers["cubic"], 1e-15*np.vdot(coeff, coeff).real, rtol=1e-12)
            shift = {k: norm(v-previous[d][k]) for k, v in fields.items()} if i else None
            previous[d] = fields
            yield dict(wave=wave, order=grid["order"], d=d, power_W=powers, shift_nm=shift,
                       difference_nm={k: norm(v-field) for k, v in fields.items() if k != "zero"},
                       fields_nm={k: pair(v) for k, v in fields.items()})


if __name__ == "__main__":
    for wave in (532, 488):
        for row in trial(wave):
            print(json.dumps(row, allow_nan=False), flush=True)
