"""Modal extinction and recoil versus two vacuum surfaces. #1110 comment 8234606440."""
import json
import numpy as np
from os_photonics.green_jones import illuminate, nested_basis, nested_weights, axial_flux
from os_photonics.vector_shell import surface_stress
from jones_nested import profile
from jones_radial_pair import PHASE, N, SHIFT, values

GAIN = {-6: .4j, -3: -.2+.3j, 0: -.25+.25j, 3: 1, 6: .6}


def trial(r, w, i):
    order = 13+2*i
    saved = nested_basis(radius_nm=r, wavelength_nm=w, core=N, irradiance_W_m2=1000,
                         harmonics={j: profile(j, 1) for j in GAIN},
                         order=order, radial=24+4*i, polar=22+4*i)
    channels = nested_weights(expansion=saved, weights=GAIN)
    for phase in [*PHASE, .37, 1.61, None]:
        f, b = ([1, .3j], [.2+.1j, -.6j]) if phase is None else ([1, 0], [0, np.exp(1j*phase)])
        a = illuminate(channels=channels, degree=2, forward=f, reverse=b)
        out = axial_flux(radiation=a["radiation"])
        flux = np.array([out[k] for k in ("axial_N", "torque_Nm", "net_W", "other_W")])
        for scale, count in ((1.6, 24), (2.2, 28)):
            a.update(surface_stress(radiation=a["radiation"], surface_nm=scale*r,
                                    polar=count, azimuth=2*count+1, energy=True))
            error = flux-values(a)
            yield dict(radius_nm=r, wavelength_nm=w, order=order, phase=phase,
                       surface_nm=scale*r, flux=out, residual=error.tolist(),
                       passed=(abs(error) <= SHIFT).tolist())


if __name__ == "__main__":
    for r, w in ((142.08, 532), (161, 488)):
        for i in (0, 1):
            for row in trial(r, w, i):
                print(json.dumps(row, allow_nan=False), flush=True)
