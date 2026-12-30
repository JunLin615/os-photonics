"""Total incident norm fixed, split free. #1110 comment 8234666915."""
import json
import numpy as np
from os_photonics.green_jones import (illuminate, nested_basis, nested_weights, axial_flux,
                                      axial_forms, axial_extrema)
from os_photonics.vector_shell import surface_stress
from jones_nested import profile
from jones_radial_pair import N, SHIFT, values
from jones_axial_flux import GAIN


def trial(r, w):
    previous = {}
    for i, order in enumerate((13, 15)):
        saved = nested_basis(radius_nm=r, wavelength_nm=w, core=N, irradiance_W_m2=1000,
                             harmonics={j: profile(j, 1) for j in GAIN},
                             order=order, radial=24+4*i, polar=22+4*i)
        channels = nested_weights(expansion=saved, weights=GAIN)
        forms = axial_forms(channels=channels, degree=2)
        bounds = axial_extrema(forms=forms, squared_norm=2)
        states = [(name, k, v) for name in forms for k, v in enumerate(bounds[name]["inputs"])]
        for k, v in enumerate(([1, .3j, .2+.1j, -.6j], [.3-.7j, .4+.1j, -.2j, 1])):
            states.append(("held", k, np.array(v)*np.sqrt(2)/np.linalg.norm(v)))
        for name, k, v in states:
            out = illuminate(channels=channels, forward=v[:2], reverse=v[2:], degree=2)
            flux = axial_flux(radiation=out["radiation"])
            pred = np.array([np.vdot(v, a@v).real for a in forms.values()])
            error = [abs(pred-[flux[key] for key in forms])]
            for scale, count in ((1.6, 24), (2.2, 28)):
                out.update(surface_stress(radiation=out["radiation"], surface_nm=scale*r,
                                          polar=count, azimuth=2*count+1, energy=True))
                error.append(abs(pred-values(out)))
            result = dict(radius_nm=r, wavelength_nm=w, order=order, name=name, index=k,
                          input_xy=np.column_stack([v.real, v.imag]).tolist(),
                          quantities=list(forms), pred=pred.tolist(),
                          absolute_errors=np.array(error).tolist(),
                          passed=(np.max(error, axis=0) <= SHIFT).tolist())
            if name != "held":
                key = name, k
                index = list(forms).index(name)
                value = bounds[name]["bounds"][k]
                result.update(extremum=value, eigen_error=abs(value-pred[index]))
                if i:
                    result.update(shift=abs(previous[key]-value),
                                  resolved=bool(abs(previous[key]-value) <= SHIFT[index]))
                previous[key] = value
            yield result


if __name__ == "__main__":
    for r, w in ((142.08, 532), (161, 488)):
        for item in trial(r, w):
            print(json.dumps(item, allow_nan=False), flush=True)
