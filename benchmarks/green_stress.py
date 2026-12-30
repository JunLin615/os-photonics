"""Independent surface tractions and net flux. #1110 comment 8228918017."""
import json
import numpy as np
from os_photonics.green_stress import series, radiation
from os_photonics.vector_shell import surface_stress
from counter_winding import model, BASE, values, difference, CAP, SHIFT


def trial(pair, weights):
    def harmonic(j, weight):
        return lambda r, u: (.003*weight*np.exp(-1j*j*np.deg2rad(17))*(2*r-1)
                             *(r*np.sqrt(1-u*u))**abs(j))

    harmonics = {j: harmonic(j, weight) for j, weight in zip(pair, weights)}
    refs, predictions = [], []
    for i, order in enumerate((10, 12)):
        polar = 22+4*i
        refs.append(model(pair, weights, dict(order=order, radial=14+2*i, polar=polar,
                                               azimuth=2*polar+1)))
        expansion = series(**BASE, harmonics=harmonics, order=order, radial=24+4*i,
                           polar=polar, degrees=4, irradiance_W_m2=1000)
        for radius, count in ((1.6, 24), (2.2, 28)):
            records = {}
            for degree in (1, 3, 4):
                out = radiation(expansion=expansion, degree=degree)
                out.update(surface_stress(radiation=out["radiation"], surface_nm=radius*BASE["radius_nm"],
                                          polar=count, azimuth=2*count+1, energy=True))
                out.update(axial_N=out["force_N"][2], torque_Nm=out["torque_vector_Nm"][2])
                records[degree] = out
            predictions.append(records)
    ref = refs[-1]
    other = ref["m"] != 1
    total = ref["power_W"][other].sum()
    for degree in (1, 3, 4):
        a, b, c, d = [p[degree] for p in predictions]
        surface = np.maximum(difference(a, b), difference(c, d))
        shift = np.maximum.reduce([surface, difference(a, c), difference(b, d), difference(*refs)])
        resolved = np.all(shift <= SHIFT) and all(abs(x["heat_W"]-x["net_W"]) <= SHIFT[2] for x in refs)
        delta = difference(d, ref)
        signal = np.minimum(abs(values(d)), abs(values(ref)))
        ratio = abs(d["power_W"][other]-ref["power_W"][other]).sum()/total if total > SHIFT[3] else None
        valid = resolved and ratio is not None and np.all(signal > SHIFT[:3])
        passed = (valid and np.all(abs(values(d)-values(ref)) <= .05*abs(values(ref)))
                  and np.all(delta <= CAP) and ratio <= .05)
        yield dict(pair=pair, weights=[[z.real, z.imag] for z in weights], degree=degree,
                   passed=bool(passed), resolved=bool(valid), surface=surface.tolist(),
                   shift=shift.tolist(), delta=delta.tolist(), ratio=ratio, ref=values(ref).tolist(),
                   force_N=d["force_N"].tolist(), torque_Nm=d["torque_vector_Nm"].tolist(),
                   net_W=d["net_W"])


if __name__ == "__main__":
    for pair in ((1, -1), (1, -2), (1, 0), (-1, 0, 1), (-2, 1, 2)):
        options = (((1, .1j), (.5-.5j, 1+.3j), (1.6, .6), (0, 1)) if len(pair) == 2
                   else ((1, .25j, .7), (.5-.5j, 1+.3j, .6)))
        for weights in options:
            for row in trial(pair, weights):
                print(json.dumps(row, allow_nan=False), flush=True)
