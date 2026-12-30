"""Volume Fourier flux vs shell stress. #1110 comment 8229493983."""
import json
import numpy as np
from os_photonics.volume_recoil import integrate
from os_photonics.green_heat import sample
from os_photonics.green_stress import series, radiation
from os_photonics.vector_shell import surface_stress
from counter_winding import model, BASE, N, values, difference, SHIFT, CAP


def trial(pair, weights):
    def harmonic(j, weight):
        return lambda r, u: (.003*weight*np.exp(-1j*j*np.deg2rad(17))*(2*r-1)
                             *(r*np.sqrt(1-u*u))**abs(j))

    harmonics = {j: harmonic(j, c) for j, c in zip(pair, weights)}
    refs, predictions, stresses = [], [], []
    for i, order in enumerate((10, 12)):
        refs.append(model(pair, weights, dict(order=order, radial=14+2*i, polar=22+4*i,
                                               azimuth=45+8*i)))
        args = dict(**BASE, order=order, irradiance_W_m2=1000, degrees=4, harmonics=harmonics)
        expansion = series(**args, radial=24+4*i, polar=22+4*i)
        stress = radiation(expansion=expansion, degree=4)
        stress.update(surface_stress(radiation=stress["radiation"], surface_nm=2.2*BASE["radius_nm"],
                                      polar=28, azimuth=57, energy=True))
        stresses.append(stress)
        nodes = dict(polar=14+4*i, azimuth=25+4*i)
        volume = sample(**args, radial=12+4*i, **nodes)
        s = volume["samples"]
        q = s["points_nm"]/BASE["radius_nm"]
        z = q[:, 0]+1j*q[:, 1]
        n = N+.003*np.maximum(2*np.linalg.norm(q, axis=1)-1, 0)*sum(
            c*(z if j >= 0 else z.conj())**abs(j)*np.exp(-1j*j*np.deg2rad(17))
            for j, c in zip(pair, weights))
        p = ((n*n-1)*s["weights_nm3"])[:, None]*s["electric"]
        out = integrate(points_nm=s["points_nm"], polarization_nm3=p, **nodes,
                        counter=1j, spin=1, wavelength_nm=532, irradiance_W_m2=1000)
        out["heat_W"] = volume["heat_W"]
        predictions.append(out)
    ref, pred = refs[-1], predictions[-1]
    shift = np.maximum.reduce([difference(*rows) for rows in (refs, predictions, stresses)])
    delta = difference(ref, pred)
    other = ref["m"] != 1
    total = ref["power_W"][other].sum()
    ratio = (np.sum(abs(pred["power_W"][2:-2]-ref["power_W"])[other])
             +pred["power_W"][[0, 1, -2, -1]].sum())/total if total > SHIFT[3] else None
    valid = (np.all(shift <= SHIFT) and ratio is not None
             and np.all(np.minimum(abs(values(ref)), abs(values(pred))) > SHIFT[:3])
             and all(abs(x["net_W"]-x["heat_W"]) <= SHIFT[2] for x in refs+predictions))
    passed = (valid and np.all(delta <= CAP) and ratio <= .05
              and np.all(abs(values(pred)-values(ref)) <= .05*abs(values(ref))))
    return dict(pair=pair, weights=[[c.real, c.imag] for c in weights], shift=shift.tolist(),
                delta=delta.tolist(), surface=difference(stresses[-1], pred).tolist(),
                ratio=ratio, resolved=bool(valid), passed=bool(passed), reference=values(ref).tolist(),
                prediction={k: np.asarray(v).tolist() for k, v in pred.items()})


if __name__ == "__main__":
    for pair in ((-1, 0, 1), (-2, 1, 2), (1, 0)):
        for weights in (((1, .25j, .7), (.5-.5j, 1+.3j, .6)) if len(pair) == 3 else ((0, 1),)):
            print(json.dumps(trial(pair, weights), allow_nan=False), flush=True)
