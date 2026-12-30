"""Second-order radial and signed angular coupling. #1110 comment 8234110420."""
from itertools import product
import json
import numpy as np
from os_photonics.green_jones import radial_pair_basis, radial_pair_weights, illuminate, phase_bounds
from os_photonics.vector_shell import solve, surface_stress
from jones_mixed import values, N, ROT, PHASE, SHIFT, CAP


def generate(base, i):
    def term(j):
        return lambda r, u: .003*ROT**j*(2*r-1)*(r*np.sqrt(1-u*u))**abs(j)

    return radial_pair_basis(**base, harmonics={j: term(j) for j in (3, -3, 0)},
                             order=10+2*i, radial=24+4*i, polar=22+4*i)


def trial(base, saved, beta, offset):
    def index(p):
        r = np.linalg.norm(p, axis=-1)
        u = ROT*(p[..., 0]+1j*p[..., 1])
        return N+.003*(2*r-1)*(offset+u**3+beta*u.conj()**3)

    refs, gaps = [], []
    stress = {"coupled": [], "omit_return": []}
    for i, expansion in enumerate(saved):
        refs.append([])
        for phi in PHASE:
            waves = ([[0, 0, 1], [0, 0, -1]], [[1, 0, 0], [0, np.exp(1j*phi), 0]])
            out = solve(**base, shell_index=index, waves=waves, order=13+2*i, radial=14+2*i,
                        polar=22+4*i, azimuth=45+8*i)
            refs[-1].append(values(out))
            gaps.append(abs(out["heat_W"]-out["net_W"]))
        channels = radial_pair_weights(expansion=expansion, weights={3: 1, -3: beta, 0: offset})
        for method, rows in stress.items():
            if method == "omit_return":
                # Discard only angular paths returning to the incident spin.
                for key, channel in channels.items():
                    l = np.arange(1, channel["order"]+1)
                    pick = l*l+l+key[0]-1
                    radial = expansion[1][key]["terms_nm"]
                    channel["terms_nm"][2, :, pick] = offset**2*radial[2, :, pick]
            for radius, count in ((1.6, 24), (2.2, 28)):
                rows.append([])
                for phi in PHASE:
                    a = illuminate(channels=channels, degree=2,
                                   forward=[1, 0], reverse=[0, np.exp(1j*phi)])
                    a.update(surface_stress(radiation=a["radiation"], energy=True,
                                            surface_nm=radius*base["radius_nm"],
                                            polar=count, azimuth=2*count+1))
                    rows[-1].append(values(a))

    yield from score(base, refs, gaps, stress, beta=[beta.real, beta.imag],
                     radial=[offset.real, offset.imag])


def score(base, refs, gaps, stress, **labels):
    for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
        low, ref = (phase_bounds(row, center, width) for row in refs)
        for name, data in stress.items():
            bounds = [phase_bounds(row, center, width) for row in data]
            pred = bounds[-1]
            shifts = [abs(bounds[i]-bounds[k]) for i, k in ((0, 1), (0, 2), (1, 3), (2, 3))]
            shift = np.max([abs(low-ref), *shifts], axis=(0, 1))
            resolved = (shift <= SHIFT) & (max(gaps) <= SHIFT[2])
            error = pred-ref
            passed = resolved & np.all((abs(error) <= CAP) &
                                       (abs(error) <= .05*abs(ref)), axis=0)

            def sign(v):
                return np.where(v[0] > SHIFT, 1, np.where(v[1] < -SHIFT, -1, 0))

            yield dict(radius_nm=base["radius_nm"], wavelength_nm=base["wavelength_nm"],
                       **labels,
                       method=name, center_rad=center, half_width_rad=width,
                       keys=["Fz_N", "Tz_Nm", "net_W", "other_W"],
                       ref=ref.tolist(), pred=pred.tolist(), residual=error.tolist(),
                       ref_sign=sign(ref).tolist(), pred_sign=np.where(resolved, sign(pred), 0).tolist(),
                       heat_gap_W=max(gaps), shift=shift.tolist(), resolved=resolved.tolist(),
                       passed=passed.tolist())


if __name__ == "__main__":
    for r, w in ((142.08, 532), (161, 488)):
        base = dict(radius_nm=r, wavelength_nm=w, irradiance_W_m2=1000, core=N)
        saved = [generate(base, i) for i in (0, 1)]
        for pair in product((1j, -.2+.3j), (.5, -.25+.25j)):
            for row in trial(base, saved, *pair):
                print(json.dumps(row, allow_nan=False), flush=True)
