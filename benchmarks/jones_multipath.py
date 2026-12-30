"""Five harmonic paths on held phase arcs. #1110 comment 8234570102."""
import json
import numpy as np
from os_photonics.green_jones import illuminate, nested_basis, nested_weights
from os_photonics.vector_shell import solve, surface_stress
from jones_nested import profile
from jones_radial_pair import PHASE, N, ROT, values, score

GAIN = {-6: .4j, -3: -.2+.3j, 0: -.25+.25j, 3: 1, 6: .6}


def index(p):
    r = np.linalg.norm(p, axis=-1)
    u = ROT*(p[..., 0]+1j*p[..., 1])
    delta = sum(v*(u if j >= 0 else u.conj())**abs(j) for j, v in GAIN.items())
    return N+.001*(2*r-1)*delta


def models(base, i):
    saved = nested_basis(**base, harmonics={j: profile(j, 1) for j in GAIN},
                         order=13+2*i, radial=24+4*i, polar=22+4*i)
    full = nested_weights(expansion=saved, weights=GAIN)
    yield "full", full
    single = [nested_weights(expansion=saved, weights={k: v if k == j else 0
                                                       for k, v in GAIN.items()}) for j in GAIN]
    for key in full:
        full[key]["terms_nm"][2] = sum(ch[key]["terms_nm"][2] for ch in single)
    yield "self", full


def trial(base, *, material=index, candidates=models, methods=("full", "self")):
    refs, gaps = [], []
    stress = {name: [] for name in methods}
    for i in (0, 1):
        refs.append([])
        for phi in PHASE:
            waves = ([[0, 0, 1], [0, 0, -1]], [[1, 0, 0], [0, np.exp(1j*phi), 0]])
            out = solve(**base, shell_index=material, waves=waves, order=13+2*i, radial=14+2*i,
                        polar=22+4*i, azimuth=45+8*i)
            refs[-1].append(values(out))
            gaps.append(abs(out["heat_W"]-out["net_W"]))
        for method, channels in candidates(base, i):
            for radius, count in ((1.6, 24), (2.2, 28)):
                rows = []
                for phi in PHASE:
                    a = illuminate(channels=channels, degree=2,
                                   forward=[1, 0], reverse=[0, np.exp(1j*phi)])
                    a.update(surface_stress(radiation=a["radiation"], energy=True,
                                            surface_nm=radius*base["radius_nm"],
                                            polar=count, azimuth=2*count+1))
                    rows.append(values(a))
                stress[method].append(rows)
    yield from score(base, refs, gaps, stress,
                     gains=[[j, v.real, v.imag] for j, v in GAIN.items()])


if __name__ == "__main__":
    for r, w in ((142.08, 532), (161, 488)):
        for row in trial(dict(radius_nm=r, wavelength_nm=w, irradiance_W_m2=1000, core=N)):
            print(json.dumps(row, allow_nan=False), flush=True)
