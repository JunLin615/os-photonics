"""Frozen depth profiles as synthetic unit tests for selected thermal modes."""
import numpy as np
from guided_smooth import setup, run
from os_photonics.guided_moment_transfer import moment_response
from os_photonics.guided_absorption_shape import absorption_shape
from os_photonics.guided_cap import cap_response
from os_photonics.guided_periodic import _stack


def reference(spec, t, modes, hz, subdivisions):
    thermal = spec["thermal"]
    count, pump = len(t), spec["pump"]
    n = complex(*pump["n"])+complex(pump["dn_dK"], pump["dk_dK"])*(t-pump["reference_K"])
    phase = 2*np.pi*pump["thickness_nm"]/(count*subdivisions*pump["wavelength_nm"])
    _, absorbed = _stack(np.repeat(n, subdivisions)[None, :], pump["substrate_n"], phase)
    power = .3*absorbed.sum()
    lateral = (np.pi*np.asarray(modes)/spec["length_m"])**2
    w = 2*np.pi*hz
    a = 1e-4*np.sqrt(lateral+1j*w*1e6/100.)
    r = cap_response(**thermal["cap"], support_argument=a, support_resistance=1e-6,
                     lateral_per_m2=lateral, omega=w, slices=count,
                     source_fractions=(absorbed[0]/absorbed.sum()).tolist())
    return np.array(list(r["slices_m2K_W"])).T*power/thermal["area_m2"], power*r["flux_ratio"]


if __name__ == "__main__":
    modes = [0, 16, 1024, 4096]
    degrees = [0, 1, 2, 4, 8]
    passed = np.zeros((len(degrees), 2), int)
    valid = np.zeros(2, int)
    bounded = np.zeros_like(passed)
    for ratio in (.1, .5):
        spec = setup(ratio, 128, 3)
        t = run(spec, 4096)["cosine_K"].real.sum(axis=2)
        t = 300.+t[0]+2*t[1:].sum(axis=0)
        shape = absorption_shape(pump=spec["pump"], temperature_K=t, radius_K=0., depths=[.5], degree=8)
        p = .3*shape["fractions"][:, None]*shape["moments"]
        for j in (0, 1, 2):
            hz = j*spec["frequency_Hz"]
            ref = reference(spec, t, modes, hz, 256)
            def diff(pair):
                return np.array([abs(pair[0]-ref[0]).max(axis=1), abs(pair[1]-ref[1])])
            threshold = np.array([1e-5, 1e-9])[:, None]
            delta = diff(reference(spec, t, modes, hz, 128))
            print(ratio, j, "resolution", delta, flush=True)
            resolved = delta <= threshold/2
            valid += resolved.sum(axis=1)
            for i, degree in enumerate(degrees):
                moments = np.tile(p[None, :, :degree+1], (len(modes), 1, 1))
                if degree == 0:
                    # Uniform includes all its even moments. Keep through order 12.
                    order = np.arange(13)
                    moments = moments*((order%2 == 0)*(.5**order)/(order+1))
                v = moment_response(thermal=spec["thermal"], length_m=spec["length_m"], modes=modes,
                                    frequency_Hz=hz, moments_W=moments,
                                    variation_W=moments[:, :, 0])
                if degree:
                    bounds = np.array([v["temperature_tail_K"].max(axis=1), v["support_tail_W"]])
                    bounded[i] += (bounds <= threshold).sum(axis=1)
                    print("tails", degree, bounds)
                err = diff((v["temperature_K"], v["support_W"]))
                print(degree, err)
                passed[i] += (resolved & (err <= threshold)).sum(axis=1)
    print("resolved", valid, "accepted", passed, "Taylor bounds (1,2,4,8)", bounded[1:])
