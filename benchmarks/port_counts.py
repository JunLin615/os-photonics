"""Common detector calibration, #7 comment 8225396819."""
import json
import sys
import numpy as np
from os_photonics.port_counts import infer
from os_photonics.shell_pair import response, pair_waves
from os_photonics.vector_shell import solve
from vector_shell import FINE, N, R, material
from shell_focus import LIGHT
from port_state import form


def trials(seed=7521, offsets=None):
    rng = np.random.Generator(np.random.PCG64(seed))
    for j in (1, 3):
        particle = dict(**FINE, radius_nm=R, core=N, shell_index=lambda p: material(p, .003, j))
        beam = dict(**LIGHT, basis="radial", charge=1, focus_nm=[25, -12, 40], radial=12, azimuth=33)
        row = response(beam=beam, particle=particle, polar=18, azimuth=43)
        ports = np.vstack([np.eye(2), np.array([[1, 1], [1, 1j]])/np.sqrt(2)])@row["S"]
        for x, y, z in ((.3, .6, -.4), (-.4, -.35, .75)):
            rho = np.array([[1+x, y-1j*z], [y+1j*z, 1-x]])/2
            weights, columns = np.linalg.eigh(rho)
            heat = sum(w*solve(**particle, **pair_waves(beam, v))["heat_W"]
                       for w, v in zip(weights, columns.T))/beam["power_W"]
            predictions = [0., 1.]+[(a@rho@a.conj()).real for a in ports]
            if offsets is not None:
                predictions[2:] = np.asarray(predictions[2:])+offsets
            for scale in (10**8, 10**10, 10**12):
                counts = rng.poisson(.98*scale*(np.array(predictions)+.001)).tolist()
                signals = [dict(form(np.outer(a.conj(), a)), count=n)
                           for a, n in zip(ports, counts[2:])]
                case = dict(source=f"synthetic shell j={j}, x={x}, scale={scale}",
                            kind="synthetic", dark=counts[0], full=counts[1], signals=signals,
                            objective=form(row["absorption"]), alpha=.05, stationary=True,
                            equal_duration=True, linear_poisson=True, unsaturated=True)
                yield case, heat


if __name__ == "__main__":
    for case, heat in trials():
        if sys.argv[1:] == ["--export"]:
            print(json.dumps(case, allow_nan=False), flush=True)
            break
        for shared in (True, False):
            result = infer(**case, shared=shared)
            lo, hi = result["interval"]
            print(case["source"], shared, heat, lo, hi, hi-lo, lo <= heat <= hi,
                  lo <= heat <= hi and hi-lo <= 1e-6, flush=True)
