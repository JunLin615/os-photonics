"""Estimate heat from two-port observations. #7 comment 8225345580."""
import numpy as np
from os_photonics.port_state import coefficients, bounds
from os_photonics.shell_pair import response, pair_waves
from os_photonics.vector_shell import solve
from vector_shell import FINE, N, R, material
from shell_focus import LIGHT


def form(a):
    # Charge roundoff and model discrepancies to the stated allowance.
    return dict(coefficients=coefficients((a+a.conj().T)/2), error=1e-9)


def trial(j):
    particle = dict(**FINE, radius_nm=R, core=N, shell_index=lambda p: material(p, .003, j))
    beam = dict(**LIGHT, basis="radial", charge=1, focus_nm=[25, -12, 40], radial=12, azimuth=33)
    row = response(beam=beam, particle=particle, polar=18, azimuth=43)
    receivers = np.vstack([np.eye(2), np.array([[1, 1], [1, 1j]])/np.sqrt(2)])@row["S"]
    for x, y, z in ((.3, .6, -.4), (-.4, -.35, .75)):
        rho = np.array([[1+x, y-1j*z], [y+1j*z, 1-x]])/2
        weights, columns = np.linalg.eigh(rho)
        heat = sum(w*solve(**particle, **pair_waves(beam, v))["heat_W"]
                   for w, v in zip(weights, columns.T))/beam["power_W"]
        obs = []
        for a in receivers:
            center = (a@rho@a.conj()).real
            obs.append(dict(form(np.outer(a.conj(), a)), interval=[center-1e-6, center+1e-6]))
        for count in (2, 4):
            out = bounds(observations=obs[:count], objective=form(row["absorption"]))
            lo, hi = out["interval"]
            print(j, x, count, "fraction", heat, lo, hi, "width", hi-lo,
                  "cover", lo <= heat <= hi, "pass", lo <= heat <= hi and hi-lo <= 1e-6,
                  flush=True)


if __name__ == "__main__":
    for j in (1, 3):
        trial(j)
