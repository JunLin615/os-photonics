"""Coherent readout tolerance on fixed synthetic counts. #7 comment 8226167525."""
import json
import numpy as np
from os_photonics.combiner import allowance
from os_photonics.port_counts import infer
from os_photonics.shell_pair import response
from vector_shell import FINE, N, R, material
from shell_focus import LIGHT
from spatial_counts import trials


def check(matrix, cap):
    v = np.array([1., 1j])/np.sqrt(2)
    w = np.array([1., -1j])/np.sqrt(2)
    result = allowance(scattering=matrix, analyzer=v, angle_rad=cap)
    phi = 2*np.pi*np.arange(1024)/1024
    p = v@matrix
    peak = 0.
    for t in np.linspace(0., cap, 65):
        rays = np.cos(t)*v+np.sin(t)*np.exp(1j*phi[:, None])*w
        q = rays@matrix
        difference = q[:, :, None].conj()*q[:, None, :]-np.outer(p.conj(), p)
        peak = max(peak, abs(np.linalg.eigvalsh(difference)).max())
    if not result["attained"]-1e-7 <= peak <= result["error"]+1e-12:
        raise ArithmeticError("independent cap sampling failed")
    return dict(error=result["error"], generic=result["generic"], sample=peak,
                attained=result["attained"])


def replay():
    beam = dict(**LIGHT, basis="radial", charge=1, focus_nm=[25, -12, 40], radial=12, azimuth=33)
    limits = {}
    for j in (1, 3):
        particle = dict(**FINE, radius_nm=R, core=N, shell_index=lambda p: material(p, .003, j))
        S = response(beam=beam, particle=particle, polar=18, azimuth=43)["S"]
        for degrees in (.001, .01, .1):
            limits[j, degrees] = check(S, np.deg2rad(degrees))
    cases = {(j, axis, scale, end): (case, temp, objective, power)
             for (j, axis, scale, model), end, case, temp, objective, power in trials()
             if model == "common"}
    for key, (case, temp, objective, power) in cases.items():
        j, axis, scale, end = key
        other = cases[j, axis, scale, 1-end][1]
        for degrees in (.001, .01, .1):
            cap = limits[j, degrees]
            for name in ("generic", "error"):
                signals = [case["signals"][k] for k in (0, 1, 3)]
                signals[-1] = dict(signals[-1], error=signals[-1]["error"]+cap[name])
                for label, t in (("same", temp), ("opposite", other)):
                    obs = dict(case["objective"], interval=[t-.002, t+.002])
                    request = dict(case, observations=[obs], objective=objective, signals=signals,
                                   drift=[case["drift"][k] for k in (0, 1, 3)], alpha=.05*5/6)
                    out = infer(**request)
                    row = dict(key=key, degrees=degrees, cap=cap, model=name, temperature=label,
                               request=request, result=out, heat_W=power)
                    if out["status"] == "bounded":
                        lo, hi = np.array(out["interval"])*beam["power_W"]
                        row.update(covered=bool(lo <= power <= hi), width_W=hi-lo,
                                   passed=bool(lo <= power <= hi and hi-lo <= 1e-9))
                    yield row


if __name__ == "__main__":
    for record in replay():
        print(json.dumps(record, allow_nan=False), flush=True)
