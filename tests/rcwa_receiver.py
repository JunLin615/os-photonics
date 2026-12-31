"""Independent finite-aperture controls for synthetic conical gratings."""
import json
import subprocess
import sys

import numpy as np

from os_photonics import rcwa, rcwa_receiver


def close(a, b):
    np.testing.assert_allclose(a, b, atol=1e-38, rtol=3e-11)


def unpack(p):
    a = np.array(p)
    return a[..., 0] + 1j*a[..., 1]


case = dict(source="synthetic", period_nm=690, harmonics=[2, 4], tolerance=1e-6,
            layers=[dict(thickness_nm=80, segments=[[213, 1.1], [477, [2.1, .06]]]),
                    dict(thickness_nm=49, segments=[[333, 1.6], [357, 1]])],
            substrate_n=1.22, azimuth_deg=35)
responses = [rcwa.conical(**case, angle_deg=a, wavelength_nm=w)
             for a, w in [(15, 600), (-21, 600), (17, 605)]]
v = [[.6, 0], [0, .8]]
beams = [dict(response=i, normal_W_m2=1000*(i+1), phase_rad=p, jones=v)
         for i, p in enumerate((0, .72, -.83))]
gate = dict(side="T", center_nm=[31, -48], size_nm=[325, 240], distance_nm=300,
            start_fs=1.5, duration_fs=18, analyzer=[[.8, 0], [0, -.6]])
windows = [gate, dict(gate, orders=[0]), dict(gate, side="R")]
args = dict(responses=responses, beams=beams, windows=windows)
report = rcwa_receiver.expose(**args)
cli = subprocess.check_output([sys.executable, "-BI", "-m", "os_photonics.rcwa_receiver"],
                              input=json.dumps(args).encode())
assert json.loads(cli) == report
assert report["response_status"] == ["unresolved"]*3

# Independently synthesize fields with a common reference frequency and integrate
# Poynting flux by tensor-product Gaussian quadrature over x, y and t.
nodes, weights = np.polynomial.legendre.leggauss(18)
grid = np.stack(np.meshgrid(nodes, nodes, nodes, indexing="ij"), axis=-1)
x, y, t = np.moveaxis(grid*[162.5, 120, 9]+[31, -48, 10.5], -1, 0)
for result in report["results"]:
    window = result["window"]
    side = window["side"]
    sign = 1 if side == "T" else -1
    n = 1.22 if side == "T" else 1
    E = np.zeros(grid.shape, complex)
    H = np.zeros_like(E)
    axis = unpack(gate["analyzer"])
    for beam, r in zip(beams, responses):
        for order in r["fine"]["orders"]:
            if order["side"] != side or order["m"] not in window.get("orders", range(-4, 5)):
                continue
            u = np.array(order["direction"])
            amp = np.vdot(axis, unpack(order["jones"]) @ unpack(v))
            unit = axis[0]*np.array(order["p"])+axis[1]*np.array(order["s"])
            w = r["wavelength_nm"]
            cycles = n*(u[0]*x + u[1]*y + u[2]*sign*300)/w - 299.792458*t*(1/w-1/600)
            f = np.exp(1j*(2*np.pi*cycles+beam["phase_rad"]))[..., None]*amp*unit
            f *= np.sqrt(beam["normal_W_m2"]/(n*abs(u[2])))
            E += f
            H += n*np.cross(u, f)
    flux = sign*np.cross(E, H.conj()).real[..., 2]
    energy = np.einsum("ijk,i,j,k", flux, weights, weights, weights)*325*240*18e-33/8
    close(result["fine"]["energy_J"], energy)
    print(side, window.get("orders"), energy, result["fine"]["interference_J"], result["change_J"])

# One full period removes inter-order interference for each beam.
cells = [dict(gate, size_nm=[690, 240], side=s, analyzer=None) for s in "IRT"]
separate = rcwa_receiver.expose(responses=responses, windows=cells,
                                beams=[dict(b, group=str(i)) for i, b in enumerate(beams)])
for item in separate["results"]:
    side = item["window"]["side"]
    z = unpack(v)
    fraction = [1 if side == "I" else np.vdot(z, unpack(r["fine"][side]) @ z).real
                for r in responses]
    close(item["fine"]["energy_J"], sum(f*b["normal_W_m2"] for f, b in zip(fraction, beams))
          * 690*240*18e-33)
# Equal opposite-phase copies cancel across the entire aperture.
dark = rcwa_receiver.expose(responses=responses, windows=windows,
                            beams=[beams[0], dict(beams[0], phase_rad=float(np.pi))])
assert all(abs(item["fine"]["energy_J"]) < 1e-13*item["fine"]["self_J"]
           for item in dark["results"])
for bad in (dict(windows=[dict(gate, distance_nm=-1)]),
            dict(beams=[dict(beams[0], response=-1)]),
            dict(responses=[responses[0], dict(responses[1], substrate_n=1.3)])):
    try:
        rcwa_receiver.expose(**dict(args, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
