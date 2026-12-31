"""Synthetic finite-patch spectra against independent direct temporal integration."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import rcwa_patch


def unpack(data):
    a = np.array(data)
    return a[..., 0]+1j*a[..., 1]


patch = dict(source="synthetic", period_nm=120, periods=2, length_y_nm=80, pitch_nm=40,
             rays=[[.6, 0, -.8], [0, 0, 1]])
cases = [(600, 25, 35), (600, 0, 0), (611, 25, 35)]
responses = [rcwa_patch.solve(**patch, wavelength_nm=w, angle_deg=theta, azimuth_deg=phi,
                              layers=[dict(thickness_nm=40, shift_nm=40,
                                           segments=[[40, 1], [80, [1.4+(w-600)/1000, .03]]])])
             for w, theta, phi in cases]
beams = [dict(wavelength_nm=w, angle_deg=theta, azimuth_deg=phi, jones=[[.6, 0], [0, .8]],
              phase_rad=.72*i, irradiance_W_m2=(i+1)*1e6) for i, (w, theta, phi) in enumerate(cases)]
beams.append(dict(beams[0], group="independent"))
gate = dict(ray=patch["rays"][0], solid_angle_sr=.0002, distance_nm=300000,
            start_fs=999, duration_fs=19, analyzer=[[.48, 0], [0, .8], [.36, 0]])
detectors = [gate, dict(gate, start_fs=1035), {k: v for k, v in gate.items() if k != "analyzer"}]
job = dict(responses=responses, beams=beams, detectors=detectors)
a = rcwa_patch.expose(**job)
cli = subprocess.check_output([sys.executable, "-BI", "-m", "os_photonics.rcwa_patch"],
                              input=json.dumps(job).encode())
assert json.loads(cli) == a
nodes, weights = np.polynomial.legendre.leggauss(48)
for d, result in zip(detectors, a["results"]):
    assert result["complete"] and not result["unresolved_beams"]
    t = d["start_fs"] + .5*(nodes+1)*d["duration_fs"]
    for level in ("coarse", "fine"):
        fields = []
        for b, r in zip(beams, [*responses, responses[0]]):
            f = unpack(r[level]["amplitude_nm"][0]) @ unpack(b["jones"])
            phase = b["phase_rad"]+2*np.pi*(d["distance_nm"]-299.792458*t)/b["wavelength_nm"]
            fields.append(np.sqrt(b["irradiance_W_m2"])*np.exp(1j*phase[:, None])*f)

        def energy(field):
            if "analyzer" in d:
                intensity = abs(field @ unpack(d["analyzer"]).conj())**2
            else:
                intensity = (abs(field)**2).sum(axis=1)
            return weights @ intensity * d["duration_fs"]*.5e-15 * d["solid_angle_sr"]*1e-18

        self_sum = sum(map(energy, fields))
        pair = energy(fields[0]+fields[1])-energy(fields[0])-energy(fields[1])
        total = energy(sum(fields[:3]))+energy(fields[3])
        q = result[level]
        np.testing.assert_allclose([q["self_J"], q["same_frequency_J"], q["beat_J"], q["energy_J"]],
                                   [self_sum, pair, total-pair-self_sum, total], rtol=2e-11, atol=0)
    print(d["start_fs"], q["same_frequency_J"], q["beat_J"], q["energy_J"])

# Missing light cannot be folded into the covered energy as zero.
extra = [dict(beams[0], wavelength_nm=632), dict(beams[0], angle_deg=11)]
partial = rcwa_patch.expose(responses=responses, beams=beams+extra,
                            detectors=[gate, dict(gate, ray=[0, 0, -1], analyzer=None)])["results"]
assert [x["reason"] for x in partial[0]["missing"]] == ["missing_wavelength", "missing_incidence"]
assert partial[0]["fine"]["covered_J"] == a["results"][0]["fine"]["energy_J"]
assert partial[0]["missing_irradiance_W_m2"] == 2e6
assert partial[1]["missing_irradiance_W_m2"] == 9e6 and partial[1]["fine"]["covered_J"] == 0
assert all(x["fine"]["energy_J"] is None and not x["complete"] for x in partial)
unresolved = rcwa_patch.expose(**dict(job, responses=[dict(responses[0], status="unresolved"),
                                                       *responses[1:]]))
assert unresolved["results"][0]["unresolved_beams"] == [0, 3]
for bad in (dict(responses=responses*2), dict(detectors=[dict(gate, analyzer=[[1, 0], [0, 0], [0, 0]])]),
            dict(responses=[responses[0], dict(responses[1], periods=3)]),
            dict(responses=[responses[0], dict(responses[1], layers=responses[2]["layers"])])):
    try:
        rcwa_patch.expose(**dict(job, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
