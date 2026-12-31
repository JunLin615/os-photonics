"""Synthetic finite array. Check both physical width and grid pitch independently."""
import json
import subprocess
import sys

import numpy as np

from os_photonics import open3d, rcwa, rcwa_patch, solve


def unpack(x):
    a = np.array(x)
    return a[..., 0]+1j*a[..., 1]


def pairs(x):
    return np.stack((x.real, x.imag), axis=-1).tolist()


base = dict(source="synthetic", wavelength_nm=600, period_nm=120,
            layers=[dict(thickness_nm=40, segments=[[40, 1], [80, [1.4, .03]]])],
            angle_deg=25, azimuth_deg=35)
periodic = rcwa.conical(**base, harmonics=[1, 2], tolerance=1e-6)
case = dict(base, periods=2, length_y_nm=80, pitch_nm=40)
a = rcwa_patch.solve(**case)
assert periodic["layers"] == a["layers"]
cli = subprocess.check_output([sys.executable, "-BI", "-m", "os_photonics.rcwa_patch"],
                              input=json.dumps(case).encode())
assert json.loads(cli) == json.loads(json.dumps(a))
assert a["status"] == "within_tolerance" and not a["grid_refinement_verified"]
assert rcwa_patch.solve(**case, rtol=1e-12)["status"] == "unresolved"
v = np.array([.6, .8j])
tilted = dict(case, layers=[dict(base["layers"][0], shift_nm=40),
                            dict(thickness_nm=40, segments=[[80, 1.3], [40, [1.6, .04]]],
                                 shift_nm=-40)], rays=[[.6, 0, -.8], [0, 1, 0]])
m = rcwa_patch.solve(**tilted)
assert [x[2] for x in m["period_layer_segment"][::2]] == [1, 0, 1]*2+[0, 1, 0]*2
model = dict(source="test", cells=m["cells"], direction=m["direction"], wavelength_nm=600,
             pitch_nm=40, polarization=pairs(v @ m["basis_ps"]), rays=m["rays"])
single = open3d.solve(**model)
for run in ("coarse", "fine"):
    b = m[run]
    for key in ("scattering_nm2", "extinction_nm2", "absorption_nm2", "cell_absorption_nm2"):
        np.testing.assert_allclose(v.conj() @ unpack(b[key]) @ v, single[run][key], atol=1e-11)
    for bins in (unpack(b["period_absorption_nm2"]), np.concatenate(
            [unpack(row) for row in b["segment_absorption_nm2"]])):
        np.testing.assert_allclose(bins.sum(axis=0), unpack(b["absorption_nm2"]), atol=1e-11)
        assert np.linalg.eigvalsh(bins).min() >= -1e-10
    f = unpack(b["amplitude_nm"]) @ v
    np.testing.assert_allclose((abs(f)**2).sum(axis=1), single[run]["differential_nm2_sr"])
    np.testing.assert_allclose((f*m["rays"]).sum(axis=1), 0, atol=1e-13)
fast = rcwa_patch.solve(**tilted, backend="fft")
for key in ("scattering_nm2", "absorption_nm2", "amplitude_nm"):
    np.testing.assert_allclose(unpack(fast["fine"][key]),
                               unpack(m["fine"][key]), atol=1e-7)
assert rcwa_patch.solve(**tilted, backend="fft", max_iterations=1)["status"] == "unresolved"

# Analytic phase for translating a single finite stripe by one grid step.
# Keep both x margins in vacuum, so that no material wraps around the cut.
bar = dict(base["layers"][0], segments=[[40, [1.4, .03]], [80, 1]])
obj = dict(tilted, periods=1)
left, right = [rcwa_patch.solve(**dict(obj, layers=[dict(bar, shift_nm=x)]))
               for x in (0, 40)]
qx = 2*np.arcsin(np.pi*40/600*np.array(obj["rays"])[:, 0])
phase = np.exp(1j*(left["phase_step_rad"][0]-qx))
np.testing.assert_allclose(unpack(right["fine"]["amplitude_nm"]),
                           unpack(left["fine"]["amplitude_nm"])*phase[:, None, None], atol=1e-12)

# Independent constant-cube Galerkin fields and outgoing continuum radiation.
# Build just the bars from their physical intervals [-20,60] + 120*j.
k = 2*np.pi/600
for periods in (1, 2):
    last = None
    for h in (40, 20):
        patch = rcwa_patch.solve(**dict(case, periods=periods, pitch_nm=h), nodes=40, backend="fft")
        assert patch["status"] == "within_tolerance"
        cells = [dict(ijk=[i, j, l], n=[1.4, .03])
                 for r in range(1-periods, 1) for i in range(120*r//h, (120*r+80)//h)
                 for j in range(80//h) for l in range(40//h)]
        ref = solve(dict(task="cubewave", wavelength_nm=600, pitch_nm=h, cells=cells,
                         origin_nm=[-20+h/2, -40+h/2, h/2], direction=patch["direction"],
                         polarization=pairs(v @ patch["basis_ps"])))["result"]
        assert ref["status"] == "computed"
        u = np.array(patch["rays"])
        point = np.array([c["center_nm"] for c in ref["moments"]])
        moment = unpack([c["moment_nm3"] for c in ref["moments"]])
        a0 = np.exp(-1j*k*(u @ point.T)) @ moment
        f0 = (a0-u*(u*a0).sum(axis=1)[:, None]) * (k*k*np.sinc(k*h/(2*np.pi)))
        f = unpack(patch["fine"]["amplitude_nm"]) @ v
        keys = ("scattering_nm2", "absorption_nm2")
        power = np.array([(v.conj() @ unpack(patch["fine"][key]) @ v).real for key in keys])
        ref_power = np.array([ref[key] for key in keys])
        err = np.r_[abs(power/ref_power-1), np.linalg.norm(f-f0)/np.linalg.norm(f0)]
        print(periods, h, power, ref_power, err)
        if last is not None:
            assert (err < last).all()
        last = err

for bad in (dict(periods=False), dict(length_y_nm=81), dict(angle_deg=90),
            dict(layers=[dict(base["layers"][0], shift_nm=1)]),
            dict(layers=[dict(thickness_nm=40, segments=[[120, [1, -.03]]])])):
    try:
        rcwa_patch.solve(**dict(case, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
