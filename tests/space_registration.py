"""Synthetic asynchronous pixels, thermal Airy slab and exact area moments."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from os_photonics import space_spectrum as cam
from os_photonics.space_registration import map_heat

check = np.testing.assert_allclose
# Four rectangular optical cells, left half of first column lost. A receiver
# extends beyond the optical window. Keep its true first moment.
m = map_heat(layer_cell_J=[[[2, 4], [0, 0]]], pitch_nm=2, duration_s=2,
             x_edges_nm=[-1, 1, 3], y_edges_nm=[-2, 2])
check(m["layer_cell_J"], [[[3, 2]]])
check(m["layer_cell_W_m2"], np.array([[[1.5, 1]]])/8e-18)
check(m["layer_clipped_J"], [1])
check(m["source_coverage"], [[.5, 1]]*2)
check(m["target_coverage"], [[1, .5]])
check(m["source_centroid_xy_nm"], [[1/3, -1]])
check(m["retained_centroid_xy_nm"], [[.7, -1]])
check(m["cell_center_centroid_xy_nm"], [[.8, 0]])

dt = 500/(cam.C*1e6)
pulse = np.zeros((1, 1, 2, 2), complex)
pulse[:] = [1, 0]
grid = dict(x_edges_nm=[-1000., -500., 1000.], y_edges_nm=[-500., 500.])
state = dict(grid, temperature_K=[[[280., 320.]]], sag_nm=[[0., 4.]])
# x averages are 300 K, 320 K. Sensor at 6 ticks for uniform transmission.
def example():
    row = dict(wavelength_nm=600., thermal=dict(temperature_K=[280., 320.],
               nk=[[[1.5, .04]], [[1.7, .08]]]), delay_sp_s=[2*dt]*2)
    face = dict(z_nm=1000., slope_xy=[0., 0.], center_xy_nm=[0., 0.],
                radius_nm=4000., thickness_nm=[125.], table=[row],
                heat_grid=grid, state=state)
    line = dict(wavelength_nm=600., drive_sqrt_J=cam._pairs(pulse), responsivity_A_W=.5)
    pixel = dict(analyzer_xy=cam._pairs(np.array([[[1., 0.], [1., 0.]]])),
                 pitch_xy_nm=[1000., 1000.], width_xy_nm=[1000., 1000.], center_xy_nm=[0., 0.],
                 windows_s=(dt*np.array([[[[6, 6.5], [6.75, 8]]],
                                         [[[0, 6], [0, 6]]]])).tolist())
    return deepcopy(dict(lines=[line], faces=[face], pixel=pixel, pitch_nm=1000.,
                         dt_s=dt, steps=12, sensor_z_nm=2000., crop_limit_J=0.,
                         flight_limit_J=1e-5, heat_windows_s=[[0., 3.25*dt], [3.25*dt, 12*dt]]))


def airy(n):
    r0 = (1-n)/(1+n)
    u = np.exp(2j*np.pi*n*125/600)
    t = (1-r0*r0)*u/(1-(r0*u)**2)
    r = r0*(1-u*u)/(1-(r0*u)**2)
    return 1-abs(r)**2-abs(t)**2, abs(t)**2


job = example()
job["faces"][0]["state"]["temperature_K"] = [[[300., 300.]]]
out = cam.solve(**job)
assert out["status"] == "solved", out["flags"]
a, t = airy(1.6+.06j)
check(out["readout"]["photo_C"], [[.5*t]*2])
check(out["readout"]["frame_photo_C"], [[[.25*t, .125*t]], [[0., 0.]]], atol=1e-15)
info = out["lines"][0]["faces"][0]
check(info["layer_cell_J"], [[[a, a]]])
check(info["state"]["sag_nm"], [[2., 4.]])
check(info["heat"]["layer_cell_J"], [[[.5*a, 1.5*a]]])
check(info["heat"]["retained_centroid_xy_nm"], [[0., 0.]], atol=1e-11)
check(info["heat_windows"][0]["heat"]["layer_J"], [.5*a])
check(info["heat_windows"][1]["heat"]["layer_J"], [1.5*a])
print("Airy A,T", a, t, out["readout"]["frame_photo_C"])
assert json.loads(subprocess.check_output(
    [sys.executable, "-BI", "-m", "os_photonics.space_spectrum"],
    input=json.dumps(job).encode())) == out

hot = example()
hot.update(steps=500, flight_limit_J=1e-10)
del hot["faces"][0]["table"][0]["delay_sp_s"]
out = cam.solve(**hot)
assert out["status"] == "solved", out["flags"]
info = out["lines"][0]["faces"][0]
b = airy(1.7+.08j)[0]
check(info["layer_cell_J"], [[[a, b]]])
check(info["state"]["temperature_K"], [[[300., 320.]]])
check(info["heat"]["retained_centroid_xy_nm"], [[500*(b-a)/(a+b), 0.]])
assert abs(out["lines"][0]["residual_J"]) < 1e-13
print("temperature gradient A, centroid", info["layer_cell_J"], info["heat"]["retained_centroid_xy_nm"])

# Sag changes reflected phase. At two-film spacing the first echo interferes
# with the long direct pulse. A uniform quarter wave reverses that echo.
job = example()
job["steps"] = 200
job["lines"][0]["drive_sqrt_J"] = cam._pairs(np.repeat(pulse, 30, axis=0))
job["sensor_z_nm"] = 3000.
job["faces"][0]["state"] = dict(grid, sag_nm=[[0., 0.]])
job["faces"][0]["table"] = [dict(wavelength_nm=600., nk=[[1.6, .06]], delay_sp_s=[0., 0.])]
job["faces"].append(deepcopy(job["faces"][0]))
job["faces"][1]["z_nm"] = 2000.
flat = cam.solve(**job)
job["faces"][1]["state"]["sag_nm"] = [[150., 150.]]
bowed = cam.solve(**job)
assert flat["status"] == bowed["status"] == "solved"
assert abs(flat["lines"][0]["sensor_J"]-bowed["lines"][0]["sensor_J"]) > .1

job = example()
job["faces"][0]["heat_grid"]["x_edges_nm"] = [0., 1000.]
bad = cam.solve(**job)
assert bad["flags"] == ["unresolved_heat_window"] and "readout" not in bad
check(bad["lines"][0]["faces"][0]["heat"]["layer_clipped_J"], [a])
job = example()
job["faces"][0]["state"]["x_edges_nm"][0] = -750.
bad = cam.solve(**job)
assert bad["flags"] == ["unresolved_state_window"] and "readout" not in bad
check(bad["lines"][0]["uncovered_faces"][0]["coverage"], [[.75, 1]])
job = example()
job["faces"][0]["state"]["temperature_K"][0][0][1] = 321.
try:
    cam.solve(**job)
    raise AssertionError("thermal extrapolation")
except ValueError as exc:
    assert "outside" in str(exc)
