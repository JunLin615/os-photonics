"""Synthetic event camera, independent Airy pulses and thermal balances."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np

from os_photonics import space_spectrum as cam
from os_photonics.space_registration import thermal_step

check = np.testing.assert_allclose

# Two unit capacities, one unit link, one second. Solve 2a-b=3, 2b-a=0.
state = dict(x_edges_nm=[-1., 0., 1.], y_edges_nm=[-.5, .5],
             temperature_K=[[[300., 300.]]])
step = thermal_step(state=state, layer_cell_J=[[[3., 0.]]], pitch_nm=1.,
                    duration_s=1., capacity_J_K=[[[1., 1.]]], links=[[0, 1, 1.]])
check(step["state"]["temperature_K"], [[[302., 301.]]])
check(step["stored_change_J"], 3.)
check(step["residual_J"], 0., atol=1e-15)


def airy(wave, temperature):
    n = 1.5+.05j+(.01+.001j)*(temperature-300)
    r = (1-n)/(1+n)
    p = np.exp(2j*np.pi*n*125/wave)
    t = (1-r*r)*p/(1-(r*p)**2)
    b = r*(1-p*p)/(1-(r*p)**2)
    return 1-abs(t)**2-abs(b)**2, abs(t)**2


# Two independent colors arrive on the same node twice, separated by 4 ticks.
dt = 500/(cam.C*1e6)
pulse = np.zeros((5, 1, 1, 2), complex)
pulse[[0, 4], 0, 0, 0] = 1e-6
waves = [600., 640.]
lines = [dict(wavelength_nm=w, drive_sqrt_J=cam._pairs(pulse),
              responsivity_A_W=.5) for w in waves]
grid = dict(x_edges_nm=[-500., 500.], y_edges_nm=[-500., 500.])
face = dict(z_nm=1000., center_xy_nm=[0., 0.], slope_xy=[0., 0.], radius_nm=800.,
            thickness_nm=[125.], state=dict(grid, temperature_K=[[[300.]]]),
            network=dict(capacity_J_K=[[[1e-13]]], sag_nm_K=[[[.5]]]),
            table=[dict(wavelength_nm=w, delay_sp_s=[0., 0.],
                        thermal=dict(temperature_K=[300., 320.],
                                     nk=[[[1.5, .05]], [[1.7, .07]]])) for w in waves])
pixel = dict(analyzer_xy=cam._pairs(np.array([[[1., 0.]]])),
             pitch_xy_nm=[1000.]*2, width_xy_nm=[1000.]*2, center_xy_nm=[0., 0.])
job = dict(lines=lines, faces=[face], sensor_z_nm=2000., dt_s=dt, pitch_nm=1000.,
           steps=12, pixel=pixel, crop_limit_J=0., flight_limit_J=1e-24,
           events=[dict(stop_tick=4), dict(stop_tick=12)], fields=True)
out = cam.solve(**job)
assert out["status"] == "solved", out["flags"]
temperature = 300+10*sum(airy(w, 300)[0] for w in waves)
hot = out["events"][0]["thermal"][0]["state"]
check(hot["temperature_K"], [[[temperature]]])
check(hot["sag_nm"], [[(temperature-300)/2]])
for w, line in zip(waves, out["lines"]):
    cold_t, hot_t = airy(w, 300)[1], airy(w, temperature)[1]
    check(line["sensor_tick_J"], 1e-12*(cold_t*np.eye(12)[4]+hot_t*np.eye(12)[8]),
          atol=1e-27)
    check(line["events"][1]["initial_flight_J"], cold_t*1e-12)
    check([e["residual_J"] for e in line["events"]], 0., atol=1e-26)
print("Airy second pulse K, charge C", temperature, out["readout"]["photo_C"])
assert json.loads(subprocess.check_output(
    [sys.executable, "-BI", "-m", "os_photonics.space_spectrum"],
    input=json.dumps(job).encode())) == out

# Force gaps, film integer queues and fractional filters all to span a cut.
fixed = cam.registered_example()
fixed.update(fields=True, steps=42, flight_limit_J=1e-11)
fixed["pixel"]["windows_s"] = [[[[0., 41e-15], [13e-15, 63e-15]]]]
fixed["heat_windows_s"] = [[0., 19e-15], [19e-15, 84e-15]]
for row in fixed["faces"][0]["table"]:
    row["delay_sp_s"] = [6e-15, 7e-15]
base = cam.solve(**fixed)
events = [dict(stop_tick=t) for t in (1, 6, 7, 10, 25, 42)]
cut = cam.solve(**fixed, events=events)
assert base["status"] == cut["status"] == "solved"
for key in ("photo_C", "frame_photo_C"):
    check(base["readout"][key], cut["readout"][key], atol=1e-27)
for a, b in zip(base["lines"], cut["lines"]):
    check(a["arrival_sqrt_J"], b["arrival_sqrt_J"], atol=0., rtol=0.)
    check(a["layer_tick_J"], b["layer_tick_J"], atol=0., rtol=0.)
    assert all(v > 0 for v in b["events"][2]["storage"].values())
    for x, y in zip(a["faces"][0]["heat_windows"], b["faces"][0]["heat_windows"]):
        check(x["heat"]["layer_cell_J"], y["heat"]["layer_cell_J"], atol=1e-27)
    print("tick 7 J", b["events"][2]["storage"])
clip = deepcopy(fixed)
clip["faces"][0]["heat_grid"]["x_edges_nm"][0] = -900.
partial = cam.solve(**clip, events=events)
assert partial["flags"] == ["unresolved_heat_window"] and "readout" not in partial
for line in partial["lines"]:
    heat = line["faces"][0]
    lost = heat["heat"]["layer_clipped_J"]
    assert sum(lost) > 0.
    check(lost, np.sum([x["heat"]["layer_clipped_J"] for x in heat["heat_windows"]], 0))

bad = deepcopy(fixed["faces"][0]["state"])
bad["x_edges_nm"][0] += 1.
partial = cam.solve(**fixed, events=[dict(stop_tick=10),
                                    dict(stop_tick=42, states=[bad, None])])
assert partial["flags"] == ["unresolved_state_window"] and "readout" not in partial
assert partial["lines"][0]["stopped_tick"] == 10

# With unit C, G and h the unforced excess above the bath halves.
cool = thermal_step(state=state, layer_cell_J=[[[0., 0.]]], pitch_nm=1.,
                    duration_s=1., capacity_J_K=[[[1., 1.]]], bath_K=280.,
                    bath_W_K=[[[1., 1.]]], sag_nm_K=[[[1., -1.]]])
check(cool["state"]["temperature_K"], [[[290., 290.]]])
check(cool["state"]["sag_nm"], [[-10., 10.]])
check(cool["to_bath_J"], 20.)
check(cool["residual_J"], 0., atol=1e-15)
# Prescribed state input and network updates may coexist on different faces.
dynamic = cam.event_example()
saved = deepcopy(dynamic)
live = cam.solve(**dynamic)
assert live["status"] == "solved" and dynamic == saved
for line in live["lines"]:
    check(line["events"][1]["faces"][1]["state"]["sag_nm"], 6.)
for event in live["events"]:
    check(event["thermal"][0]["residual_J"], 0., atol=1e-26)
