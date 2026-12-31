"""Synthetic axial pulses, moving-film work and cross-face heat conduction."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np

from os_photonics import space_spectrum as cam
from os_photonics.space_registration import thermal_network

check = np.testing.assert_allclose
dt = 500/(cam.C*1e6)
grid = dict(x_edges_nm=[-500., 500.], y_edges_nm=[-500., 500.])
nodes = [dict(face=i, state=dict(grid, temperature_K=[[[t]]]),
              layer_cell_J=[[[e]]], network=dict(capacity_J_K=[[[1.]]]))
         for i, t, e in [(2, 300., 3.), (5, 300., 0.)]]
net = thermal_network(nodes=nodes, cross_links=[[2, 0, 5, 0, 1.]], pitch_nm=1000.,
                      duration_s=1.)
check(net["cross_link_J"], [1.])
check([n["stored_change_J"] for n in net["thermal"]], [2., 1.])
check([n["residual_J"] for n in net["thermal"]], 0., atol=1e-14)

drive = np.array([[[[1e-6, 0.]]]])
face = dict(z_nm=2000., radius_nm=3000., center_xy_nm=[0., 0.], slope_xy=[0., 0.],
            thickness_nm=[100.], table=[dict(wavelength_nm=600., nk=[[1.5, 0.]],
                                              delay_sp_s=[0., 0.])])
line = dict(wavelength_nm=600., drive_sqrt_J=cam._pairs(drive), responsivity_A_W=.5)
pixel = dict(analyzer_xy=cam._pairs(np.array([[[1., 0.]]])),
             pitch_xy_nm=[1000.]*2, width_xy_nm=[1000.]*2, center_xy_nm=[0., 0.])
beta = 1e-6
v = beta*cam.C*1e-3
job = dict(lines=[line], faces=[face], sensor_z_nm=4000., dt_s=dt, pitch_nm=1000.,
           steps=12, pixel=pixel, crop_limit_J=0., flight_limit_J=0., moving=True,
           events=[dict(stop_tick=2, velocity_m_s=[v]), dict(stop_tick=12, velocity_m_s=[v])])
out = cam.solve(**job)
assert out["status"] == "solved", out["flags"]
assert json.loads(subprocess.check_output([sys.executable, "-BI", "-m", "os_photonics.space_spectrum"],
                                         input=json.dumps(job).encode())) == out
r = out["lines"][0]
# Quarter wave reflectance and work v*impulse, independent of residual.
R = ((1.5**2-1)/(1.5**2+1))**2
check(r["escape_J"], R*1e-12*(1-beta)/(1+beta))
check(r["sensor_J"], (1-R)*1e-12)
check(r["mechanical_J"], 2*R*1e-12*beta/(1+beta))
check(r["events"][1]["faces"][0]["impulse_N_s"]*v, r["mechanical_J"])
check(r["residual_J"], 0., atol=1e-27)
check(r["events"][0]["storage"]["gap_queue_J"], 1e-12)
hit = r["segments"][0]["intercepts"][0]
check(hit["flight_ticks"], [4/(1-beta)])
assert hit["tick"] == 5
print("intercept ticks, work J", hit["flight_ticks"], r["mechanical_J"])

# At tick 3 a prescribed axial step overtakes the light packet.
shift = dict(grid, sag_nm=[[-550.]])
cut = dict(job, events=[dict(stop_tick=3), dict(stop_tick=12, states=[shift])])
r = cam.solve(**cut)["lines"][0]
hit = r["segments"][0]["intercepts"][0]
assert hit["state_jump"] and hit["tick"] == 3
check(r["events"][1]["initial_flight_J"], 1e-12)
check(r["sensor_tick_J"], np.eye(12)[9]*1e-12*(1-R))
check(r["residual_J"], 0., atol=1e-27)
# A discontinuity collapsing two samples must not overwrite an earlier arrival.
collision = deepcopy(cut)
collision["events"][1]["states"][0]["sag_nm"] = [[-1100.]]
collision["lines"][0]["drive_sqrt_J"] *= 2
out = cam.solve(**collision)
assert "unresolved_order_collision" in out["flags"] and "readout" not in out
check(out["lines"][0]["collision_J"], 1e-12)

# Finite differences for a sampled affine sag on the projected optical cells.
sloped = deepcopy(job)
sloped["lines"][0]["drive_sqrt_J"] = cam._pairs(np.tile(drive, (1, 1, 3, 1)))
sloped["faces"][0]["state"] = dict(x_edges_nm=[-1500., -500., 500., 1500.],
                                    y_edges_nm=[-500., 500.], sag_nm=[[-10., 0., 10.]])
ops = cam.solve(**sloped)["lines"][0]["faces"][0]
check(ops["normal_xyz"][0][1], np.array([-.01, 0., 1.])/np.hypot(1., .01))
# Direct quarter-wave formula generalized to tangential p at oblique incidence.
sine = .01/np.hypot(1., .01)
kz = np.sqrt(1.5**2-sine**2)
a, b = 1/np.sqrt(1-sine**2), 1.5**2/kz
f = (a-b)/(a+b)
phase = np.exp(2j*np.pi*kz/6)
check(complex(*ops["S_sp"][0][1][1][0][0]), f*(1-phase**2)/(1-(f*phase)**2))

# Lossless windows, different initial temperatures, hG=C. The difference
# decays by a factor of three on each step with backward Euler.
faces = [dict(deepcopy(face), z_nm=z, state=dict(grid, temperature_K=[[[t]]]),
              network=dict(capacity_J_K=[[[1e-14]]])) for z,t in [(1200.,303.),(2600.,300.)]]
for item in faces:
    row = item["table"][0]
    row["thermal"] = dict(temperature_K=[290.,310.], nk=[row.pop("nk")]*2)
both = dict(job, faces=faces, cross_links=[[0,0,1,0,1e-14/(6*dt)]],
            flight_limit_J=1e-12, events=[dict(stop_tick=6),dict(stop_tick=12)])
out = cam.solve(**both)
assert out["status"] == "solved", out["flags"]
for i, event in enumerate(out["events"]):
    check(event["cross_link_J"], [1e-14/3**i])
    check([entry["residual_J"] for entry in event["thermal"]], 0., atol=1e-27)
print("contact J", [e["cross_link_J"] for e in out["events"]])
# A fractional crossing before the prescribed cut cannot be assigned to
# either state with confidence at this clock resolution.
early = deepcopy(cut)
early["faces"][0]["z_nm"] = 1450.
early["events"][1]["states"][0]["sag_nm"] = [[550.]]
out = cam.solve(**early)
assert "unresolved_state_crossing" in out["flags"] and "readout" not in out
