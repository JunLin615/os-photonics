"""Independent axial intersections and Airy balances on the installed event clock."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from os_photonics import space_spectrum as cam

check = np.testing.assert_allclose
dt = 500/299792458e9
wave = 600.
pitch = 1000.
energy = 1e-12
speed = 299792458.
beta = 1e-6
pixel = dict(center_xy_nm=[0., 0.], pitch_xy_nm=[pitch]*2, width_xy_nm=[pitch]*2,
             analyzer_xy=[[[[1., 0.], [0., 0.]]]])
face = dict(z_nm=1125., center_xy_nm=[0., 0.], slope_xy=[.02, 0.],
            thickness_nm=[100.], radius_nm=5000.,
            table=[dict(wavelength_nm=wave, nk=[[1.5, 0.]], delay_sp_s=[.4*dt]*2)])
line = dict(wavelength_nm=wave, launch_ticks=[.125], responsivity_A_W=.5,
            drive_sqrt_J=[[[[[1e-6, 0.], [0., 0.]]]*3]])
job = dict(lines=[line], faces=[face], sensor_z_nm=2560., pixel=pixel,
           pitch_nm=pitch, dt_s=dt, steps=9, crop_limit_J=0., flight_limit_J=0.,
           fields=True, local=True, moving=True,
           events=[dict(stop_tick=t, velocity_m_s=[speed*beta]) for t in (1.1, 2.49, 2.7, 9)])
out = cam.solve(**job)
assert out["status"] == "solved", out["flags"]
assert json.loads(subprocess.check_output(
    [sys.executable, "-BI", "-m", "os_photonics.space_spectrum"],
    input=json.dumps(job).encode())) == out
r = out["lines"][0]
hits = r["segments"][0]["intercepts"]
expected = (.125+(1125.+.02*np.array([-1000., 0., 1000.]))/500)/(1-beta)
check([h["tick"] for h in hits], expected, rtol=1e-13)
check([h["target_nm"] for h in hits], (expected-.125)*500)
check([a["tick"] for a in r["arrivals"]], .125+2560/500+.4*(1-beta))
check(r["events"][1]["storage"]["film_queue_J"], 3*energy*(1-beta))
print("tilted intercepts, arrival", expected, r["arrivals"][0]["tick"])


def airy(n, slope=0.):
    sin2 = slope**2/(1+slope**2)
    k = np.sqrt(n*n-sin2)
    ratio = n*n/k*np.sqrt(1-sin2)
    rho = (1-ratio)/(1+ratio)
    phase = np.exp(2j*np.pi*k/6)
    denom = 1-(rho*phase)**2
    return rho*(1-phase**2)/denom, phase*(1-rho*rho)/denom


b, t = airy(1.5, .02)
check(r["escape_J"], 3*energy*abs(b)**2*(1-beta)/(1+beta))
check(r["mechanical_J"], 3*energy*abs(b)**2*2*beta/(1+beta), rtol=1e-10)
check(r["sensor_J"], 3*energy*abs(t)**2)
check(complex(*r["arrivals"][0]["xy_sqrt_J"][0]),
      1e-6*t*np.exp(2j*np.pi*(2560-.4*500*beta)/wave), rtol=1e-11)
check([e["residual_J"] for e in r["events"]], 0., atol=1e-26)

# Non-affine imposed sag. Different local slopes alter transmittance,
# while a fixed sensor has the same ballistic transit for all columns.
bow = deepcopy(job)
bow["faces"][0].update(state=dict(x_edges_nm=[-1500., -500., 500., 1500.],
                                 y_edges_nm=[-500., 500.], sag_nm=[[10., 0., 10.]]))
bow["events"] = [dict(stop_tick=9)]
r = cam.solve(**bow)["lines"][0]
check([h["tick"] for h in r["segments"][0]["intercepts"]], [2.355, 2.375, 2.435])
check(r["sensor_J"], energy*sum(abs(airy(1.5, a)[1])**2 for a in (.01, .02, .03)))

# Two packets launch in the same tick. The first deposits heat at 2.575,
# the second reaches the thermally displaced film after the 2.65 cut.
hot = deepcopy(job)
hot["lines"][0].update(launch_ticks=[.125, .625],
                        drive_sqrt_J=[[[[[1e-6, 0.], [0., 0.]]]]]*2)
hot["faces"][0].update(slope_xy=[0., 0.],
    state=dict(x_edges_nm=[-500., 500.], y_edges_nm=[-500., 500.], temperature_K=[[[300.]]]),
    network=dict(capacity_J_K=[[[1e-13]]], sag_nm_K=[[[2.]]]),
    table=[dict(wavelength_nm=wave, delay_sp_s=[.4*dt]*2,
                thermal=dict(temperature_K=[300., 320.],
                             nk=[[[1.5, .1]], [[1.7, .2]]]))])
hot.update(events=[dict(stop_tick=t) for t in (2.65, 3.1, 9)],
           heat_windows_s=[[0., 2.65*dt], [2.65*dt, 9*dt]])
hot["pixel"]["windows_s"] = [[[[5.6*dt, 5.7*dt]]], [[[6.1*dt, 6.2*dt]]]]
out = cam.solve(**hot)
assert out["status"] == "solved", out["flags"]
r = out["lines"][0]
b, t = airy(1.5+.1j)
dT = 10*(1-abs(b)**2-abs(t)**2)
bh, th = airy(1.5+.1j+(.01+.005j)*dT)
check(out["events"][0]["thermal"][0]["state"]["temperature_K"], 300+dT)
check([h["tick"] for h in r["segments"][0]["intercepts"]], [2.375, 2.875+2*dT/500])
times = [a["tick"] for a in r["arrivals"]]
# Both packets are inside the film at their respective thermal updates.
dTh = 10*(1-abs(bh)**2-abs(th)**2)
check(times, [5.645-2*dT/500, 6.145-2*dTh/500])
check([w["layer_cell_J"][0][0][0] for w in r["faces"][0]["heat_windows"]],
      energy*np.array([dT/10, 1-abs(bh)**2-abs(th)**2]))
check(np.ravel(out["readout"]["frame_photo_C"]), .5*energy*np.abs([t, th])**2)
check(r["events"][0]["storage"]["gap_queue_J"], energy)
check(r["events"][0]["storage"]["film_queue_J"], energy*(1-dT/10))
check([e["residual_J"] for e in r["events"]], 0., atol=1e-26)
print("thermal pulse pair", 300+dT, times, out["readout"]["frame_photo_C"])

# A jump trapping a travelling packet cannot certify a reading.
bad = deepcopy(bow)
bad["events"] = [dict(stop_tick=2.35), dict(stop_tick=9, states=[
    dict(bow["faces"][0]["state"], sag_nm=[[-200.]*3])])]
out = cam.solve(**bad)
assert "unresolved_state_crossing" in out["flags"] and "readout" not in out

# At the first face a delayed input coincides with a cavity return.
# Independently add direct and first-roundtrip fields at the sensor.
pair = deepcopy(job)
pair["lines"][0].update(launch_ticks=[.125, 1.125],
                        drive_sqrt_J=[[[[[1e-6, 0.], [0., 0.]]]]]*2)
pair["faces"] = [dict(face, z_nm=z, slope_xy=[0., 0.],
                      table=[dict(face["table"][0], delay_sp_s=[0., 0.])])
                 for z in (500., 750.)]
pair.update(sensor_z_nm=1000., steps=4, flight_limit_J=energy,
            events=[dict(stop_tick=t) for t in (1.75, 2.125, 4)])
out = cam.solve(**pair)
assert out["status"] == "solved", out["flags"]
r = out["lines"][0]
b, t = airy(1.5)
u = 1e-6*t*t*np.exp(2j*np.pi*1000/wave)
check([complex(*a["xy_sqrt_J"][0]) for a in r["arrivals"]],
      [u, u*(1+b*b*np.exp(2j*np.pi*500/wave))], rtol=1e-11)
check([e["residual_J"] for e in r["events"]], 0., atol=1e-26)
assert r["events"][1]["sensor_J"] == 0.
assert r["reverse_segments"][1]["intercepts"][0]["tick"] == 2.125
assert cam.solve(**cam.local_example())["status"] == "solved"

# Decimal flight times split a nominal coincidence by one ulp on binary64.
# Preserve the raw diagnostic. Do not publish a resolved detector charge.
for f, z in zip(pair["faces"], (1000., 2010.)):
    f["z_nm"] = z
pair["lines"][0]["launch_ticks"] = [0., 4.04]
pair.update(sensor_z_nm=3010., steps=11, events=[dict(stop_tick=11)])
out = cam.solve(**pair)
assert "unresolved_coincidence" in out["flags"] and "readout" not in out
