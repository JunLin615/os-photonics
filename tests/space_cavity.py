"""Synthetic clocked ghosts, plate motion, independent work and truncation."""
import json
import numpy as np
from os_photonics import space_cavity as cam


job = cam.example()
original = json.dumps(job)
out = cam.solve(**job)
assert original == json.dumps(job)
assert out["status"] == "solved"
h = out["history"]
np.testing.assert_allclose(np.sum(out["readout"]["photo_C"]), .5*out["absorbed_J"])
assert abs(out["residual_J"]) < 1e-25
work = sum(x["bending_work_J"] for x in h)
loss = sum(x["damping_J"] for x in h)
np.testing.assert_allclose(work, h[-1]["mechanical_J"]+loss, rtol=1e-12)
heat = np.sum(h[-1]["excess_K"])*job["plate"]["cell_J_K"]
np.testing.assert_allclose(heat+sum(x["bath_J"] for x in h)+loss+h[-1]["mechanical_J"],
                           out["absorbed_J"], rtol=1e-12)
print(out["absorbed_J"], out["escape_J"], work, loss, out["residual_J"])

# The direct and first two ghost contributions at resonance are in phase
# for a negative real sensor coefficient. Change to an imaginary one to
# distinguish the signed electric return from intensity routing.
pulse = np.zeros((1, 3, 5, 2, 2))
pulse[..., 0, 0] = 1e-7
case = dict(job, plate=dict(job["plate"], curvature_per_m_K=0),
            reflection=[0., .4], drive_sqrt_J=pulse)
r = cam.solve(**case)
a = np.asarray([x["arrival_sqrt_J"] for x in r["history"]])@[1, 1j]
np.testing.assert_allclose(a[3, :, :, 0], .96e-7, atol=1e-16)
np.testing.assert_allclose(a[5, :, :, 0], .96e-7*(.04-.2*.4j), atol=1e-16)
assert not a[:3].any()
late = cam.solve(**dict(case, steps=2))
assert late["status"] == "not_caught_by_end" and "readout" not in late
np.testing.assert_allclose(late["flight_J"], .96*15e-14)
off = cam.solve(**dict(case, dt_s=1.1*case["dt_s"]))
assert off["status"] == "unresolved_delay" and "readout" not in off
print(a[3, 1, 2, 0], a[5, 1, 2, 0], late["flight_J"], off["segments"][0])

# Independent free plate frequency, compare analytic displacement under refinement.
p = dict(job["plate"], damping_per_s=0., modes_xy=[1, 1])
omega = np.sqrt(p["rigidity_N_m"]/p["kg_m2"])*np.pi**2*((5*750e-9)**-2+(3*750e-9)**-2)
errors = []
for count in (10, 20, 40):
    q, v = [1e-9], [0.]
    for _ in range(count):
        step = cam.advance(plate=p, dt_s=1/(count*omega), pitch_nm=750, q_m=q, v_m_s=v,
                           excess_K=np.zeros((3, 5)), absorbed_J=np.zeros((3, 5)))
        q, v = step["q_m"], step["v_m_s"]
    errors.append(abs(q[0]/1e-9-np.cos(1)))
print(errors)
assert all(3.9 < u/v < 4.1 for u, v in zip(errors, errors[1:]))

# Exercise the guard by deliberately corrupting the passive kernel.
from unittest.mock import patch
native = cam.paths._scatter
def faulty(*args):
    d, frame, j, material = native(*args)
    return d, frame, j*1.01, material
with patch.object(cam.paths, "_scatter", faulty):
    bad = cam.solve(**dict(case, steps=2))
    assert bad["status"] == "unresolved_gain" and "readout" not in bad
    print("injected gain", -bad["residual_J"])
