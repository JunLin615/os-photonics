"""Two native carriers at a hot film. Independent time integration of collected light."""
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot
from os_optics.contracts.materials import PowerSeriesMaterial
from os_photonics import space_paths as sp, space_comb, space_feedback


def cli(case, *args):
    return json.loads(subprocess.check_output(
        [sys.executable, "-BI", "-m", "os_photonics.space_comb", *args],
        input=json.dumps(case), text=True))


def channel(wave):
    source = b.laser("A", wavelength_nm=wave, position=(0, 0, 0))
    optic = b.window("P", material="G", position=(.03, 0, 0), thickness_mm=.012, clear_radius_mm=.1)
    sensor = b.observation_plane("D", position=(.06, 0, 0), normal=(1, 0, 0))
    law = PowerSeriesMaterial(material_id="G", valid_wavelength_nm=(400, 800),
                              coefficients=(1.44,), exponents=(-2,), absorption_coefficient_per_mm=0.)
    project = ProjectSnapshot(components=(source, optic), observations=(sensor,), materials=(law,))
    modes = sp._pairs(np.eye(2).reshape(2, 1, 1, 2))
    return dict(project=project.model_dump(mode="json", by_alias=True), source="A", observation="D",
                branches=sp.ghosts([["P", "front"], ["P", "back"]], 2)["rear"],
                pitch_nm=400, wavelength_nm=wave, launch=modes, collect=modes,
                routing=sp._pairs(np.vstack([.1*np.eye(2), .8*np.eye(2)])))


waves = (600, 603)
bench = cli(dict(channels=[channel(wave) for wave in waves]), "--bench")
job = space_feedback.example()
film = job["film"]
states = film["patches"]["left"]["states"]
states.append(dict(states[0], wavelength_nm=waves[1]))
film["transient"] = dict(capacity_J_m3K=[1e6], frames=[
    dict(steps=4, step_s=2e-13, power_scale=dict(left=1, right=1)),
    dict(steps=3, step_s=1e-13, power_scale=dict(left=.1, right=1))])
job["bench"] = bench
job["ports"][1] = dict(job["ports"][0], state=1, modes=[4, 5])
window = dict(analyzers=sp._pairs(np.array([[1, 0], [1j, 0]])))
job["windows"] = [dict(window, gate_s=g) for g in ([0, 3e-13], [0, 1e-12], [5e-13, 1e-12])]
result = cli(job)
assert result["status"] == "converged"
history = result["history"]
assert result["gates"][0]["energy_J"] == 0
assert history[-1]["film"]["patches"]["left"]["target_K"][0] > 300
np.testing.assert_allclose([h["film"]["balance_W"] for h in history], 0., atol=1e-12)
times = [h["time_s"] for h in history]
emitted = np.asarray([h["bench"]["emitted"] for h in history])@[1, 1j]
for gate in result["gates"][1:]:
    lo, hi = gate["gate_s"]
    t = np.linspace(lo, hi, 200000, endpoint=False)+(hi-lo)/400000
    light = np.zeros_like(t, complex)
    # Direct integration from the analytic plate coefficients and group
    # delays. Neither the compiled taps nor the endpoint receiver is used.
    for k, wavelength in enumerate(waves):
        n = 1200/wavelength
        r = (n-1)/(n+1)
        for order in (1, 3):
            delay = (.048+.012*order*2*n)/sp.C
            phase = 2*np.pi*(.048+.012*order*n-t*sp.C)*1e6/wavelength
            amp = np.interp(t-delay, times, emitted[:, 4*k])
            amp[t < delay] = 0
            light += (.8*(-1j)**k*(1-r*r)*r**(order-1))*np.exp(1j*phase)*amp
    reference = np.mean(abs(light)**2)*(hi-lo)
    np.testing.assert_allclose(gate["energy_J"], reference, atol=0, rtol=2e-5)
    print(gate["gate_s"], gate["energy_J"], reference, gate["beat_J"])
assert abs(result["gates"][1]["beat_J"]) > 1e-19
assert space_comb.solve(**dict(job, max_passes=1))["status"] == "unresolved_feedback"
with np.testing.assert_raises(ValueError):
    space_feedback.solve(film=film, bench=bench, ports=[dict(job["ports"][0], modes=[4, 5])],
                         tolerance_sqrt_W=1e-12, max_passes=1)
