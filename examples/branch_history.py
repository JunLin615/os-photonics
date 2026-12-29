"""Synthetic single-valued absorber. Replay midpoint powers in os-physics."""
import json
from math import expm1
from os_photonics import solve
from os_physics import solve as thermal


def heat(x):
    return .0192 / (1 + (2 - .1*x)**2)


def trajectory(start, dt):
    x = start - 300
    history, drives = [start], []
    for _ in range(round(90 / dt)):
        mid = x - (heat(x)/.001 - x)*expm1(-dt/2)
        power = heat(mid)
        drives.append([power])
        x -= (power/.001 - x)*expm1(-dt)
        history.append(x + 300)
    out = thermal(dict(kind="thermal", integrator="exponential",
                       times_s=[i*dt for i in range(len(history))],
                       initial_K=[start], capacity_J_K=[.001], power_W=[0.],
                       convection=[[0, .001, 300.]], extra_power_W=drives))
    actual = [v[0] for v in out["history_K"]]
    assert len(actual) == len(history)
    assert max(abs(a-b) for a, b in zip(actual, history)) < 1e-8
    return actual


case = solve(dict(task="examples"))["thermalloop"]
roots = solve(case)["result"]["equilibria"]
assert 313.3 < roots[1]["temperature_K"] < 313.8
for start, root in zip((313.3, 313.8), roots[::2]):
    traces = [trajectory(start, dt) for dt in (.5, .25, .125)]
    changes = [max(abs(t-u) for t, u in zip(a, b[::2]))
               for a, b in zip(traces, traces[1:])]
    assert changes[0] > 3 * changes[1]
    assert abs(traces[-1][-1] - root["temperature_K"]) < 1e-4
    print(json.dumps(dict(branch_initial_K=start, final_K=traces[-1][-1],
                          max_change_K=changes)))
