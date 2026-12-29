"""Synthetic absorbed power, thermal network and co-located probe."""
import json
from math import isclose
from pathlib import Path

from os_photonics import solve
from os_physics import solve as physics


def check(actual, expected, tol=1e-11):
    if not isclose(actual, expected, abs_tol=tol, rel_tol=0):
        raise ValueError(f"{actual} differs from {expected}")


fixture = json.loads(Path(__file__).with_name("heat.json").read_text())
rays = [dict(band="pump", wavelength_nm=532, polarization="s", angle_deg=0,
             point_m=point, power_W=power)
        for point, power in zip(fixture["points_m"], [0.5, 1.5])]
pump = dict(task="beam", source="synthetic", rays=rays,
            stack=dict(substrate_n=1, layers=[dict(n=[1, 2], thickness_nm=1e6)]))
heat = solve(pump)["result"]["heat"]
check(heat["total_W"], 1)
for p, expected in zip(heat["power_W"], fixture["power_W"]):
    check(p, expected)

mesh = dict(kind="transfer", mesh_frame="bench",
            nodes_m=[[0, 0, 0], [0.002, 0, 0], [0, 0.002, 0]], triangles=[[0, 1, 2]])
mapped = physics(dict(mesh, operation="power", **heat))
check(mapped["unmapped_W"], 0)
check(mapped["max_distance_m"], 0)
check(mapped["balance_error_W"], 0)
powers = mapped["nodal_power_W"]
check(sum(powers), 1)
check(powers[1]*0.002/sum(powers), 0.00075)
thermal = physics(dict(kind="thermal", power_W=powers, fixed_K={"2": 300},
                       links=[[0, 2, 0.1], [1, 2, 0.1]]))
check(sum(thermal["sink_W"]), 1)
for t, expected in zip(thermal["temperature_K"], [306.25, 303.75, 300]):
    check(t, expected)

surface = physics(dict(mesh, operation="surface", frame=heat["frame"],
                       source=heat["source"], points_m=heat["points_m"],
                       temperature_K=thermal["temperature_K"], displacement_m=[[0, 0, 0]]*3))
check(surface["temperature_K"][0], 306.25)
check(surface["temperature_K"][1], 305)
# Separate lossless thermometer, no feedback into the pump.
probe = dict(task="thermo", reference_K=300, max_distance_m=1e-9,
             wavelength_nm=600, angle_deg=0, polarization="s",
             points_m=heat["points_m"], surface=surface,
             stack=dict(substrate_n=1, layers=[dict(n=1.5, thickness_nm=100,
                        dn_dK=1e-4, expansion_per_K=1e-5)]))
samples = solve(probe)["result"]["samples"]
check(samples[1]["layers"][0]["n"], 1.5005)
check(samples[1]["layers"][0]["thickness_nm"], 100.005)
print(json.dumps(dict(heat=heat, nodal_W=powers, mapped_error_W=mapped["balance_error_W"],
                      max_distance_m=mapped["max_distance_m"], sink_W=sum(thermal["sink_W"]),
                      temperature_K=surface["temperature_K"],
                      probe_R=[s["response"]["R"] for s in samples])))
