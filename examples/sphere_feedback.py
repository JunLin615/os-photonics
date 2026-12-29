"""Feedback through independently clipped sphere/receiver intersections."""
from math import fsum, prod
import json
from os_photonics.volume_feedback import steady_volume


def run(basis, count):
    sphere = dict(radius_nm=60, diameter_cells=3, n=[1.5, .01], dn_dK=1e-4, dk_dK=2e-4)
    optical = dict(device=dict(task="voxeliter", wavelength_nm=532, sphere=sphere),
                   focus=dict(power_W=.001, na=.8, basis=basis), source="synthetic crystal-free sphere",
                   axes_bench=[[1, 0, 0], [0, 1, 0], [0, 0, 1]], origin_m=[0]*3)
    grid = dict(frame="bench", shape=[count]*3, origin_m=[-60e-9]*3,
                spacing_m=[120e-9/count]*3, k_W_mK=1, faces={"z-": {"temperature_K": 300}})
    case = dict(optical=optical, grid=grid, reference_K=300, valid_K=[295, 315],
                max_steps=12, tolerance_K=1e-7, power_tolerance_W=1e-13)
    result = steady_volume(case)
    assert result["status"] == "converged"
    ts = result["returned_temperature_K"]
    mapping = result["mapping"]
    cold = result["history"][0]["absorbed_W"]
    assert mapping["total_W"] > cold
    # Check the transpose with a nonuniform temperature field, removing
    # the large bath contribution before taking both power-weighted sums.
    a = fsum((t-300)*w for t, w in zip(ts, mapping["source_power_W"]))
    b = prod(grid["spacing_m"])*fsum((t-300)*q for t, q in zip(
        result["thermal_temperature_K"], mapping["grid"]["generation_W_m3"]))
    assert abs(a/b-1) < 1e-9
    for t, (n, k) in zip(ts, result["indices"]):
        assert abs(n-1.5-(t-300)*1e-4) < 2e-11
        assert abs(k-.01-(t-300)*2e-4) < 3e-11
    print(json.dumps(dict(basis=basis, receiver=count, cold_W=cold, warm_W=mapping["total_W"],
                          steps=len(result["history"]), temperature_span_K=max(ts)-min(ts),
                          transpose_error_W_K=a-b)))
    return mapping["total_W"]/cold-1


for count in (4, 6):
    radial = run("radial", count)
    azimuthal = run("azimuthal", count)
    assert radial > azimuthal > 0
