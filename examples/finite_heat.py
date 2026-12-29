"""Asymmetric full-wave source, two independent thermal moment checks."""
import json
from os_photonics import solve
from os_physics import solve as physics

case = solve(dict(task="examples"))["open2d"]
# Artificial scale for arithmetic checks, not an operating point.
spec = dict(source="synthetic", incident_W_m2=1e8, length_y_m=1e-5, center_m=[0, 0, 0])
k, bath = 1.0, 300.0
for pol in ("TE", "TM"):
    for ref in (1, 2):
        cells = [[v for v in row for _ in range(ref)] for row in case["indices"] for _ in range(ref)]
        request = dict(case, polarization=pol, absorption=spec, indices=cells,
                       pitch_nm=case["pitch_nm"]/ref, pml_cells=12*ref, padding_cells=6*ref)
        field = solve(request)["result"]
        assert field["status"] == "converged"
        heat = field["absorption"]
        grid, watts = heat["grid"], heat["power_W"]
        total = sum(watts)
        assert abs(total/heat["cross_section_W"]-1) < 1e-12
        assert abs(heat["flux_error_W"]) < 1e-5*total
        n = 2*ref
        assert grid["shape"] == [n, 1, n] and grid["frame"] == "bench"
        assert all((p > 0) == (i % n >= ref and i // n < ref) for i, p in enumerate(watts))
        h, length, _ = grid["spacing_m"]
        assert abs(grid["origin_m"][2]+ref*h) < 1e-20
        for axis in ("x", "z"):
            problem = dict(grid, k_W_mK=k, faces={axis+"-": {"temperature_K": bath}})
            result = physics(dict(kind="thermal", grid=problem))
            assert abs(sum(result["environment_W"])/total-1) < 1e-7
            # Lateral insulation cancels transverse links in each plane sum.
            # Integrate q times distance from the fixed face independently.
            depths = [i % n if axis == "x" else i // n for i in range(n*n)]
            mean_depth = sum((j+0.5)*h*p for j, p in zip(depths, watts))/total
            expected = total*mean_depth/(k*length*n*h)
            rise = sum(t-bath for j, t in zip(depths, result["temperature_K"]) if j == n-1)/n
            assert abs(rise-expected) < 1e-8
            collapsed = total/(2*k*length)
            assert (rise > collapsed) == (axis == "x")
            print(json.dumps(dict(polarization=pol, n=n, axis=axis, source_W=total,
                                  depth_nm=mean_depth*1e9, rise_K=rise,
                                  moment_error_K=rise-expected, collapsed_bias_K=collapsed-rise)))
