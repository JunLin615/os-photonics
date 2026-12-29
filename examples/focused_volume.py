"""Power, geometry and temperature errors for a synthetic focused inclusion."""
import json
from os_photonics import solve
from os_physics import solve as thermal

radius, bath, k = 60e-9, 300, 1
area = (2*radius)**2
source = "synthetic centered sphere, uniform angular intensity"
sphere = dict(radius_nm=60, n=[1.5, 0.01])
for basis in ("radial", "azimuthal"):
    focus = dict(power_W=0.001, na=0.8, basis=basis)
    analytic = solve(dict(task="miefocus", source=source, wavelength_nm=532,
                       interior_nodes=16, **sphere, **focus))["result"]
    exact = analytic["absorbed_W"]
    z = analytic["inside"]["centroid_z_nm"]*1e-9
    assert abs(analytic["inside"]["error_W"]/exact) < 1e-11
    analytic_rise = (radius+z)*exact/(area*k)
    for d in (3, 5):
        device = dict(task="voxeliter", wavelength_nm=532,
                      sphere=dict(sphere, diameter_cells=d))
        optical = dict(device=device, source=source, focus=focus, origin_m=[0]*3,
                       axes_bench=[[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        for n in (4, 8):
            step = 2*radius/n
            grid = dict(frame="bench", origin_m=[-radius]*3, shape=[n]*3,
                        spacing_m=[step]*3)
            m = solve(dict(task="volumegrid", optical=optical, grid=grid))["result"]
            assert m["status"] == "mapped"
            watts = m["solver"]["focus"]["absorbed_W"]
            assert abs(m["mapped_W"]/watts-1) < 1e-9
            assert abs(sum(m["grid"]["generation_W_m3"])*step**3/watts-1) < 1e-9
            problem = dict(m["grid"], k_W_mK=k, faces={"z-": {"temperature_K": bath}})
            t = thermal(dict(kind="thermal", grid=problem))
            assert abs(sum(t["environment_W"])/watts-1) < 1e-5
            rise = sum(x-bath for x in t["temperature_K"][-n*n:])/(n*n)
            ref = (radius+m["centroid_m"][2])*watts/(area*k)
            bias = m["shift_m"][2]*watts/(area*k)
            assert abs(rise-ref-bias) < 1e-8
            scale_bias = (radius+z)*(watts-exact)/(area*k)
            spatial_bias = (m["centroid_m"][2]-z)*watts/(area*k)
            assert abs(rise-analytic_rise-scale_bias-spatial_bias-bias) < 1e-8
            error = watts/exact-1
            if d == 3:
                coarse = abs(error)
            else:
                assert abs(error) < coarse
            print(json.dumps(dict(basis=basis, d=d, n=n, mie_W=exact, absorbed_W=watts,
                                  optical_relative=error, mean_rise_K=rise, map_bias_K=bias,
                                  analytic_K=analytic_rise, power_bias_K=scale_bias,
                                  spatial_bias_K=spatial_bias, moment_residual_K=rise-ref-bias)))
