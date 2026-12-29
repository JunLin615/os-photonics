"""A curved inclusion in a homogeneous thermal host, SI bench axes."""
from math import pi
import json
from os_photonics import solve
from os_physics import solve as thermal

radius = 50e-9
optical = dict(device=dict(task="voxeliter", wavelength_nm=532,
                           sphere=dict(radius_nm=50, n=[1.5, 0.01], diameter_cells=3)),
               source="synthetic sphere", irradiance_W_m2=1e6, origin_m=[0, 0, 0],
               axes_bench=[[1, 0, 0], [0, 1, 0], [0, 0, 1]])
bath, k = 300, 1
total_volume = 4*pi*radius**3/3
area = (2*radius)**2
for n in (2, 4, 8):
    step = 2*radius/n
    request = dict(task="volumegrid", optical=optical, weights=True,
                   grid=dict(frame="bench", origin_m=[-radius]*3, shape=[n]*3,
                             spacing_m=[step]*3))
    m = solve(request)["result"]
    assert m["status"] == "mapped"
    volumes = m["receiver_material_volume_m3"]
    assert abs(sum(volumes)/total_volume-1) < 1e-6
    if n == 2:
        assert all(abs(v/(total_volume/8)-1) < 1e-6 for v in volumes)
    watts = [q*step**3 for q in m["grid"]["generation_W_m3"]]
    assert abs(sum(watts)/m["total_W"]-1) < 1e-8
    # Receiver cells contain the same conductor everywhere. Only the
    # deposition support is spherical. Do not rescale q by fill a second time.
    problem = dict(m["grid"], k_W_mK=k, faces={"z-": {"temperature_K": bath}})
    result = thermal(dict(kind="thermal", grid=problem))
    assert abs(sum(result["environment_W"])/sum(watts)-1) < 1e-5
    rise = sum(t-bath for t in result["temperature_K"][-n*n:])/(n*n)
    ref = (radius+m["centroid_m"][2])*m["total_W"]/(area*k)
    bias = m["shift_m"][2]*m["total_W"]/(area*k)
    assert abs(rise-ref-bias) < 1e-9
    if n == 2:
        coarse = bias
        assert abs(coarse) > 1e-7
    if n == 8:
        assert abs(bias) < abs(coarse)/10
    print(json.dumps(dict(n=n, absorbed_W=m["total_W"], mapped_m3=sum(volumes),
                          top_mean_rise_K=rise, moment_K=ref, bias_K=bias,
                          centroid_shift_m=m["shift_m"])))
