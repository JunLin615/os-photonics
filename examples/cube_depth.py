"""Synthetic Galerkin rod with a depth-only thermal receiver."""
import json
from os_photonics import solve
from os_physics import solve as physics


def evaluate(n, sign, depth):
    d = 40/n
    cells = [dict(ijk=[x,y,z], n=[1.8,.07])
             for z in range(2*n) for y in range(n) for x in range(n)]
    device = dict(task="cubewave", wavelength_nm=532, pitch_nm=d, direction=[0,0,sign],
                  origin_nm=[d/2]*3, cells=cells)
    optical = dict(device=device, source="synthetic vacuum rod", irradiance_W_m2=1e7,
                   origin_m=[0,0,0], axes_bench=[[1,0,0],[0,1,0],[0,0,1]])
    spacing = [4e-8,4e-8,8e-8/depth]
    grid = dict(frame="bench", shape=[1,1,depth], spacing_m=spacing, origin_m=[0,0,0])
    result = solve(dict(task="volumegrid", optical=optical, grid=grid, weights=True))["result"]
    assert result["status"] == "mapped"
    power = result["total_W"]
    assert abs(result["mapped_W"]/power-1) < 1e-10
    area = 1.6e-15
    # Independent source first moment in physical coordinates.
    moment = sum((ijk[2]+.5)*d*1e-9*p for ijk,p in
                 zip(result["source_ijk"],result["source_power_W"]))
    offset = moment/power-40e-9
    assert abs(offset+40e-9-result["centroid_m"][2]) < 1e-18
    generated = result["grid"]["generation_W_m3"]
    thermal = physics(dict(kind="thermal", grid=dict(result["grid"], k_W_mK=1.,
                           faces={"z-":{"temperature_K":300.}})))
    assert abs(sum(thermal["environment_W"])/power-1) < 1e-6
    rise = thermal["temperature_K"][-1]-300
    # With constant k=1 and insulated sides, area-mean top rise is M/(k A).
    bias = result["shift_m"][2]*power/area
    assert abs(rise-moment/area-bias) < 1e-9
    print(json.dumps(dict(optical_cells=len(cells), sign=sign, depth=depth,
                          nW=power*1e9, offset_nm=offset*1e9, top_K=rise+300,
                          mapping_bias_K=bias)))
    return power, offset, generated, bias


offsets = []
for n in (1,2,3):
    a, b, c, e = evaluate(n, 1, 12)
    x, y, z, f = evaluate(n,-1, 12)
    assert abs(x/a-1) < 1e-10 and abs(b+y) < 1e-18
    assert max(abs(p-q) for p,q in zip(c,z[::-1])) < 1e-9*max(c)
    assert abs(e)+abs(f) < 1e-12
    offsets.append(b)
assert offsets[1] > max(offsets[0],offsets[2]) > 0
assert 3e-6 < abs(evaluate(2,1,3)[3]) < 4e-6
