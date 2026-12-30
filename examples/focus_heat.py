"""Identical total absorption, different temperature under phase reversal."""
import json
from math import prod
from os_photonics import solve
from os_photonics.subcell import quarter_grid
from os_physics import solve as thermal


def temperature(heat):
    handoff = quarter_grid(heat)
    grid = handoff["grid"]
    nx, _, nz = grid["shape"]
    dx, length, dz = grid["spacing_m"]
    watts = [q*prod(grid["spacing_m"]) for q in grid["generation_W_m3"]]
    total = sum(watts)
    moment = sum(w*dx*(i % nx+.5) for i, w in enumerate(watts))
    centered = sum(w*dx*(2*(i % (nx//2))+1) for i, w in enumerate(heat["power_W"]))
    assert abs(moment-centered-handoff["moment_change_W_m"][0]) < 1e-10*moment
    grid.update(k_W_mK=1., faces={"x-": dict(temperature_K=300.)})
    result = thermal(dict(kind="thermal", grid=grid))
    assert abs(sum(result["environment_W"])/total-1) < 1e-6
    rise = sum(t-300 for t in result["temperature_K"][nx-1::nx])/nz
    # Integrated through-depth conduction with one isothermal face.
    assert abs(rise-moment/(length*dz*nz)) < 1e-8
    return dict(absorbed_W=total, rise_K=rise, centroid_nm=moment/total*1e9,
                cell_center_bias_K=(centered-moment)/(length*dz*nz))


base = solve(dict(task="examples"))["linefocus"]
for pol in ("TE", "TM"):
    for scale in (1, 2):
        row = [v for v in [[1.3, .04], 1, 1, [1.3, .04]] for _ in range(scale)]
        device = dict(wavelength_nm=532, pitch_nm=30/scale, indices=[row]*scale,
                      padding_cells=6*scale, pml_cells=12*scale, polarization=pol)
        cases = [dict(base, device=device, pupil=[
            dict(range_deg=[-45, 0], amplitude=[1, 0]),
            dict(range_deg=[0, 45], amplitude=[0, sign])]) for sign in (1, -1)]
        first, second = [temperature(o["result"]["heat"]) for o in solve(cases)]
        assert abs(first["absorbed_W"]/second["absorbed_W"]-1) < 1e-6
        assert abs(first["centroid_nm"]+second["centroid_nm"]-120) < 1e-4
        assert first["rise_K"] < second["rise_K"]
        print(json.dumps(dict(line_heat=pol, scale=scale, plus=first, minus=second)))


def depth_partition(out):
    """Both z faces isothermal. Power to +z is the first depth moment / depth."""
    grid = quarter_grid(out["heat"])["grid"]
    nx, _, nz = grid["shape"]
    dx,length,dz = grid["spacing_m"]
    q = [v*dx*length*dz for v in grid["generation_W_m3"]]
    total = sum(q)
    assert abs(total-out["absorbed_W"])<1e-15
    positive = sum(w*((i//nx)+.5)/nz for i,w in enumerate(q))
    bath = 300.
    grid.update(k_W_mK=1.,faces={side:dict(temperature_K=bath) for side in ("z-","z+")})
    result = thermal(dict(kind="thermal",grid=grid))
    # A cell center sits half a step from the fixed-temperature face.
    coefficient = 2*dx*length/dz
    front,back = [coefficient*sum(t-bath for t in row) for row in
                  (result["temperature_K"][:nx],result["temperature_K"][-nx:])]
    assert abs(front+back-total)<1e-6*total
    assert abs(back-positive)<1e-6*total
    return dict(total_W=total,positive_z_W=back,negative_z_W=front,
                moment_fraction=positive/total,far_balance_W=out["balance_error_W"])


for pol in ("TE","TM"):
    for scale in (1,2):
        rows = [[v]*scale for v in [[1.3,.04],1,1,[1.3,.04]] for _ in range(scale)]
        device = dict(wavelength_nm=532,pitch_nm=30/scale,indices=rows,
                      padding_cells=6*scale,pml_cells=12*scale,polarization=pol)
        cases = [dict(base,device=device,opposed_pupil=[
            dict(range_deg=[-45,45],amplitude=[0,sign])]) for sign in (1,-1)]
        left,right = [o["result"] for o in solve(cases)]
        assert left["status"]==right["status"]=="converged"
        assert abs(left["forward_out_W"]-right["backward_out_W"])<1e-11
        plus,minus = map(depth_partition,(left,right))
        assert abs(plus["total_W"]/minus["total_W"]-1)<1e-6
        assert abs(plus["positive_z_W"]/minus["negative_z_W"]-1)<1e-5
        assert (plus["moment_fraction"]>.5)==(pol=="TE")
        print(json.dumps(dict(opposed_heat=pol,scale=scale,plus=plus,minus=minus)))
