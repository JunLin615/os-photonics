"""Power, geometry and temperature errors for a synthetic focused inclusion."""
import json
from os_photonics import solve
from os_photonics.ringgrid import map_rings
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

# Keep the material at bench zero. Move the optical focus by -z_nm.
shifted = "synthetic 532 nm radial pupil, fixed sphere, two focal positions"
scan = solve(dict(task="miefocus",source=shifted,wavelength_nm=532,**sphere,
                  basis="radial",na=.8,power_W=.001,interior_nodes=16,
                  axial_scan_nm=[-700,700]))["result"]["axial"]
assert abs(scan[0]["absorbed_W"]/scan[1]["absorbed_W"]-1)<1e-12
for row in scan:
    light = row["inside"]
    watts = row["absorbed_W"]
    z = light["centroid_z_nm"]*1e-9
    reference = (radius+z)*watts/(area*k)
    for n in (4,8):
        step = 2*radius/n
        grid = dict(frame="bench",origin_m=[-radius]*3,shape=[n]*3,spacing_m=[step]*3)
        m = map_rings(source=shifted,rings=light["rings"],center_m=[0]*3,grid=grid,
                      axes_bench=[[1,0,0],[0,1,0],[0,0,1]],absorbed_W=watts)
        assert m["status"]=="mapped" and abs(m["mapped_W"]/watts-1)<1e-11
        assert abs(m["balance_error_W"])<1e-18 and abs(m["centroid_m"][2]-z)<1e-19
        t = thermal(dict(kind="thermal",grid=dict(m["grid"],k_W_mK=k,
                                                 faces={"z-":{"temperature_K":bath}})))
        assert abs(sum(t["environment_W"])/watts-1)<1e-5
        rise = sum(x-bath for x in t["temperature_K"][-n*n:])/(n*n)
        moved = (radius+m["mapped_centroid_m"][2])*m["mapped_W"]/(area*k)
        assert abs(rise-moved)<1e-8 and (rise>1)==(row["z_nm"]<0)
        assert abs(rise-reference)<(.001 if n==4 else .0002)
        print("Ring heating",row["z_nm"],n,watts,z,reference,rise,rise-reference)


# A linearly polarized standing pair. Integrate the azimuthal harmonic
# analytically before sending the source to the synthetic thermal cube.
R = 150e-9
conductivity = .01
for sign in (-1,1):
    query = dict(task="mie",radius_nm=150,n=[1.5,.01],wavelength_nm=532,
                 force_irradiance_W_m2=1000,counter=dict(amplitude=[0,sign]))
    heat = solve(dict(query,absorption_nodes=16))["result"]["heating"]
    power = heat["absorbed_W"]
    assert abs(heat["error_W"]/power)<1e-11
    assert abs(heat["centroid_z_nm"]-sign*13.98478081)<1e-7
    assert heat["second_xy_nm2"][0]-heat["second_xy_nm2"][1]>700
    n = 8
    step = 2*R/n
    cell_grid = dict(frame="bench",origin_m=[-R]*3,shape=[n]*3,spacing_m=[step]*3)
    transfer = map_rings(source="synthetic x polarized standing pair",rings=heat["rings"],
                         center_m=[0]*3,grid=cell_grid,absorbed_W=power,
                         axes_bench=[[1,0,0],[0,1,0],[0,0,1]])
    assert transfer["status"]=="mapped" and abs(transfer["mapped_W"]/power-1)<1e-11
    generation = transfer["grid"]["generation_W_m3"]
    anisotropy = sum(v*((i%n-3.5)**2-((i//n)%n-3.5)**2)
                     for i,v in enumerate(generation))*step**5/power
    assert anisotropy>0
    field = thermal(dict(kind="thermal",grid=dict(transfer["grid"],k_W_mK=conductivity,
                                                   faces={"z-":{"temperature_K":bath}})))
    rise = sum(v-bath for v in field["temperature_K"][-n*n:])/(n*n)
    factor = power/((2*R)**2*conductivity)
    predicted = factor*(R+transfer["mapped_centroid_m"][2])
    assert abs(rise-predicted)<1e-8 and (rise>factor*R)==(sign>0)
    print("Standing heat",sign,power,anisotropy*1e18,heat["centroid_z_nm"],
          transfer["mapped_centroid_m"][2]*1e9,rise,predicted)
