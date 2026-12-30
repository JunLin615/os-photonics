"""Finite absorption at a vector focus, even for a dark on-axis field."""
import json
from os_photonics import solve


example = solve(dict(task="examples"))["miefocus"]
for basis in ("radial", "azimuthal"):
    ref = solve(dict(example, basis=basis))["result"]
    assert abs(ref["balance_error_W"]) < 1e-15
    assert ref["absorbed_W"] > 4e-8
    errors = []
    for d in (3, 5):
        sphere = dict(n=example["n"], radius_nm=example["radius_nm"], diameter_cells=d)
        device = dict(wavelength_nm=example["wavelength_nm"], sphere=sphere)
        model = dict(task="voxfocus", device=device, power_W=example["power_W"],
                     source="synthetic", na=example["na"], basis=basis)
        out = solve(model)["result"]
        assert out["status"] == "converged"
        assert abs(out["balance_error_W"]) < 1e-12
        errors.append(out["absorbed_W"]/ref["absorbed_W"]-1)
        delta = {key: out[key]-ref[key] for key in
                 ("absorbed_W", "reflected_W", "scattered_W", "collected_W")}
        print(json.dumps(dict(focused_sphere=basis, diameter_cells=d,
                              reference_W=ref["absorbed_W"], delta=delta)))
    assert abs(errors[1]) < abs(errors[0])
    if basis == "radial":
        assert abs(errors[1]) < .01
    else:
        assert -.07 < errors[1] < -.05

    request = dict(example,basis=basis,matched=True,interior_nodes=12,axial_bracket_nm=[0.,500.],axial_scan_nm=[-700.,0.,700.])
    other = dict(request,nodes=48,interior_nodes=16,max_order=ref["max_order"]+4)
    main,fine = [r["result"] for r in solve([request,other])]
    scan,hold = main["axial"],fine["axial"]
    for row in (main,fine):
        root = row["axial_bracket"]
        assert root["full_series"]["status"]=="unique_series"
        assert root["continuous_pupil"]["status"]=="unique_fixed_order"
        assert root["status"]=="unique_discrete" and root["restoring"]
        lo,hi = root["root_nm"]
        assert hi-lo<1e-5 and abs(lo-(439.25747 if basis=="radial" else 175.72516))<1e-4
        print("Discrete bracket",basis,row["nodes"],root)
    assert scan[0]["force_N"]>0>scan[-1]["force_N"]
    assert abs(scan[0]["absorbed_W"]-scan[-1]["absorbed_W"])<1e-19
    for row,test in zip(scan,hold):
        assert abs(row["force_N"]-test["force_N"])<1e-26
        assert abs(row["force_N"]-row["angular_force_N"])<1e-26
        assert abs(row["inside"]["error_W"])<1e-18
        assert abs(row["inside"]["centroid_z_nm"]-test["inside"]["centroid_z_nm"])<1e-9
        assert abs(complex(*row["matched"]["reverse"]["amplitude"])-
                   complex(*test["matched"]["reverse"]["amplitude"]))<1e-13
        print("Axial",basis,row["z_nm"],row["absorbed_W"],row["force_N"])

    # Keep the sphere at coordinate zero and translate the focus instead.
    for row in (scan[0],scan[-1]):
        centroids,amplitudes,errors = [],[],[]
        target_z = row["inside"]["centroid_z_nm"]
        reference = complex(*row["matched"]["reverse"]["amplitude"])
        assert target_z*row["z_nm"]<0
        for diameter in (3,5):
            q = dict(model,device=dict(device,sphere=dict(sphere,diameter_cells=diameter)),
                     focus_nm=[0,0,-row["z_nm"]],momentum=True,radial=20,matched=True)
            result = solve(q)["result"]
            assert result["status"]=="converged"
            m = result["momentum"]
            assert m["recoil_grid_change_N"]<1e-26
            error = m["force_N"][2]/row["force_N"]-1
            errors.append(abs(error))
            centroid = sum(c["power_W"]*c["center_nm"][2] for c in result["cells"])/result["absorbed_W"]
            amplitude = complex(*result["matched"]["reverse"]["amplitude"])
            centroids.append(abs(centroid-target_z))
            amplitudes.append(abs(amplitude/reference-1))
            print("Voxel force",basis,diameter,row["z_nm"],m["force_N"][2],error)
        assert centroids[1]<centroids[0] and centroids[1]<.05
        assert amplitudes[1]<amplitudes[0] and amplitudes[1]<.03
        print("Matched return",basis,row["z_nm"],target_z,reference,centroids,amplitudes)
        assert errors[1]<errors[0] and errors[1]<(.006 if basis=="radial" else .04)

# A tilted ring spans y=cos(phi) nm, z=sin(phi) nm and x=.25 nm.
# Exactly 1/3 of the power lies above the y=.5 nm receiver seam.
from os_photonics.ringgrid import map_rings
grid = dict(frame="bench",origin_m=[-1e-9,-1.5e-9,-2e-9],
            spacing_m=[1e-9,2e-9,4e-9],shape=[2,2,1])
ring = dict(source="synthetic tilted circle",center_m=[0]*3,absorbed_W=1.,
            axes_bench=[[0,1,0],[0,0,1],[1,0,0]],rings=[dict(rho_nm=1,z_nm=.25,watts=1)])
mapped = map_rings(**ring,grid=grid)
for v,w in zip(mapped["grid"]["generation_W_m3"],[0,2/3,0,1/3]):
    assert abs(v*8e-27-w)<1e-13
clipped = map_rings(**ring,grid=dict(grid,shape=[2,1,1]))
assert clipped["grid"] is None and abs(clipped["unmapped_W"]-1/3)<1e-13


# Equal power after the stop. Central scattering is outside the receiver.
for inner,sign in ((0,-1),(.4,1)):
    ann = solve(dict(example,inner_na=inner,axial_scan_nm=[500],
                     axial_bracket_nm=[0,800],max_order=4))["result"]
    force = ann["axial"][0]["force_N"]
    root = ann["axial_bracket"]["full_series"]["root_nm"]
    assert sign*force>5e-16 and sign*(root[0]-500)>50 and sign*(root[1]-500)>50
    assert (ann["central_W"]>1e-8)==bool(inner)
    print("Pupil stop",inner,ann["central_W"],force,root)

bucket = solve(dict(example,inner_na=.4,matched=True,axial_scan_nm=[500],
                    detector=dict(side="backward",inner_na=.4,na=.8)))["result"]["axial"][0]
total = bucket["detector"]["power_W"]
single = bucket["matched"]["reverse"]["power_W"]
assert 119e-9<total<119.1e-9 and 86.7e-9<single<86.8e-9
print("Annular return",total,single)


# Pupil polarimetry. One isotropic site, four prepared Jones states.
site = solve(dict(task="examples"))["voxfocus"]
t = 2**-.5
states = ["x","y",[[t,0],[t,0]],[[t,0],[0,-t]]]
columns = []
for basis in states:
    r = solve(dict(site,basis=basis,radial=12,matched=True,
                   detector=dict(side="backward",na=1)))["result"]
    columns.append(r["detector"]["collimated_stokes_W"])
assert r["matched"]["reverse"]["power_W"]<1e-30
matrix = []
for x,y,d,c in zip(*columns):
    avg = (x+y)/2
    matrix.append([avg,(x-y)/2,d-avg,c-avg])
factor = matrix[0][0]
assert factor>0
for i,ideal in enumerate([1,7/8,-7/8,-3/4]):
    for j,value in enumerate(matrix[i]):
        assert abs(value/factor-(ideal if i==j else 0))<1e-12
print("Collimated Mueller",factor,[[v/factor for v in row] for row in matrix])


# Dipole-weighted detector leakage through an idealized dichroic.
import math
layers = [dict(n=n,thickness_nm=500/(4*math.sqrt(n*n-.5))) for n in [2.15,1.45]*8]
coating = dict(source="synthetic dichroic",layers=layers,substrate_n=1.52)
detector = dict(side="backward",inner_na=math.sin(math.radians(40)),
                na=math.sin(math.radians(50)),coating=coating)
for wavelength,target in [(532,.04494387735),(600,.90829032402)]:
    device = dict(site["device"],wavelength_nm=wavelength)
    d = solve(dict(site,device=device,detector=detector,basis="radial",radial=16))["result"]["detector"]
    through = d["filtered"]["transmitted_W"]/d["power_W"]
    center = solve(dict(task="film",layers=layers,substrate_n=1.52,polarization="p",
                        angle_deg=45,wavelength_nm=wavelength))["result"]["T"]
    assert abs(through-target)<1e-8 and abs(center-through)>.006
    print("Dipole dichroic",wavelength,through,center)


# Power-only table. All azimuths on one polar ring share one phase.
table = dict(source="synthetic",kind="synthetic",incident_n=1,wavelength_nm=532,
             interpolation="linear",rows=[[0,1,1],[90,1,1]],analyzer=[0,0,1])
for charge,limits in ((0,[.5,.5]),(2,[.125,.875])):
    d = solve(dict(site,basis="x",charge=charge,radial=12,
                   detector=dict(side="backward",na=1,power_table=table)))["result"]["detector"]
    ratios = [x/d["power_W"] for x in d["power_only"]["analyzed_W"]]
    assert max(abs(a-b) for a,b in zip(ratios,limits))<1e-12
    print("Missing phase",charge,ratios)


# Shared power knots. With Tp=1, cancellation at each node would
# require Ts=cos(theta)^2. The two-knot linear model cannot do that.
data = dict(table,rows=[[0,1,[0,1]],[90,1,[0,1]]],bounds_source="synthetic passive range")
def measure(power_table):
    return solve(dict(site,basis="x",charge=2,radial=16,
                      detector=dict(side="backward",na=1,power_table=power_table)))["result"]["detector"]


d = measure(data)
p = d["power_only"]
w = d["power_W"]
assert .0032<p["analyzed_W"][0]/w<.00324 and p["gap_W"]/w<.0001
assert abs(p["analyzed_W"][1]/w-.875)<1e-12
replay = measure(dict(table,rows=p["candidate_rows"]))["power_only"]
assert abs(replay["analyzed_W"][0]-p["minimum_candidate_W"])<1e-12*w
# Separate continuum calculation. Positive derivative at the grazing
# knot and stationarity at the normal knot give a convex minimum.
N = 4096
mu = [(i+.5)/N for i in range(N)]
r = [2*math.asin(t)/math.pi for t in mu]
a = sum(r)/N
b = sum(t*math.sqrt(x) for t,x in zip(mu,r))/N
g = 1-a-a/b*sum((1-x)*t/math.sqrt(x) for t,x in zip(mu,r))/N
control = 3/8*(1/3-b*b/a)
assert 0<(b/a)**2<1 and g>.16 and abs(control-.00323777)<2e-7
print("Shared knots",p["analyzed_W"][0]/w,p["minimum_candidate_W"]/w,control)
