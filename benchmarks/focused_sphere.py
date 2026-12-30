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
    if wavelength==532:
        pump = d
        single_angle = center


# Power-only table. All azimuths on one polar ring share one phase.
table = dict(source="synthetic",kind="synthetic",incident_n=1,wavelength_nm=532,
             interpolation="linear",rows=[[0,1,1],[90,1,1]],analyzer=[0,0,1])
for charge,limits in ((0,[.5,.5]),(2,[.125,.875])):
    d = solve(dict(site,basis="x",charge=charge,radial=12,
                   detector=dict(side="backward",na=1,power_table=table)))["result"]["detector"]
    ratios = [x/d["power_W"] for x in d["power_only"]["analyzed_W"]]
    assert max(abs(a-b) for a,b in zip(ratios,limits))<1e-12
    print("Missing phase",charge,ratios)


# Center an angular sector on local +x. cos(2 phi) integrates analytically.
for beta in (-1,0,1):
    test = dict(ring,rings=[dict(ring["rings"][0],cos2=beta)])
    q = map_rings(**test,grid=grid)
    value = q["grid"]["generation_W_m3"][-1]*8e-27
    assert abs(value-(1/3+beta*math.sqrt(3)/(4*math.pi)))<1e-13


# An exact first-quadrant cut checks the sign of the sine harmonic.
square = dict(frame="bench",origin_m=[-2e-9]*3,spacing_m=[2e-9,2e-9,4e-9],shape=[2,2,1])
for gamma in (-1,1):
    test = dict(ring,axes_bench=[[1,0,0],[0,1,0],[0,0,1]],
                rings=[dict(ring["rings"][0],sin2=gamma)])
    q = map_rings(**test,grid=square)
    value = q["grid"]["generation_W_m3"][-1]*16e-27
    assert abs(value-(.25+gamma/(2*math.pi)))<1e-13


# Equal splitter after collection, before the coating. The monitor
# receives a copy of the entire angular distribution without filtering.
from os_photonics.count_limits import solve as count_limits
limit = .04
frames = []
for dt in (.0001,.02):
    conversion = .5*.5*dt*532e-9/(6.62607015e-34*299792458)
    def dark(rate):
        return dict(duration_ratio=100,count=round(100*rate*dt))
    frames.append(dict(id=str(dt),stable_background=True,unit_ratio=[.99,1.01],
                       count=round(conversion*pump["filtered"]["transmitted_W"]+5000*dt),
                       reference_count=round(conversion*pump["power_W"]+2000*dt),
                       signal_dark=dark(5000),reference_dark=dark(2000)))
trial = count_limits(source="synthetic split pupil, rounded expectations",kind="synthetic",
                     alpha=.05,linear_poisson=True,frames=frames)
assert trial["status"]=="bounded"
short,long = [r["fraction"] for r in trial["rows"]]
assert short[0]<single_angle<limit<short[1] and limit<long[0]
assert abs(long[0]-.04364263091)<1e-10 and abs(long[1]-.04628444405)<1e-10
print("Dichroic counts",frames,short,long)

# Independent p-admittance characteristic matrices and midpoint integral.
weighted = norm = 0.
for j in range(1000):
    theta = math.radians(40+10*(j+.5)/1000)
    s = math.sin(theta)
    y = 1/math.cos(theta)
    exit_y = 1.52**2/math.sqrt(1.52**2-s*s)
    a,b,c,d = 1,0,0,1
    for layer in layers:
        n = layer["n"]
        kz = math.sqrt(n*n-s*s)
        admittance = n*n/kz
        phase = 2*math.pi*kz*layer["thickness_nm"]/532
        u,v = math.cos(phase),math.sin(phase)
        a,b,c,d = (a*u-b*v*admittance,a*v/admittance+b*u,
                   c*u+d*v*admittance,d*u-c*v/admittance)
    weighted += s**3*4*y*exit_y/((y*a+exit_y*d)**2+(c+y*exit_y*b)**2)
    norm += s**3
assert abs(weighted/norm-pump["filtered"]["transmitted_W"]/pump["power_W"])<1e-8
print("Dipole matrix control",weighted/norm)


# A common radial mask before the split can change the ratio even
# when the lost fraction of pre-coating power is known exactly.
for loss in (.1,.2):
    mask = dict(source="synthetic power budget",max_lost_fraction=loss)
    result = solve(dict(site,basis="radial",radial=32,
                        detector=dict(detector,vignetting=mask)))["result"]["detector"]
    envelope = result["filtered"]["vignetting"]
    for end in ("low","high"):
        bound = envelope[end]
        def replay(key):
            return sum(weight*r[key] for weight,r in zip(bound["keep"],envelope["rows"]))
        assert abs(replay("incident_W")/result["power_W"]-(1-loss))<1e-12
        assert abs(replay("transmitted_W")/replay("incident_W")-bound["fraction"])<1e-12
    low,high = [envelope[key]["fraction"] for key in ("low","high")]
    assert (low>limit)==(loss==.1) and high>limit
    print("Common pupil loss",loss,low,high)


# Independent pilot line constrains the *same* radial attenuations.
from os_photonics.pupil_limits import bounds
from os_photonics.utilities import guide
two = guide("pupil_limits")["example"]
check = bounds(**two)
for key,v in zip(("low","high"),two["pilot_interval"]):
    expected = .1+.8*(v-.2)/(1.4-v)
    assert abs(check[key]["fraction"]-expected)<1e-12
assert bounds(**dict(two,pilot_interval=[.85,.9]))["status"]=="incompatible"
assert bounds(**dict(two,max_lost_fraction=0,pilot_interval=[.59,.61]))["status"]=="bounded"

def rings(w):
    request = dict(site,basis="radial",radial=32,
                   device=dict(site["device"],wavelength_nm=w),
                   detector=dict(detector,vignetting=mask))
    return solve(request)["result"]["detector"]["filtered"]["vignetting"]["rows"]


target_rows = rings(532)
for w,interval in [(600,[.907,.909]),(800,[.991,.993])]:
    trial = bounds(source="synthetic stationary common pupil",target=target_rows,
                   pilot=rings(w),pilot_interval=interval,max_lost_fraction=.2,
                   shared_radial_mask=True)
    assert trial["status"]=="bounded"
    low,high = trial["fraction"]
    assert (low>.04)==(w==600) and low<.044944<high
    print("Pilot constraint",w,interval,low,high,trial["low"]["gap"],trial["high"]["gap"])


# Pilot weights may vary independently while its per-ring transmission
# stays fixed. Replay both sets of nuisance variables at each endpoint.
pilot_rows = rings(600)
for delta in (.05,.3):
    r = bounds(source="synthetic stationary common pupil",target=target_rows,
               pilot=pilot_rows,pilot_interval=[.907,.909],max_lost_fraction=.2,
               shared_radial_mask=True,pilot_weight_error=delta,weight_source="synthetic")
    assert r["status"]=="bounded" and (r["fraction"][0]>.04)==(delta==.05)
    for name in ("low","high"):
        keep = r[name]["keep"]
        factors = r[name]["pilot_weight_factors"]
        assert all(abs(f-1)<=delta+1e-13 for f in factors)
        def weighted(key):
            return sum(row[key]*v*f for row,v,f in zip(pilot_rows,keep,factors))
        v = weighted("transmitted_W")/weighted("incident_W")
        assert .907-1e-12<=v<=.909+1e-12
    print("Pilot weight uncertainty",delta,r["fraction"])
# Closed form with unequal bin powers and worst-case pilot odds.
alt = bounds(**two,pilot_weight_error=.2,weight_source="synthetic")
for key,v,gain in zip(("low","high"),two["pilot_interval"],(1.5,2/3)):
    odds = (v-.2)/(.8-v)/(2*gain)
    assert abs(alt[key]["fraction"]-(.1+.8*odds/(1+odds)))<1e-11


# Same radius, two incoherent equal-power sectors. The two pilot
# readings are *before* the coating. A radial average loses their order.
from fractions import Fraction as F
for low,high in [(F(1),F(7,10)),(F(7,10),F(1))]:
    pilot = (low+high)/2
    original = (low*F(5,1000)+high*F(85,1000))/2
    surviving = original/pilot
    gain = F(7,3)
    contrast = (high*gain-low*gain)/(high*gain+low*gain)
    assert pilot==F(85,100) and surviving==F(45,1000)+F(4,100)*contrast
    assert original==(F(3225,100000) if low>high else F(4425,100000))
    assert (surviving<=F(4,100))==(low>high)
    print("Sector pilot",float(pilot),float(original),float(surviving),float(contrast))
for error in (2,3):
    upper = F(45,1000)+F(4,100)*F(-15+error,100)
    assert upper==F(398 if error==2 else 402,10000)
    assert (upper<=F(4,100))==(error==2)
    print("Sector contrast",error/100,float(upper))
# Never encode azimuth sectors as duplicate polar rows in a radial model.
try:
    bounds(**dict(two,target=[dict(row,angle_deg=45) for row in two["target"]]))
except ValueError:
    pass
else:
    raise AssertionError("radial bins must be unique")
