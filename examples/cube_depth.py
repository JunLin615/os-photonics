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


# Same optical solution in both runs. Only the transfer resolution changes.
device = dict(task="cubewave",wavelength_nm=532,pitch_nm=40,origin_nm=[20]*3,
              cells=[dict(ijk=[0,0,z],n=[1.8,.07]) for z in range(2)],refine_ijk=[[0,0,1]])
optical = dict(source="synthetic half-pitch receiver",device=device,irradiance_W_m2=1e7,
               origin_m=[0]*3,axes_bench=[[1,0,0],[0,1,0],[0,0,1]])
grid = dict(frame="bench",origin_m=[0]*3,shape=[1,1,4],spacing_m=[4e-8,4e-8,2e-8])
coarse, fine = [r["result"] for r in solve([
    dict(task="volumegrid",optical=dict(optical,octant_heat=flag),grid=grid,weights=True)
    for flag in (False,True)])]
assert abs(fine["total_W"]-coarse["total_W"])<1e-20
assert len(fine["source_power_W"])==16 and fine["diagnostics"]["heat_pitch_nm"]==20
tops = []
for result in (coarse,fine):
    assert result["status"]=="mapped"
    thermal = physics(dict(kind="thermal",grid=dict(result["grid"], k_W_mK=1.,
                           faces={"z-":{"temperature_K":300.}})))
    assert abs(sum(thermal["environment_W"])/result["total_W"]-1)<1e-6
    tops.append(thermal["temperature_K"][-1])
delta = fine["centroid_m"][2]-coarse["centroid_m"][2]
assert abs(tops[1]-tops[0]-delta*fine["total_W"]/1.6e-15)<1e-9
assert .46e-9<delta<.48e-9
print(json.dumps(dict(octant_W=fine["total_W"],centroid_change_nm=delta*1e9,
                      top_change_K=tops[1]-tops[0])))


# Return temperatures to nine optical sites from sixteen transfer cubes.
from os_photonics.volume_feedback import steady_volume

law = dict(device,cells=[dict(c,dn_dK=0.,dk_dK=.002) for c in device["cells"]])
case = dict(optical=dict(optical,device=law,octant_heat=True),
            grid=dict(grid,k_W_mK=1.,faces={"z-":{"temperature_K":300.}}),
            reference_K=300,valid_K=[299,301],max_steps=8,tolerance_K=1e-9,power_tolerance_W=1e-15)
state = steady_volume(case)
assert state["status"]=="converged"
assert [len(g) for g in state["transfer_groups"]]==[8]+[1]*8
assert len(state["indices"])==len(state["site_power_W"])==9
assert abs(sum(state["site_power_W"])-state["mapping"]["total_W"])<1e-20
field = state["thermal_temperature_K"]
for i,site in enumerate(state["optical_sites"]):
    expected = (field[0]+field[1])/2 if i==0 else field[2+site["octant"][2]]
    assert abs(state["returned_temperature_K"][i]-expected)<1e-9
    assert abs(state["indices"][i][1]-(.07+.002*(expected-300)))<3e-12
assert state["indices"][2][1]>state["indices"][1][1]
assert abs(state["history"][-1]["pairing_error_W_K"])<1e-20
print(json.dumps(dict(site_K=state["returned_temperature_K"],power_W=state["mapping"]["total_W"])))


# Signed sensitivity of a pair of thermal experiments to distributed loss.
# Top with a cold bottom minus bottom with a cold top.
indices = [c["ijk"] for c in device["cells"]]
weights = [[z + .5*(j % 2) - .75 for j in range(8)] for z in range(2)]
screen = solve(dict(device, refine_ijk=[], spatial_check=True, absorption_goal=True,
                    goal_weights=weights))["result"]["diagnostics"]["spatial"]
assert screen["status"] == "exceeds_tolerance"
assert screen["goal"]["weighted"] and screen["goal"]["linear_solve_resolved"]
assert abs(screen["goal"]["closure_nm2"]) < 1e-9
work = [c["absorption_work_nm2"] for c in screen["cells"]]
assert work[0] < -2 and work[1] > 2 and 0 < sum(work) < .06

def end_difference(targets):
    request = dict(optical, device=dict(device, refine_ijk=targets), octant_heat=bool(targets))
    mapped = solve(dict(task="volumegrid", optical=request, grid=grid))["result"]
    assert mapped["status"] == "mapped"
    assert abs(mapped["mapped_W"]/mapped["total_W"]-1) < 1e-10
    ends = []
    for sink, read in (("z-", -1), ("z+", 0)):
        mesh = dict(mapped["grid"], k_W_mK=1., faces={sink: {"temperature_K":300.}})
        solution = physics(dict(kind="thermal", grid=mesh))
        assert abs(sum(solution["environment_W"])/mapped["total_W"]-1) < 1e-6
        ends.append(solution["temperature_K"][read])
    return ends[0]-ends[1]


changes = [end_difference(t) for t in ([], indices[:1], indices[1:], indices)]
factor = optical["irradiance_W_m2"] * 1e-18 * 80e-9 / 1.6e-15
assert abs(changes[-1]-changes[0]-factor*sum(work)) < 1e-9
assert changes[1] < 0 < changes[0] < changes[3] < changes[2]
print(json.dumps(dict(signed_work_nm2=work, end_differences_K=changes,
                      joint_change_K=factor*sum(work))))


# Heterogeneous carrier cells versus an explicit independent half-pitch input.
laws = [dict(n=[1.5+i/20,.02+i*.005],dn_dK=0.,dk_dK=.001*(-1)**i) for i in range(8)]
bits = [[i>>2,(i>>1)&1,i&1] for i in range(8)]
split = dict(device, basis="incident",direction=[.6,0,.8],polarization=[.8,0,-.6],
             nodes=4,cells=[dict(ijk=[0,0,0],octant_laws=laws)],refine_ijk=[[0,0,0]])
direct = dict(split, pitch_nm=20,origin_nm=[10]*3,refine_ijk=[],
              cells=[dict(law,ijk=b) for b,law in zip(bits,laws)])
receiver = dict(case["grid"],shape=[1,1,2])
def coupling(config, enable):
    return steady_volume(dict(case,grid=receiver,
                         optical=dict(optical,device=config,octant_heat=enable)))


a, b = coupling(split,True), coupling(direct,False)
assert a["status"] == b["status"] == "converged"
assert a["mapping"]["source_ijk"] == b["mapping"]["source_ijk"] == bits
for j, law in enumerate(laws):
    assert abs(a["site_power_W"][j]-b["mapping"]["source_power_W"][j])<1e-20
    temp = b["thermal_temperature_K"][j%2]
    assert abs(a["returned_temperature_K"][j]-temp)<1e-9
    assert abs(a["indices"][j][1]-law["n"][1]-law["dk_dK"]*(temp-300))<2e-12
try:
    coupling(split,False)
except ValueError as error:
    assert "octant_laws" in str(error)
else:
    raise AssertionError("lost child materials")
print(json.dumps(dict(heterogeneous_W=a["mapping"]["total_W"],
                      carrier_temperatures_K=a["thermal_temperature_K"])))


# Nonuniform material conversion on a homogeneous thermal block.
# Verify every FV cell by independent separable Laplacian eigenfunctions.
def discrete_block(mesh):
    from math import cos, sin, pi
    nx,ny,nz = mesh["shape"]
    h = mesh["spacing_m"][0]
    rhs = [g*h*h for g in mesh["generation_W_m3"]]  # k = 1 W/(m K)
    out = [0.]*len(rhs)
    for i in range(nx):
        for j in range(ny):
            for l in range(nz):
                a,b,c = pi*i/nx,pi*j/ny,pi*(l+.5)/nz
                lam = 6-2*(cos(a)+cos(b)+cos(c))
                # Odd reflection about the fixed-temperature z- face.
                # Even reflection about all five insulated faces.
                basis = [cos(a*(x+.5))*cos(b*(y+.5))*sin(c*(z+.5))
                         for z in range(nz) for y in range(ny) for x in range(nx)]
                alpha = sum(u*v for u,v in zip(basis,rhs))/(lam*sum(u*u for u in basis))
                out = [v+alpha*u for v,u in zip(out,basis)]
    return out


def check_tensor_heat(split,refine,unity=False):
    from pathlib import Path
    data = json.loads(Path(__file__).with_name("cube_conversion.json").read_text())
    data["optical"]["octant_heat"] = split
    if unity:
        del data["optical"]["local_conversion"]
    if refine:
        data["grid"].update(shape=[8,8,4],spacing_m=[1e-8]*3)
    mapped = solve(data)["result"]
    assert mapped["status"]=="mapped"
    mesh = mapped["grid"]
    power = mapped["mapped_W"]
    thermal = physics(dict(kind="thermal",grid=dict(mesh,k_W_mK=1.,
                           faces={"z-":{"temperature_K":300.}})))
    T = [v-300 for v in thermal["temperature_K"]]
    reference = discrete_block(mesh)
    error = max(abs(v-u) for v,u in zip(T,reference))
    assert len(T)==len(reference) and error<1e-8
    assert abs(sum(thermal["environment_W"])/power-1)<1e-6
    count = mesh["shape"][0]*mesh["shape"][1]
    mean = sum(T[-count:])/count
    moment = power*(mapped["mapped_centroid_m"][2]-mesh["origin_m"][2])
    assert abs(mean-moment/(80e-9)**2)<1e-8
    print("Tensor temperature",split,refine,unity,power,max(T),mean,error)
    return power,max(T),mean

parent = check_tensor_heat(False,False)
children = check_tensor_heat(True,False)
finer = check_tensor_heat(True,True)
all_heat = check_tensor_heat(True,False,True)
assert abs(parent[0]-children[0])+abs(finer[0]-children[0])<1e-20
assert abs(finer[2]-children[2])<1e-8
assert children[1]<.0508<min(parent[1],finer[1])
assert all_heat[1]>.1


# Infer heat split using two normalized Physics temperature responses.
from pathlib import Path
from os_photonics.heat_split import peak


def cube_rise(x,y,refine=False):
    case = json.loads(Path(__file__).with_name("cube_conversion.json").read_text())
    if refine:
        case["grid"].update(shape=[8,8,4],spacing_m=[1e-8]*3)
    case["optical"]["local_conversion"]["fractions"] = [[x]*4,[y]]
    output = solve(case)["result"]
    assert output["status"]=="mapped"
    field = physics(dict(kind="thermal",grid=dict(output["grid"],k_W_mK=1.,
                         faces={"z-":{"temperature_K":300.}})))
    return output["mapped_W"],[T-300 for T in field["temperature_K"]]


templates = [cube_rise(1,0),cube_rise(0,1)]
inverse = dict(source="synthetic two-region calorimetry, 4x4x2 x-fastest",
               total_W=1e-9,absorbed_W=[p for p,_ in templates],
               rise_K_per_W=[[v/p for v in T] for p,T in templates])
for error,expected in ((None,.00792739),(.0002,.00456052),(.002,.00641379)):
    probes = [] if error is None else [dict(index=28,saturated=False,
        rise_K=[.00436052267-error,.00436052267+error])]
    limits = peak(dict(inverse,probes=probes))
    assert abs(limits["minimum"]["peak_K"]-.004353664)<1e-8
    assert abs(limits["maximum"]["peak_K"]-expected)<1e-8
    # Re-solve both engines with the actual inferred heat fractions.
    for key in ("minimum","maximum"):
        end = limits[key]
        p,T = cube_rise(*end["fractions"])
        assert abs(p-1e-9)<1e-20
        assert abs(max(T)-end["peak_K"])<1e-8
        if error is not None:
            assert abs(T[28]-.00436052267)<error+1e-8
    print("Thermal split",error,limits)

# Keep probe precision fixed while changing the calorimeter error.
for radius,expected in ((.05,.00499598),(.1,.00543866)):
    probes = [dict(index=28,saturated=False,rise_K=[.00416052267,.00456052267])]
    limits = peak(dict(inverse,total_W=[(1-radius)*1e-9,(1+radius)*1e-9],probes=probes))
    assert abs(limits["maximum"]["peak_K"]-expected)<1e-8
    for key in ("minimum","maximum"):
        end = limits[key]
        p,T = cube_rise(*end["fractions"])
        assert abs(p/1e-9-1)<=radius+1e-9
        assert abs(max(T)-end["peak_K"])<1e-8
        assert abs(T[28]-.00436052267)<=.00020001
    print("Calorimeter interval",radius,limits)

# Before observing, compare simultaneous bounded-error hypotheses.
choices = [dict(weights=[[j,1/len(ids)] for j in ids],error_K=.0002)
           for ids in ([28],[24,25,28,29],list(range(16,32)))]
scores = peak(dict(inverse,candidates=choices))["scores"]
for option,score,expected in zip(choices,scores,[.000413443,.000522552,.003573725]):
    assert abs(score["ambiguity_K"]-expected)<1e-8
    common = score["common_rise_K"]
    probe = dict(weights=option["weights"],rise_K=[common-.0002,common+.0002],saturated=False)
    fitted = peak(dict(inverse,probes=[probe]))
    gap = fitted["maximum"]["peak_K"]-fitted["minimum"]["peak_K"]
    assert abs(gap-score["ambiguity_K"])<1e-10
    for u,expected_peak in zip(score["first_shares"],score["peaks_K"]):
        powers = inverse["absorbed_W"]
        total,T = cube_rise(u*1e-9/powers[0],(1-u)*1e-9/powers[1])
        assert abs(max(T)-expected_peak)<1e-8
        assert abs(sum(T[i]*w for i,w in option["weights"])-common)<.00020001
print("Probe footprints",scores)

# Fix the physical detector and its observed interval before changing mesh.
from os_photonics.heat_split import footprint
for resolution in (1,2):
    geometry = dict(frame="bench",origin_m=[-2e-8,-6e-8,-2e-8],
                    shape=[4*resolution,4*resolution,2*resolution],spacing_m=[2e-8/resolution]*3)
    weights = footprint(geometry,[-2e-8,-2e-8,0],[2e-8,2e-8,2e-8])
    assert sum(w>1e-10 for i,w in weights)==4*resolution**3
    signals = templates if resolution==1 else [cube_rise(1,0,True),cube_rise(0,1,True)]
    probe = dict(weights=weights,rise_K=[.003758850306,.004158850306],saturated=False)
    data = dict(inverse,probes=[probe],rise_K_per_W=[[v/p for v in T] for p,T in signals])
    result = peak(data)
    high = result["maximum"]
    assert abs(high["peak_K"]-(.004613303 if resolution==1 else .005202109))<1e-8
    power,field = cube_rise(*high["fractions"],refine=resolution==2)
    assert abs(max(field)-high["peak_K"])<1e-8
    assert abs(sum(w*field[i] for i,w in weights)-.003958850306)<.00020001
    print("Fixed physical probe",resolution,high)
