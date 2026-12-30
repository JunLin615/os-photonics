"""Translated coherent heating of an absorbing biaxial film."""
import json
from os_photonics import solve
from os_photonics.subcell import periodic_strip
from os_physics import solve as thermal

case = solve({"task": "examples"})["crystalheat"]
for index, phase in enumerate(([1, 0], [0, 1])):
    case["orders"][1]["jones"][0] = phase
    result = solve(case)["result"]
    heat = result["volume"]
    assert heat["status"] == "mapped"
    flux = sum(o["A"] for o in result["rays"])/2
    assert abs(heat["total_W"]/heat["incident_W"]-flux) < 3e-7
    data = periodic_strip(heat, k_W_mK=1., bath_K=300.)
    answer = thermal(data["problem"])
    rise = [t-300 for t in answer["temperature_K"]]
    nx, _, nz = data["problem"]["grid"]["shape"]
    assert abs(sum(answer["environment_W"])/heat["total_W"]-1) < 1e-6
    mean = sum(rise[:nx])/nx
    predicted = (100e-9-heat["centroid_z_m"]-heat["shift_z_m"])*heat["total_W"]/(1.2e-6*1e-5)
    assert abs(mean-predicted) < 1e-8
    if not index:
        first = rise
        assert max(first[:nx])-min(first[:nx]) > 1e-3
    else:
        shift = nx//8
        residual = max(abs(t-rise[(i//nx)*nx+(i-shift)%nx]) for i, t in enumerate(first))
        assert residual < 1e-7
        print(json.dumps(dict(total_W=heat["total_W"], mean_K=mean, peak_K=max(rise),
                              translation_K=residual, centroid_shift_m=heat["shift_z_m"])))

# Same absorbed W, different standing-wave profiles. The mirror changes
# only the optical load. The back of the film is always thermally sunk.
layer = dict(bias_axis=[0, 0, 1], n_plus=[1.6, .01], n_minus=[1.5, .04],
             n_parallel=1.55, thickness_nm=425)
model = dict(case, wavelength_nm=600, stack=dict(layers=[layer], substrate_n=1),
             source="synthetic biased return", intervals=128)
means = []
for gap in (75, 225):
    port = solve(dict(task="crystalports", mirror_gap_nm=gap, **model["stack"],
                      source=model["source"], wavelength_nm=600))["result"]["return_port"]
    loss = port["component_deficits_W_m"][0]
    order = dict(m=0, jones=[[1, 0], [0, 0]], normal_W_m2=1e7/loss)
    previous = None
    for nz in (8, 16, 32):
        request = dict(model, mirror_gap_nm=gap, orders=[order],
                       volume=dict(model["volume"], shape=[4, nz]))
        out = solve(request)["result"]
        heat = out["volume"]
        assert abs(out["rays"][0]["A"]-loss) < 1e-10
        assert heat["status"] == "mapped" and abs(heat["total_W"]/1.2e-4-1) < 1e-6
        problem = periodic_strip(heat, k_W_mK=1., bath_K=300.)["problem"]
        answer = thermal(problem)
        assert abs(sum(answer["environment_W"])/heat["total_W"]-1) < 1e-6
        mean = sum(answer["temperature_K"][:4])/4-300
        predicted = (212.5e-9-heat["centroid_z_m"]-heat["shift_z_m"])*heat["total_W"]/1.2e-11
        assert abs(mean-predicted) < 1e-7
        error = abs(heat["shift_z_m"])
        assert previous is None or error < .3*previous
        previous = error
        print(json.dumps(dict(gap_nm=gap, cells=nz, loss=loss, total_W=heat["total_W"],
                              centroid_m=heat["centroid_z_m"], mapping_m=error, rise_K=mean)))
    means.append(mean)
assert .39 < means[1]-means[0] < .40

# Unaligned optical and thermal interfaces. One whole period, centered
# at z=0. Keep the same stack and incident phases on both depth grids.
pair = json.loads('{"task":"crystalheat","stack":{"layers":[{"bias_axis":[1,2,-3],"n_plus":[1.6,0.01],"n_minus":[1.5,0.04],"n_parallel":1.55,"thickness_nm":1425},{"axis":[1,-3,2],"n_e":1.5,"n_o":[1.6,0.05],"thickness_nm":500}],"substrate_n":1},"source":"synthetic","orders":[{"m":1,"normal_W_m2":100000000,"jones":[[0.7071067811865476,0],[0,0.7071067811865476]]},{"m":0,"normal_W_m2":70000000,"jones":[[1,0],[0,0]]}],"volume":{"center_m":[0,0,0],"shape":[8,4],"length_y_m":0.001,"loss_atol":0.00001},"period_nm":879.767511383775,"wavelength_nm":600,"integral":true,"intervals":4}')
blind = solve(pair)["result"]["volume"]
pair["align_depth"] = True
previous = None
for nz in (4,8):
    pair["volume"]["shape"][1] = nz
    result = solve(pair)["result"]
    heat = result["volume"]
    assert len(result["depth_segments"]) == nz+1 and len(heat["layer_W"]) == 2
    assert abs(sum(heat["layer_W"])-heat["total_W"])<1e-13
    power = heat["power_W"]
    if previous is None:
        residual = max(abs(x-y) for x,y in zip(blind["power_W"],power))
        assert .00022<residual<.00023
    else:
        for i,watt in enumerate(previous):
            j = i + 8*(i//8)
            assert abs(watt-power[j]-power[j+8])<1e-13
    previous = power
    problem = periodic_strip(heat,k_W_mK=10.,bath_K=300.)["problem"]
    answer = thermal(problem)
    assert abs(sum(answer["environment_W"])/heat["total_W"]-1)<1e-6
    nx = problem["grid"]["shape"][0]
    rise = sum(answer["temperature_K"][:nx])/nx-300
    resistance = 1/(10*pair["period_nm"]*1e-9*pair["volume"]["length_y_m"])
    ideal = (962.5e-9-heat["centroid_z_m"])*heat["total_W"]*resistance
    mapped = ideal-heat["shift_z_m"]*heat["total_W"]*resistance
    assert abs(mapped-rise)<1e-6
    print("Aligned crystal",nz,heat["total_W"],heat["shift_z_m"],rise,ideal,residual)

# A time average with degree +0.6i. Compare against an independent
# mixture of quadrature and opposite-quadrature illumination states.
pair["volume"]["shape"] = [8,4]
def temperatures(request):
    result = solve(request)["result"]
    heat = result["volume"]
    problem = periodic_strip(heat,k_W_mK=10.,bath_K=300.)["problem"]
    return heat["power_W"], thermal(problem)["temperature_K"]

partial = dict(pair,coherence=dict(source="synthetic modal factors",
                                   amplitudes=[[[1,0],[0,0]],[[0,.6],[.8,0]]]))
mixed = temperatures(partial)
pair["orders"][1]["jones"][0] = [0,1]
plus = temperatures(pair)
pair["orders"][1]["jones"][0] = [0,-1]
minus = temperatures(pair)
for x,y,z,eps in zip(mixed,plus,minus,[1e-13,1e-6]):
    assert max(abs(a-.8*b-.2*c) for a,b,c in zip(x,y,z))<eps
a = mixed[0][:8]
assert .003891<max(a)-min(a)<.003893
print("Partial coherence",max(a)-min(a),max(mixed[1]))

from os_photonics.thermal_fringe import infer

pair["orders"][1]["jones"][0] = [1,0]
def at_degree(a,b):
    factors = [[[1,0],[0,0]],[[a,b],[(1-a*a-b*b)**.5,0]]]
    return temperatures(dict(pair,coherence=dict(source="synthetic",amplitudes=factors)))[1]

control = at_degree(.3,.6)
inputs = dict(source="synthetic common thermometer zero",independent_K=at_degree(0,0),
              real_K=temperatures(pair)[1],imaginary_K=plus[1],holdout=2)
readings = [(i,control[i]+.075,.002) for i in (0,8,4,12)]
few = infer(**inputs,readings_K=readings[:2])
fit = infer(**inputs,readings_K=readings)
assert few["imaginary"][1]-few["imaginary"][0]>1.6
for key,value in (("real",.3),("imaginary",.6)):
    lo,hi = fit[key]
    assert lo<value<hi and .039<hi-lo<.041
lo,hi = fit["temperature_K"]
assert lo<control[2]<hi and hi-lo<.006
assert infer(**inputs,readings_K=readings+[(0,control[0],.002)])["status"]=="no_witness"
print("Thermal degree",few["imaginary"],fit,control[2])

# Test model discrepancy. Equal-width surface probes with fixed support.
from os_photonics.strip_temperature import surface

probe = dict(pair,coherence=dict(source="synthetic",amplitudes=[
    [[1,0],[0,0]],[[.3,.6],[.55**.5,0]]]))
for scale in (1,2,4):
    probe["volume"]["shape"] = [8*scale,4*scale]
    heat = solve(probe)["result"]["volume"]
    args = dict(k_W_mK=10.,bath_K=300.,probes=16)
    field = surface(heat,**args)
    short = surface(heat,harmonics=32,**args)
    t = field["temperature_K"]
    assert max(abs(v-u) for v,u in zip(t,short["temperature_K"]))<=short["tail_K"]+field["tail_K"]
    assert abs(sum(t)/16-field["mean_K"])<1e-10
    assert field["tail_K"]<5e-6
    if scale==1:
        assert .0016<max(abs(v-u) for v,u in zip(t,control[:16]))<.0018
    print("Strip continuum",scale,field["mean_K"],field["tail_K"],t[0]-t[8])
different = [(i,t[i]+.075,.002) for i in (0,8,4,12)]
wrong = infer(**inputs,readings_K=different)
assert .42<wrong["real"][0]<wrong["real"][1]<.47
assert wrong["temperature_K"][1]<t[2]-.1
print("Coarse model apparent coherence",wrong["real"],wrong["temperature_K"],t[2])

from os_photonics.strip_temperature import optical_surface

probe["surface_kernel"] = True
probe["align_depth"] = False
probe["volume"]["shape"] = [8,4]
direct = optical_surface(solve(probe)["result"],**args)
values = direct["temperature_K"]
assert abs(direct["mean_K"]-311.8385426632)<1e-7
assert -.079<values[0]-values[8]<-.078
assert .0038<max(abs(a-b) for a,b in zip(t,values))<.004
probe["align_depth"] = True
probe["volume"]["shape"] = [2,8]
check = optical_surface(solve(probe)["result"],**args)
assert max(abs(a-b) for a,b in zip(check["temperature_K"],values))<1e-9

def surface_at(x,y):
    c = dict(source="synthetic",amplitudes=[[[1,0],[0,0]],[[x,y],[(1-x*x-y*y)**.5,0]]])
    return optical_surface(solve(dict(probe,coherence=c))["result"],**args)["temperature_K"]

recovered = infer(**dict(inputs,independent_K=surface_at(0,0),real_K=surface_at(1,0),
                          imaginary_K=surface_at(0,1)),readings_K=different)
assert recovered["real"][0]<.3<recovered["real"][1]
assert recovered["imaginary"][0]<.6<recovered["imaginary"][1]
print("Direct surface",direct["mean_K"],values[0]-values[8],recovered)

# Translate the actual probe apertures by four positions. The second
# order minus the first is -1. Each scan has its own additive zero.
from os_photonics.thermal_fringe import registered

reference = surface_at(1,0)
def shifted(row,bias):
    return [(i,row[(i+4)%16]+bias,.0002) for i in (0,4,8,12)]

registration = dict(source="synthetic displaced array",independent_K=surface_at(0,0),
                    real_K=reference,imaginary_K=surface_at(0,1),readings_K=shifted(values,.075),
                    holdout=2,period_nm=probe["period_nm"],order_difference=-1)
free = registered(**registration)
assert free["real"][0]<-.66 and free["real"][1]>.66
assert free["apparent"]["real"][0]>.59 and free["apparent"]["imaginary"][1]<-.29
fixed = registered(**registration,reference_K=shifted(reference,-.032))
offset, = fixed["offset_nm"]
assert offset[0]<probe["period_nm"]/4<offset[1] and offset[1]-offset[0]<.5
for key,v in (("real",.3),("imaginary",.6)):
    lo,hi = fixed[key]
    assert lo<v<hi and hi-lo<.006
print("Thermal registration nm",offset,fixed["real"],fixed["imaginary"])
