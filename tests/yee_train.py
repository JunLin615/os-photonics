"""Compare a regenerated optical train against an independent thermal recurrence."""
from math import isclose, exp, expm1
from os_photonics.yee3d import train, solve
from os_physics import solve as physics

case = dict(source="synthetic",shape=[6]*3,steps=80,pitch_nm=50,courant=.5,
            drives=[dict(ijk=[3,3,3],axis="x",J_A_m2=[1e15,-1e15]+[0]*78)],
            probes=[],cells=[dict(ijk=[3,2,3],epsilon_r=2,sigma_S_m=2e4)],
            absorber=dict(layers=4,strength=10,method="pml"),
            heat=dict(origin_m=[0]*3,end_steps=[2,10,40,80],fractions=[.8]))
thermal = dict(k_W_mK=1.,capacity_J_m3K=1e6,faces={"x-":dict(temperature_K=300.)})
pulse = dict(current_scale=1.,cooling_s=[0.,1e-9])
request = dict(request=case,reference_K=300.,initial_K=[300.],valid_K=[290.,500.],
               slopes=[dict(epsilon_r_K_inv=.01,sigma_S_m_K=500.)],thermal=thermal,
               pulses=[pulse,pulse,dict(pulse,current_scale=.5)],integrator="exponential")
result = train(**request)
assert result["status"]=="computed"
rise = peak = 0.
dx = case["pitch_nm"]*1e-9
capacity = 1e6*dx**3
G = 2*dx
for run in result["pulses"]:
    cell = dict(case["cells"][0],epsilon_r=2+.01*rise,sigma_S_m=2e4+500*rise)
    drive = dict(case["drives"][0],J_A_m2=[x*run["current_scale"] for x in case["drives"][0]["J_A_m2"]])
    expected = solve(**dict(case,cells=[cell],drives=[drive]))["heat"]
    assert isclose(run["optical"]["heat"]["heat_J"],expected["heat_J"],rel_tol=1e-11)
    log = expected["generation_history"]["optical"]
    times = log["times_s"]
    for i,(a,b) in enumerate(zip(times,times[1:])):
        power = log["generation_W_m3"][i][0]*dx**3
        assert isclose(run["heating"]["intervals"][i]["input_J"],power*(b-a),rel_tol=1e-10)
        z = -(b-a)*G/capacity
        rise = rise*exp(z)-power/G*expm1(z)
        peak = max(peak,rise)
        assert abs(run["heating"]["history_K"][i+1][0]-300-rise)<1e-9
    rise *= exp(-1e-9*G/capacity)
    assert abs(run["cooling"]["temperature_K"][0]-300-rise)<1e-9
assert abs(result["sampled_peak_K"]-300-peak)<1e-9
print([r["optical"]["heat"]["heat_J"] for r in result["pulses"]],peak+300)
stopped = train(**dict(request,valid_K=[290.,300.01]))
assert stopped["status"]=="temperature_out_of_range" and len(stopped["pulses"])==1

# Same energy over one long thermal interval misses the actual heating peak.
clock = dict(pulse_starts_s=[0.],times_s=[0.,1e-8])
coarse = solve(**dict(case,heat=dict(case["heat"],clock=clock)))["heat"]
avg = physics(dict(kind="thermal",grid=dict(coarse["grid"],**thermal),initial_K=[300.],
                   generation_history=coarse["generation_history"],times_s=clock["times_s"],
                   integrator="exponential"))
first = result["pulses"][0]
assert isclose(avg["intervals"][0]["input_J"],first["optical"]["heat"]["heat_J"],rel_tol=1e-12)
print(avg["temperature_K"],first["heating"]["temperature_K"])
assert avg["temperature_K"][0]-300 < .2*(first["heating"]["temperature_K"][0]-300)

# Material order differs from the Physics x-fastest box, with two gaps.
import json
reversed_cells = [case["cells"][0],dict(case["cells"][0],ijk=[2,3,3])]
two = dict(case,cells=reversed_cells,heat=dict(case["heat"],fractions=[.8,.2]))
pair = train(**dict(request,request=two,initial_K=[301.,302.,303.,304.],
                    slopes=request["slopes"]*2,pulses=[pulse,pulse]))
json.dumps(pair,allow_nan=False)
assert pair["status"]=="computed"
for run in pair["pulses"]:
    for c,i in zip(run["optical"]["cells"],[1,2]):
        assert isclose(c["epsilon_r"],2+.01*(run["initial_K"][i]-300))

# Shifted grid, 1/4 and 3/4 overlap in x, half in y, extended in z.
substrate = dict(shape=[2,2,2],frame="bench",origin_m=[112.5e-9,75e-9,100e-9],
                 spacing_m=[50e-9,50e-9,100e-9])
# z=150..200 nm lies entirely in the lower thermal layer.
weights = [.125,.375,.125,.375,0.,0.,0.,0.]
extended = dict(request,substrate=substrate,initial_K=list(range(300,308)),
                thermal=dict(k_W_mK=1.,capacity_J_m3K=1e6,contacts=[[0,4,1e-8]]),
                pulses=[pulse,pulse])
out = train(**extended)
assert out["status"]=="computed"
for row in out["pulses"]:
    energy = row["optical"]["heat"]["heat_J"]
    received = row["heating"]["generation_history"]["optical"]["cell_J"]
    average = sum(w*t for w,t in zip(weights,row["initial_K"]))
    print(average,energy,received)
    assert abs(row["material_K"][0]-average)<1e-10
    assert all(abs(x/energy-w)<1e-12 for x,w in zip(received,weights))
    assert isclose(sum(received),energy,rel_tol=1e-12)
assert isclose(sum(out["temperature_K"])-sum(extended["initial_K"]),
               out["heat_J"]/(2*capacity),rel_tol=1e-10)
try:
    train(**dict(extended,substrate=dict(substrate,shape=[1,2,2])))
except ValueError as exc:
    assert "cover" in str(exc)
else:
    raise AssertionError("truncated substrate accepted")
