"""A short heat burst under a deliberately fast synthetic thermal sink."""
from math import exp, expm1, isclose
from os_photonics.yee3d import train,solve

case = dict(source="synthetic",shape=[6]*3,steps=40,pitch_nm=50,courant=.5,
            drives=[dict(ijk=[3,3,3],axis="x",J_A_m2=[1e15,-1e15]+[0]*38)],
            probes=[dict(ijk=[3,3,3],axis="x")],
            cells=[dict(ijk=[3,2,3],epsilon_r=2,sigma_S_m=2e4)],
            absorber=dict(layers=4,strength=10,method="pml"),
            heat=dict(origin_m=[0]*3,end_steps=[40],fractions=[.8]))
args = dict(request=case,reference_K=300.,initial_K=[300.],valid_K=[290.,500.],
            slopes=[dict(epsilon_r_K_inv=.01,sigma_S_m_K=500.)],feedback=True,
            pulses=[dict(current_scale=1.,cooling_s=[0.])],integrator="exponential",
            thermal=dict(k_W_mK=1e6,capacity_J_m3K=1e6,faces={"x-":dict(temperature_K=300.)}))
coarse = train(**args)
fine = train(**args,source_steps=list(range(1,40)))
print([(r["heat_J"],r["sampled_peak_K"]) for r in (coarse,fine)])
assert isclose(coarse["heat_J"],fine["heat_J"],rel_tol=1e-12)
assert fine["sampled_peak_K"]>coarse["sampled_peak_K"]+1
row = fine["pulses"][0]
assert row["optical"]["changes"]==[]
assert row["optical"]["probes"]==coarse["pulses"][0]["optical"]["probes"]
direct = solve(**dict(case,heat=dict(case["heat"],end_steps=list(range(1,41)))))
dx = 50e-9
z = -2*direct["dt_s"]/dx**2
rise = peak = 0.
for step,(power,) in enumerate(direct["heat"]["generation_history"]["optical"]["generation_W_m3"]):
    rise = rise*exp(z)-power*dx**2/(2e6)*expm1(z)
    assert abs(row["updates"][step]["end_material_K"][0]-300-rise)<1e-9
    peak = max(peak,rise)
assert abs(fine["sampled_peak_K"]-300-peak)<1e-9
case["heat"]["end_steps"] = [10,40]
r = train(**args,source_steps=[2,7,10,12])
assert [c["step"] for c in r["pulses"][0]["optical"]["changes"]]==[10]
