"""Map synthetic damped-pulse bins into an insulated OS Physics grid."""
from math import isclose
from os_photonics.yee3d import solve
from os_physics import solve as physics

cell = dict(epsilon_r=2,sigma_S_m=2e4,lorentz=[
    dict(omega_rad_s=3e15,gamma_s_inv=2e14,delta_epsilon=1.2)])
case = dict(source="synthetic pulse",shape=[6]*3,steps=80,pitch_nm=50,courant=.5,
            drives=[dict(ijk=[3,3,3],axis="x",J_A_m2=[1e14,-1e14]+[0]*78)],
            probes=[],cells=[dict(cell,ijk=p) for p in [[3,2,3],[2,3,3]]],
            absorber=dict(layers=4,strength=10),
            heat=dict(origin_m=[1e-6,0,0],end_steps=[2,10,40,80],fractions=[.2,.8]))
out = solve(**case)
heat = out["heat"]
grid = dict(heat["grid"],k_W_mK=1.,capacity_J_m3K=1e6)
assert grid["shape"]==[2,2,1] and isclose(grid["origin_m"][0],1.1e-6)
log = heat["generation_history"]
times = log["optical"]["times_s"]
state = physics(dict(kind="thermal",grid=grid,generation_history=log,
                     times_s=times,initial_K=[300]*4))
energy = state["generation_history"]["optical"]["cell_J"]
print(energy,heat["heat_J"],state["temperature_K"])
assert energy[0]==energy[3]==0
for i,f in enumerate(heat["fractions"]):
    assert isclose(energy[i+1],f*out["cells"][i]["dissipated_J"],rel_tol=1e-12)
assert isclose(sum(energy),heat["heat_J"],rel_tol=1e-12)
assert isclose(sum(t-300 for t in state["temperature_K"])*1e6*(50e-9)**3,
               heat["heat_J"],rel_tol=1e-8)

# Two independent pulses. Split the first material bin and place the second
# pulse so late that adding optical dt to its start would round back to it.
dt = out["dt_s"]
ticks = [0.,dt,10*dt,1.,10.,11.]
clock = dict(times_s=ticks,pulse_starts_s=[0.,10.])
case["heat"]["clock"] = clock
train = solve(**case)["heat"]
assert train["heat_J"]==2*heat["heat_J"]
assert train["generation_history"]["optical"]["generation_W_m3"][0]==log["optical"]["generation_W_m3"][0]
budget = physics(dict(kind="thermal",grid=dict(grid,k_W_mK=1e-12),
                      generation_history=train["generation_history"],
                      times_s=ticks,initial_K=[300]*4))["generation_history"]["optical"]
print(budget["interval_J"])
assert budget["interval_J"][3]==0
assert isclose(budget["interval_J"][-1],heat["heat_J"],rel_tol=1e-12)
for a,b in zip(energy,budget["cell_J"]):
    assert isclose(2*a,b,rel_tol=1e-12)
for starts in ([0.,dt],[11.]):
    clock["pulse_starts_s"] = starts
    try:
        solve(**case)
    except ValueError as exc:
        assert "complete" in str(exc)
    else:
        raise AssertionError("truncated or overlapping thermal pulse")
