"""Map synthetic damped-pulse bins into an insulated OS Physics grid."""
from math import isclose
from os_photonics.yee3d import solve
from os_physics import solve as physics

cell = dict(epsilon_r=2,sigma_S_m=2e4,lorentz=[
    dict(omega_rad_s=3e15,gamma_s_inv=2e14,delta_epsilon=1.2)])
out = solve(source="synthetic pulse",shape=[6]*3,steps=80,pitch_nm=50,courant=.5,
            drives=[dict(ijk=[3,3,3],axis="x",J_A_m2=[1e14,-1e14]+[0]*78)],
            probes=[],cells=[dict(cell,ijk=p) for p in [[3,2,3],[2,3,3]]],
            absorber=dict(layers=4,strength=10),
            heat=dict(origin_m=[1e-6,0,0],end_steps=[2,10,40,80],fractions=[.2,.8]))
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
