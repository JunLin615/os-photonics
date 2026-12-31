"""A turn in the thermal law within one pulse, versus a matching two-step jump."""
from math import isclose
from os_photonics.yee3d import train

pole = dict(omega_rad_s=2e15,gamma_s_inv=1e14,delta_epsilon=1.5)
base = dict(epsilon_r=2,sigma_S_m=2e4,lorentz=[pole])
cell = dict(ijk=[3,2,3],**base)
case = dict(source="synthetic",shape=[6]*3,steps=2,pitch_nm=50,courant=.5,
            drives=[dict(ijk=[3,3,3],axis="x",J_A_m2=[1e15,-1e15])],
            probes=[dict(ijk=[3,3,3],axis="x")],cells=[cell],
            heat=dict(origin_m=[0]*3,end_steps=[1,2],fractions=[.8]))
rows = [dict(base,temperature_K=300),dict(temperature_K=301,epsilon_r=3,sigma_S_m=1e4,
        lorentz=[dict(omega_rad_s=1e15,gamma_s_inv=2e14,delta_epsilon=2)]),
        dict(base,temperature_K=311),dict(base,temperature_K=500)]
table = dict(source="synthetic absolute parameters",table=rows)
args = dict(request=case,reference_K=300.,initial_K=[300.],valid_K=[300.,500.],
            slopes=[table],feedback=True,pulses=[dict(current_scale=1.,cooling_s=[0.])],
            integrator="exponential",thermal=dict(k_W_mK=1.,capacity_J_m3K=1e6))
r = train(**args)
run = r["pulses"][0]
assert r["material_tables"]==[dict(cell_index=0,**table)]
rise = run["updates"][0]["end_material_K"][0]-300
assert 1<rise<11
factor = (11-rise)/10
linear = dict(epsilon_r_K_inv=factor/rise,sigma_S_m_K=-1e4*factor/rise,
              lorentz=[dict(omega_rad_s=-1e15*factor/rise,gamma_s_inv=1e14*factor/rise,
                            delta_epsilon=.5*factor/rise)])
# Restrict the equivalent extrapolated line to the single material jump.
expected = train(**dict(args,slopes=[linear]))["pulses"][0]["optical"]
o = run["optical"]
print(rise,o["modulation_J"],r["heat_J"],r["sampled_peak_K"])
assert isclose(o["changes"][0]["cells"][0]["epsilon_r"],2+factor)
assert isclose(o["modulation_J"],expected["modulation_J"],rel_tol=1e-11)
assert isclose(o["probes"][0]["E_V_m"][1],expected["probes"][0]["E_V_m"][1],rel_tol=1e-11)
assert abs(o["balance_J"])<1e-12*o["work_J"]
other = train(**dict(args,feedback=False,initial_K=[306.]))["pulses"][0]
assert other["initial_cells"][0]["epsilon_r"]==2.5
for bad in [rows[:-1],rows[::-1],rows+[dict(rows[-1],temperature_K=501,lorentz=[])],
            [dict(rows[0],epsilon_r=3)]+rows[1:],rows+[dict(rows[-1],temperature_K=501,sigma_S_m=-1)]]:
    try:
        train(**dict(args,slopes=[dict(table,table=bad)]))
    except ValueError:
        continue
    raise AssertionError(bad)
