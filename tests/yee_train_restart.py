"""Hot continuation before, on and after jumps with PML, poles and gated receivers."""
from io import BytesIO
import numpy as np
from os_photonics.yee3d import advance, project_train, solve, train

case = dict(source="synthetic two pulses",shape=[6,5,7],steps=12,pitch_nm=50,courant=.5,
            drives=[dict(ijk=[3,3,3],axis="x",J_A_m2=[1e15,-1e15]+[0]*10)],
            probes=[dict(ijk=[3,3,3],axis="x")],save_fields=True,
            cells=[dict(ijk=[3,2,3],epsilon_r=2,sigma_S_m=2e4,
                        lorentz=[dict(omega_rad_s=2e15,gamma_s_inv=4e13,delta_epsilon=.7)])],
            absorber=dict(layers=2,strength=10,method="pml"),block_x=3,disk=True,
            heat=dict(origin_m=[0]*3,end_steps=[2,8,12],fractions=[.8]),
            plane_readout=dict(planes=[dict(axis=a,index=3) for a in "xyz"],
                               wavelengths_nm=[450.,600.],gates=[[0,12],[0,2],[2,12]]))
args = dict(request=case,reference_K=300.,initial_K=[300.],valid_K=[290.,500.],
            slopes=[dict(epsilon_r_K_inv=.1,sigma_S_m_K=500.,
                         lorentz=[dict(omega_rad_s=1e12,gamma_s_inv=1e11,delta_epsilon=.01)])],
            thermal=dict(k_W_mK=1.,capacity_J_m3K=1e6),
            pulses=[dict(current_scale=s,cooling_s=[0.,1e-12]) for s in (1.,-.6)],
            integrator="exponential",feedback=True,source_steps=[5],
            peak_limit=dict(source="test",max_K=350.,sample_error_K=.01))
expected = train(**args)
assert expected["status"]=="computed"
state = None
files = []
for pulse,k in [(0,1),(0,2),(0,5),(0,7),(1,3),(1,8),(1,11)]:
    out = BytesIO()
    files.append(BytesIO())
    paused = train(**args,resume=state,stop_at=(pulse,k),output=out,plane_stream=files[-1])
    assert paused["status"]=="paused" and paused["pulse_index"]==pulse and paused["completed_steps"]==k
    out.seek(0)
    state = out
with np.testing.assert_raises(ValueError):
    train(**dict(args,source_steps=[4]),resume=state)
state.seek(0)
files.append(BytesIO())
actual = train(**args,resume=state,plane_stream=files[-1])
assert actual==expected
# Independent adiabatic single-cell energy balance across both pulses.
np.testing.assert_allclose(actual["heat_J"],(actual["temperature_K"][0]-300.)*1e6*(50e-9)**3,rtol=1e-12)
print(actual["temperature_K"],actual["heat_J"])
cold = BytesIO()
advance(case,stop_step=4,output=cold)
cold.seek(0)
assert advance(case,resume=cold)==solve(**case)

readouts = dict(original={k:case["plane_readout"][k] for k in ("wavelengths_nm","gates")},
                other=dict(wavelengths_nm=[525.],gates=[[1,10]]))
alt = train(**dict(args,request=dict(case,plane_readout=dict(case["plane_readout"],**readouts["other"]))))
parts = [s.getvalue() for s in files]
rows = list(project_train(map(BytesIO,parts),readouts=readouts))
assert len(rows)==2
for i,row in enumerate(rows):
    for name,ref in zip(readouts,[expected,alt]):
        assert row["readouts"][name]==ref["pulses"][i]["optical"]["plane_spectrum"]
for broken in (parts[:-1],parts[1:],parts[:2]+parts):
    with np.testing.assert_raises(ValueError):
        list(project_train(map(BytesIO,broken),readouts=readouts))
