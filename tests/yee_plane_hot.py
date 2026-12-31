"""Check transient plane sampling across D-preserving jumps and against disk."""
import io
import json
import numpy as np
from os_photonics.yee3d import C, directions, project, record, solve, train

waves = [450.,600.]
planes = [dict(axis=a,index=i) for a,i in zip("xyz",[3,2,3])]
readout = dict(planes=planes,wavelengths_nm=waves,gates=[[0,12],[0,2],[2,12]])
probes = [dict(axis="x",ijk=[3,y,z]) for y in (2,3) for z in (3,4)]
case = dict(source="synthetic switch",shape=[6,5,7],steps=12,pitch_nm=50,courant=.5,
            drives=[dict(probes[2],J_A_m2=[1e15,-1e15]+[0]*10)],probes=probes,
            cells=[dict(ijk=[3,2,3],epsilon_r=2,sigma_S_m=2e4)],
            absorber=dict(layers=3,strength=10,method="pml"),block_x=3,
            heat=dict(origin_m=[0]*3,end_steps=[2,12],fractions=[.8]))
stream = io.BytesIO()
record(case,planes=planes,output=stream)
stream.seek(0)
cold = project(stream,wavelengths_nm=waves)
request = dict(case,plane_readout=readout)
direct = solve(**request)["plane_spectrum"]["gates"][0]
assert direct["planes"]==cold["planes"]
for invalid in (dict(gates=[[0,13]]),dict(wavelengths_nm=[10.]),dict(planes=[dict(axis="y",index=5)])):
    with np.testing.assert_raises(ValueError):
        solve(**dict(case,plane_readout=dict(readout,**invalid)))

def complex_field(plane,key):
    a = np.asarray(plane[key])
    return a[...,0]+1j*a[...,1]

opts = dict(request=request,reference_K=300.,initial_K=[300.],valid_K=[290.,500.],
            slopes=[dict(epsilon_r_K_inv=.1,sigma_S_m_K=500.)],
            thermal=dict(k_W_mK=1.,capacity_J_m3K=1e6),
            pulses=[dict(current_scale=1.,cooling_s=[0.])]*2,integrator="exponential")
assert train(**opts)["pulses"][0]["optical"]["plane_spectrum"]["gates"][0]==direct
hot = train(**opts,feedback=True)
json.dumps(hot,allow_nan=False)
assert hot["status"]=="computed"
for run in hot["pulses"]:
    optical = run["optical"]
    full,left,right = optical["plane_spectrum"]["gates"]
    split = directions(full,index=1.)  # Algebra only, the planes cross the inclusion.
    for p,a,b,s in zip(full["planes"],left["planes"],right["planes"],split["planes"]):
        for key in ("E_V_s_m","H_A_s_m"):
            f = complex_field(p,key)
            error = complex_field(a,key)+complex_field(b,key)-f
            assert np.linalg.norm(error)<1e-13*np.linalg.norm(f)
        for j,line in enumerate(s["lines"]):
            x,y = [line[d]["total_J_Hz"] for d in ("forward","backward")]
            assert abs(x-y+line["unresolved_J_Hz"]-p["flux_J_Hz"][j])<1e-12*(x+y)

    # Ex on four edges around the voxel. Probe times are *after* each switch.
    # The effective normalised edge permittivity is (3+epsilon_r)/4.
    after = np.mean([p["E_V_m"] for p in optical["probes"]],axis=0)
    before = after.copy()
    ratio = (3+optical["changes"][0]["cells"][0]["epsilon_r"])/(3+optical["cells"][0]["epsilon_r"])
    assert ratio>1.001
    before[1] *= ratio
    mid = .5*(before+np.r_[0.,after[:-1]])
    dt = optical["dt_s"]
    phase = 2j*np.pi*C*dt/(1e-9*np.array(waves))
    for gate in (full,left,right):
        window = np.arange(*gate["indices"])
        expected = dt*np.exp(np.outer(phase,window+.5))@mid[window]
        got = complex_field(gate["planes"][2],"E_V_s_m")[:,0,3,2]
        np.testing.assert_allclose(got,expected,rtol=1e-12)
    print(ratio,full["planes"][2]["flux_J"],got)
