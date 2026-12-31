"""Lock-in phase, gate partition and dynamic two-probe train versus FFT."""
import numpy as np
from os_photonics.yee3d import C, probe_spectrum, train

n = 80
dt = .5*50e-9/C
waves = [C*dt*1e9*n/j for j in (3,5)]
probes = [dict(ijk=[3,3,3],axis=a) for a in ("x","y")]
def vector(row):
    return np.array([complex(*v) for v in row["trace_V_s_m"]])

angle = 6*np.pi*np.arange(1,n+1)/n
optical = dict(status="computed",steps=n,dt_s=dt,probes=[dict(p,E_V_m=v.tolist())
               for p,v in zip(probes,(np.cos(angle),np.sin(angle)))])
lines = probe_spectrum(optical=optical,wavelengths_nm=waves)["gates"][0]["lines"]
np.testing.assert_allclose(vector(lines[0])/(n*dt),[.5,.5j],atol=1e-14)
np.testing.assert_allclose(vector(lines[1])/(n*dt),0,atol=1e-14)
with np.testing.assert_raises(ValueError):
    probe_spectrum(optical=optical,wavelengths_nm=[30])

request = dict(source="synthetic",shape=[6]*3,steps=n,pitch_nm=50,courant=.5,
    drives=[dict(probes[0],J_A_m2=[1e15,-1e15]+[0]*78)],probes=probes,
    cells=[dict(ijk=[3,2,3],epsilon_r=2,sigma_S_m=2e4)],
    absorber=dict(layers=4,strength=10,method="pml"),
    heat=dict(origin_m=[0]*3,end_steps=[2,10,40,80],fractions=[.8]))
out = train(request=request,reference_K=300.,initial_K=[300.],valid_K=[290.,500.],
    slopes=[dict(epsilon_r_K_inv=.01,sigma_S_m_K=500.)],
    thermal=dict(k_W_mK=1.,capacity_J_m3K=1e6,faces={"x-":dict(temperature_K=300.)}),
    pulses=[dict(current_scale=1.,cooling_s=[0.,1e-9])]*2,integrator="exponential",feedback=True,
    probe_readout=dict(wavelengths_nm=waves,gates=[[0,80],[0,10],[10,80]]))
assert out["status"]=="computed"
for run in out["pulses"]:
    full,left,right = run["probe_spectrum"]["gates"]
    values = np.array([row["E_V_m"] for row in run["optical"]["probes"]])
    fft = np.fft.ifft(np.roll(values,1,axis=1))*n*dt
    for i,j in enumerate((3,5)):
        z = vector(full["lines"][i])
        np.testing.assert_allclose(z,fft[:,j],rtol=1e-11)
        np.testing.assert_allclose(z,vector(left["lines"][i])+vector(right["lines"][i]),rtol=1e-11)
        print(j,z)
assert out["pulses"][0]["probe_spectrum"]!=out["pulses"][1]["probe_spectrum"]
