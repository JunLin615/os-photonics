"""Offline field maps against full-volume samples and signed Parseval flux."""
from tempfile import TemporaryFile
import numpy as np
from os_photonics.yee3d import solve,record,project,C

n = 9
case = dict(source="synthetic",shape=[4,5,6],pitch_nm=45,courant=.52,steps=n,
            drives=[dict(ijk=[2,2,3],axis=i,J_A_m2=[1e13,-1e13]+[0]*(n-2)) for i in "xyz"],
            cells=[],probes=[],absorber=dict(method="pml",layers=2,strength=8),
            block_x=2,disk=True)
planes = [dict(axis=i,index=1) for i in "xyz"]
buf = TemporaryFile()
result = record(case,planes=planes,output=buf)
assert result==solve(**case)
dt = result["dt_s"]
freq = np.arange(1,n//2+1)/(dt*n)
buf.seek(0)
maps = project(buf,wavelengths_nm=C*1e9/freq)
buf.seek(0)
line = project(buf,wavelengths_nm=[C*1e9/freq[0]])
assert line["planes"][0]["E_V_s_m"][0]==maps["planes"][0]["E_V_s_m"][0]
buf.close()

# Independent full-volume interpolation by successive pair averages.
history = []
previous = np.zeros((3,*case["shape"]))
for step in range(1,n+1):
    drives = [dict(d,J_A_m2=d["J_A_m2"][:step]) for d in case["drives"]]
    full = solve(**dict(case,steps=step,drives=drives,save_fields=True,disk=False))
    fields = []
    for name in ("E_V_m","H_A_m"):
        for a in full[name]:
            a = np.asarray(a)
            for j,count in enumerate(case["shape"]):
                if a.shape[j]>count:
                    a = (np.take(a,range(count),axis=j)+np.take(a,range(1,count+1),axis=j))/2
            fields.append(a)
    values = np.asarray(fields)
    history.append(np.concatenate([.5*(previous+values[:3]),values[3:]]))
    previous = values[:3]
for i,p in enumerate(maps["planes"]):
    u,v = (i+1)%3,(i+2)%3
    grid = np.asarray(history).transpose(0,1,i+2,u+2,v+2)[:,:,1]
    fields = grid[:,[u,v,u+3,v+3]]
    direct = np.fft.ifft(fields,axis=0)*dt*n
    spectra = direct[1:len(freq)+1]*np.exp(1j*np.pi*freq*dt)[:,None,None,None]
    for key,a in zip(("E_V_s_m","H_A_s_m"),(spectra[:,:2],spectra[:,2:])):
        pairs = np.asarray(p[key])
        delta = pairs[...,0]+1j*pairs[...,1]-a
        assert np.linalg.norm(delta)<1e-13*np.linalg.norm(a)
    ex,ey,hx,hy = direct[0].real
    dc = np.sum(ex*hy-ey*hx)*(45e-9)**2
    flux = (dc+sum(p["flux_J_Hz"]))/(n*dt)
    print(p["basis"],p["flux_J"],flux)
    assert abs(flux-p["flux_J"])<1e-13*abs(flux)

# Restore E at both boundaries before forming midpoint samples.
from io import BytesIO
from os_photonics.yee3d import directions,MU
files = []
previous = None
for stop in (1,6,None):
    state = BytesIO() if stop else None
    part = BytesIO()
    out = record(case,planes=planes,output=part,resume=previous,stop_step=stop,checkpoint=state)
    if state:
        state.seek(0)
    previous = state
    files.append(part.getvalue())
assert out==result
assert project(list(map(BytesIO,files)),wavelengths_nm=C*1e9/freq)==maps
for broken in (files[1:],files[:-1],files[::-1],files+files):
    try:
        project(list(map(BytesIO,broken)),wavelengths_nm=[500])
    except ValueError:
        pass
    else:
        raise AssertionError("accepted incomplete or reordered record")

for p,q in zip(maps["planes"],directions(maps,index=1.)["planes"]):
    for expected,row in zip(p["flux_J_Hz"],q["lines"]):
        positive,negative = (row[key]["total_J_Hz"] for key in ("forward","backward"))
        assert abs(positive-negative+row["unresolved_J_Hz"]-expected)<1e-13*(positive+negative+abs(expected))

# Independent Maxwell plane waves via 3D cross products, both polarizations.
medium = 1.5
nu,nv = 12,16
x,y = np.indices((nu,nv))
phase = np.exp(2j*np.pi*(x/nu-y/nv))
tangent = np.array([.8,-.6,0])
s = np.array([.6,.8,0])
E,H = np.zeros((2,3,nu,nv),complex)
for sign,te,tm in [(1,2j,1),(-1,-3,.5j)]:
    k = .6*tangent+[0,0,.8*sign]
    electric = te*s+tm*np.cross(s,k)*sign/.8
    magnetic = np.cross(k,electric)*medium/(MU*C)
    E += electric[:,None,None]*phase
    H += magnetic[:,None,None]*phase

def pairs(a):
    return np.stack((a.real,a.imag),axis=-1)[None].tolist()

wavelength = medium*.6*100/np.hypot(1/nu,1/nv)
plane = dict(axis="z",index=0,basis=["x","y"],E_V_s_m=pairs(E[:2]),H_A_s_m=pairs(H[:2]))
data = dict(request=dict(pitch_nm=100),planes=[plane],wavelengths_nm=[wavelength])
row = directions(data,index=medium)["planes"][0]["lines"][0]
for key,te,tm in [("forward",2j,1),("backward",-3,.5j)]:
    f = np.asarray(row[key]["E_V_s_m"])[:,1,-1]
    np.testing.assert_allclose((f[:,0]+1j*f[:,1])/np.sqrt(nu*nv),[te,tm],rtol=1e-13)
    target = 2*nu*nv*1e-14*medium/(MU*C)*(.8*abs(te)**2+abs(tm)**2/.8)
    assert abs(row[key]["total_J_Hz"]/target-1)<1e-13
    print(key,target)
