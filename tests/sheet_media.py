"""Two conducting interfaces with unequal transparent half spaces and spacer."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics.sheet_heat import stack

data = runpy.run_path(str(Path(__file__).with_name("sheet_stack.py")))
args,pairs,x,z = (data[k] for k in ("args","pairs","x","z"))
uniform = stack(**args)
coarse = stack(**dict(args,media_n=[1]*4,max_iterations=1))
assert coarse["status"]=="unresolved" and all(layer["heat"] is None for layer in coarse["layers"])
same = stack(**dict(args,media_n=[1]*4,max_iterations=500))
print(same["residual_V_m"])
assert same["status"]=="converged"
for old,new in zip(uniform["layers"],same["layers"]):
    np.testing.assert_allclose(new["surface_E_V_m"],old["surface_E_V_m"],atol=2e-12)
media = [1,1.6,1.35]
def field(n,axis,value):
    a = np.zeros((2,1,7),complex)
    a[axis,0] = value
    return dict(args["front"],n=n,ex=pairs(a[0]),ey=pairs(a[1]))

for m in [0,1,2,3]:
    h = np.sqrt(np.square(media)-(.6*m)**2+0j)
    wave = np.exp(2j*np.pi*m*x/7)
    for axis,y in enumerate((np.square(media)/h,h)):
        a,b,c = y
        phase = np.exp(2j*np.pi*h[1]*94/420)
        # Solve directly for outgoing reflection, gap waves and transmission.
        r,p,q,t = np.linalg.solve([[1,-1,-1,0],[0,phase,1/phase,-1],
                                   [-a-1,-b,b,0],[0,b*phase,-b/phase,-c-2]],
                                  [-1,.3j,1-a,(2-c)*.3j])
        sheets = [dict(s,admittance_S=[v/z,0]) for s,v in zip(args["sheets"],[1,2])]
        result = stack(**dict(args,front=field(1,axis,wave),back=field(1.35,axis,.3j*wave),
                              media_n=media,sheets=sheets,gaps_nm=[94]))
        assert result["status"]=="converged"
        for layer,e in zip(result["layers"],[1+r,t+.3j]):
            np.testing.assert_allclose(layer["surface_E_V_m"][axis][0],pairs(e*wave),atol=1e-12)
            np.testing.assert_allclose(layer["flux_drop_W"],layer["absorbed_W"],rtol=1e-10,atol=0)
        print(m,axis,result["absorbed_W"],result["flux_drop_W"])
single = stack(**dict(args,back=None,media_n=media[:2],sheets=sheets[:1],gaps_nm=[]))
assert single["status"]=="converged"
