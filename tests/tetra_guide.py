"""Synthetic scalar guides. Installed Python with NumPy and SciPy."""
from copy import deepcopy
import json
import math
import subprocess
import sys

import numpy as np
from scipy.optimize import brentq

from os_photonics import tetra_mesh
from os_photonics import tetra_guide as tg


def make(nx, shift=0., width=2000., core=False, height=2000.):
    xs = [shift+i*width/nx for i in range(nx+1)]
    ys = [i*height/nx for i in range(nx+1)]
    labels = [[["core" if core and nx//4 <= i < 3*nx//4 else "glass"]
               for _ in range(nx)] for i in range(nx)]
    return tetra_mesh.box(axes_nm=[xs,ys,[0,10]],regions=labels)


def basis(mesh, f=200.e12, **kw):
    return tg.modes(mesh=mesh, boundary="zmin", frequency_Hz=f, count=3,
                    n=dict(glass=1.5,core=1.54), **kw)


def matrix(a,b):
    return np.asarray(tg.overlap(left=a,right=b)["matrix"]) @ [1,1j]


# Continuum sine-sine comparison and nondispersive group derivative.
exact = math.sqrt(1.5**2 - 2*(299792458/200.e12/4.e-6)**2)
values = []
for nx in (4,8,16):
    b = basis(make(nx))
    values.append(b["neff"][0])
    np.testing.assert_allclose(b["group_index"], 2.25/np.array(b["neff"]), rtol=2.e-13)
print("box neff", values, exact)
assert values[0] < values[1] < values[2] < exact and exact-values[2] < .001

# Finite slab, even cos in core matched to sinh in both claddings.
k = 2*math.pi*200.e12*1.e-9/299792458
V = 2000*k*math.sqrt(1.54**2-1.5**2)
def mismatch(u):
    w = math.sqrt(V**2-u**2)
    return u*math.tan(u)-w/math.tanh(w)
u0 = brentq(mismatch,0,math.pi/2-1.e-9)
target = math.sqrt(1.54**2-(u0/(2000*k))**2-(math.pi/(8000*k))**2)
slab = [basis(make(nx,width=8000.,height=8000.,core=True),
              min_neff=1.5)["neff"][0] for nx in (8,16,24)]
print("finite slab",slab,target)
assert slab[0] < slab[1] < slab[2] < target and target-slab[2] < .0001

# Dispersive, heterogeneous cells against independent centered frequency steps.
m = make(8,core=True)
ref = basis(m,dn_dHz=dict(glass=3.e-16,core=-1.e-16))
def propagation(df):
    f = 200.e12+df
    n = dict(glass=1.5+3.e-16*df,core=1.54-1.e-16*df)
    return f*tg.modes(mesh=m,boundary="zmax",frequency_Hz=f,n=n,count=1)["neff"][0]
np.testing.assert_allclose(ref["group_index"][0],
                           (propagation(1.e9)-propagation(-1.e9))/2.e9, rtol=1.e-8)

# Different grids, registration, independent phase gauges and zero extension.
a,b = basis(make(5)),basis(make(6,shift=123.,width=1700.))
np.testing.assert_allclose(matrix(a,a), np.eye(3), atol=1.e-13)
t = matrix(a,b)
assert np.linalg.svd(t,compute_uv=False)[0] < 1
np.testing.assert_allclose(t, matrix(b,a).T.conj(), atol=1.e-13)
assert abs(tg.overlap(left=a,right=b)["common_nm2"]-1700*2000)<1.e-7
phase = np.exp(1j*np.array([.3,-2.,1.]))
rot = deepcopy(b)
z = (np.array(b["field_nm_inv"]) @ [1,1j])*phase
rot["field_nm_inv"] = np.stack([z.real,z.imag],axis=-1).tolist()
np.testing.assert_allclose(matrix(a,rot),phase.conj()[:,None]*t,atol=1.e-13)
assert not matrix(a,basis(make(4,shift=2000.))).any()

# Two different arrival times, then projection from two to one mode.
case = tg.example()
case["sections"][0]["count"] = 2
case["sections"][1]["mesh"] = make(6,shift=123.,width=1700.)
case["lines"] = case["lines"][:1]
case["lines"][0]["incident_sqrt_W"] = [[.6,0],[0,.8]]
row = tg.solve(**case)["lines"][0]
assert 0 < row["unmatched_J"] < row["input_J"]
assert abs(row["residual_J"]) < 1.e-23
assert len(row["packets"]) == 3
print("2 to 1",row["output_J"],row["unmatched_J"])
# Cut the retained basis entirely, then remove the second frequency.
case = tg.example()
case["sections"][1].update(min_neff=1.5,materials=case["sections"][1]["materials"][:1])
res = tg.solve(**case)
assert res["status"] == "partial"
assert [r["status"] for r in res["lines"]] == ["no_retained_mode","missing_frequency"]
for r in res["lines"]:
    assert math.isclose(r["excluded_J"],70.e-12) and r["section"] == 1

# Analytic quarter-beat and independent midpoint integration with fractional flight.
case = tg.example()
for s in case["sections"]:
    s["length_nm"] = 0.
g = tg.solve(**case)["covered_gates"][0]
assert math.isclose(g["beat_J"],1.e-10/math.pi,rel_tol=1.e-13)
run = [sys.executable,"-BI","-m","os_photonics.tetra_guide"]
source = subprocess.check_output(run+["--example"])
data = json.loads(subprocess.check_output(run,input=source))
assert data["status"] == "computed"
a,b = data["lines"]
x,y = [r["packets"][0] for r in (a,b)]
lo = max(x["start_s"],y["start_s"])
assert 150.e-15 < lo < 151.e-15
hi = 25.e-12
u,v = [complex(*p["received_sqrt_W"]) for p in (x,y)]
t = lo+(np.arange(4096)+.5)*(hi-lo)/4096
direct = (hi-lo)*np.mean(abs(u+v*np.exp(-2j*np.pi*1.e10*t))**2)
direct += abs(v)**2*(lo-y["start_s"])+abs(u)**2*(lo-x["start_s"])
observed = data["covered_gates"][0]["received_J"]
print("delay and gate",lo,observed,direct)
assert math.isclose(direct,observed,rel_tol=1.e-8)

for bad in ("receiver","launch","duplicate","negative"):
    case = tg.example()
    if bad == "receiver":
        case["lines"][0]["receiver"] = [[1.,1.]]
    if bad == "launch":
        case["lines"][0]["incident_sqrt_W"] *= 2
    if bad == "duplicate":
        case["lines"] *= 2
    if bad == "negative":
        case["sections"][0]["length_nm"] = -1
    try:
        tg.solve(**case)
    except ValueError:
        continue
    raise AssertionError(bad)
