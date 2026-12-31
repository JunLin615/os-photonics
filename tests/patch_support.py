"""Synthetic nonconforming grid, optical power, plate and independent thermal checks."""
import json
import numpy as np
from numpy.testing import assert_allclose as close
from os_photonics import patch_support as support

args = support.example()
before = json.dumps(args)
s = support.solve(**args)
assert s["status"]=="converged" and len(s["history"])>=2
assert json.dumps(args)==before
json.dumps(s,allow_nan=False)
o,ledger = s["optical"],s["ledger"]
g = s["grid"]
shape = tuple(g["shape"][::-1])
step = np.array(g["spacing_m"])
pitch = o["pitch_nm"]*1e-9
origin = np.array(g["origin_m"])-args["origin_m"]
index = np.indices(shape)[::-1].reshape(3,-1).T
low = origin+step*index
high = low+step
heat = np.zeros(len(low))

# Brute force volume intersections with every target, independently of
# the tensor product mapping. Sum only the fraction on the receiver.
def add(a,b,power):
    intersection = np.maximum(np.minimum(high,b)-np.maximum(low,a),0)
    q = np.prod(intersection,axis=1)*power/np.prod(b-a)
    heat[:] += q
    return q.sum()

deep = lateral = old = 0.
for kji,v in np.ndenumerate(o["window_W"]):
    i,j,k = np.array(kji[::-1])+[*o["first"],0]
    a = pitch*np.array([i,j,k])
    p = add(a,a+pitch,v)
    if k>=3:
        deep += p
    elif -1<=i<3 and -1<=j<2:
        old += p
    else:
        lateral += p
for part,w in zip(o["parts"],o["part_W"]):
    close(add(np.array(part["low_nm"])*1e-9,np.array(part["high_nm"])*1e-9,w),w)
close(heat,np.array(g["generation_W_m3"])*np.prod(step),atol=1e-25)
close([old,lateral,deep],[ledger[k] for k in ("original_window_W","added_lateral_W","added_depth_W")])
assert deep>old and lateral>old and ledger["tail_W"]>0 and ledger["fringe_W"]>0
# Full-plane work independent of the cell heat bookkeeping.
net = sum(row["fine"]["source_W"]-row["fine"]["states"]["total"]["vacuum_W"]
          for row in o["results"])
close(net,heat.sum()+ledger["unassigned_W"],rtol=1e-7)
close(ledger["support_W"],old+lateral+deep+ledger["unassigned_W"])
print("old, lateral, deep, omitted, mismatch W",old,lateral,deep,
      ledger["unassigned_W"],net-heat.sum()-ledger["unassigned_W"])

# Steady finite-volume fluxes and independent bottom bath. k = 1 W/(m K).
T = np.array(s["thermal"]["temperature_K"]).reshape(shape)
flux = np.zeros(shape)
for axis,h in enumerate(step[::-1]):
    current = np.diff(T,axis=axis)*np.prod(step)/h**2
    flux -= np.diff(current,axis=axis,prepend=0.,append=0.)
bath = 2*(T[-1]-300)*step[0]*step[1]/step[2]
flux[-1] += bath
close(flux.ravel(),heat,atol=1e-18)
close(bath.sum(),heat.sum(),rtol=1e-8)
close(bath.sum(),ledger["removed_W"],rtol=1e-8)
close([ledger["thermal_balance_W"],ledger["boundary_input_W"]],0.,atol=1e-18)
close(s["history"][-1]["proposal_K"][-2:],
      [T[1].mean(),(5*T[1].mean()+45*T[2:].mean()*7)/320])

# Plane stress with a common equibiaxial strain and edge restraint.
m = s["mechanics"]
t0,t1 = np.array(s["used_K"][-2:])-300
A,B = 80e9*40e-9/.75,40e9*320e-9/.75
strain = (A*3e-5*t0+B*1e-5*t1)/(A+B+1e4)
close(m["strain"],strain)
close(m["balance_N_m"],0,atol=1e-16)
close(m["stress_Pa"][0],80e9/.75*(strain-3e-5*t0))
close(sum(b["low_nm"][0]+b["high_nm"][0] for b in o["boxes"])/2,(18+61.5)*(1+strain),rtol=1e-13)
eps = complex(*o["lines"][0]["support"][0]["epsilon_r"])
close(eps,(np.sqrt(1.69+.12j)+(.002+.0002j)*t0+m["stress_Pa"][0]*1e-11)**2,rtol=1e-13)
print("bath W, strain, stress Pa",bath.sum(),strain,m["stress_Pa"])
for restraint,expected in [(0.,.001),(2*(A+B),.001/3)]:
    free = support._mechanics([dict(l,alpha_per_K=.0001) for l in args["support_laws"]],
                              [310.,310.],np.array([40e-9,320e-9]),dict(restraint_N_m=restraint))
    close(free["strain"],expected)

failure = support.solve(**dict(args,max_omitted_W=1e-9))
assert failure["status"]=="outside_window_budget" and "thermal" not in failure
coarse = support.solve(**dict(args,case=dict(args["case"],nodes=12)))
assert coarse["status"]=="unresolved_optical" and "thermal" not in coarse
print("12 to 24", [x["max_change"] for x in coarse["optical"]["results"]])
for bad in (dict(grid=dict(g,shape=[1,1,1],generation_W_m3=0)),
            dict(grid=dict(args["grid"],shape=[8,6,3])),
            dict(mount=dict(args["mount"],restraint_N_m=-1))):
    with np.testing.assert_raises(ValueError):
        support.solve(**dict(args,**bad))
