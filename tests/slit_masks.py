"""Check cell means and the sharp linear covariance defect on an uneven grid."""
from os_photonics.slit_masks import cells

edges = [-1,-.8,.2,.55,1]
q = cells(edges=edges,error=[1e-5,0],modulus_cap=1.3,lipschitz=.3)
# W(x) = 1 + 0.3 i x. Cell means for a linear function equal midpoint values.
values = [0j,0j]
for a,b,(first,second) in zip(edges,edges[1:],q["amplitudes"]):
    for k,v in enumerate((first,second)):
        assert abs(v*(b-a)-(b**(k+2)-a**(k+2))/(k+2))<1e-15
        values[k] += (b-a)*v*(1+.3j*(a+b)/2)/2
assert abs(abs(values[0]-.1j)-q["discretization"][0])<1e-15
assert abs(values[1]-1/3)<q["discretization"][1]
assert q["total"][0]>q["discretization"][0]
assert cells(edges=edges,error=[0,0],modulus_cap=1,lipschitz=0)["total"]==[0,0]
for bad in ([-1,0,0,1],[-1,.2,0,1],[0,1]):
    try:
        cells(edges=bad,error=[0,0],modulus_cap=1)
    except ValueError:
        pass
    else:
        raise AssertionError("invalid partition accepted")

# Sharp odd/even defects on a symmetric pair. The true responses
# W=t|t|/2 and W=t²/2 both have |W''|=1 a.e. and continuous slopes.
pair = dict(layout="paired",curvature=1,error=[0,0],modulus_cap=1)
q = cells(edges=[-1,0,1],**pair)
left,right = q["amplitudes"]
assert abs(1/8-(right[0]-left[0])/12-q["discretization"][0])<1e-15
assert abs(1/10-(right[1]+left[1])/12-q["discretization"][1])<1e-15
# Unequal pair widths still reproduce both moments of affine W=1+.2i x.
edges = [-1,-.7,-.4,.3,1]
q = cells(edges=edges,**dict(pair,curvature=0))
for j,truth in enumerate((.2j/3,1/3)):
    result = sum(v[j]*(b-a)*(1+.1j*(a+b))/2
                 for v,a,b in zip(q["amplitudes"],edges,edges[1:]))
    assert abs(result-truth)<1e-15
for bad in ([-1,.01,1],[-1,1]):
    try:
        cells(edges=bad,**pair)
    except ValueError:
        pass
    else:
        raise AssertionError("mismatched pair")
