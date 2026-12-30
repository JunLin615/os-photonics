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
