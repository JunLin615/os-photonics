from os_photonics.pupil_gauge import solve,_bernstein
from fractions import Fraction as F

inputs = dict(offsets_nm=[-1,1],scale_nm=1,anchor_nm=500,compensation_nm=400,
              slope=.012,curvature=-.025,core_powers=["1/2","1/2"],standards_x=[-.5,0,.5],
              order=2,maximum=.1)
for k in (1,2,3,4):
    result = solve(**dict(inputs,order=k))
    c = list(map(F,result["coefficients"]))
    assert any(c)
    assert sum(a/(i+1) for i,a in enumerate(c) if not i%2)==0
    for x in map(F,inputs["standards_x"]):
        assert sum(a*x**i for i,a in enumerate(c))==0
    assert max(map(abs,_bernstein(c,32)))<=F(1,10)
    for j in range(-100,101):
        x = F(j,100)
        ratio = 1+sum(a*x**i for i,a in enumerate(c))
        eta = 400*(1+F(".012")*x-F(".025")*x*x)/(500+x)
        assert 0<eta/ratio<=1 and eta/ratio*ratio==eta
assert solve(**dict(inputs,maximum=.5))["status"]=="unresolved"
for bad in (dict(order=0),dict(standards_x=[1.01]),dict(core_powers=[0,0])):
    try:
        solve(**dict(inputs,**bad))
    except ValueError:
        continue
    raise AssertionError("invalid gauge inputs")
print("Reciprocal detector gauge, normalization and passivity checked")
