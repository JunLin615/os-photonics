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

from os_photonics.pupil_gauge_moments import solve as preserve
trial = dict(inputs,order=3,powers_by_state=[[.2,.2],[.3,.3]],standards_x=[0])
del trial["core_powers"]
for powers in ([[.2,.2],[.3,.3]],[[.2,.2],[.1,.5]],[[.5,.5],[0,0]]):
    result = preserve(**dict(trial,powers_by_state=powers))
    coeff = list(map(F,result["coefficients"]))
    # Even redundant state moments should leave a nonzero polynomial.
    assert coeff[0]==0 and coeff[-1]!=0
    for l,h in powers:
        for k in range(4):
            mean = sum(a*((F(str(l))+F(str(h))) if (i+k)%2==0 else
                          (F(str(h))-F(str(l))))/(i+k+1+(i+k)%2) for i,a in enumerate(coeff))
            assert mean==0
print("Per-state moment preservation with dependent and missing channels checked")
