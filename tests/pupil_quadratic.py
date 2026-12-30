from os_photonics.pupil_quadratic import enclose

case = dict(source="interface",kind="synthetic",anchor_nm=500,offsets_nm=[-5,2,9],
            stack=dict(substrate_n=1.5),angle_deg=[0,0],panels=1)
for pol in ("s","p"):
    for a,b in enclose(**case,polarization=pol):
        assert a<=.96<=b and b-a<1e-7
for change in [dict(angle_deg=[45,45],stack=dict(substrate_n=.5)),
               dict(stack=dict(substrate_n=1.5,layers=[dict(n=2,thickness_nm=1e10)]))]:
    assert enclose(**dict(case,**change),polarization="p")==[[0.,1.]]*3
try:
    enclose(**case,polarization="s",scale_range=[.99,1])
except ValueError:
    pass
else:
    raise AssertionError("uncertain scale")
print("Interface, cutoff, phase and scale checks passed")

# Within each asymmetric half-hat, reconstruct the two exact
# spectral moments from segment masses, centroids and variances.
from os_photonics.pupil_quadratic import QuadraticProfile
knots = [-5,2,9,20]
model = QuadraticProfile(source="test",kind="synthetic",center_nm=[500,500],
                         knots=[[x,0,1] for x in knots],segments=7)
for i,z in enumerate(knots):
    deltas = [x-z for j,x in enumerate(knots) if abs(i-j)==1]
    width = sum(map(abs,deltas))
    m1 = sum(abs(x)*x/3 for x in deltas)/width
    m2 = sum(abs(x)*x*x/6 for x in deltas)/width
    first = second = 0.
    for (area,center,_),variance in zip(model.hats[i],model.variances[i]):
        displacement = sum(center)/2-500-z
        first += float(area)*displacement
        second += float(area)*(displacement**2+float(variance))
    assert abs(first-m1)<1e-12 and abs(second-m2)<1e-11
