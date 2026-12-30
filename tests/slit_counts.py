"""Fixed projection checks against exact intensities, dark imbalance and sign replay."""
from os_photonics.slit_counts import project,infer
from os_photonics.utilities import guide


def channel(z,w):
    counts = [[int(50*abs(z+ref)**2+.5)+13,int(50*abs(z-ref)**2+.5)+61]
              for ref in (2,2j,-2,-2j)]
    return dict(weight=w,reference=2,events_per_unit=100,counts=counts,saturated=False)


q = dict(source="synthetic",stationary=True,independent_poisson=True,alpha=.05,
         channels=[channel(1+2j,[1,0]),channel(2-1j,[0,2])])
r = project(**q)
assert r["estimate"]==1 and r["amplitudes"]==[[1,2],[2,-1]]
assert project(**dict(q,alpha=.001))["radius"]>r["radius"]
for bad in (dict(stationary=False),dict(independent_poisson=False),
            dict(channels=[dict(q["channels"][0],saturated=True)]),
            dict(channels=[channel(1,[0,0])])):
    try:
        project(**dict(q,**bad))
    except ValueError:
        continue
    raise AssertionError("accepted invalid counts")
request = guide("slit_counts")["example"]
out = infer(**request)
assert out["sign"]=="negative" and 6.56e-7<out["counts"]["radius"]<6.57e-7
