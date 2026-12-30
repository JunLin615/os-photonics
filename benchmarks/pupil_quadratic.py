"""Second-order spectral/angle envelopes, #7 comment 8226964257."""
import numpy as np
from math import sin,radians
from os_photonics.pupil_profile import Profile
from os_photonics.pupil_quadratic import enclose
from os_photonics.pupil_stokes import SharedMonitor
from pupil_analyzer import matrix
from pupil_wings import design,offsets


def sample(pol,angle,n):
    h = sin(radians(angle))**2
    x,w = np.polynomial.legendre.leggauss(n)
    values = np.zeros(4)
    for i in range(3):
        for t,weight in zip((x+1)/2,w/2):
            y = matrix(532+offsets[i]+16*t,1,h,pol)*weight
            values[i] += y*(1-t)
            values[i+1] += y*t
    values[[0,-1]] *= 2
    return values


if __name__=="__main__":
    keys = SharedMonitor(**design)._geometry([2,2])[2]
    for n in (4,8):
        old = Profile(source="synthetic",kind="synthetic",knots=[[x,0,1] for x in offsets],
                      center_nm=[532,532],segments=n,missing_fraction=0)
        ratios = []
        max_error = 0.
        for pol,a,b in keys:
            optics = dict(stack=design["stack"],angle_deg=[a,b],polarization=pol,panels=4)
            base = np.array(old.components(**optics),float)
            lo,hi = np.array(enclose(source="synthetic",kind="synthetic",offsets_nm=offsets,
                                     anchor_nm=532,segments=n,**optics)).T
            ratios.extend((hi-lo)/(base[1]-base[0]))
            for angle in np.linspace(a,b,5):
                truth = sample(pol,angle,20)
                max_error = max(max_error,max(abs(truth-sample(pol,angle,12))))
                assert np.all((lo<=truth)&(truth<=hi))
                assert np.all((base[0]<=truth)&(truth<=base[1]))
        print(n,len(ratios),sum(x<1 for x in ratios),min(ratios),np.median(ratios),max(ratios),max_error,flush=True)

    # End-to-end comparison registered after the angle-wise test,
    # issue #7 comment 8227028396.
    from pupil_isolate import cases, check, solve
    for j,case,ref in cases():
        result = solve(**case,core_order=2)
        assert result["core_order"]==2 and len(result["spectrum"]["fit_vertices"])==(492,456)[j]
        print(j,end=" ")
        check(result,ref)
