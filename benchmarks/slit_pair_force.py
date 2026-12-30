"""Independent polar force and the archived four-channel phase cycle."""
import json
import sys
from slit_commands import challenge as cycle
from slit_mask_budget import recordings,np
from os_photonics.utilities import guide
from os_photonics.slit_pair_force import compare


def challenge(export=False,archive=False):
    rng = np.random.default_rng(761301)
    fixed,ratio,f = cycle(False,first_gradient=.001)
    control,z,f0 = cycle(False,first_gradient=0)
    record = guide("slit_counter")["example"]
    assert z==ratio and fixed==record
    for sign in (1,-1):
        for args,bounds,method,tag,good,counts,x,force in recordings(rng,ratio=sign*ratio):
            if method!="designed":
                continue
            radius,g,N,slope,_ = tag
            if sign==1:
                assert abs(force-(f if g else f0))<=1e-28
            frames = []
            for v in bounds:
                mu = 1e16*(1+.8e-6)*(.8*v-4e-8)**2
                frames.append(dict(count=int(rng.poisson(mu+80)),dark=int(rng.poisson(800)),
                                   duration_ratio=10,scale=[1e16*(1-1e-6),1e16*(1+1e-6)],
                                   matched=True,unsaturated=True,poisson=True,stable_dark=True))
            monitor = dict(frames=frames,transfer=[5e-8]*3,common_masks=True,
                           source="synthetic difference ports")
            case = dict(family=record if g else control,direct=dict(args,alpha=.05/12,mask_monitor=monitor),
                        alpha=.0125,matched=True,force_error_N=0)
            if archive:
                if N==10**14 and g==.001 and sign==1:
                    del case["family"]
                    print(json.dumps(case,separators=(",",":")))
                    return
                continue
            if export:
                print(json.dumps(case))
                return
            result = compare(**case)
            a,b = result["family"]["slit"]["receiver"]["conditional_N"]
            c,d = result["direct"]["force"]["conditional_N"]
            print(sign,g,N,good,result["status"],result["drive_gap"],a<=force<=b,c<=force<=d,
                  a,b,c,d,force,result.get("conditional_N"),result.get("gap_N"))


if __name__=="__main__":
    challenge("--export" in sys.argv,"--archive" in sys.argv)
