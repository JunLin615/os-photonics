"""Independent polar force and the archived four-channel phase cycle."""
import json
import sys
from slit_commands import challenge as cycle
from slit_mask_budget import recordings,np
from os_photonics.utilities import guide
from os_photonics.slit_pair_force import compare


def paired(case,force,ratio,prefix):
    for link in (False,True):
        result = compare(**case,common_drive=link)
        if "conditional_N" not in result:
            print(*prefix,link,result["status"],result["reason"])
            continue
        report = result.get("common_drive",result["direct"]["drive"])
        valid = abs(complex(*report["center"])-ratio)<=report["radius"]
        a,b = result["family"]["slit"]["receiver"]["conditional_N"]
        c,d = result["direct"]["force"]["conditional_N"]
        e,f = result["conditional_N"]
        print(*prefix,link,result["status"],valid,e<=force<=f,
              b-a,d-c,f-e,b<0 or a>0,d<0 or c>0,f<0 or e>0)


def challenge(export=False,archive=False,common=False,predict=False,collect=None):
    rng = np.random.default_rng(761301)
    low = np.random.default_rng(761308)
    def frame(v):
        raw = [[int(low.poisson(1e8*abs(v+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
               for r in (1,1j,-1,-1j)]
        return dict(reference=1,events_per_unit=1e8,counts=raw,saturated=False)
    fixed,ratio,f = cycle(False,first_gradient=.001)
    control,z,f0 = cycle(False,first_gradient=0)
    record = guide("slit_counter")["example"]
    assert z==ratio and fixed==record
    drives = [ratio,-ratio]
    if predict:
        drives.extend([.6+.3j,-.4-.6j])
    for index,actual in enumerate(drives):
        sign = (1,-1,None,None)[index]
        if index==2:
            rng = np.random.default_rng(761313)
        for args,bounds,method,tag,good,counts,x,force in recordings(rng,ratio=actual):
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
            if collect is not None:
                collect(index,g,N,good,x,force,case)
                continue
            if predict:
                old = compare(**case)
                new = compare(**case,predict_drive=True)
                print(index,g,N,good,old["status"],new["status"],force,end=" ")
                for branch in (old,new):
                    a,b = branch["family"]["slit"]["receiver"]["conditional_N"]
                    print(a,b,a<=force<=b,b<0 or a>0,end=" ")
                c,d = new["direct"]["force"]["conditional_N"]
                print(c,d,c<=force<=d,d<0 or c>0,new.get("gap_N"),new.get("conditional_N"))
                continue
            if common:
                paired(case,force,sign*ratio,(sign,g,N,"base"))
                if sign==1:
                    anchor = .87*np.exp(-.15j)
                    args["drive"].update(forward=frame(anchor),reverse=frame(anchor*ratio))
                    paired(case,force,ratio,(sign,g,N,"weak"))
                continue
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
    challenge("--export" in sys.argv,"--archive" in sys.argv,"--common" in sys.argv,"--predict" in sys.argv)
