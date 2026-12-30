"""Registered synthetic coherent mask test with independent radial fields."""
import sys
import json
from radial_reference import reference, np
from os_photonics.utilities import guide
from os_photonics.slit_moments import solve


def fields(optics,gradient,n,order):
    beta,t,q,r = optics
    x,w = np.polynomial.legendre.leggauss(n)
    response = .94*np.exp(.07j)*(1+beta*x)*np.exp(1j*x*(t+x*(q+r*x)))
    mask = response*w/2
    moments = np.array([mask@(x**j) for j in range(3)])
    obs = []
    for sign in (1,-1):
        z = sign*1j*(1+8e-6)*np.exp(-1j*np.deg2rad(.0008))
        ref = reference(532,142.08,gradient,counter=z,angles_deg=90+.5*x,order=order)
        obs.extend(mask@ref["amplitude"])
        if sign==1:
            force = ref["force"]
    return moments,np.array(obs),force


def challenge(export=False):
    rng = np.random.default_rng(7041101)

    def frame(y):
        counts = [[int(rng.poisson(1e12*abs(y+s*ref)**2/2+d))
                   for s,d in ((1,40),(-1,70))] for ref in (2,2j,-2,-2j)]
        return dict(reference=2,events_per_unit=10**12,counts=counts,saturated=False)

    a,b = (.07,-.022,.09,-.06),(-.11,.028,-.12,.04)
    for optics,gradient in ((a,.001),(b,.001),(a,0)):
        m,y,f = fields(optics,gradient,32,12)
        M,Y,F = fields(optics,gradient,48,14)
        delta = max(max(abs(m-M)),max(abs(y-Y)))
        for drift in (2e-6,2e-4):
            receiver = guide("slit_counts")["example"]
            del receiver["alpha"]
            receiver.update(common_phase_deg=.001,common_amplitude_error=1e-5)
            receiver["study"]["source"] = "synthetic coherent masks, gradient %g"%gradient
            case = dict(receiver=receiver,pilot=[frame(v) for v in M],alpha=.05/6,
                        matched=True,drift=drift,modulus_cap=1.1)
            rows = receiver["study"]["readings"]
            w = np.array([complex(*r["weight"]) for r in rows])
            for row,v in zip(rows,Y):
                row["frame"] = frame(v*(1+.8*drift*np.exp(-.4j)))
            if export:
                print(json.dumps(case,indent=2))
                return
            result = solve(**case)
            truths = (M[1]/M[0],M[2]/M[0],w@Y/M[0]/sum(abs(w)))
            errors = [float(abs(truth-complex(*result[key]["center"]))/result[key]["radius"])
                      for key,truth in zip(("first","second","projection"),truths)]
            bounds = result.get("receiver",{}).get("conditional_N")
            accepted = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=F<=bounds[1])
            print(optics,gradient,drift,"refinement",delta,abs(f-F),"disk fractions",errors,
                  "force",F,bounds,"shape",result.get("shape_error"),"pass",
                  bool(accepted and max(errors)<=1 and delta<1e-9 and abs(f-F)<1e-28))


if __name__=="__main__":
    challenge(sys.argv[1:]==["--export"])
