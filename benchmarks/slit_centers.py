"""Independent center monitoring under unequal complex block drift."""
import sys
import json
from slit_moments import fields,np,guide,solve


def challenge(export=False):
    rng = np.random.default_rng(741112)
    def frame(y):
        counts = [[int(rng.poisson(1e12*abs(y+s*ref)**2/2+d))
                   for s,d in ((1,40),(-1,70))] for ref in (2,2j,-2,-2j)]
        return dict(reference=2,events_per_unit=10**12,counts=counts,saturated=False)

    a,b = (.13,.041,-.14,.057),(-.09,-.034,.13,-.052)
    gain = [.993*np.exp(.013j),1.009*np.exp(-.011j)]
    anchor = .81*np.exp(-.09j)
    for optics,gradient in ((a,.001),(b,.001),(b,0)):
        m,y,f = fields(optics,gradient,48,14)
        for drift in (2e-6,2e-4):
            receiver = guide("slit_counts")["example"]
            del receiver["alpha"]
            receiver.update(common_phase_deg=.001,common_amplitude_error=1e-5)
            receiver["study"]["source"] = "synthetic monitored centers, gradient %g"%gradient
            rows = receiver["study"]["readings"]
            case = dict(receiver=receiver,pilot=[frame(v) for v in m],alpha=.05/6,
                        matched=True,drift=drift,modulus_cap=1.1)
            center = dict(stable=True,pilot=frame(anchor),
                          blocks={row["group"]:frame(anchor*g) for row,g in zip(rows[::2],gain)})
            w = np.array([complex(*r["weight"]) for r in rows])
            for i,(row,v) in enumerate(zip(rows,y)):
                sign = 1 if i<2 else -1
                row["frame"] = frame(v*gain[i//2]*(1+.8*drift*np.exp(.7j*sign)))
            if export:
                print(json.dumps(dict(case,center=center),indent=2))
                return
            truth = w@y/m[0]/sum(abs(w))
            invalid = solve(**case)
            result = solve(**case,center=center)
            def fraction(d,v):
                return float(abs(v-complex(*d["center"]))/d["radius"])
            errors = [fraction(result[k],v) for k,v in
                      zip(("first","second","projection"),(m[1]/m[0],m[2]/m[0],truth))]
            bounds = result.get("receiver",{}).get("conditional_N")
            accepted = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=f<=bounds[1])
            print(optics,gradient,drift,"disk fractions",errors,"force",f,bounds,
                  "pass",bool(accepted and max(errors)<=1),
                  "invalid shared",fraction(invalid["projection"],truth),invalid["status"])


if __name__=="__main__":
    challenge(sys.argv[1:]==["--export"])
