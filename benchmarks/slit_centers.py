"""Independent center monitoring under unequal complex block drift."""
import sys
import json
from slit_moments import fields,np,guide,solve


def acquisition(rng,steps,m,y,gradient,drift,N):
    """Acquire the masks, centers, receiver and optional axis frames in order."""
    def frame(y,N=10**12):
        counts = [[int(rng.poisson(N*abs(y+s*ref)**2/2+d))
                   for s,d in ((1,40),(-1,70))] for ref in steps]
        return dict(reference=2,events_per_unit=N,counts=counts,saturated=False)

    gain = [.993*np.exp(.013j),1.009*np.exp(-.011j)]
    anchor = .81*np.exp(-.09j)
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
    case["center"] = center
    if N is not None:
        case["axes"] = dict(real=frame(1,N),imag=frame(1j,N),stable=True)
    return case,w


def challenge(export=False,axes=False,shared=False,held=False):
    rng = np.random.default_rng(741119 if held else 741116 if axes else 741112)
    steps = (2*np.exp(1j*np.deg2rad([.4,89.1,181.3,270.7])) if axes else (2,2j,-2,-2j))
    if held:
        steps = 2*np.exp(1j*np.deg2rad([-.32,90.64,179.27,271.12]))
    a,b = (.13,.041,-.14,.057),(-.09,-.034,.13,-.052)
    if axes:
        a,b = (.12,-.026,.11,.035),(-.08,.037,-.16,-.03)
    if held:
        a,b = (.10,.029,-.13,.048),(-.14,-.035,.105,-.041)
    for optics,gradient in ((a,.001),(b,.001),(b,0)):
        m,y,f = fields(optics,gradient,48,14)
        for drift,N in ([(2e-6,10**10),(2e-6,10**11 if held else 10**13)] if axes else [(2e-6,None),(2e-4,None)]):
            case,w = acquisition(rng,steps,m,y,gradient,drift,N)
            invalid_case = dict(case)
            del invalid_case["axes" if axes else "center"]
            if shared:
                case["shared_axes"] = True
            if export:
                print(json.dumps(case,indent=2))
                return
            truth = w@y/m[0]/sum(abs(w))
            invalid = solve(**invalid_case)
            result = solve(**case)
            def fraction(d,v):
                return float(abs(v-complex(*d["center"]))/d["radius"])
            errors = [fraction(result[k],v) for k,v in
                      zip(("first","second","projection"),(m[1]/m[0],m[2]/m[0],truth))]
            bounds = result.get("receiver",{}).get("conditional_N")
            accepted = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=f<=bounds[1])
            if shared:
                ratio = result["projection"]["radius"]/result["axes"]["channelwise_radius"]
                print("radius ratio",ratio,"width pass",ratio<=.75)
            print(optics,gradient,N if axes else drift,"disk fractions",errors,"force",f,bounds,
                  "pass",bool(accepted and max(errors)<=1),
                  "invalid axes" if axes else "invalid shared",fraction(invalid["projection"],truth),invalid["status"])


if __name__=="__main__":
    held = "--held" in sys.argv
    shared = held or "--shared" in sys.argv
    challenge("--export" in sys.argv,shared or "--axes" in sys.argv,shared,held)
