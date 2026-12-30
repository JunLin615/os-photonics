"""Four independently monitored incident phases and a deliberately invalid control."""
import json
import sys
from slit_cycle import np,acquire,fields,WEIGHTS
from os_photonics.slit_counter import solve,cycle


def challenge(export,residual=False,exposure=None,joint=False,bracket=False,first_gradient=None):
    from os_photonics.slit_exposure import frames
    compare = exposure is not None
    rng = np.random.default_rng(751182 if bracket else 751180 if joint else 741176 if compare else 741172 if residual else 741159)
    def frame(y,N):
        counts = [[int(rng.poisson(N*abs(y+s*ref)**2/2+d)) for s,d in ((1,40),(-1,70))]
                  for ref in (2,2j,-2,-2j)]
        return dict(reference=2,events_per_unit=N,counts=counts,saturated=False)
    specs = [(1j,"+i",-.00012,-.009),(-1j,"-i",.00019,.017),
             (1,"+1",-.00021,.026),(-1,"-1",.00011,-.013)]
    beams = {z:(1+a)*np.exp(1j*np.deg2rad(t)) for z,_,a,t in specs}
    anchor = .87*np.exp(-.15j)
    a,b = (.079,.015,-.108,.044,.022),(-.119,-.021,.096,-.038,-.027)
    if residual:
        a,b = (.113,-.018,.082,-.039,.016),(-.081,.024,-.094,.033,-.015)
    if compare:
        a,b = (.102,.026,-.092,.028,.02),(-.097,-.022,.083,-.032,-.017)
    if joint:
        a,b = (.084,-.021,-.087,.031,-.018),(-.115,.017,.101,-.036,.023)
    if bracket:
        a,b = (.091,.018,-.097,.035,.016),(-.107,-.026,.088,-.033,-.019)
    for optics,gradient in ((a,.001 if first_gradient is None else first_gradient),(b,.001),(b,0)):
        m,y,f,energy = fields(optics,gradient,48,beams=beams)
        delta = max(abs(y-fields(optics,gradient,32,beams=beams)[1]))
        choices = (10**13,exposure) if compare else (10**10,10**13)
        for N,bend in ([(exposure,0.),(exposure,.00002)] if bracket else [(v,None) for v in choices]):
            plan = N if isinstance(N,dict) else None
            allocation = None if plan is None else [
                plan[k] for k in [*(f"reading.{i}" for i in range(4)),
                                   *(f"block.{i}" for i in range(4)),"axis.real","axis.imag"]]
            slit = acquire(rng,optics,gradient,10**12,y,energy,allocation=allocation,bend=bend)["slit"]
            slit["alpha"] = .00566666666666666 if bracket else .00543478260869565
            monitors = {}
            for z,key,_,_ in specs:
                left,right = (N,N) if plan is None else (plan[key+".forward"],plan[key+".reverse"])
                monitors[key] = dict(forward=frame(anchor,left),reverse=frame(anchor*z*beams[z],right),
                                     transfer=1e-6,matched=True,ideal_steps=True,stationary=True,
                                     independent_poisson=True,source="synthetic "+key,alpha=.00066666666666666 if bracket else .00072463768115942)
            case = dict(monitors=monitors,slit=slit,alpha=.05/6)
            if first_gradient is not None:
                return case,1j*beams[1j],f
            if residual:
                slit["residual_phases"] = 64
            if export:
                print(json.dumps(case,indent=2))
                return
            report = cycle(**case)
            result = report["slit"]
            invalid = None if residual else solve(monitor=monitors["+i"],slit=slit,alpha=.05/6,phase_cycle=True)
            miss = None if residual else invalid["slit"]["receiver"].get("conditional_N")
            truth = [m[1]/m[0],m[2]/m[0],WEIGHTS@y/m[0]/sum(abs(WEIGHTS)),*beams.values()]
            disks = [result[k] for k in ("first","second","projection")]
            disks.extend(report["monitors"][k] for k in monitors)
            errors = [float(abs(v-complex(*d["center"]))/d["radius"]) for d,v in zip(disks,truth)]
            lo,hi = result["power"]["energy"]
            if residual:
                audit = result["residual"]
                weights = np.array([complex(*w) for w in audit["weights"]])
                truth = weights@y/m[0]/sum(abs(weights))
                d = audit["projection"]
                errors.append(float(abs(truth-complex(*d["center"]))/d["radius"]))
                lower = audit["receiver"]["projection"]["lower"]
                if compare:
                    scales = frames(case)
                    if plan is not None:
                        assert {k:r["events_per_unit"] for k,r in scales.items()}==plan
                    if not joint:
                        assert abs(sum(r["events_per_unit"] for r in scales.values())-88.2e12)<1
                    total = sum(sum(pair) for r in scales.values() for pair in r["counts"])
                    extra = [*slit["pilot"],slit["center"]["pilot"]]
                    if bracket:
                        from copy import deepcopy
                        extra.extend(slit["axes"]["end"].values())
                        plain = cycle(**dict(case,slit=dict(slit,shared_axes=False)))
                        bad = deepcopy(case)
                        other = bad["slit"]
                        other["axes"] = dict(real=other["axes"]["real"],imag=other["axes"]["imag"],stable=True)
                        for frame_data in [*frames(bad).values(),*other["pilot"],other["center"]["pilot"]]:
                            frame_data.pop("time",None)
                        wrong = cycle(**bad)["slit"]
                        fixed = WEIGHTS@y/m[0]/sum(abs(WEIGHTS))
                        d = wrong.get("projection")
                        print("bend",bend,"invalid fixed ratio",None if d is None else
                              abs(fixed-complex(*d["center"]))/d["radius"],
                              "shared/plain fixed",result["projection"]["radius"]/plain["slit"]["projection"]["radius"],
                              "plain signed",plain["slit"]["residual"]["receiver"]["projection"]["signed_lower"])
                    full = total+sum(sum(pair) for r in extra for pair in r["counts"])
                    bounds = result["receiver"].get("conditional_N")
                    good = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=f<=bounds[1])
                    print("design" if plan else "original",total,
                          full+slit["power"]["count"]+slit["power"]["dark"],
                          "signed",audit["receiver"]["projection"]["signed_lower"],
                          "quadrature",delta,"force",bool(good),"status",report["status"])
                print(optics[0],gradient,"" if plan else N,"covered",max(errors)<=1 and lo<=energy<=hi,
                      "lower",lower,"strict",lower>0,"original",lower>1e-4,
                      "fixed",result["receiver"].get("conditional_N"))
                continue
            bounds = result["receiver"].get("conditional_N")
            accepted = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=f<=bounds[1])
            print(optics[0],gradient,N,delta,max(errors),lo<=energy<=hi,f,bounds,
                  "pass",bool(accepted and max(errors)<=1 and lo<=energy<=hi and delta<1e-9),
                  "invalid common",invalid["status"],miss)


if __name__=="__main__":
    challenge("--export" in sys.argv,"--residual" in sys.argv)
