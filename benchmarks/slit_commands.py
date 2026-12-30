"""Four independently monitored incident phases and a deliberately invalid control."""
import json
import sys
from slit_cycle import np,acquire,fields,WEIGHTS
from os_photonics.slit_counter import solve,cycle


def challenge(export):
    rng = np.random.default_rng(741159)
    def frame(y,N):
        counts = [[int(rng.poisson(N*abs(y+s*ref)**2/2+d)) for s,d in ((1,40),(-1,70))]
                  for ref in (2,2j,-2,-2j)]
        return dict(reference=2,events_per_unit=N,counts=counts,saturated=False)
    specs = [(1j,"+i",-.00012,-.009),(-1j,"-i",.00019,.017),
             (1,"+1",-.00021,.026),(-1,"-1",.00011,-.013)]
    beams = {z:(1+a)*np.exp(1j*np.deg2rad(t)) for z,_,a,t in specs}
    anchor = .87*np.exp(-.15j)
    a,b = (.079,.015,-.108,.044,.022),(-.119,-.021,.096,-.038,-.027)
    for optics,gradient in ((a,.001),(b,.001),(b,0)):
        m,y,f,energy = fields(optics,gradient,48,beams=beams)
        delta = max(abs(y-fields(optics,gradient,32,beams=beams)[1]))
        for N in (10**10,10**13):
            slit = acquire(rng,optics,gradient,10**12,y,energy)["slit"]
            slit["alpha"] = .00543478260869565
            monitors = {}
            for z,key,_,_ in specs:
                monitors[key] = dict(forward=frame(anchor,N),reverse=frame(anchor*z*beams[z],N),
                                     transfer=1e-6,matched=True,ideal_steps=True,stationary=True,
                                     independent_poisson=True,source="synthetic "+key,alpha=.00072463768115942)
            case = dict(monitors=monitors,slit=slit,alpha=.05/6)
            if export:
                print(json.dumps(case,indent=2))
                return
            report = cycle(**case)
            result = report["slit"]
            invalid = solve(monitor=monitors["+i"],slit=slit,alpha=.05/6,phase_cycle=True)
            miss = invalid["slit"]["receiver"].get("conditional_N")
            truth = [m[1]/m[0],m[2]/m[0],WEIGHTS@y/m[0]/sum(abs(WEIGHTS)),*beams.values()]
            disks = [result[k] for k in ("first","second","projection")]
            disks.extend(report["monitors"][k] for k in monitors)
            errors = [float(abs(v-complex(*d["center"]))/d["radius"]) for d,v in zip(disks,truth)]
            lo,hi = result["power"]["energy"]
            bounds = result["receiver"].get("conditional_N")
            accepted = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=f<=bounds[1])
            print(optics[0],gradient,N,delta,max(errors),lo<=energy<=hi,f,bounds,
                  "pass",bool(accepted and max(errors)<=1 and lo<=energy<=hi and delta<1e-9),
                  "invalid common",invalid["status"],miss)


if __name__=="__main__":
    challenge("--export" in sys.argv)
