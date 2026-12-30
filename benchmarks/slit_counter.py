"""Registered independent reverse-beam test with discontinuous detector weighting."""
import json
import sys
from slit_energy import continuous,segment,acquisition,np
from os_photonics.slit_counter import solve


def challenge(export=False):
    rng = np.random.default_rng(741133)
    steps = 2*np.exp(1j*np.deg2rad([-.32,90.64,179.27,271.12]))
    a,b = (.08,.025,-.09,.035,.018),(-.11,-.028,.093,-.047,-.023)
    anchor = .87*np.exp(-.15j)
    def frame(y,N):
        counts = [[int(rng.poisson(N*abs(y+s*ref)**2/2+d))
                   for s,d in ((1,40),(-1,70))] for ref in (2,2j,-2,-2j)]
        return dict(reference=2,events_per_unit=N,counts=counts,saturated=False)
    for optics,gradient in ((a,.001),(b,.001),(b,0)):
        amp,phase = (.00015,.013) if optics==a else (-.00012,-.009)
        beam = (1+amp)*np.exp(1j*np.deg2rad(phase))
        m,y,f,energy = continuous(optics,gradient,48,beam)
        delta = max(abs(y-continuous(optics,gradient,32,beam)[1]))
        pilot = segment(optics,256,16)
        for N in (10**10,10**13):
            slit,w = acquisition(rng,steps,pilot,y,gradient,2e-6,10**11)
            del slit["modulus_cap"]
            del slit["receiver"]["common_amplitude_error"],slit["receiver"]["common_phase_deg"]
            slit.update(alpha=.00722222222222222,shared_axes=True,
                        masks=dict(edges=np.linspace(-1,1,257).tolist(),error=[1e-5]*2))
            slit["power"] = dict(count=int(rng.poisson(1e12*(1+8e-6)*energy+80)),
                                 dark=int(rng.poisson(800)),duration_ratio=10,
                                 scale=[1e12*(1-1e-5),1e12*(1+1e-5)],matched=True,
                                 unsaturated=True,poisson=True,stable_dark=True)
            monitor = dict(forward=frame(anchor,N),reverse=frame(1j*beam*anchor,N),
                           transfer=1e-6,matched=True,ideal_steps=True,stationary=True,
                           independent_poisson=True,source="synthetic center",alpha=.00111111111111111)
            case = dict(monitor=monitor,slit=slit,alpha=.05/6)
            if export:
                print(json.dumps(case,indent=2))
                return
            for symmetric in (False,True):
                out = solve(**case,symmetric=symmetric)
                result = out["slit"]
                lo,hi = result["power"]["energy"]
                truth = m[1]/m[0],m[2]/m[0],w@y/m[0]/sum(abs(w)),beam
                disks = [result[k] for k in ("first","second","projection")]+[out["monitor"]]
                errors = [float(abs(v-complex(*d["center"]))/d["radius"]) for d,v in zip(disks,truth)]
                bounds = result.get("receiver",{}).get("conditional_N")
                accepted = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=f<=bounds[1])
                print("symmetric" if symmetric else "disk",amp,gradient,N,delta,errors,f,bounds,
                      "pass",bool(accepted and max(errors)<=1 and lo<=energy<=hi and delta<1e-9))


if __name__=="__main__":
    challenge("--export" in sys.argv)
