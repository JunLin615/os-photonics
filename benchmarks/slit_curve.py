"""Compare linear and quadratic calibration on shared raw frames."""
from slit_cycle import np,acquire,fields,WEIGHTS
from os_photonics.slit_counter import cycle
from os_photonics.slit_exposure import joint_design,frames
from os_photonics.utilities import guide


def challenge():
    pilot = guide("slit_counter")["example"]
    pilot["slit"]["residual_phases"] = 64
    baseline = {k:(1e13 if k[0] in "+-" else v["events_per_unit"]) for k,v in frames(pilot).items()}
    plan = joint_design(pilot,baseline,1e11,3e13)["exposure"]
    allocation = [plan[k] for k in [*(f"reading.{i}" for i in range(4)),
                                    *(f"block.{i}" for i in range(4)),"axis.real","axis.imag"]]
    rng = np.random.default_rng(751189)
    def frame(y,N):
        counts = [[int(rng.poisson(N*abs(y+s*ref)**2/2+d)) for s,d in ((1,40),(-1,70))]
                  for ref in (2,2j,-2,-2j)]
        return dict(reference=2,events_per_unit=N,counts=counts,saturated=False)
    specs = [(1j,"+i",-.00012,-.009),(-1j,"-i",.00019,.017),
             (1,"+1",-.00021,.026),(-1,"-1",.00011,-.013)]
    beams = {z:(1+a)*np.exp(1j*np.deg2rad(t)) for z,_,a,t in specs}
    anchor = .87*np.exp(-.15j)
    a,b = (.112,-.016,-.093,.042,.019),(-.088,.028,.109,-.031,-.024)
    for optics,gradient in ((a,.001),(b,.001),(b,0)):
        m,y,f,energy = fields(optics,gradient,48,beams=beams)
        delta = max(abs(y-fields(optics,gradient,32,beams=beams)[1]))
        for cubic in (0.,.00002):
            slit = acquire(rng,optics,gradient,10**12,y,energy,allocation=allocation,
                           bend=.00002,cubic=cubic)["slit"]
            risk = .0499999999999999/6/54
            monitors = {}
            for z,key,_,_ in specs:
                monitors[key] = dict(forward=frame(anchor,plan[key+".forward"]),
                                     reverse=frame(anchor*z*beams[z],plan[key+".reverse"]),
                                     transfer=1e-6,matched=True,ideal_steps=True,stationary=True,
                                     independent_poisson=True,source="synthetic "+key,alpha=4*risk)
            axes = slit.pop("axes")
            for quadratic in (False,True):
                excluded = {"curvature"} if quadratic else {"middle","third"}
                active = {k:v for k,v in axes.items() if k not in excluded}
                case = dict(slit,axes=active,residual_phases=64,alpha=(38 if quadratic else 34)*risk)
                report = cycle(monitors=monitors,slit=case,alpha=.05/6)
                result = report["slit"]
                audit = result["residual"]
                weights = np.array([complex(*w) for w in audit["weights"]])
                truth = [m[1]/m[0],m[2]/m[0],WEIGHTS@y/m[0]/sum(abs(WEIGHTS)),
                         weights@y/m[0]/sum(abs(weights)),*beams.values()]
                disks = [result[k] for k in ("first","second","projection")]+[audit["projection"]]
                disks.extend(report["monitors"][k] for k in monitors)
                errors = [abs(v-complex(*d["center"]))/d["radius"] for d,v in zip(disks,truth)]
                lo,hi = result["power"]["energy"]
                bounds = result["receiver"].get("conditional_N")
                good = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=f<=bounds[1])
                signed = audit["receiver"]["projection"]["signed_lower"]
                print(optics[0],gradient,cubic,"quadratic",quadratic,"covered",
                      max(errors)<=1 and lo<=energy<=hi and delta<1e-9,
                      "signed",signed,"strict",signed>0,"original",signed>1e-4,
                      "force",bool(good),bounds,"status",report["status"])


if __name__=="__main__":
    challenge()
