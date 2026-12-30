"""Registered phase-cycle projection with a separately monitored common multiplier."""
import json
import sys
from slit_energy import response,segment,reference,np
from os_photonics.slit_counter import solve
from os_photonics.utilities import guide
from os_photonics.slit_solve import _json

COMMANDS = [(-1j,165),(1,90),(-1,15),(-1,165)]
WEIGHTS = -np.array([.11623267267255619+.0776641889080683j,
                     .27407874275681426+.4101878258339603j,
                     -.13166820919049682-.19705540063434268j,
                     .07215909216422284+.10799371316168603j])
BEAM = (1-.00012)*np.exp(-1j*np.deg2rad(.009))


def fields(optics,gradient,n,commands=COMMANDS,beams=None):
    x,w = np.polynomial.legendre.leggauss(n)
    t = np.concatenate([.625*x-.375,.375*x+.625])
    weight = np.concatenate([.625*w,.375*w])/2
    y = response(optics,t)
    m = np.array([(weight*y)@(t**k) for k in range(3)])
    values = []
    for z,angle in commands:
        data = reference(532,142.08,gradient,counter=z*(BEAM if beams is None else beams[z]),order=14,angles_deg=angle+.5*t)
        values.append((weight*y)@data["amplitude"][:,0])
    f = reference(532,142.08,gradient,counter=1j*(BEAM if beams is None else beams[1j]),order=14)["force"]
    return m,np.array(values),f,float(weight@abs(y)**2)


def acquire(rng,optics,gradient,N,values,energy,*,allocation=None,bend=None,cubic=None):
    if allocation is None:
        allocation = [N]*4+[10**12]*4+[10**11]*2
    ideal = [2,2j,-2,-2j]
    steps = 2*np.exp(1j*np.deg2rad([-.32,90.64,179.27,271.12]))
    times = iter(i/13 for i in range(1,13))
    def frame(y,scale=10**12,phases=steps,*,endpoint=None):
        metadata = {}
        if bend is not None and phases is steps:
            t = next(times) if endpoint is None else endpoint
            if endpoint is None:
                metadata["time"] = t
            angle = .002*t+bend*t*(1-t)+(cubic or 0)*t*(t-.5)*(t-1)
            phases = steps*np.exp(1j*angle)
        counts = [[int(rng.poisson(scale*abs(y+s*ref)**2/2+d))
                   for s,d in ((1,40),(-1,70))] for ref in phases]
        return dict(reference=2,events_per_unit=scale,counts=counts,saturated=False,**metadata)
    receiver = guide("slit_counts")["example"]
    del receiver["alpha"],receiver["common_phase_deg"]
    study = receiver["study"]
    study["source"] = "synthetic S1 cycle, gradient %g"%gradient
    study["readings"] = []
    links = {str(i):"common" for i in range(4)}
    study.update(gain_links=links,offset_links=links)
    gains = [.993*np.exp(.013j),1.009*np.exp(-.011j),.997*np.exp(.007j),1.006*np.exp(-.009j)]
    pilot = [frame(y) for y in segment(optics,256,16)]
    center = .81*np.exp(-.09j)
    centers = dict(pilot=frame(center),stable=True,blocks={str(i):frame(center*g,allocation[4+i]) for i,g in enumerate(gains)})
    for i,((z,t),w,g,v) in enumerate(zip(COMMANDS,WEIGHTS,gains,values)):
        y = v*g*(1+1.6e-6*np.exp((-1)**i*.7j))
        study["readings"].append(dict(counter=_json(z),angle_deg=t,group=str(i),channel="S1",
                                      weight=_json(w),frame=frame(y,allocation[i])))
    def basis(t):
        scale = .5 if cubic is not None and t!=.5 else 1
        return dict(real=frame(1,scale*allocation[8],endpoint=t),
                    imag=frame(1j,scale*allocation[9],endpoint=t))
    axes = dict(basis(0),stable=True) if bend is None else dict(
        basis(0),end=basis(1),curvature=2*(2*abs(bend)+(.002+abs(bend))**2))
    if cubic is not None:
        d1,d2,d3 = .002+abs(bend)+abs(cubic),2*abs(bend)+3*abs(cubic),6*abs(cubic)
        axes["curvature"] = 2*(d2+d1**2)
        axes.update(middle=basis(.5),third=2*(d3+3*d1*d2+d1**3))
    power = dict(count=int(rng.poisson(1e12*(1+8e-6)*energy+80)),dark=int(rng.poisson(800)),
                 duration_ratio=10,scale=[1e12*(1-1e-5),1e12*(1+1e-5)],matched=True,
                 unsaturated=True,poisson=True,stable_dark=True)
    slit = dict(pilot=pilot,receiver=receiver,center=centers,axes=axes,shared_axes=True,
                masks=dict(edges=np.linspace(-1,1,257).tolist(),error=[1e-5]*2),
                power=power,matched=True,drift=2e-6,alpha=.00735294117647058)
    anchor = .87*np.exp(-.15j)
    monitor = dict(forward=frame(anchor,10**13,ideal),reverse=frame(1j*BEAM*anchor,10**13,ideal),
                   transfer=1e-6,matched=True,ideal_steps=True,stationary=True,
                   independent_poisson=True,source="synthetic center",alpha=.000980392156862745)
    return dict(monitor=monitor,slit=slit,alpha=.05/6,phase_cycle=True)


def challenge(export=False):
    rng = np.random.default_rng(741145)
    a,b = (-.11,-.028,.093,-.047,-.023),(.094,.021,-.097,.039,.017)
    for optics,gradient in ((a,.001),(b,.001),(b,0)):
        m,y,f,energy = fields(optics,gradient,48)
        delta = max(abs(y-fields(optics,gradient,32)[1]))
        for N in (10**10,10**12):
            case = acquire(rng,optics,gradient,N,y,energy)
            if export:
                print(json.dumps(case,indent=2))
                return
            for linked in (True,False):
                if not linked:
                    case["slit"]["receiver"]["study"]["gain_links"] = None
                out = solve(**case)
                result = out["slit"]
                lo,hi = result["power"]["energy"]
                truth = m[1]/m[0],m[2]/m[0],WEIGHTS@y/m[0]/sum(abs(WEIGHTS)),BEAM
                disks = [result[k] for k in ("first","second","projection")]+[out["monitor"]]
                errors = [float(abs(v-complex(*d["center"]))/d["radius"]) for d,v in zip(disks,truth)]
                bounds = result.get("receiver",{}).get("conditional_N")
                accepted = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=f<=bounds[1])
                print(optics[0],gradient,N,linked,delta,max(errors),lo<=energy<=hi,f,out["status"],bounds,
                      "pass",bool(accepted and max(errors)<=1 and lo<=energy<=hi and delta<1e-9))


if __name__=="__main__":
    challenge("--export" in sys.argv)
