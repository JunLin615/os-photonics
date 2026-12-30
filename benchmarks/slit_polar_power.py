"""Independent light/dark power calibration under a common complex gain."""
from copy import deepcopy
from slit_polar_response import np,nodes,synthetic,profile,request,solve,infer
from os_photonics.slit_polar_counts import solve as counts


def challenge():
    rng = np.random.default_rng(751209)
    ratio = 1+1.6e-5*np.exp(.71j)
    actual = 1j*ratio
    gain = 1+.0008*np.exp(1.1j)
    anchor = .87*np.exp(-.15j)
    steps = 2*np.exp(1j*np.deg2rad([-.32,90.64,179.27,271.12]))
    ideal = (2,2j,-2,-2j)
    def frame(v,refs=steps):
        raw = [[int(rng.poisson(1e13*abs(v+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
               for r in refs]
        return dict(reference=2,events_per_unit=1e13,counts=raw,saturated=False)
    def port(n,p,sign):
        return dict(count=int(rng.poisson(n*p*(1+sign*.8e-6)+80)),
                    dark=int(rng.poisson(800)),duration_ratio=10,
                    scale=[n*(1-1e-6),n*(1+1e-6)],matched=True,unsaturated=True,
                    poisson=True,stable_dark=True)
    angles = nodes(8)
    response,_ = profile(angles)
    for radius in (142.075,142.095):
        for g in (-.001,0,.001):
            task = dict(request(532,radius,g),max_order=8,force_tail=True,
                        counter=dict(amplitude=[float(actual.real),float(actual.imag)]))
            bound = solve(task)["result"]["standing"]["truncation"]
            if bound["status"]!="bounded":
                print("unresolved tail",radius,g)
                continue
            force,y = synthetic(radius,g,angles,16,24,counter=actual)
            f0,y0 = synthetic(radius,g,angles,14,16,counter=actual)
            good = abs(force-f0)<=1e-28 and abs(y-y0).max()<=1e-9
            for N in (10**10,10**13):
                rows = [dict(angle_deg=t,S1=frame(u/gain),S2=frame(v/gain))
                        for t,(u,v) in zip(angles,y)]
                optical = dict(source=f"synthetic R={radius} nm g={g}",wavelength_nm=532,
                               irradiance_W_m2=1000,half_deg=.5,response=response,
                               amplitude_tail=bound["amplitude"],margin_N=1e-28)
                case = dict(optical,readings=rows,gain_radius=.001,
                            axes=dict(real=frame(1),imag=frame(1j),stable=True),
                            alpha=.05/12,stationary=True,independent_poisson=True,field_margin=1.01e-9,
                            monitor=dict(forward=frame(anchor,ideal),reverse=frame(actual*anchor,ideal),
                                         matched=True,source="synthetic monitor",ideal_steps=True,
                                         stationary=True,transfer=1e-6,independent_poisson=True))
                power = dict(reference=port(N,.8,1),detector=port(N,.8/abs(gain)**2,-1),same_field=True)
                out = counts(**case,power=power)
                plain = counts(**dict(case,alpha=case["alpha"]*44/48))
                beam = out["monitor"]
                a,b = beam["center"]
                p,q = out["gain_power"]
                covered = p<=abs(gain)**2<=q and abs(complex(a,b)-ratio)<=beam["radius"]
                invalid = deepcopy(out["readings"])
                factor = float((np.sqrt(p)+np.sqrt(q))/2)
                for i,row in enumerate(invalid):
                    for k,ch in enumerate(("S1","S2")):
                        d = row[ch]
                        v = y[i,k]/gain
                        covered &= abs(complex(*d["center"])-v)<=d["radius"]
                        d.update(center=[x*factor for x in d["center"]],radius=factor*d["radius"])
                bad = infer(**optical,counter=[-b,a],counter_radius=beam["radius"],readings=invalid,
                            gain_radius=float(np.sqrt(q)/factor-1))
                for label,result in (("power",out["shared"]),("plain",plain["shared"]),("invalid",bad)):
                    lo,hi = result["conditional_N"]
                    print(radius,g,N,label,good,covered,lo<=force<=hi,hi< -1e-28 or lo>1e-28,
                          hi-lo,lo,hi,force,p,q)


if __name__=="__main__":
    challenge()
