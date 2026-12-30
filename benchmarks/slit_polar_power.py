"""Independent light/dark power calibration under a common complex gain."""
from copy import deepcopy
import sys
from slit_polar_response import np,nodes,synthetic,profile,request,solve,infer
from os_photonics.slit_polar_counts import solve as counts


def sampled(value):
    if isinstance(value,dict):
        if "counts" in value:
            return sum(map(sum,value["counts"]))
        if "count" in value:
            return value["count"]+value["dark"]
        return sum(map(sampled,value.values()))
    return sum(map(sampled,value)) if isinstance(value,list) else 0


def spot_case(rng,scale,offset,width=None):
    from scipy.special import ndtr
    t = offset+.00012
    sigma = width or .02
    def port(a,b,sign):
        p = ndtr((b-t)/sigma)-ndtr((a-t)/sigma)
        return dict(count=int(rng.poisson(.86*scale*p*(1+sign*.00016)+80)),
                    dark=int(rng.poisson(800)),duration_ratio=10,
                    scale=[scale*.9998,scale*1.0002],matched=True,unsaturated=True,
                    poisson=True,stable_dark=True)
    if width:
        edges = [-.04,-.02,0,.02,.04]
        return dict(ports=[port(x,y,1 if x>=0 else -1) for x,y in zip(edges,edges[1:])],
                    edges_deg=edges,width_deg=[.015,.025],resolution_deg=.00002,
                    matched=True,transfer_deg=.00015)
    return dict(left=port(-.04,0,-1),right=port(0,.04,1),sigma_deg=.02,extent_deg=.04,
                matched=True,transfer_deg=.00015)


def challenge(phase=False,common=False,export=False,pointing=False,spot=False,profile_fit=False):
    spot = spot or profile_fit
    pointing = pointing or spot
    common = common or pointing
    phase = phase or common
    rng = np.random.default_rng(751230 if profile_fit else 751229 if spot else 751225 if pointing else 751221 if common else 751213 if phase else 751209)
    ratio = 1+1.6e-5*np.exp(.71j)
    actual = 1j*ratio
    gain = 1+.0008*np.exp(1.1j)
    anchor = .87*np.exp(-.15j)
    steps = 2*np.exp(1j*np.deg2rad([-.32,90.64,179.27,271.12]))
    ideal = (2,2j,-2,-2j)
    def frame(v,refs=steps,scale=1e13):
        raw = [[int(rng.poisson(scale*abs(v+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
               for r in refs]
        return dict(reference=2,events_per_unit=scale,counts=raw,saturated=False)
    def port(n,p,sign):
        return dict(count=int(rng.poisson(n*p*(1+sign*.8e-6)+80)),
                    dark=int(rng.poisson(800)),duration_ratio=10,
                    scale=[n*(1-1e-6),n*(1+1e-6)],matched=True,unsaturated=True,
                    poisson=True,stable_dark=True)
    angles = nodes(8)
    response,_ = profile(angles)
    radii = (142.077,142.093) if phase else (142.075,142.095)
    if pointing:
        radii = (142.079,142.091) if spot else (142.078,142.092)
    if profile_fit:
        radii = (142.076,142.094)
    for radius in radii:
        for g in (-.001,0,.001):
            task = dict(request(532,radius,g),max_order=8,force_tail=True,
                        counter=dict(amplitude=[float(actual.real),float(actual.imag)]))
            bound = solve(task)["result"]["standing"]["truncation"]
            if bound["status"]!="bounded":
                print("unresolved tail",radius,g)
                continue
            choices = (8,32) if common else (10**10,10**13)
            if pointing:
                choices = (1e4,1e8) if spot else (.001,.01)
            if profile_fit:
                choices = (.0165,.0235)
            for setting in choices:
                if common:
                    from slit_polar_bins import synthetic as continuous
                    n,N = (32 if pointing else setting),10**13
                    shift = (.8 if setting==.001 else -.8)*setting if pointing else None
                    if spot:
                        shift = .008 if radius<142.08 else -.008
                    force,y,m,E = continuous(radius,g,angles,n,16,24,counter=actual,shift=shift)
                    f0,y0,m0,E0 = continuous(radius,g,angles,n,14,16,counter=actual,shift=shift)
                    assert abs(m-m0).max()<=1e-12 and abs(E-E0)<=1e-12
                else:
                    N = setting
                    force,y = synthetic(radius,g,angles,16,24,counter=actual)
                    f0,y0 = synthetic(radius,g,angles,14,16,counter=actual)
                good = abs(force-f0)<=1e-28 and abs(y-y0).max()<=1e-9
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
                if phase:
                    pilot = .77*np.exp(.2j)
                    sensor = dict(case["monitor"],forward=frame(pilot,ideal,N),
                                  reverse=frame(.92*gain*pilot,ideal,N))
                    if common:
                        del case["response"]
                        pilots = [dict(frame(v,(1,1j,-1,-1j),8e14/n),reference=1) for v in m]
                        case["detector"] = dict(source="synthetic detector",edges=np.linspace(-1,1,n+1).tolist(),
                                                pilots=pilots,power=port(1e14,E,1),ideal_steps=True,
                                                stationary=True,independent_poisson=True,matched=True,pilot_margin=1e-12)
                        if pointing:
                            case.update(pointing_deg=setting,differential_deg=.0001)
                        if spot:
                            case.update(pointing_deg=.01,spot=spot_case(rng,1e8 if profile_fit else setting,
                                                                        shift,setting if profile_fit else None))
                        if export:
                            import json
                            print(json.dumps(dict(case,power=power,phase_monitor=sensor)))
                            return
                    out = counts(**case,power=power,phase_monitor=sensor)
                else:
                    out = counts(**case,power=power)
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
                if phase:
                    angle,half = out["gain_phase"]
                    covered &= abs(np.angle(gain)-angle)<=half
                    if common:
                        assert out["allocations"]==52+2*n+2+4*spot+4*profile_fit
                        detector = out["detector"]
                        r = detector["response"]
                        covered &= detector["energy"][0]<=E<=detector["energy"][1] and all(
                            abs(complex(*w)-v)<=e for w,v,e in zip(r["weights"][0],m,r["bin_errors"]))
                        total = sampled([case,power,sensor])
                        if profile_fit:
                            for key,changes in (("profile",{}),("split",dict(split_only=True)),
                                                ("fixed",dict(width_deg=[.02,.02]))):
                                trial = dict(case,power=power,phase_monitor=sensor,
                                             spot=dict(case["spot"],**changes))
                                replay = counts(**trial)
                                if replay["status"]!="bounded":
                                    print(radius,g,setting,key,replay["status"])
                                    continue
                                lo,hi = replay["shared"]["conditional_N"]
                                obs = replay["spot"]
                                u,v = obs["spot_deg"]
                                l,h = obs["offset_deg"]
                                x,yw = obs["width_deg"]
                                print(radius,g,setting,key,good,covered,u<=shift+.00012<=v and l<=shift<=h,
                                      x<=setting<=yw,lo<=force<=hi,hi< -1e-28 or lo>1e-28,
                                      hi-lo,h-l,yw-x,obs["pending"])
                            continue
                        if spot:
                            for key,extent in (("finite",.04),("infinite",None),("prior",0)):
                                trial = dict(case,power=power,phase_monitor=sensor)
                                if extent==0:
                                    del trial["spot"]
                                    trial["alpha"] *= 118/122
                                else:
                                    trial["spot"] = dict(case["spot"],extent_deg=extent)
                                replay = counts(**trial)
                                if replay["status"]!="bounded":
                                    print(radius,g,setting,key,replay["status"])
                                    continue
                                lo,hi = replay["shared"]["conditional_N"]
                                ok = True
                                if extent!=0:
                                    u,v = replay["spot"]["spot_deg"]
                                    l,h = replay["spot"]["offset_deg"]
                                    ok = u<=shift+.00012<=v and l<=shift<=h
                                print(radius,g,setting,key,good,covered,ok,lo<=force<=hi,
                                      hi< -1e-28 or lo>1e-28,hi-lo,lo,hi,force,total)
                            continue
                        if pointing:
                            for label,offset in (("common",setting),("independent",0),("invalid",0)):
                                error = 0 if label=="invalid" else setting-offset+.0001
                                replay = counts(**dict(case,pointing_deg=offset,differential_deg=error),
                                                power=power,phase_monitor=sensor)
                                lo,hi = replay["shared"]["conditional_N"]
                                print(radius,g,setting,label,good,covered,lo<=force<=hi,hi< -1e-28 or lo>1e-28,
                                      hi-lo,lo,hi,force,total)
                            continue
                        for key in ("shared","separate_detector"):
                            lo,hi = out[key]["conditional_N"]
                            print(radius,g,n,key,good,covered,lo<=force<=hi,hi< -1e-28 or lo>1e-28,
                                  hi-lo,lo,hi,force,total)
                        continue
                    assert out["allocations"]==52
                    ratio_disk = out["phase_ratio"]
                    false_unit = abs(complex(*ratio_disk["center"])-1)<=.001+ratio_disk["radius"]
                    single = dict(case,alpha=case["alpha"]*48/52)
                    for key,replay in (("both",out),("power",counts(**single,power=power)),
                                       ("phase",counts(**single,phase_monitor=sensor))):
                        lo,hi = replay["shared"]["conditional_N"]
                        print(radius,g,N,key,good,covered,lo<=force<=hi,hi< -1e-28 or lo>1e-28,
                              hi-lo,lo,hi,force,false_unit)
                    continue
                plain = counts(**dict(case,alpha=case["alpha"]*44/48))
                bad = infer(**optical,counter=[-b,a],counter_radius=beam["radius"],readings=invalid,
                            gain_radius=float(np.sqrt(q)/factor-1))
                for label,result in (("power",out["shared"]),("plain",plain["shared"]),("invalid",bad)):
                    lo,hi = result["conditional_N"]
                    print(radius,g,N,label,good,covered,lo<=force<=hi,hi< -1e-28 or lo>1e-28,
                          hi-lo,lo,hi,force,p,q)


if __name__=="__main__":
    challenge("--phase" in sys.argv,"--common" in sys.argv,"--export" in sys.argv,"--pointing" in sys.argv,"--spot" in sys.argv,"--profile" in sys.argv)
