"""Synthetic common calibration witness for the archived four-channel cycle."""
from math import log
from slit_commands import challenge
from slit_cycle import fields, COMMANDS, segment, response, reference, np
from os_photonics.count_limits import _mean_interval
from os_photonics.slit_uniform import predict, search

OPTICS = (.079,.015,-.108,.044,.022)
SETTINGS = [(1j,"+i",-.00012,-.009),(-1j,"-i",.00019,.017),
            (1,"+1",-.00021,.026),(-1,"-1",.00011,-.013)]
BEAMS = {z:(1+a)*np.exp(1j*np.deg2rad(t)) for z,_,a,t in SETTINGS}
RATIOS = [z*BEAMS[z] for z,t in COMMANDS]


def quadrature(n):
    u,w = np.polynomial.legendre.leggauss(n)
    t = np.r_[.625*u-.375,.375*u+.625]
    return t,np.r_[.625*w,.375*w]*response(OPTICS,t)/2


def counts(case,signals,energy,beams=BEAMS,alpha=.025):
    means = []
    steps = 2*np.exp(1j*np.deg2rad([-.32,90.64,179.27,271.12]))
    def frame(record,y,phases=steps):
        for counts,ref in zip(record["counts"],phases):
            for c,s,d in zip(counts,(1,-1),(40,70)):
                means.append((c,record["events_per_unit"]*abs(y+s*ref)**2/2+d))
    for z,label,_,_ in SETTINGS:
        anchor = .87*np.exp(-.15j)
        for key,y in (("forward",anchor),("reverse",anchor*z*beams[z])):
            frame(case["monitors"][label][key],y,[2,2j,-2,-2j])
    slit = case["slit"]
    for record,y in zip(slit["pilot"],segment(OPTICS,256,16)):
        frame(record,y)
    center = .81*np.exp(-.09j)
    frame(slit["center"]["pilot"],center)
    gains = [.993*np.exp(.013j),1.009*np.exp(-.011j),.997*np.exp(.007j),1.006*np.exp(-.009j)]
    for i,(row,g,v) in enumerate(zip(slit["receiver"]["study"]["readings"],gains,signals)):
        frame(slit["center"]["blocks"][str(i)],center*g)
        frame(row["frame"],v*g*(1+1.6e-6*np.exp((-1)**i*.7j)))
    frame(slit["axes"]["real"],1)
    frame(slit["axes"]["imag"],1j)
    means.extend([(slit["power"]["count"],1e12*(1+8e-6)*energy+80),(slit["power"]["dark"],800)])
    passed = 0
    for c,mu in means:
        a,b = _mean_interval(c,log(2*len(means)/alpha))
        passed += int(a<=mu<=b)
    return passed,len(means)


def run(g,frozen=False):
    case,z,force = challenge(False,first_gradient=g)
    study = case["slit"]["receiver"]["study"]
    m,signals,f,energy = fields(OPTICS,g,48,beams=BEAMS)
    assert force==f
    y = signals/m[0]
    if frozen:
        a = (dict(radius_nm=142.0999,index=1.500029+.010108j,
                  gain=.999553-.000536j,offset_deg=0.) if g else
             dict(radius_nm=142.08,index=1.5+.01j,gain=1.,offset_deg=0.))
    else:
        nodes,weights = quadrature(16)
        result = search(study=study,ratios=RATIOS,observed=y,nodes=nodes,weights=weights)
        a = result["candidate"]
    r,index = a["radius_nm"],a["index"]
    legal = (abs(r-study["radius_nm"])<=study["radius_error_nm"] and
             abs(index-complex(*study["n"]))<=study["index_radius"] and
             abs(a["gain"]-1)<=study["gain_error"] and abs(a["offset_deg"])<=study["offset_limit_deg"])
    predictions = []
    for n in (16,32,48):
        t,w = quadrature(n)
        angles = np.array([theta for _,theta in COMMANDS])[:,None]+a["offset_deg"]+.5*t
        closed = predict(532,r,index,12,angles,RATIOS,w)
        ode = [reference(532,r,0,counter=q,order=16,mean=index,angles_deg=angle)["amplitude"][:,0]@w/w.sum()
               for angle,q in zip(angles,RATIOS)]
        predictions.extend([a["gain"]*closed,a["gain"]*np.asarray(ode)])
    delta = abs(predictions[-1]-predictions).max()
    residual = abs(y-predictions[-1])
    high = residual.max()+study["margin"]
    fit_force = reference(532,r,0,counter=z,order=16,mean=index)["force"]
    # Charge the fitted complex discrepancy before the original gain and drift.
    discrepancy = y-predictions[-1]
    recovered = (predictions[-1]+discrepancy)*m[0]
    slit = case["slit"]
    assert min(slit["masks"]["error"])>=8e-6 and slit["drift"]>=1.6e-6
    assert slit["power"]["scale"][0]<=1e12*(1+8e-6)<=slit["power"]["scale"][1]
    assert max(abs(segment(OPTICS,256,16)-segment(OPTICS,256,8)))<1e-9
    assert abs(segment(OPTICS,256,16)[0]-m[0])<1e-9
    passed,total = counts(case,recovered,energy)
    print(g,passed,total,legal,a if frozen else result,delta,residual,high,force,fit_force,
          bool(legal and passed==total and delta<1e-9 and high<=study["error"]))


if __name__=="__main__":
    import sys
    for gradient in (.001,0):
        run(gradient,"--frozen" in sys.argv)
