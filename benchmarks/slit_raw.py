"""Check all 130 Poisson bins at fixed physical truth and frozen candidate residuals."""
import json
import sys
from slit_cycle import acquire,fields,segment,BEAM,np,_json
from slit_cycle_witness import trial
from os_photonics.slit_raw import check


def calibration(case,optics,energy,signals):
    q = case["slit"]
    anchor = .87*np.exp(-.15j)
    center = .81*np.exp(-.09j)
    gains = [.993*np.exp(.013j),1.009*np.exp(-.011j),.997*np.exp(.007j),1.006*np.exp(-.009j)]
    frames = {}
    def add(key,frame,y,steps=(-.32,90.64,179.27,271.12)):
        frames[key] = dict(frame=frame,steps_deg=list(steps),field=_json(y),dark=[40,70],gains=[1,1])
    for i,(frame,value) in enumerate(zip(q["pilot"],segment(optics,256,16))):
        add("mask"+str(i),frame,value)
    add("center",q["center"]["pilot"],center)
    for i,g in enumerate(gains):
        add("center"+str(i),q["center"]["blocks"][str(i)],center*g)
        value = signals[i]*g*(1+1.6e-6*np.exp((-1)**i*.7j))
        add("receiver"+str(i),q["receiver"]["study"]["readings"][i]["frame"],value)
    add("real",q["axes"]["real"],1)
    add("imag",q["axes"]["imag"],1j)
    add("forward",case["monitor"]["forward"],anchor,(0,90,180,270))
    add("reverse",case["monitor"]["reverse"],1j*BEAM*anchor,(0,90,180,270))
    aux = dict(intensity=dict(count=q["power"]["count"],mean=1e12*(1+8e-6)*energy+80),
               dark=dict(count=q["power"]["dark"],mean=800))
    return dict(source="synthetic fixed nuisance truth",frames=frames,auxiliary=aux,
                alpha=.05/16,fixed=True,poisson=True)


def challenge(export):
    rng = np.random.default_rng(741145)
    for optics in ((-.11,-.028,.093,-.047,-.023),(.094,.021,-.097,.039,.017)):
        m,y,_,energy = fields(optics,.001,48)
        models = [trial(optics,linked,False,True) for linked in (True,False)]
        for N in (10**10,10**12):
            case = acquire(rng,optics,.001,N,y,energy)
            for linked,model in zip((True,False),models):
                discrepancy = y/m[0]-model
                assert max(abs(discrepancy))+1e-7<=1e-4
                for allowed in (False,True):
                    signals = m[0]*(model+allowed*discrepancy)
                    request = calibration(case,optics,energy,signals)
                    if export:
                        print(json.dumps(request))
                        return
                    report = check(**request)
                    assert report["bins"]==130
                    bad = report["rejected"]
                    print(optics[0],N,linked,allowed,len(bad),sorted({v["name"] for v in bad}),
                          report["max_standardized"],report["deviance"],report["status"])


if __name__=="__main__":
    challenge("--export" in sys.argv)
