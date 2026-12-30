"""Post hoc positive-force witness search, including the actual discontinuous pupil."""
import sys
import json
from slit_energy import response,continuous,np,reference
from os_photonics.utilities import guide
from os_photonics.slit_solve import _compare,_json
from os_photonics.slit_direction import _coefficients,_force
from os_photonics.slit_samples import check


def nodes(optics,n):
    x,w = np.polynomial.legendre.leggauss(n)
    t = np.concatenate([.625*x-.375,.375*x+.625])
    weights = np.concatenate([.625*w,.375*w])/2*response(optics,t)
    return t,weights


def direct(optics,beam,candidate,flat=False):
    x,w = nodes(optics,48)
    if flat:
        x,w = np.polynomial.legendre.leggauss(48)
    obs = []
    for name,sign in (("5",1),("16",-1)):
        group = candidate["groups"][name]
        data = reference(532,candidate["radius_nm"],0,mean=complex(*candidate["n"]),
                         counter=sign*1j*beam,order=14,
                         angles_deg=90+group["offset_deg"]+.5*x)
        obs.extend(complex(*group["gain"])*(w@data["amplitude"])/sum(w))
        if sign==1:
            force = data["force"]
    return np.array(obs),force


def trial(optics,amp,phase,export,floor=1e-24,propose_only=False):
    beam = (1+amp)*np.exp(1j*np.deg2rad(phase))
    m,y,f,_ = continuous(optics,.001,48,beam)
    y = y/m[0]
    q = guide("slit_direction")["example"]["study"]
    del q["correlated"]
    nominal = dict(radius_nm=q["radius_nm"],n=q["n"],
                   groups={k:dict(gain=[1,0],offset_deg=0) for k in ("5","16")})
    change = direct(optics,beam,nominal)[0]-direct(optics,beam,nominal,True)[0]
    for r,value in zip(q["readings"],y-change):
        del r["weight"]
        r["counter"] = _json(beam*complex(*r["counter"]))
        r["observed"] = _json(value)
    report = _coefficients(532,142.08,[1.5,.01],12,.02,q["index_radius"])
    c,r,d,_ = _force(report,532,1j*beam,1000)
    window = ([1e22*r,1e22*d.real,-1e22*d.imag],floor*1e22-1e22*c,10-1e22*c)
    proposal = _compare(study=q,phases=64,correlated=True,linear_window=window)
    candidate = proposal["candidate"]
    if propose_only:
        return candidate
    for row,value in zip(q["readings"],y):
        row["observed"] = _json(value)
    x,w = nodes(optics,32)
    case = dict(study=q,candidate=candidate,force_counter=_json(1j*beam),
                irradiance_W_m2=1000,samples=[dict(x=float(t),weight=_json(v)) for t,v in zip(x,w)])
    if export:
        print(json.dumps(case,indent=2))
        return
    result = check(**case)
    actual,force = direct(optics,beam,candidate)
    delta = max(abs(a-complex(*v)) for a,v in zip(actual,result["predicted"]))
    gap = abs(force-result["force_N"])
    residual = max(abs(actual-y))+q["margin"]
    polarity = 1 if floor>0 else -1
    ok = (delta<=1e-8 and gap<=1e-28 and min(polarity*force,polarity*result["force_N"])>1e-28 and f< -1e-28
          and max(residual,result["upper"])<=q["error"])
    print(amp,floor,candidate,"truth",f,"candidate",force,"errors",result["errors"],"upper",residual,
          "agreement",delta,gap,"witness",bool(ok))


if __name__=="__main__":
    if "--export" not in sys.argv and "--scan" not in sys.argv:
        trial((.08,.025,-.09,.035,.018),.00015,.013,False)
    for floor in ([1e-25,2e-25,5e-25,-1e-22] if "--scan" in sys.argv else [1e-24]):
        trial((-.11,-.028,.093,-.047,-.023),-.00012,-.009,"--export" in sys.argv,floor)
        if "--export" in sys.argv:
            break
