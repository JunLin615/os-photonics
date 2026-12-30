"""Independent coherent slit integration and conditional force inference."""
from radial_reference import np, reference, request
from os_photonics import solve
from os_photonics.utilities import guide
from os_photonics.slit_direction import interval
from os_photonics.slit_solve import compare


def integrate(beta,candidate=None,phase=0):
    x,w = np.polynomial.legendre.leggauss(24)
    values = []
    for z,group in ((1j,"5"),(-1j,"16")):
        if candidate is None:
            r,n,d,g,t = 142.08,1.5+.01j,.001,1,0
        else:
            rec = candidate["groups"][group]
            r,n,d = candidate["radius_nm"],complex(*candidate["n"]),0
            g,t = complex(*rec["gain"]),rec["offset_deg"]
        ref = reference(532,r,d,counter=z,mean=n,angles_deg=90+t+.5*x)
        values.extend(g*((w*(1+beta*x)*np.exp(1j*phase*x))@ref["amplitude"])/2)
    return np.array(values)


def challenge(beta):
    q = guide("slit_direction")["example"]
    target = integrate(beta)
    tasks = [dict(request(532,142.08,.001),counter=dict(amplitude=[0,s]),
                  angles_deg=[90],slit_half_deg=.5,slit_slope=beta) for s in (1,-1)]
    values = [complex(*out["result"]["standing"]["slit"]["angular"][0][k])
              for out in solve(tasks) for k in ("S1","S2")]
    delta = max(abs(values-target))
    if not delta<=1e-7:
        raise ArithmeticError("slit mismatch")
    for row,y in zip(q["study"]["readings"],target):
        row["observed"] = [float(y.real),float(y.imag)]
    for model in (0,beta):
        actual = dict(q["study"],slit_slope=model,
                      readings=[{k:v for k,v in r.items() if k!="weight"} for r in q["study"]["readings"]])
        del actual["correlated"]
        fit = compare(study=actual)
        ref = integrate(model,fit["candidate"])
        diff = max(abs(ref-np.array([complex(*v) for v in fit["check"]["predicted"]])))
        ok = (diff<=1e-7 and max(abs(ref-target))+1e-7<=1e-4 and fit["status"]=="not_excluded")
        for error,common in ([(0,True)] if model==0 else [(0,True),(.01,True),(.01,False)]):
            outcome = interval(**dict(q,study=dict(q["study"],slit_slope=model,
                                                  slope_error=error,shared_slope=common)))
            upper = outcome.get("conditional_N",[None,None])[1]
            print(beta,model,error,common,delta,diff,ok,upper,
                  "pass",ok and upper is not None and upper< -1e-28,flush=True)


if __name__=="__main__":
    for beta in (.1,-.08):
        challenge(beta)
