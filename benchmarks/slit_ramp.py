"""Known angular phase gradients. Synthetic amplitudes from independent integration."""
from slit_kernel import integrate, request, solve, guide, compare, interval, np


def challenge(beta,phase):
    q = guide("slit_direction")["example"]
    target = integrate(beta,phase=phase)
    jobs = [dict(request(532,142.08,.001),counter=dict(amplitude=[0,s]),angles_deg=[90],
                 slit_half_deg=.5,slit_slope=beta,slit_phase_rad=phase) for s in (1,-1)]
    predicted = [complex(*r["result"]["standing"]["slit"]["angular"][0][k])
                 for r in solve(jobs) for k in ("S1","S2")]
    diff = max(abs(target-predicted))
    if not diff<=1e-7:
        raise ArithmeticError("independent reference disagreement")
    for r,y in zip(q["study"]["readings"],target):
        r["observed"] = [float(y.real),float(y.imag)]
    for tau in (phase,0):
        model = dict(q["study"],slit_slope=beta,slit_phase_rad=tau)
        actual = dict(model,readings=[{k:v for k,v in r.items() if k!="weight"} for r in model["readings"]])
        del actual["correlated"]
        fit = compare(study=actual)
        ref = integrate(beta,fit["candidate"],tau)
        delta = max(abs(ref-np.array([complex(*v) for v in fit["check"]["predicted"]])))
        if not delta<=1e-7:
            raise ArithmeticError("candidate solver mismatch")
        ok = fit["status"]=="not_excluded" and max(abs(target-ref))+1e-7<=1e-4
        result = interval(**dict(q,study=model))
        print(beta,phase,tau,diff,delta,ok,fit["status"],result["status"],
              result.get("conditional_N"),flush=True)


if __name__=="__main__":
    challenge(.1,.02)
    challenge(-.08,-.015)
