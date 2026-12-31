"""Clocked balanced detection of delayed coherent combs."""
import numpy as np
from . import space_comb as comb
from .space_guide import _complex, _real


def _moments(z, degree):
    """Integral from zero to one of u**k exp(z*u), Re z <= 0."""
    small = abs(z) < 2
    safe = np.where(small, 1, z)
    term = np.ones_like(z)
    values = [term/(k+1) for k in range(degree+1)]
    for j in range(1, 26):
        term = term*np.where(small, z, 0)/j
        for k in range(degree+1):
            values[k] += term/(k+j+1)
    e = np.exp(z)
    current = np.expm1(z)/safe
    for k in range(degree+1):
        if k:
            current = (e-k*current)/safe
        values[k] = np.where(small, values[k], current)
    return np.array(values)


def _advance(delta, field, end, dt, tau, dark, initial):
    # u=(end-t)/dt. For each pair, current is a quadratic times a beat.
    x = field[1]
    y = field[0]-x
    p = np.array([np.outer(x,x.conj()), np.outer(x,y.conj())+np.outer(y,x.conj()),
                  np.outer(y,y.conj())])*np.exp(-1j*delta*end)
    p[0,0,0] += dark
    z = 1j*delta*dt
    if tau == 0:
        return p[0].sum().real, dt*(p*_moments(z,2)).sum().real
    r = dt/tau
    decay = _moments(z-r,2)
    if r < .01:
        # Integrate 1-exp(-r*u) directly for a slow receiver.
        raw = _moments(z,8)
        kernel = 0
        factor = -1.
        for j in range(1,7):
            factor *= -r/j
            kernel += factor*raw[j:j+3]
    else:
        kernel = _moments(z,2)-decay
    final = initial*np.exp(-r)+(p*(r*decay)).sum().real
    charge = initial*tau*(-np.expm1(-r))+dt*(p*kernel).sum().real
    return final, charge


def _contact(bench, times, emitted, gates, *, analyzers, response, initial_A,
             dark_A, tau_s, weight):
    current, dark, tau, weight = _real([initial_A,dark_A,tau_s,weight], (4,))
    waves = [c["wavelength_nm"] for c in bench["comb"]]
    n = len(waves)
    if (tau < 0 or len(analyzers)!=n or response["wavelengths_nm"]!=waves
            or not response["source"].strip() or not response["plane"].strip()):
        raise ValueError("register spectral response, analyzer, plane and nonnegative time constant")
    gain = _real(response["A_W"], (n,))
    if np.any(gain < 0):
        raise ValueError("negative responsivity")
    factor = np.sqrt(gain)*np.exp(1j*_real(response["phase_rad"], (n,)))
    freq = 2*np.pi*comb.space_paths.C*1e6/np.array(waves)
    delta = freq[:,None]-freq
    cuts = {0.,*gates.flat}
    taps = []
    for j,(channel,start,l,m) in enumerate(comb._groups(bench)):
        v = _complex(analyzers[j], (m,))
        if np.linalg.norm(v)>1+1e-12:
            raise ValueError("active analyzer")
        for tap in channel["taps"]:
            d = tap["delay_s"]
            cuts.update(t for t in [d,*(times+d)] if t<gates.max())
            a = v.conj()@_complex(tap["matrix"], (l+m,l))[l:]
            taps.append((j,d,factor[j]*(emitted[:,start:start+l]@a)))
    cuts = sorted(cuts)
    charges = np.zeros(len(gates))
    for a,b in zip(cuts,cuts[1:]):
        field = np.zeros((2,n),complex)
        for j,d,values in taps:
            if a>=d:
                field[:,j] += [comb._sample(times,values,t-d) for t in (a,b)]
        current,q = _advance(delta,field,b,b-a,tau,dark,current)
        charges[(gates[:,0]<=a)&(gates[:,1]>=b)] += q
    return dict(charge_C=charges.tolist(),final_A=current,intervals=len(cuts)-1,
                weight=weight,plane=response["plane"],source=response["source"])


def calibrate(*, charge_C, gates_s, standards, covariance_A2):
    """Shared downstream gain and bias. Covariance in training record order."""
    train = [r for r in standards if r["split"]=="train"]
    if len(train)<2 or any(r["split"] not in ("train","held") or not r["source"].strip()
                           for r in standards):
        raise ValueError("supply training and optional held standards with provenance")
    x,y = _real([[r["input_A"],r["reading_A"]] for r in train],(len(train),2)).T
    cov = _real(covariance_A2,(len(train),len(train)))
    if not np.allclose(cov,cov.T,atol=0,rtol=1e-12):
        raise ValueError("asymmetric calibration covariance")
    lower = np.linalg.cholesky(cov)
    scale = max(abs(x))
    if not scale:
        raise ValueError("zero calibration span")
    def design(a):
        return np.column_stack((a/scale,np.ones_like(a)))
    matrix = np.linalg.solve(lower,design(x))
    u,s,v = np.linalg.svd(matrix,full_matrices=False)
    if s[-1]<=np.finfo(float).eps*len(train)*s[0]:
        raise ValueError("unidentified gain")
    root = v.T/s
    beta = root@(u.T@np.linalg.solve(lower,y))
    duration = np.diff(_real(gates_s,(len(charge_C),2)),axis=1).ravel()
    if np.any(duration<=0):
        raise ValueError("nonpositive gate duration")
    proj = design(_real(charge_C,(len(duration),))/duration)*duration[:,None]
    errors = proj@root
    held = [r for r in standards if r["split"]=="held"]
    test = _real([[r["input_A"],r["reading_A"]] for r in held],(len(held),2)) if held else np.empty((0,2))
    return dict(gain=beta[0]/scale,bias_A=beta[1],reading_C=(proj@beta).tolist(),
                covariance_C2=(errors@errors.T).tolist(),
                held_residual_A=(test[:,1]-design(test[:,0])@beta).tolist())


def detect(*, bench, history, gates_s, contacts, calibration=None, feedback_status=None):
    if feedback_status is not None and feedback_status != "converged":
        return dict(status=feedback_status)
    size = len(comb.validate(bench))
    times = _real([h["time_s"] for h in history], (len(history),))
    gates = _real(gates_s, (len(gates_s),2))
    if (not len(times) or times[0]<=0 or np.any(np.diff(times)<=0) or not contacts
            or not len(gates) or gates.min()<0 or gates.max()>times[-1]
            or np.any(gates[:,0]>=gates[:,1])):
        raise ValueError("require contacts, increasing endpoints and covered gates")
    emitted = _complex([h["bench"]["emitted"] for h in history], (len(times),size))
    rows = {k:_contact(bench,times,emitted,gates,**v) for k,v in contacts.items()}
    q = sum(r["weight"]*np.array(r["charge_C"]) for r in rows.values())
    result = dict(gates_s=gates.tolist(),contacts=rows,charge_C=q.tolist())
    if calibration is not None:
        result["meter"] = calibrate(charge_C=q,gates_s=gates,**calibration)
    return result
