"""Coherent feedback between a passive scattering matrix and finite modal leads."""
import json
import math
import sys

from . import yee_layers
from .yee_current import _pairs
from .yee_modes import _complex


def connect(*, scattering, drive_sqrt_J_Hz, segments, reflection, transmission, rtol=1e-11):
    """Connect orthogonal power modes with sources at the device reference planes."""
    import numpy as np
    s,r,h,a = map(_complex,(scattering,reflection,transmission,drive_sqrt_J_Hz))
    n = a.size
    if (not n or a.ndim!=1 or s.shape!=(n,n) or r.shape!=(n,n) or h.ndim!=2
            or h.shape[1]!=n or len(segments)!=n or not 0<rtol<1):
        raise ValueError("expected one source and lead per mode, square S and R, and T with n columns")
    for matrix in (s,np.vstack((r,h))):
        if np.linalg.norm(matrix,2)>1+1e-10:
            raise ValueError("nonpassive response in power basis")
    phase = []
    for row in segments:
        length = row["length_nm"]
        beta = _complex(row["beta_nm_inv"])
        if (beta.ndim or not 0<=length<math.inf or min(beta.real,beta.imag)<0
                or not math.isfinite(abs(beta*length))):
            raise ValueError("expected nonnegative finite length and passive beta pair")
        phase.append(np.exp(1j*beta*length))
    p = np.array(phase)
    back = p[:,None]*r*p
    loop = np.eye(n)-s@back
    sv = np.linalg.svd(loop,compute_uv=False)
    result = dict(singular_values=sv.tolist(),rtol=rtol,phase="exp(-iwt)",unit="J/Hz",
                  bare_out_sqrt_J_Hz=_pairs(s@a))
    if sv[-1]<=rtol*max(1.,sv[0]):
        return dict(result,status="unresolved")
    out = np.linalg.solve(loop,s@a)
    arriving = p*out
    reflected = r@arriving
    through = h@arriving
    returned = p*reflected
    incident = a+returned
    forward_loss = abs(out)**2-abs(arriving)**2
    reverse_loss = abs(reflected)**2-abs(returned)**2
    port = abs(incident)**2-abs(out)**2
    work = abs(a)**2+2*(a.conj()*returned).real
    remainder = (abs(arriving)**2).sum()-(abs(reflected)**2).sum()-(abs(through)**2).sum()
    balance = work.sum()-port.sum()-forward_loss.sum()-reverse_loss.sum()-remainder-(abs(through)**2).sum()
    result.update(status="computed",incident_sqrt_J_Hz=_pairs(incident),out_sqrt_J_Hz=_pairs(out),
                  return_sqrt_J_Hz=_pairs(returned),transmitted_sqrt_J_Hz=_pairs(through),
                  transmitted_J_Hz=(abs(through)**2).tolist(),return_J_Hz=(abs(returned)**2).tolist(),
                  drive_J_Hz=(abs(a)**2).tolist(),source_work_J_Hz=work.tolist(),
                  net_into_device_J_Hz=port.tolist(),device_deficit_J_Hz=float(port.sum()),
                  forward_loss_J_Hz=forward_loss.tolist(),reverse_loss_J_Hz=reverse_loss.tolist(),
                  terminal_unaccounted_J_Hz=float(remainder),balance_J_Hz=float(balance),
                  residual_sqrt_J_Hz=float(np.linalg.norm(out-s@incident)))
    return result


def solve(*, t, rho, layers, **network):
    """TE/TM plane channels with vacuum on the left and a transparent substrate on the right."""
    import numpy as np
    if not .15<=t<=1 or t*math.sqrt(yee_layers.check(layers))>=1.9 or not 0<=rho<t:
        raise ValueError("require propagating vacuum modes in the Yee band")
    eps = np.array([1,*map(yee_layers.permittivity,layers)],complex)
    q = 2*np.arcsin(np.sqrt(eps*t*t-rho*rho)/2)
    y = np.array([np.sin(q),np.sin(q)*eps*t*t/(eps*t*t-rho*rho)])
    m = len(layers)-1
    step = np.exp(1j*q*np.array([0,*[l["cells"] for l in layers[:-1]],0]))
    s = np.zeros((4,4),complex)
    fields = []
    for pol,admit in enumerate(y):
        # Unknowns f_j, b_j at their respective entrance faces. Never
        # transfer a decaying wave backwards through a thick layer.
        lhs = np.zeros((2*m+4,2*m+4),complex)
        rhs = np.zeros((2*m+4,2),complex)
        lhs[0,0] = lhs[-1,-1] = 1
        rhs[0,0],rhs[-1,1] = 1/np.sqrt(admit[[0,-1]])
        for i in range(m+1):
            k = 2*i
            a,b = step[i:i+2]
            u,v = admit[i:i+2]
            lhs[k+1,k:k+4] = [a,1,-1,-b]
            lhs[k+2,k:k+4] = [a*u,-u,-v,b*v]
        f = np.linalg.solve(lhs,rhs)
        fields.append(f)
        s[pol::2,pol::2] = np.sqrt(admit[[0,-1],None])*f[[1,-2]]
    result = connect(scattering=_pairs(s),**network)
    result.update(scattering=_pairs(s),basis=["vacuum_TE","vacuum_TM","substrate_TE","substrate_TM"],
                  t=t,rho=rho,layers=layers)
    if result["status"]!="computed":
        return result
    heat = np.zeros(m)
    incident = _complex(result["incident_sqrt_J_Hz"])
    for pol,f in enumerate(fields):
        forward,back = (f@incident[pol::2]).reshape(-1,2)[1:-1].T
        def flux(a,b):
            return ((a+b).conj()*y[pol,1:-1]*(a-b)).real
        heat += flux(forward,step[1:-1]*back)-flux(step[1:-1]*forward,back)
    return dict(result,layer_heat_J_Hz=heat.tolist(),
                heat_residual_J_Hz=float(result["device_deficit_J_Hz"]-heat.sum()))


def terminate(*,bank,**network):
    """Use the current patterns as power-conjugate terminals on the open lattice."""
    import numpy as np
    from . import yee_stack
    from .yee3d import MU,C
    if bank["status"]!="computed":
        return bank
    data = bank["payload"]
    if data["format"]!="yee-stack/1" or bank["sha256"]!=yee_stack._digest(data):
        raise ValueError("wrong or damaged stack bank")
    state,case = data["state"],data["case"]
    names = state["names"]
    d,e = (_complex(state[k]) for k in ("direct","total"))
    norm = np.linalg.norm(d,axis=0)
    if np.any(norm==0):
        raise ValueError("zero spectral terminal current")
    scale = math.sqrt(2*state["center"]/(MU*C)*state["t"])*case["pitch_nm"]*1e-9
    # In normalized units Re(I† V) is exactly the current work.
    z = -1j*(d.conj().T@e)/np.outer(norm,norm)
    identity = np.eye(len(names))
    current = np.linalg.solve(z+identity,2*identity)
    s = identity-current
    result = dict(names=names,impedance=_pairs(z),scattering=_pairs(s),
                  bank_sha256=bank["sha256"])
    if np.linalg.norm(s,2)>1+1e-10:
        return dict(result,status="unresolved",reason="nonpassive terminal solve")
    feedback = connect(scattering=_pairs(s),**network)
    result.update(status=feedback["status"],feedback=feedback)
    if feedback["status"]=="computed":
        basis = {}
        for label,key in (("matched","drive_sqrt_J_Hz"),("loaded","incident_sqrt_J_Hz")):
            a = _complex(network[key] if label=="matched" else feedback[key])
            coeff = (current@a)/(norm*scale)
            basis[label] = dict(zip(names,_pairs(coeff)))
        result["mixtures"] = basis
    return result


def loaded(*,case,windows,**network):
    """Solve, terminate and read matched and loaded fields in one step."""
    from . import yee_stack
    bank = yee_stack.freeze(**case)
    result = terminate(bank=bank,**network)
    if result["status"]=="computed":
        feedback = result["feedback"]
        fields = yee_stack.illuminate(bank=bank,mixtures=result["mixtures"],windows=windows)
        result.update(fields=fields,terminal_residual_J_Hz=(
            feedback["device_deficit_J_Hz"]-fields["energy"]["loaded"]["source_J_Hz"]))
    return result


def example():
    lead = dict(length_nm=100,beta_nm_inv=[.015,.001])
    def diagonal(value):
        return [[[value if i==j else 0,0] for j in range(4)] for i in range(4)]
    return dict(t=.61,rho=.32,layers=[dict(epsilon_r=[2,.2],cells=3),dict(epsilon_r=1.6)],
                drive_sqrt_J_Hz=[[1,0],[0,0],[0,.5],[0,.2]],segments=[lead]*4,
                reflection=diagonal(.6),transmission=diagonal(.8))


if __name__=="__main__":
    action = {"--connect":connect,"--loaded":loaded,"--terminate":terminate}.get(sys.argv[1] if len(sys.argv)>1 else "",solve)
    json.dump(example() if sys.argv[1:]==["--example"] else action(**json.load(sys.stdin)),
              sys.stdout,allow_nan=False)
