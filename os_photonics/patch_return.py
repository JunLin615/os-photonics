"""Bidirectional vector ports on the vacuum lattice shell of a moving finite body."""
import json
import sys

from . import open3d, patch_conjugate, patch_motion, yee_stack
from .rcwa import _index, _pairs, _real, np
from .yee_modes import _complex


def _basis(modes, t, h, n):
    """Weighted orthonormal columns with ordered, positive-diagonal QR."""
    if not 1<=len(modes)<=12:
        raise ValueError("require 1..12 external modes")
    z,w = np.polynomial.legendre.leggauss(n)
    z = np.r_[-(z+1)/2,(z+1)/2]
    phi = np.arange(2*n)*np.pi/n
    xy = np.sqrt(1-z[:,None]**2)*np.exp(1j*phi)
    rays = np.stack([xy.real,xy.imag,np.broadcast_to(z[:,None],xy.shape)],-1).reshape(-1,3)
    weights = np.repeat(np.tile(w,2)*np.pi/(2*n),2*n)
    q = 2*np.arcsin(t*rays/2)
    profiles = []
    for lobes in modes:
        profile = np.zeros_like(rays,complex)
        for lobe in lobes:
            axis = np.asarray(lobe["axis"],float)
            center = np.asarray(lobe["center_nm"],float)
            p = _complex(lobe["polarization"])
            width = _real(lobe["concentration"],False)
            if (axis.shape!=(3,) or not abs(np.linalg.norm(axis)-1)<1e-12 or
                    center.shape!=(3,) or not np.isfinite(center).all() or
                    p.shape!=(3,) or width<0):
                raise ValueError("require unit direction, centre, polarization and concentration >= 0")
            profile += np.exp(width*(rays@axis-1)-1j*(q@center)/h)[:,None]*p
        profile -= rays*(rays*profile).sum(1)[:,None]
        profiles.append((np.sqrt(weights[:,None])*profile).ravel())
    raw = np.column_stack(profiles)
    norm = np.linalg.norm(raw,axis=0)
    if not np.all(np.isfinite(norm)&(norm>0)):
        raise ValueError("zero or invalid mode")
    u,r = np.linalg.qr(raw/norm)
    if np.linalg.cond(r)>1e9:
        raise ValueError("dependent or poorly resolved modes")
    u *= np.diag(r)/abs(np.diag(r))
    scale = h*1e-9*t*t/(4*np.pi)*np.sqrt(
        weights/(2*yee_stack.MU*yee_stack.C*np.cos(q/2).prod(axis=1)))
    return rays,q,scale,u


def _bank(line,h,parts,keys,edges,n):
    t = 2*np.pi*h/_real(line["wavelength_nm"])
    if not .15<=t<=1:
        raise ValueError("outside lattice band")
    contrast = np.array([(_index(v)**2-1)*p["volume_nm3"]/h**3
                         for p,v in zip(parts,line["indices"])])
    chi = np.zeros(len(keys),complex)
    np.add.at(chi,edges,contrast[:,None]/4)
    factor = (h*1e-9)**2*t/(2*yee_stack.MU*yee_stack.C)
    xyz,axis = map(np.array,zip(*keys))
    rays,q,scale,u = _basis(line["external"]["modes"],t,h,n)
    # Project outgoing dipoles. The adjoint launches regular waves. The
    # receiver is already transverse, so the first projection needs no P.
    def chunks():
        for i in range(0,len(q),512):
            s = slice(i,i+512)
            yield s,scale[s,None]*np.exp(-.5j*(q[s]@xyz.T))
    m = u.shape[1]
    port = np.zeros((m,len(keys)),complex)
    for s,phase in chunks():
        for j in range(3):
            mask = axis==j
            port[:,mask] += u[j::3][s].conj().T@phase[:,mask]
    green = open3d._dyadic(t,xyz,axis,n)
    field = np.linalg.solve(np.eye(len(keys))-green*chi,2j*port.conj().T/factor)
    dipoles = chi[:,None]*field
    scatter = port@dipoles
    # Integrate the orthogonal complement explicitly. Subtracting two
    # powers would lose weak uncollected radiation in a bright background.
    escape = np.zeros((2,m,m),complex)
    for s,phase in chunks():
        vector = np.stack([phase[:,axis==j]@dipoles[axis==j] for j in range(3)],1)
        a = rays[s,:,None]
        vector -= a*(vector*a).sum(1,keepdims=True)
        vector -= u.reshape(-1,3,m)[s]@scatter
        for k,mask in enumerate((a[:,2,0]<0,a[:,2,0]>0)):
            f = vector[mask].reshape(-1,m)
            escape[k] += f.conj().T@f
    return dict(nodes=n,scattering=_pairs(np.eye(m)+scatter),escape=_pairs(escape),
                response_V_m_sqrt_W=_pairs(field),part_loss=(factor*contrast.imag/4).tolist())


def _apply(bank,edges,drive_sqrt_W,return_matrix,arrival=None):
    S = _complex(bank["scattering"])
    R,d = _complex(return_matrix),_complex(drive_sqrt_W)
    if R.shape!=S.shape or d.shape!=(len(S),):
        raise ValueError("one complex drive and square return map in ordered mode coordinates")
    # Unitary completion couples exterior drives to the feedback loop.
    u,s,vh = np.linalg.svd(R)
    if s.max()>=1:
        raise ValueError("return map must be a strict contraction")
    a = np.sqrt(1-s*s)
    direct = u@(a*(u.conj().T@d))
    sigma = None
    if arrival is None:
        loop = np.eye(len(S))-R@S
        sigma = float(np.linalg.svd(loop,compute_uv=False)[-1])
        if sigma<=1e-12:
            raise ValueError("singular or unresolved feedback")
        incoming = np.linalg.solve(loop,direct)
        arrival = S@incoming
    else:
        incoming = direct+R@arrival
    outgoing = S@incoming
    reflected = vh.conj().T@(a*(vh@arrival))-R.conj().T@d
    field = _complex(bank["response_V_m_sqrt_W"])@incoming
    heat = bank["part_loss"]*np.sum(abs(field[edges])**2,axis=1)
    neg,pos = (incoming.conj()@_complex(bank["escape"])@incoming).real
    def power(v):
        return float(np.vdot(v,v).real)
    ports = dict(incoming_sqrt_W=_pairs(incoming),outgoing_sqrt_W=_pairs(outgoing),
                 returned_sqrt_W=_pairs(R@arrival),reflected_sqrt_W=_pairs(reflected),
                 incoming_W=power(incoming),outgoing_W=power(outgoing),returned_W=power(R@arrival),
                 loop_sigma_min=sigma,reflection_rad=[
                     float(np.angle(b*x.conjugate())) if x and b else None for b,x in zip(reflected,d)])
    total = dict(negative_z_W=float(neg),positive_z_W=float(pos),reflected_W=power(reflected))
    if sigma is None:
        ports.update(arrival_sqrt_W=_pairs(arrival),arrival_W=power(arrival))
        total["flight_change_W"] = power(outgoing)-power(arrival)
    return dict(bank=bank,source_W=power(d),edge_E_V_m=_pairs(field),part_W=heat.tolist(),
                states=dict(total=total),ports=ports,
                balance_W=float(power(d)-sum(total.values())-heat.sum()))


def _evaluate(banks,edges,drive_sqrt_W,return_matrix,rtol,arrivals=(None,None)):
    coarse,fine = [_apply(b,edges,drive_sqrt_W,return_matrix,z) for b,z in zip(banks,arrivals)]
    power = fine["source_W"]+fine["ports"].get("arrival_W",0.) or 1.
    changes = dict(balance=abs(fine["balance_W"])/power,
                   heat=float(np.sum(abs(np.subtract(fine["part_W"],coarse["part_W"]))))/power,
                   scattering=float(np.linalg.norm(_complex(banks[0]["scattering"])-
                                                   _complex(banks[1]["scattering"]))))
    for k,v in fine["states"]["total"].items():
        changes[k] = abs(v-coarse["states"]["total"][k])/power
    for k in ("incoming_sqrt_W","outgoing_sqrt_W","reflected_sqrt_W"):
        changes[k] = float(np.linalg.norm(_complex(fine["ports"][k])-
                                           _complex(coarse["ports"][k])))/np.sqrt(power)
    delta = float(max(changes.values()))
    return dict(coarse=coarse,fine=fine,changes=changes,max_change=delta,
                status="within_tolerance" if delta<=rtol else "unresolved")


def _line(line,h,parts,keys,edges,nodes,rtol):
    ext = line["external"]
    banks = [_bank(line,h,parts,keys,edges,n) for n in (nodes,2*nodes)]
    return _evaluate(banks,edges,ext["drive_sqrt_W"],ext["return_matrix"],rtol)


def _scaled(ports,scale):
    output = {}
    for k,v in ports.items():
        if k.endswith("_sqrt_W"):
            v = (np.sqrt(scale)*np.asarray(v)).tolist()
        elif k.endswith("_W"):
            v *= scale
        elif k=="reflection_rad" and not scale:
            v = [None]*len(v)
        output[k] = v
    return output


def redrive(filename,index,line,*,drive_sqrt_W,return_matrix):
    """Read one archived half-step. Drive in physical units, ignoring old pulse scale."""
    data = patch_motion.read(filename,index,line=line)
    if "external" not in data["lines"][0]:
        raise ValueError("external port archive required")
    result = data["results"][0]
    keys = {(tuple(p),axis):j for j,(p,axis) in enumerate(data["edges"])}
    edges = np.array([[keys[k] for k in open3d._edges(c)] for c in data["cells"]])
    edges = edges[[p["cell"] for p in data["parts"]]]
    banks = [result[k]["bank"] for k in ("coarse","fine")]
    job = data["job"]
    case = job["case"]
    new = _evaluate(banks,edges,drive_sqrt_W,return_matrix,case.get("rtol",.001))
    ledger = patch_motion._ledger([new],[1.],data["parts"],data["cells"],case["sites"],
                                  job["laws"],job.get("window"))
    limit = job.get("max_omitted_W")
    status = "frozen_only"
    if new["status"]!="within_tolerance":
        status = "unresolved_optical"
    elif limit is not None and max(ledger["omitted_W"],ledger["lines"][0]["coarse_omitted_W"])>limit:
        status = "outside_window_budget"
    # Reconstruct the same P1 nodal source without stepping the old trajectory.
    step = data["step"]
    tets = step["mechanics"]["request"]["tetrahedra"]
    nodal = np.zeros(len(step["used_K"]))
    window = job.get("window")
    for p,w in zip(data["parts"],new["fine"]["part_W"]):
        cell = data["cells"][p["cell"]]
        if window is None or all(lo<=i<hi for i,lo,hi in zip(cell,*window)):
            nodal[tets[p["tetrahedron"]]] += w*np.array(p["basis"])
    return dict(status=status,ledger=ledger,changes=new["changes"],part_W=new["fine"]["part_W"],
                power_W=nodal.tolist(),cells=data["cells"],
                edge_E_V_m=new["fine"]["edge_E_V_m"],edges=data["edges"],parts=data["parts"],
                line=line,index=index,drive_sqrt_W=drive_sqrt_W,return_matrix=return_matrix,
                wavelength_nm=data["lines"][0]["wavelength_nm"],used_K=data["step"]["used_K"])


def solve(**job):
    return patch_conjugate.solve(**job)


write = patch_conjugate.write
resume = patch_conjugate.resume


def example():
    job = patch_conjugate.example()
    job["physics_source"] = "OS Physics 6a0a9ebf15e7bc1c10e32de021dfc7742ecc4526"
    modes = [[dict(axis=[0,0,z],center_nm=[x,0,0],concentration=3,
                   polarization=[[1,0],[0,y],[0,0]])] for z,x,y in [(1,0,.4),(-1,35,-.3)]]
    for line in job["case"]["lines"]:
        del line["drives"]
        line["external"] = dict(modes=modes,drive_sqrt_W=[[.01,0],[0,.006]],
                                return_matrix=[[[0,0],[0,.5]],[[.4,0],[0,0]]])
    for row,w in zip(job["intervals"],[[1,.2],[0,.5],[0,0]]):
        row["power_scales"] = w
    job["case"]["nodes"] = 20
    return job


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
