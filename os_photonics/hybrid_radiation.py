"""Outgoing plane-wave load for a whole-plane magnetic trace."""
import math

from .hybrid_facet import np, _hermite, _positive


def load(side, scale, k, n, sector, spec):
    """Galerkin projection of E/H in outgoing homogeneous or gap/substrate space."""
    if (side["n_core"] != side["n_clad"] or not isinstance(spec,dict)
            or set(spec) not in ({"orders"},{"orders","gap_nm","gap_n"})):
        raise ValueError("use homogeneous exterior and orders, optionally gap_nm and gap_n")
    c = side["n_clad"]
    d,g = spec.get("gap_nm",0),spec.get("gap_n",c)
    if ("gap_nm" in spec and (not _positive(d) or not _positive(g) or g>c)):
        raise ValueError("positive gap with index at most substrate index")
    orders = spec["orders"]
    if (not isinstance(orders,list) or len(orders)!=2
            or any(type(i) is not int or not 8<=i<=512 for i in orders) or orders[1]%2):
        raise ValueError("use radial and even azimuthal orders in 8..512")
    nodes,weights = np.polynomial.legendre.leggauss(orders[0])
    phi = np.arange(orders[1])*(math.tau/orders[1])
    x,y = np.cos(phi),np.sin(phi)
    phase = (-1j)**np.r_[0:2*n:2,1:2*n:2]
    size = 2*(2*n if sector=="both" else n)**2
    z = np.zeros((size,size),complex)
    # q/k=r. Integrate using axial index for the first and last intervals,
    # sin/cos substitution for the frustrated region between light lines.
    def samples():
        for t,w in zip((nodes+1)/2,weights/2):
            yield g*math.sqrt(1-t*t),g*t,math.hypot(math.sqrt(c*c-g*g),g*t),w*g*g*t
            if g<c:
                a = math.sqrt(c*c-g*g)
                u,v = a*math.sin(t*math.pi/2),a*math.cos(t*math.pi/2)
                yield math.hypot(g,u),1j*u,v,w*math.pi/2*u*v
            # Beyond q*min(scale)=14 the retained Hermite tails are negligible.
            u = 14*t/(k*min(scale))
            yield math.hypot(c,u),1j*math.hypot(math.sqrt(c*c-g*g),u),1j*u,w*u*14/(k*min(scale))

    for r,beta,out,weight in samples():
        radial,azimuthal = _polar(r,k,scale,n,sector,x,y,phase)
        for h,local,far in ((radial,1/beta,1/out),(azimuthal,beta/g**2,out/c**2)):
            # H reflection at the remote plane. Never grow a decaying wave.
            rho = (local-far)/(local+far)*np.exp(2j*k*d*beta)
            impedance = local*(1-rho)/(1+rho)
            z += (weight*k*k*math.tau/len(phi)*impedance)*(h.conj() @ h.T)
    if (not np.isfinite(z).all() or np.linalg.norm(z-z.T)>1e-8*np.linalg.norm(z)):
        raise ValueError("unresolved continuous load")
    return (z+z.T)/2,[],dict(multiplicities=[],radiation_load=spec)


def transmit(c, mu, k, spec, polarization):
    """H(substrate)/H(entrance) at substrate polar cosine mu."""
    g,d = spec["gap_n"],spec["gap_nm"]
    out = c*mu
    beta = complex(g*g-c*c*(1-mu*mu))**.5
    if beta==0:
        return 1 if polarization==0 else 1/(1-1j*k*d*out*(g/c)**2)
    ratio = beta/out if polarization==0 else out/beta*(g/c)**2
    phase = 1j*k*d*beta
    return np.exp(phase)/(1+.5*(1-ratio)*np.expm1(2*phase))


def _polar(r,k,scale,n,sector,x,y,phase):
    hx,hy = [np.vstack(_hermite(n,k*r*s*t))*phase[:,None]*math.sqrt(s)
             for s,t in zip(scale,(x,y))]
    blocks = [(hx,hy)]*2
    if sector!="both":
        blocks = [(hx[:n],hy[:n]),(hx[n:],hy[n:])]
        if sector=="Ex":
            blocks.reverse()
    a,b = [(vx[:,None,:]*vy[None,:,:]).reshape(-1,len(x)) for vx,vy in blocks]
    radial = np.vstack((x*a,y*b))
    azimuthal = np.vstack((-y*a,x*b))
    return radial,azimuthal


def gap(layer,scale,k,n,sector):
    """Two H traces to inward E for a uniform open spacer below half wave."""
    guide = layer["guide"]
    c = guide["n_clad"]
    orders = layer["continuous_orders"]
    d = k*layer["length_nm"]
    if (guide["n_core"]!=c or "epsilon_lossless" in guide
            or set(layer)-{"shape","opening","edge_return"}!={"guide","length_nm","continuous_orders"} or c*d>=math.pi
            or not isinstance(orders,list) or len(orders)!=2
            or any(type(i) is not int or not 8<=i<=512 for i in orders) or orders[1]%2):
        raise ValueError("use a uniform lossless sub-half-wave spacer, radial and even angular orders 8..512")
    nodes,weights = np.polynomial.legendre.leggauss(orders[0])
    phi = np.arange(orders[1])*(math.tau/orders[1])
    x,y = np.cos(phi),np.sin(phi)
    phase = (-1j)**np.r_[0:2*n:2,1:2*n:2]

    def project(r):
        for h in _polar(r,k,scale,n,sector,x,y,phase):
            yield (h.conj() @ h.T).real*(math.tau*k*k/len(phi))

    # TE has i/(d*(c^2-r^2+i0)) at grazing. Pair equal |beta|
    # on both sides for the principal value, add its outgoing residue.
    radial,_ = project(c)
    A = math.pi/(2*d)*radial.astype(complex)
    B = -A
    stop = max(c,14/(k*min(scale)))
    for t,w in zip((nodes+1)/2,weights/2):
        for u,du,sign in ((c*t,c,1),(c*t,c,1j),(c+(stop-c)*t,stop-c,1j)):
            if not du:
                continue
            beta = u*sign
            r = math.sqrt(c*c-u*u) if sign==1 else math.hypot(c,u)
            travel = np.exp(1j*d*beta)
            factor = w*u*du/(-np.expm1(2j*d*beta))
            for h,z in zip(project(r),(1/beta,beta/c**2)):
                A += 1j*(factor*z*(1+travel**2)).imag*h
                B -= 1j*(factor*z*2*travel).imag*h
    A,B = (A+A.T)/2,(B+B.T)/2
    if "opening" not in layer and "edge_return" not in layer:
        return A,B
    if sector!="both":
        raise ValueError("local opening requires both sectors")
    from .hybrid_wedge import roots
    root,inverse = roots(layer,scale,k,n) if "opening" in layer else (np.eye(len(A)),)*2
    even = root @ (A+B) @ root
    odd = inverse @ (A-B) @ inverse
    h,_ = _polar(c,k,scale,n,sector,x,y,phase)
    ports = math.pi*k/math.sqrt(d*len(phi)) * (h.T @ inverse)
    if "edge_return" in layer:
        from .hybrid_slide import load as terminate
        correction,ports = terminate(ports,k*c,layer["edge_return"])
        odd += 2*correction
    return (even+odd)/2,(even-odd)/2,ports
