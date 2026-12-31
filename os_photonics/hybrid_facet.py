"""Projected tangential Maxwell matching on whole-plane Hermite functions."""
import json
import math
import sys

from .open_facet import _positive, _pair, _pair_complex, np


def _hermite(count,u):
    h = [np.exp(-.5*u*u)/math.pi**.25]
    h.append(math.sqrt(2)*u*h[0])
    for j in range(2, 2*count):
        h.append(math.sqrt(2/j)*u*h[-1]-math.sqrt((j-1)/j)*h[-2])
    even, odd = np.array(h[::2]), np.array(h[1::2])
    return even,odd


def _rectangle(n, widths, center, scale, angle, ellipse=False):
    """Scalar overlap on a rectangle or its inscribed ellipse."""
    co,si = math.cos(angle),math.sin(angle)
    nodes,w = np.polynomial.legendre.leggauss(80)
    a,b = (s/2 for s in widths)
    u,v = a*nodes[:,None],b*nodes[None,:]
    weights = np.outer(w,w)
    if ellipse:
        # u=a sin(t), v=b cos(t) l with both t and l integrated by Gauss.
        t = (math.pi/2)*nodes[:,None]
        u,v = a*np.sin(t),v*np.cos(t)
        weights *= (math.pi/2)*np.cos(t)**2
    sx,sy = scale
    x = (center[0]+co*u-si*v)/sx
    y = (center[1]+si*u+co*v)/sy
    if max(abs(x).max(),abs(y).max())>8:
        raise ValueError("increase Hermite scale for rotated rectangle")
    hx,hy = (np.vstack(_hermite(n,t.ravel())) for t in (x,y))
    values = (hx[:,None,:]*hy[None,:,:]).reshape((2*n)**2,-1)
    weights = weights.ravel()*(a/sx)*(b/sy)
    matrix = (values*weights) @ values.T
    return (matrix+matrix.T)/2


def _quad(n, mesh, ix, iy, scale):
    """Bilinear image of [0,1]^2 in the fixed lab Hermite basis."""
    vertices = np.asarray(mesh)[iy:iy+2,ix:ix+2]/scale
    if np.max(abs(vertices))>8:
        raise ValueError("increase Hermite scale for warped section")
    a,b,c,d = vertices.reshape(4,2)
    e,f,g = b-a,c-a,d-c-b+a
    nodes,w = np.polynomial.legendre.leggauss(80)
    u,v = (nodes[:,None,None]+1)/2,(nodes[None,:,None]+1)/2
    x,y = (a+u*e+v*f+u*v*g).reshape(-1,2).T
    du,dv = e+v*g,f+u*g
    jac = du[:,:,0]*dv[:,:,1]-du[:,:,1]*dv[:,:,0]
    hx,hy = (np.vstack(_hermite(n,t)) for t in (x,y))
    values = (hx[:,None,:]*hy[None,:,:]).reshape((2*n)**2,-1)
    matrix = (values*(np.outer(w,w)*jac/4).ravel()) @ values.T
    return (matrix+matrix.T)/2


def _check_mesh(layer,nx,ny):
    # Positive symmetric part at all corners implies strict monotonicity
    # on the whole rectangular parameter domain, excluding global overlaps.
    from .hybrid_mechanics import _array
    mesh = _array(layer["vertices_nm"],(ny+1,nx+1,2))
    angle = layer["guide"].get("angle_rad",0)
    c,s = math.cos(angle),math.sin(angle)
    local = mesh @ [[c,-s],[s,c]]
    pitch = np.array(layer["guide"]["core_nm"])/layer["shape"][:2]
    for dy in (0,1):
        for dx in (0,1):
            du = np.diff(local,axis=1)[dy:dy+ny]/pitch[0]
            dv = np.diff(local,axis=0)[:,dx:dx+nx]/pitch[1]
            if np.any((du[:,:,0]<=0) | (4*du[:,:,0]*dv[:,:,1]<=(du[:,:,1]+dv[:,:,0])**2)):
                raise ValueError("require a strictly monotone transverse mesh")


def _basis(count, width, scale, k, center, full):
    half = width/(2*scale)
    if half+abs(center/scale) > 8:
        raise ValueError("increase Hermite scale")
    nodes, weights = np.polynomial.legendre.leggauss(80)
    u = nodes*half + center/scale
    even, odd = _hermite(count,u)
    m = np.arange(count)
    derivative = (np.diag(-np.sqrt(m+.5)) + np.diag(np.sqrt(m[1:]),1))/(scale*k)
    if full:
        h = np.vstack((even,odd))
        zero = np.zeros_like(derivative)
        return (h*(half*weights)) @ h.T, np.block([[zero,-derivative.T],[derivative,zero]])
    return [(a*(half*weights)) @ a.T for a in (even,odd)], derivative


def _inside(layer, ix, iy):
    nx,ny,_ = layer["shape"]
    px,py = layer.get("padding",[0,0])
    return (px <= ix < px+nx and py <= iy < py+ny and
            ("core_mask" not in layer or layer["core_mask"][iy-py][ix-px]))


def _blocks(layer, scale, k, n):
    """Local overlap matrices in the full transverse basis."""
    side = layer["guide"]
    nx,ny,_ = layer["shape"]
    px,py = layer.get("padding",[0,0])
    counts = nx+2*px, ny+2*py
    pitch = [w/j for w,j in zip(side["core_nm"],(nx,ny))]
    center = side.get("center_nm",[0,0])
    angle = side.get("angle_rad",0)
    c,s = math.cos(angle),math.sin(angle)
    offsets = [[(i+.5-count/2)*d for i in range(count)] for d,count in zip(pitch,counts)]
    if not angle and "vertices_nm" not in layer:
        axes = [[_basis(n,d,a,k,t+u,True)[0] for u in axis]
                for d,a,t,axis in zip(pitch,scale,center,offsets)]
    for iy,ry in enumerate(offsets[1]):
        for ix,rx in enumerate(offsets[0]):
            if "column_index" not in layer and not _inside(layer,ix,iy):
                continue
            if "_blocks" in layer:
                block = layer["_blocks"][ix,iy]
            elif "vertices_nm" in layer:
                block = _quad(n,layer["vertices_nm"],ix,iy,scale)
            elif angle:
                location = [center[0]+c*rx-s*ry,center[1]+s*rx+c*ry]
                block = _rectangle(n,pitch,location,scale,angle)
            else:
                block = np.kron(axes[0][ix],axes[1][iy])
            yield iy*counts[0]+ix, block


def _profile(layer, scale, k, n, clad):
    """Project epsilon and inverse epsilon separately onto the full transverse basis."""
    material = np.eye((2*n)**2,dtype=complex)*clad**2
    inverse = np.eye((2*n)**2,dtype=complex)/clad**2
    for index,block in _blocks(layer,scale,k,n):
        value = complex(*layer["column_index"][index])
        material += (value**2-clad**2)*block
        inverse += (1/value**2-1/clad**2)*block
    if not material.imag.any() and not inverse.imag.any():
        return material.real,inverse.real
    return material,inverse


def _tensor_profile(layer,scale,k,n,clad,D,G):
    # Eliminate Ez locally before projection, including shear coupling.
    size = (2*n)**2
    inverse = np.eye(size,dtype=complex)/clad**2
    Q = np.eye(2*size,dtype=complex)*clad**2-G.T @ G
    coupling = np.zeros((2*size,size),complex)
    J = np.array([[0,1],[-1,0]])
    for i,block in _blocks(layer,scale,k,n):
        value = complex(*layer["column_index"][i])
        eps = value**2*np.eye(3)
        tensor = layer["column_epsilon"][i]
        if tensor is not None:
            eps += np.asarray(tensor)-value.real**2*np.eye(3)
        v = -J @ eps[:2,2]
        z = eps[2,2]
        inverse += (1/z-1/clad**2)*block
        Q += np.kron(J @ eps[:2,:2] @ J.T-np.outer(v,v)/z-clad**2*np.eye(2),block)
        coupling += np.kron(v[:,None]/z,block)
    P = np.eye(2*size)-D.T @ inverse @ D
    if coupling.any():
        return _directional(P,Q,1j*coupling @ D,D,None)
    values,h = np.linalg.eig(Q @ P)
    return values,h,P,Q,D


def _operator(side, scale, k, n, sector, loss, clad_loss, profile=None):
    if not isinstance(side, dict) or set(side) - {"ellipse","center_nm","angle_rad","epsilon_lossless"} != {"core_nm","n_core","n_clad"}:
        raise ValueError("require core_nm, n_core and n_clad")
    a, c = side["n_core"], side["n_clad"]
    if not (_pair(side["core_nm"]) and _positive(a) and _positive(c) and a >= c):
        raise ValueError("require positive widths and real core >= cladding")
    center = side.get("center_nm",[0,0])
    full = sector == "both"
    if (not isinstance(center,list) or len(center) != 2 or
            any(type(x) not in (int,float) or not math.isfinite(x) for x in center)
            or (not full and any(center))):
        raise ValueError("finite [x,y] centers, choose both for offsets")
    angle = side.get("angle_rad",0)
    if type(angle) not in (int,float) or not math.isfinite(angle) or (angle and not full):
        raise ValueError("choose both for finite rotation angle_rad")
    ellipse = side.get("ellipse",False)
    if type(ellipse) is not bool or (ellipse and (not full or profile is not None)):
        raise ValueError("use ellipse with both sectors and no pixel profile")
    (x,dx),(y,dy) = [_basis(n,w,s,k,t,full) for w,s,t in zip(side["core_nm"],scale,center)]
    if full:
        n *= 2
    I = np.eye(n)
    if full:
        X,Y = np.kron(dx,I),np.kron(I,dy)
        D = np.hstack((-Y,X))
        G = np.hstack((X,Y))
        if profile is not None and "column_index" not in profile:
            curl_core = sum(block for _,block in _blocks(profile,scale,k,n//2))
            profile = None
        else:
            curl_core = (_rectangle(n//2,side["core_nm"],center,scale,angle,ellipse)
                         if angle or ellipse else np.kron(x,y))
        core = np.kron(np.eye(2),curl_core)
    else:
        ix = int(sector == "Ex")  # Hx odd-odd in Ex sector
        iy = 1-ix
        Dx = [np.kron(dx,I), -np.kron(dx.T,I)]
        Dy = [np.kron(I,dy), -np.kron(I,dy.T)]
        D = np.hstack((-Dy[ix],Dx[iy]))
        G = np.hstack((Dx[ix],Dy[iy]))
        core = np.zeros((2*n*n,2*n*n))
        core[:n*n,:n*n] = np.kron(x[ix],y[ix])
        core[n*n:,n*n:] = np.kron(x[iy],y[iy])
        curl_core = np.kron(x[ix],y[iy])
    tensor = side.get("epsilon_lossless")
    if "epsilon_lossless" in side:
        from .hybrid_mechanics import _array
        tensor = _array(tensor,(3,3))
        if (not full or not np.allclose(tensor,tensor.T,atol=1e-14,rtol=1e-14)
                or np.linalg.eigvalsh(tensor)[0]<=0):
            raise ValueError("use both sectors and a positive symmetric permittivity")
    if loss:
        a = complex(a,loss)
    if clad_loss:
        c = complex(c,clad_loss)
    longitudinal = a**2 if tensor is None else tensor[2,2]+a**2-side["n_core"]**2
    K = np.eye(n*n)/c**2 + (1/longitudinal-1/c**2)*curl_core
    if profile is not None:
        if "column_epsilon" in profile:
            return _tensor_profile(profile,scale,k,n//2,c,D,G)
        material,K = _profile(profile,scale,k,n//2,c)
        Q = np.kron(np.eye(2),material)-G.T @ G
    else:
        Q = np.eye(2*n*n)*c**2+(a*a-c*c)*core-G.T @ G
    P = np.eye(2*n*n)-D.T @ K @ D
    if tensor is not None:
        # u = (Ey, -Ex) for H=(Hx,Hy) up to a global sign.
        J = np.array([[0,1],[-1,0]])
        Q += np.kron(J @ tensor[:2,:2] @ J.T-side["n_core"]**2*np.eye(2),curl_core)
        if np.any(tensor[:2,2]):
            # U=(-Ey,Ex), v dot U = epsilon_zt E_t. Eliminate Ez locally.
            v = -J @ tensor[:2,2]
            Q = Q-np.kron(np.outer(v,v)/longitudinal,curl_core)
            coupling = 1j*np.kron(v[:,None],curl_core) @ D/longitudinal
            return _directional(P,Q,coupling,D,v)
    if profile is None and tensor is None and a == c and not clad_loss:
        # Homogeneous medium has repeated polarizations with a real symmetric product.
        values, h = np.linalg.eigh(c*c*np.eye(2*n*n)-D.T @ D-G.T @ G)
    else:
        values, h = np.linalg.eig(Q @ P)
    return values,h,P,Q,D


def _directional(P,Q,coupling,curl,v):
    """First-order Maxwell system for nonzero transverse-longitudinal shear."""
    b,w = np.linalg.eig(np.block([[coupling,Q],[P,-coupling.T]]))
    h,u = np.vsplit(w,2)
    flux = np.sum(h.conj()*u,axis=0).real
    propagating = abs(b.imag)<1e-11
    if np.any(propagating & (abs(flux)<1e-11)):
        raise ValueError("unresolved grazing tensor mode")
    forward = np.where(propagating,flux>0,b.imag>0)
    if forward.sum()!=len(P):
        raise ValueError("unresolved tensor mode count")
    def basis(mask,sign):
        H = h[:,mask]
        if np.linalg.cond(H)>1e10:
            raise ValueError("unresolved directional basis")
        return H,sign*u[:,mask],sign*b[mask],curl
    return dict(plus=basis(forward,1),minus=basis(~forward,-1),v=v)


def _admittance(side, scale, k, n, sector, length=None, loss=0, clad_loss=0, profile=None):
    if length is None and "epsilon_lossless" in side:
        raise ValueError("tensor cores supported only inside finite sections")
    operator = _operator(side, scale, k, n, sector, loss, clad_loss, profile)
    if isinstance(operator,dict):
        def maps(modes):
            h,u,b,_ = modes
            inverse = np.linalg.inv(h)
            return u @ inverse,(h*np.exp(1j*k*length*b)) @ inverse
        z,t = maps(operator["plus"])
        operator["reverse"] = maps(operator["minus"])
        return z,t,operator
    values,h,P,Q,curl = operator
    c = side["n_clad"]
    if np.min(abs(values)) < 1e-12 or np.linalg.cond(h) > 1e10:
        raise ValueError("unresolved grazing or defective basis")
    b = np.sqrt(values.astype(complex))
    # Roundoff in a repeated forward eigenvalue can create a conjugate pair.
    near_real = (b.real > c) & (abs(b.imag) < 1e-12)
    if not np.iscomplexobj(Q):
        b[near_real] = b[near_real].real
    b[b.imag < 0] *= -1
    u = (P @ h)/b
    Z = u @ np.linalg.inv(h)
    error = max(np.linalg.norm(Z-Z.T),np.linalg.norm(Z @ Q @ Z-P))/np.linalg.norm(Z)
    if error > 1e-7 or np.linalg.eigvalsh((Z+Z.conj().T)/2)[0] < -1e-8:
        raise ValueError("unresolved outgoing operator")
    if length is not None:
        transfer = (h*np.exp(1j*k*length*b)) @ np.linalg.inv(h)
        return Z,transfer,(h,u,b,curl)
    propagating = np.flatnonzero(b.imag == 0)
    groups = []
    for j in sorted(propagating,key=lambda j: -b[j].real):
        beta = float(b[j].real)
        if abs(beta-c) < 1e-9:
            raise ValueError("unresolved continuum threshold")
        if beta < c:
            continue
        if beta > side["n_core"]:
            raise ValueError("unresolved guided flux")
        if not groups or abs(beta-b[groups[-1][0]].real) > 1e-10:
            groups.append([])
        groups[-1].append(j)
    ports = []
    for group in groups:
        beta = float(np.mean(b[group].real))
        basis = h[:,group]
        # Recover a real spanning set even for conjugate roundoff pairs.
        if len(group) == 1:
            vectors = basis.real
        else:
            vectors = np.linalg.svd(np.hstack((basis.real,basis.imag)),full_matrices=False)[0][:,:len(group)]
        gram = vectors.T @ Z.real @ vectors
        normalized = vectors @ np.linalg.inv(np.linalg.cholesky(gram).T)
        # Select a reproducible gauge by projecting the strongest remaining coordinate.
        for _ in group:
            strengths = np.sum(normalized**2,axis=1)
            pivot = np.flatnonzero(strengths >= strengths.max()*(1-1e-10))[0]
            direction = normalized[pivot]/math.sqrt(strengths[pivot])
            v = normalized @ direction
            ports.append((beta,v))
            normalized = normalized-np.outer(v,direction)
    if ports:
        H = np.column_stack([v for _,v in ports])
        if np.linalg.norm(H.T @ Z @ H-np.eye(len(ports))) > 1e-7:
            raise ValueError("unresolved guided power basis")
    return Z,ports,dict(operator_residual=float(error), multiplicities=list(map(len,groups)),
                        decaying=len(b)-len(propagating),continuum=len(propagating)-len(ports))


def _cascade(modes, layers, scale, k, n, sector, incident, lateral=None, far=None):
    # Blocks map signed H amplitudes to signed H amplitudes.
    # Join a new interface on the right after propagating over the last layer.
    z = modes[0][0]
    eye = np.eye(len(z))
    A,D = np.zeros_like(z),np.zeros_like(z)
    B,C,T = eye,eye,eye
    zb,Tb = z,T
    steps = []
    details = None
    previous_index = None
    spacer = None
    for index,layer in enumerate([*layers,None]):
        if layer is not None and "continuous_orders" in layer:
            if spacer is not None:
                raise ValueError("combine adjacent continuous spacers")
            from .hybrid_radiation import gap
            _operator(layer["guide"],scale,k,n,sector,0,0)
            spacer = gap(layer,scale,k,n,sector)
            continue
        if layer is None:
            y,propagate,next_details = modes[1][0],eye,None
        else:
            y,propagate,next_details = _admittance(layer["guide"],scale,k,n,sector,layer["length_nm"],
                                      layer.get("k_core",0),layer.get("k_clad",0),
                                      layer if "core_mask" in layer or "column_index" in layer else None)
        yb,propagate_back = (next_details["reverse"] if isinstance(next_details,dict)
                             else (y,propagate))
        if spacer is None:
            F = np.linalg.solve(zb+y,z+zb)
            R = F-eye
            L = eye-R if z is zb and y is yb else np.linalg.solve(zb+y,y+yb)
            G = L-eye if z is not zb or y is not yb else -R
        else:
            # Inward signed E: z*f-zb*r and yb*b-y*t. Solve for
            # reflected r and transmitted t from f and reverse b.
            U,V = spacer[:2]
            rr,tt = np.vsplit(np.linalg.solve(np.block([[zb+U,V],[V,y+U]]),
                               np.block([[z-U,-V],[-V,yb-U]])),2)
            R,L = np.hsplit(rr,2)
            F,G = np.hsplit(tt,2)
        forward = T @ C
        back = B @ Tb
        loop = T @ D @ Tb
        response = np.linalg.solve(eye-loop @ R,np.hstack((forward,loop @ L)))
        x,w = np.hsplit(response,2)
        steps.append((z,zb,Tb,C,D,R,L,x,w,details,previous_index,spacer,F,G,index))
        previous_index = index
        spacer = None
        details = next_details
        A,B = A+back @ R @ x, back @ (L+R @ w)
        C,D = F @ x,F @ w+G
        T,z = propagate,y
        Tb,zb = propagate_back,yb
    a,b = incident
    # Recover signed waves at both ends without propagating any evanescent
    # field backwards through its decay. Include standing-wave flux terms.
    incoming = -b
    losses = [np.zeros((a.shape[1],a.shape[1]),complex) for _ in layers]
    volumes = [None]*len(layers)
    for Z,Zb,Tb,previous,reflection,R,L,x,w,details,index,spacer,F,G,j in reversed(steps):
        forward = x @ a+w @ incoming
        reverse = R @ forward+L @ incoming
        if spacer is not None:
            # The real impedance is exclusively the outgoing grazing pole.
            jump = forward+reverse-(F @ forward+G @ incoming+incoming)
            lateral["gap"+str(j-1)] = jump.conj().T @ spacer[0].real @ jump
            if len(spacer)==3:
                far["gap"+str(j-1)] = [list(map(_pair_complex,v)) for v in spacer[2] @ jump]
            layer = layers[j-1]
            if "shape" in layer:
                # Thermal sampling footprint only. Radiation leaves laterally.
                guide = layer["guide"]
                angle = guide.get("angle_rad",0)
                c,s = math.cos(angle),math.sin(angle)
                x,y = guide.get("center_nm",[0,0])
                w,h = guide["core_nm"]
                zero = [list(map(_pair_complex,row)) for row in losses[j-1]]
                count = math.prod(layer["shape"])
                volumes[j-1] = dict(angle_rad=angle,shape=layer["shape"],
                    origin_nm=[x-(w*c-h*s)/2,y-(w*s+h*c)/2,sum(t["length_nm"] for t in layers[:j-1])],
                    spacing_nm=[v/m for v,m in zip([w,h,layer["length_nm"]],layer["shape"])],
                    absorption=[zero]*count,outside=zero,regions=["core"]*count,k_clad=0)
        if index is None:
            break
        incoming = Tb @ reverse
        start = previous @ a+reflection @ incoming
        def flux_at(f,g):
            if Z is Zb:
                return (f+g).conj().T @ Z @ (f-g)
            return (f+g).conj().T @ (Z @ f-Zb @ g)
        enter = flux_at(start,incoming)
        leave = flux_at(forward,reverse)
        flux = enter-leave
        gram = (flux+flux.conj().T)/2
        if np.linalg.eigvalsh(gram)[0] < -1e-7:
            raise ValueError("unresolved negative section absorption")
        losses[index] = gram
        if "shape" in layers[index]:
            from .hybrid_heat import _section
            volumes[index] = _section(layers[index],scale,k,n,sector,details,start,reverse,
                                      sum(t["length_nm"] for t in layers[:index]))
    return A @ a-B @ b, C @ a-D @ b, losses, volumes


def _angular(side,scale,k,n,sector,outgoing,spec,load=None):
    """Continuous angular power from a prescribed outgoing H trace in uniform space."""
    c = side["n_clad"]
    if side["n_core"]!=c:
        raise ValueError("angular windows require a homogeneous exterior")
    theta,phi,orders = (spec[key] for key in ("theta_rad","phi_rad","orders"))
    if (not all(isinstance(r,list) and len(r)==2 for r in (theta,phi,orders))
            or not all(type(x) in (int,float) and math.isfinite(x) for x in theta+phi)
            or not 0<=theta[0]<theta[1]<=math.pi/2 or not 0<phi[1]-phi[0]<=math.tau
            or not all(type(x) is int and 1<=x<=256 for x in orders)):
        raise ValueError("require outward polar and azimuth intervals and two orders in 1..256")

    def nodes(a,b,count):
        x,w = np.polynomial.legendre.leggauss(count)
        return a+(b-a)*(x+1)/2,w*(b-a)/2

    mu,wm = nodes(math.cos(theta[1]),math.cos(theta[0]),orders[0])
    az,wa = nodes(*phi,orders[1])
    x,y = np.cos(az),np.sin(az)
    phase = (-1j)**np.r_[0:2*n:2,1:2*n:2]
    powers = np.zeros((2,outgoing.shape[1],outgoing.shape[1]),complex)
    for u,w in zip(mu,wm):
        q = k*c*math.sqrt(1-u*u)
        # Unitary 2D Fourier transform, Hermites ordered even then odd.
        hx,hy = [np.vstack(_hermite(n,q*s*t))*phase[:,None]*math.sqrt(s)
                 for s,t in zip(scale,(x,y))]
        if sector=="both":
            blocks = [(hx,hy)]*2
        else:
            blocks = [(hx[:n],hy[:n]),(hx[n:],hy[n:])]
            if sector=="Ex":
                blocks.reverse()
        a,b = [(vx[:,None,:]*vy[None,:,:]).reshape(-1,len(az)).T @ field
               for (vx,vy),field in zip(blocks,np.split(outgoing,2))]
        # d²q = (kc)² mu dmu dphi. H radial for s and azimuthal for p.
        for j,h in enumerate((x[:,None]*a+y[:,None]*b,u*(x[:,None]*b-y[:,None]*a))):
            if load and "gap_nm" in load:
                from .hybrid_radiation import transmit
                h = h*transmit(c,u,k,load,j)
            powers[j] += k*k*c*w*(h.conj().T @ (wa[:,None]*h))
    return dict(s=powers[0],p=powers[1],total=powers.sum(axis=0))


def _windows(side,scale,k,n,sector,Z,outgoing,guided,windows,load=None):
    """Finite signed outward flux, retaining guided and near-field interference."""
    result = {}
    bound = np.zeros_like(outgoing)
    for _,v in guided:
        bound += np.outer(v,(Z@v).real@outgoing)
    cache = {}
    def save(spec,values):
        result[spec["id"]] = dict(spec=spec,forms={
            name:[list(map(_pair_complex,row)) for row in matrix] for name,matrix in values.items()})

    modes = None
    for spec in windows:
        if "theta_rad" in spec:
            save(spec,_angular(side,scale,k,n,sector,outgoing,spec,load))
            continue
        width,center = spec["width_nm"],spec["center_nm"]
        angle,distance = spec["angle_rad"],spec["distance_nm"]
        if (not _pair(width) or len(center)!=2 or
                not all(type(x) in (int,float) and math.isfinite(x) for x in [*center,angle,distance])
                or distance<0):
            raise ValueError("give finite receiver center, angle, positive widths and outward distance")
        if modes is None:
            _,_,(h,_,b,_) = _admittance(side,scale,k,n,sector,length=0)
            modes = np.linalg.solve(h,np.hstack((outgoing,bound)))
            decay = b.imag>0
        if distance not in cache:
            amplitudes = np.exp(1j*k*distance*b)[:,None]*modes
            total,g = np.split(h@amplitudes,2,axis=1)
            ev = h[:,decay]@amplitudes[decay,:outgoing.shape[1]]
            cache[distance] = total,g,ev
        total,g,ev = cache[distance]
        overlap = _rectangle(n,width,center,scale,angle)
        if sector=="both":
            mask = np.kron(np.eye(2),overlap)
        else:
            # Hx is odd-odd in Ex symmetry, Hy is even-even.
            even = (np.arange(n)[:,None]*2*n+np.arange(n)).ravel()
            odd = even+n*(2*n+1)
            parts = [overlap[np.ix_(ids,ids)] for ids in (even,odd)]
            if sector=="Ex":
                parts.reverse()
            zero = np.zeros_like(parts[0])
            mask = np.block([[parts[0],zero],[zero,parts[1]]])

        def form(h):
            power = h.conj().T@mask@(Z@h)
            return (power+power.conj().T)/2
        values = dict(total=form(total),guided=form(g),residual=form(total-g))
        values["interference"] = values["total"]-values["guided"]-values["residual"]
        values.update(continuum=form(total-g-ev),evanescent=form(ev))
        values["continuum_decay_cross"] = values["residual"]-values["continuum"]-values["evanescent"]
        save(spec,values)
    return result


def _junction(sides, scale, k, n, sector, layers, traces=None, windows=(), radiation_load=None, left_load=None):
    if left_load is None:
        modes = [_admittance(sides[0],scale,k,n,sector)]
    else:
        from .hybrid_radiation import load
        _operator(sides[0],scale,k,n,sector,0,0)
        if "epsilon_lossless" in sides[0]:
            raise ValueError("require isotropic left exterior")
        modes = [load(sides[0],scale,k,n,sector,left_load)]
    if radiation_load is None:
        modes.append(_admittance(sides[1],scale,k,n,sector))
    else:
        from .hybrid_radiation import load
        _operator(sides[1],scale,k,n,sector,0,0)  # validate exterior
        if "epsilon_lossless" in sides[1]:
            raise ValueError("require isotropic right exterior")
        modes.append(load(sides[1],scale,k,n,sector,radiation_load))
    ports = [(i,b,v) for i,(_,rows,_) in enumerate(modes) for b,v in rows]
    labels = ["left","right"]
    if traces is not None:
        traces.extend(v for _,_,v in ports)
    result = dict(terms=n, scale_nm=scale, diagnostics=[q for _,_,q in modes],
                  ports=[dict(side=labels[i],n_eff=b) for i,b,v in ports])
    if not ports:
        return dict(result,status="no_guided_trial",S=None,drives=[])
    launches = [np.column_stack([v if i == j else np.zeros_like(v) for j,b,v in ports])
                for i in range(2)]
    losses = []
    lateral = {}
    far = {}
    if layers:
        from .hybrid_sweep import cascade
        propagate = cascade if any("faces_nm" in layer for layer in layers) else _cascade
        left,right,losses,result["volumes"] = propagate(modes,layers,scale,k,n,sector,launches,**(dict(lateral=lateral,far=far) if propagate is _cascade else {}))
        outgoing_fields = (-left,right)
    else:
        # Use H for the common trace. Reflected waves preserve transverse E.
        rhs = np.column_stack([2*(1-2*i)*modes[i][0] @ v for i,b,v in ports])
        field = np.linalg.solve(modes[0][0]+modes[1][0],rhs)
        outgoing_fields = (launches[0]-field, launches[1]+field)
    S = []
    radiation = {}
    drives = [dict() for _ in ports]
    for i,(Z,guided,_) in enumerate(modes):
        outgoing = outgoing_fields[i]
        if windows:
            selected = [w for w in windows if w["side"]==labels[i]]
            if selected:
                result.setdefault("windows",{}).update(
                    _windows(sides[i],scale,k,n,sector,Z,outgoing,guided,selected,
                             radiation_load if i else left_load))
        flux = outgoing.conj().T @ Z @ outgoing
        gram = (flux+flux.conj().T)/2
        power = np.diag(gram).real.copy()
        bound = np.zeros(len(ports))
        for _,v in guided:
            amplitude = (Z @ v).real @ outgoing
            S.append(list(map(_pair_complex, amplitude)))
            bound += abs(amplitude)**2
            gram -= np.outer(amplitude.conj(),amplitude)
        if np.linalg.eigvalsh(gram)[0] < -1e-7:
            raise ValueError("unresolved radiation power")
        radiation[labels[i]] = [list(map(_pair_complex,row)) for row in gram]
        for a,drive in enumerate(drives):
            drive[labels[i]] = dict(guided_W=float(bound[a]), radiation_W=float(power[a]-bound[a]))
    if far:
        result["gap_ports"] = far
    for name,g in lateral.items():
        radiation[name] = [list(map(_pair_complex,row)) for row in g]
        for a,drive in enumerate(drives):
            drive[name] = dict(radiation_W=float(g[a,a].real))
    result["absorption"] = [[list(map(_pair_complex,row)) for row in g] for g in losses]
    for a,drive in enumerate(drives):
        drive["absorbed_W"] = [float(g[a,a].real) for g in losses]
        drive["balance_W"] = 1-sum(drive["absorbed_W"])-sum(sum(drive[key].values()) for key in radiation)
    matrix = np.array(S)
    error = float(np.max(abs(matrix-matrix.transpose(1,0,2))))
    if (error > 1e-7 or any(abs(d["balance_W"]) > 1e-7 or
            min(d[s]["radiation_W"] for s in labels) < -1e-7 for d in drives)):
        raise ValueError("unresolved flux or reciprocity")
    return dict(result,status="computed",S=S,radiation=radiation,drives=drives,reciprocity_error=error)


def drive(trial, incident_sqrt_W):
    """Coherent guided incidence on one saved projection, without repeating the solve."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if trial.get("status") != "computed" or "radiation" not in trial:
        raise ValueError("require a single computed projection with radiation matrices")
    n = len(trial["ports"])
    if (not isinstance(incident_sqrt_W,list) or len(incident_sqrt_W) != n
            or any(not isinstance(z,list) or len(z) != 2
                   or any(type(t) not in (int,float) or not math.isfinite(t) for t in z)
                   for z in incident_sqrt_W)):
        raise ValueError("one complex power wave per port")
    a = np.array([complex(*z) for z in incident_sqrt_W])

    def apply(matrix):
        return np.array([[complex(*z) for z in row] for row in matrix]) @ a

    out = apply(trial["S"])
    rad = {side: float(np.vdot(a,apply(matrix)).real) for side,matrix in trial["radiation"].items()}
    loss = [float(np.vdot(a,apply(matrix)).real) for matrix in trial.get("absorption",[])]
    power = float(np.vdot(a,a).real)
    other = {}
    if "other_guided" in trial:
        other["other_guided_W"] = {side:sum(float(abs(apply([r["S"]])[0])**2)
            for r in trial["other_guided"] if r["side"]==side) for side in ("left","right")}
    if "lead_absorption" in trial:
        other["lead_absorbed_W"] = {s:float(np.vdot(a,apply(g)).real)
                                    for s,g in trial["lead_absorption"].items()}
    if "windows" in trial:
        other["windows_W"] = {key:{name:float(np.vdot(a,apply(matrix)).real)
                                    for name,matrix in window["forms"].items()}
                              for key,window in trial["windows"].items()}
    remaining = power-sum(other.get("other_guided_W",{}).values())-sum(other.get("lead_absorbed_W",{}).values())
    return dict(status="computed",incident_W=power,**other,outgoing_sqrt_W=list(map(_pair_complex,out)),
                absorbed_W=loss,radiation_W=rad,balance_W=remaining-sum(loss)-sum(rad.values())-float(np.vdot(out,out).real))


def solve(*, left, right, wavelength_nm, scale_nm, terms, polarization, layers=None, _traces=None, windows=(), radiation_load=None, left_load=None, _trial_traces=None):
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if not (_positive(wavelength_nm) and _pair(scale_nm) and type(terms) is int
            and 4 <= terms <= (7 if polarization == "both" else 12)
            and polarization in ("Ex","Ey","both")):
        raise ValueError("positive vacuum wavelength and scales, 4 to 12 terms for Ex/Ey or 4 to 7 for both")
    if windows:
        if (not isinstance(windows,list)
                or any(not isinstance(w,dict) or set(w) not in (
                       {"id","side","width_nm","center_nm","angle_rad","distance_nm"},
                       {"id","side","theta_rad","phi_rad","orders"})
                       or w["side"] not in ("left","right") or not isinstance(w["id"],str)
                       or not w["id"].strip() for w in windows)
                or len({w["id"] for w in windows})!=len(windows)):
            raise ValueError("give named distinct observation windows in a single facet solve")
    if radiation_load is not None and any(
            w["side"]=="right" and "theta_rad" not in w
            for w in windows):
        raise ValueError("continuous right windows require angular sampling")
    if left_load is not None and any(w["side"]=="left" and "theta_rad" not in w for w in windows):
        raise ValueError("continuous left windows require angular sampling")
    if layers is None:
        layers = []
    if not isinstance(layers,list) or any(not isinstance(t,dict) or set(t)-{"edge_return","opening","continuous_orders","k_core","k_clad","padding","shape","nodes","core_mask","column_index","column_epsilon","vertices_nm","faces_nm"} != {"guide","length_nm"}
            or type(t.get("k_core",0)) not in (int,float) or not 0 <= t.get("k_core",0) < math.inf
            or type(t.get("k_clad",0)) not in (int,float) or not 0 <= t.get("k_clad",0) < math.inf
            or not _positive(t["length_nm"]) for t in layers):
        raise ValueError("supply ordered guide sections with positive length_nm")
    if any("continuous_orders" in t for t in layers) and any("faces_nm" in t for t in layers):
        raise ValueError("continuous spacers require planar guide sections")
    for layer in layers:
        if ("opening" in layer or "edge_return" in layer) and "continuous_orders" not in layer:
            raise ValueError("opening requires a continuous spacer")
        if "faces_nm" in layer and ("column_index" not in layer or "vertices_nm" in layer):
            raise ValueError("faces_nm requires column_index and replaces vertices_nm")
        if "vertices_nm" in layer and "column_index" not in layer:
            raise ValueError("vertices_nm requires column_index")
        if "column_epsilon" in layer:
            from .hybrid_mechanics import _array
            tensors = layer["column_epsilon"]
            if "column_index" not in layer or len(tensors)!=len(layer["column_index"]):
                raise ValueError("require matching padded column_index and column_epsilon")
            for item in tensors:
                if item is not None:
                    tensor = _array(item,(3,3))
                    if (not np.allclose(tensor,tensor.T,atol=1e-14,rtol=1e-14)
                            or np.linalg.eigvalsh(tensor)[0]<=0):
                        raise ValueError("require positive symmetric column tensor")
        if "padding" in layer:
            pad = layer["padding"]
            if ("shape" not in layer or not isinstance(pad,list) or len(pad)!=2
                    or any(type(x) is not int or x<0 for x in pad)):
                raise ValueError("supply shape and nonnegative [x,y] padding in cells")
        if not isinstance(layer["guide"],dict):
            raise ValueError("require a guide object")
        if layer["guide"].get("ellipse") and "shape" in layer:
            raise ValueError("ellipse does not support rectangular heat grids")
        if "shape" in layer or "nodes" in layer:
            shape = layer.get("shape")
            if (not isinstance(shape,list) or len(shape) != 3
                    or any(type(m) is not int or m < 1 for m in shape)
                    or type(layer.get("nodes",6)) is not int or not 1 <= layer.get("nodes",6) <= 64):
                raise ValueError("positive integer shape=[nx,ny,nz] and 1..64 axial nodes")
        if "core_mask" in layer or "column_index" in layer:
            if "shape" not in layer or polarization!="both":
                raise ValueError("sample profiles with shape and both sectors")
            if "column_index" in layer and "epsilon_lossless" in layer["guide"]:
                raise ValueError("column_index requires isotropic profiles")
            nx,ny,_ = layer["shape"]
            px,py = layer.get("padding",[0,0])
            if "core_mask" in layer:
                mask = layer["core_mask"]
                if (not isinstance(mask,list) or len(mask)!=ny or any(not isinstance(row,list)
                        or len(row)!=nx or any(type(v) is not bool for v in row) for row in mask)
                        or not any(map(any,mask))):
                    raise ValueError("require ny by nx boolean core_mask with nonempty core")
            if "column_index" in layer:
                if "vertices_nm" in layer:
                    _check_mesh(layer,nx+2*px,ny+2*py)
                if "faces_nm" in layer:
                    faces = layer["faces_nm"]
                    if not isinstance(faces,list) or len(faces)!=layer["shape"][2]+1:
                        raise ValueError("require nz+1 transverse faces_nm")
                    for mesh in faces:
                        _check_mesh(dict(layer,vertices_nm=mesh),nx+2*px,ny+2*py)
                values = layer["column_index"]
                if (not isinstance(values,list) or len(values)!=(nx+2*px)*(ny+2*py) or
                        any(not isinstance(v,list) or len(v)!=2 or not _positive(v[0])
                            or type(v[1]) not in (float,int) or not 0<=v[1]<math.inf for v in values)):
                    raise ValueError("require passive column_index [n,k] per padded column")
    k = math.tau/wavelength_nm
    trials = []
    for name,s,n in (("base",scale_nm,terms-2),("fine",scale_nm,terms),
                     ("wide",[1.25*x for x in scale_nm],terms)):
        traces = _traces if name=="fine" else None
        if _trial_traces is not None:
            _trial_traces[name] = traces = [] if traces is None else traces
        trials.append(_junction((left,right),s,k,n,polarization,layers,traces,windows,radiation_load,left_load))
    base,fine,wide = trials
    status = fine["status"]
    if any([p["side"] for p in r["ports"]] != [p["side"] for p in fine["ports"]] for r in trials):
        status = "unstable_port_count"
    return dict(status=status,base=base,fine=fine,wide=wide,phase="exp(-iwt)",
                polarization=polarization,wavelength_nm=wavelength_nm,
                reference_planes_nm=[0,sum(t["length_nm"] for t in layers)])


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
