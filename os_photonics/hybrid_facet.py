"""Projected tangential Maxwell matching on whole-plane Hermite functions."""
import json
import math
import sys

from .open_facet import _positive, _pair, _pair_complex, np


def _basis(count, width, scale, k, center, full):
    half = width/(2*scale)
    if half+abs(center/scale) > 8:
        raise ValueError("increase Hermite scale")
    nodes, weights = np.polynomial.legendre.leggauss(80)
    u = nodes*half + center/scale
    h = [np.exp(-.5*u*u)/math.pi**.25]
    h.append(math.sqrt(2)*u*h[0])
    for j in range(2, 2*count):
        h.append(math.sqrt(2/j)*u*h[-1]-math.sqrt((j-1)/j)*h[-2])
    even, odd = np.array(h[::2]), np.array(h[1::2])
    m = np.arange(count)
    derivative = (np.diag(-np.sqrt(m+.5)) + np.diag(np.sqrt(m[1:]),1))/(scale*k)
    if full:
        h = np.vstack((even,odd))
        zero = np.zeros_like(derivative)
        return (h*(half*weights)) @ h.T, np.block([[zero,-derivative.T],[derivative,zero]])
    return [(a*(half*weights)) @ a.T for a in (even,odd)], derivative


def _operator(side, scale, k, n, sector):
    if not isinstance(side, dict) or set(side) - {"center_nm"} != {"core_nm","n_core","n_clad"}:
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
    (x,dx),(y,dy) = [_basis(n,w,s,k,t,full) for w,s,t in zip(side["core_nm"],scale,center)]
    if full:
        n *= 2
    I = np.eye(n)
    if full:
        X,Y = np.kron(dx,I),np.kron(I,dy)
        D = np.hstack((-Y,X))
        G = np.hstack((X,Y))
        curl_core = np.kron(x,y)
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
    K = np.eye(n*n)/c**2 + (1/a**2-1/c**2)*curl_core
    P = np.eye(2*n*n)-D.T @ K @ D
    Q = np.eye(2*n*n)*c**2+(a*a-c*c)*core-G.T @ G
    if a == c:
        # Homogeneous medium has repeated polarizations with a real symmetric product.
        values, h = np.linalg.eigh(c*c*np.eye(2*n*n)-D.T @ D-G.T @ G)
    else:
        values, h = np.linalg.eig(Q @ P)
    return values,h,P,Q


def _admittance(side, scale, k, n, sector):
    values,h,P,Q = _operator(side, scale, k, n, sector)
    c = side["n_clad"]
    if np.min(abs(values)) < 1e-12 or np.linalg.cond(h) > 1e10:
        raise ValueError("unresolved grazing or defective basis")
    b = np.sqrt(values.astype(complex))
    b[b.imag < 0] *= -1
    u = (P @ h)/b
    Z = u @ np.linalg.inv(h)
    error = max(np.linalg.norm(Z-Z.T),np.linalg.norm(Z @ Q @ Z-P))/np.linalg.norm(Z)
    if error > 1e-7 or np.linalg.eigvalsh((Z+Z.conj().T)/2)[0] < -1e-8:
        raise ValueError("unresolved outgoing operator")
    propagating = np.flatnonzero(b.imag == 0)
    ports = []
    for j in sorted(propagating,key=lambda j: -b[j].real):
        beta = float(b[j].real)
        if abs(beta-c) < 1e-9:
            raise ValueError("unresolved continuum threshold")
        if beta < c:
            continue
        if ports and abs(beta-ports[-1][0]) < 1e-8:
            raise ValueError("unresolved guided degeneracy")
        v = h[:,j].real
        flux = v @ (Z @ v).real
        if flux <= 0 or beta > side["n_core"]:
            raise ValueError("unresolved guided flux")
        v = v * (np.sign(v[np.argmax(abs(v))])/math.sqrt(flux))
        ports.append((beta,v))
    return Z,ports,dict(operator_residual=float(error),
                        decaying=len(b)-len(propagating),continuum=len(propagating)-len(ports))


def _junction(sides, scale, k, n, sector):
    modes = [_admittance(side,scale,k,n,sector) for side in sides]
    ports = [(i,b,v) for i,(_,rows,_) in enumerate(modes) for b,v in rows]
    labels = ["left","right"]
    result = dict(terms=n, scale_nm=scale, diagnostics=[q for _,_,q in modes],
                  ports=[dict(side=labels[i],n_eff=b) for i,b,v in ports])
    if not ports:
        return dict(result,status="no_guided_trial",S=None,drives=[])
    # Use H for the common trace. Reflected power waves preserve transverse E.
    rhs = np.column_stack([2*(1-2*i)*modes[i][0] @ v for i,b,v in ports])
    field = np.linalg.solve(modes[0][0]+modes[1][0],rhs)
    S = []
    drives = [dict() for _ in ports]
    for i,(Z,guided,_) in enumerate(modes):
        launch = np.column_stack([v if i == j else np.zeros_like(v) for j,b,v in ports])
        outgoing = launch-(1-2*i)*field
        power = np.sum(outgoing.conj()*(Z @ outgoing),axis=0).real
        bound = np.zeros(len(ports))
        for _,v in guided:
            amplitude = (Z @ v).real @ outgoing
            S.append(list(map(_pair_complex, amplitude)))
            bound += abs(amplitude)**2
        for a,drive in enumerate(drives):
            drive[labels[i]] = dict(guided_W=float(bound[a]), radiation_W=float(power[a]-bound[a]))
    for drive in drives:
        drive["balance_W"] = 1-sum(sum(drive[key].values()) for key in labels)
    matrix = np.array(S)
    error = float(np.max(abs(matrix-matrix.transpose(1,0,2))))
    if (error > 1e-7 or any(abs(d["balance_W"]) > 1e-7 or
            min(d[s]["radiation_W"] for s in labels) < -1e-7 for d in drives)):
        raise ValueError("unresolved flux or reciprocity")
    return dict(result,status="computed",S=S,drives=drives,reciprocity_error=error)


def solve(*, left, right, wavelength_nm, scale_nm, terms, polarization):
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if not (_positive(wavelength_nm) and _pair(scale_nm) and type(terms) is int
            and 4 <= terms <= (7 if polarization == "both" else 12)
            and polarization in ("Ex","Ey","both")):
        raise ValueError("positive vacuum wavelength and scales, 4 to 12 terms for Ex/Ey or 4 to 7 for both")
    k = math.tau/wavelength_nm
    trials = [_junction((left,right),s,k,n,polarization) for s,n in
              ((scale_nm,terms-2),(scale_nm,terms),([1.25*x for x in scale_nm],terms))]
    base,fine,wide = trials
    status = fine["status"]
    if any([p["side"] for p in r["ports"]] != [p["side"] for p in fine["ports"]] for r in trials):
        status = "unstable_port_count"
    return dict(status=status,base=base,fine=fine,wide=wide,phase="exp(-iwt)",
                polarization=polarization,wavelength_nm=wavelength_nm)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
