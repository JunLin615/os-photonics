"""Scalar projection of a rectangular junction on the whole transverse plane."""
import json
import math
import sys

try:
    import numpy as np
except ModuleNotFoundError as exc:
    if exc.name != "numpy":
        raise
    np = None


def _positive(value):
    return type(value) in (int, float) and math.isfinite(value) and value > 0


def _pair(value):
    return isinstance(value, list) and len(value) == 2 and all(map(_positive, value))


def _axis(size, scale, count):
    # Even Hermite sector. Derivative lives in the odd sector including order 2N-1.
    orders = 2*np.arange(count)
    deriv = np.diag(-np.sqrt((orders+1)/2)) + np.diag(np.sqrt(orders[1:]/2), 1)
    half = size/(2*scale)
    if half > 8:
        raise ValueError("increase Hermite scale")
    t, weights = np.polynomial.legendre.leggauss(80)
    u = half*t
    basis = [np.exp(-.5*u*u)/math.pi**.25]
    basis.append(math.sqrt(2)*u*basis[0])
    for j in range(2, 2*count):
        basis.append(math.sqrt(2/j)*u*basis[-1]-math.sqrt((j-1)/j)*basis[-2])
    h = np.array(basis[::2])
    return deriv.T @ deriv / scale**2, (h*(half*weights)) @ h.T


def _side(side, scales, k, count):
    if not isinstance(side, dict) or set(side) != {"core_nm", "n_core", "n_clad"}:
        raise ValueError("require core_nm and core and cladding indices")
    n, c = side["n_core"], side["n_clad"]
    if not (_positive(n) and _positive(c) and _pair(side["core_nm"]) and 0 <= 1-(c/n)**2 <= .1):
        raise ValueError("require weak guidance, real indices and positive sizes")
    (dx, x), (dy, y) = [_axis(a,b,count) for a,b in zip(side["core_nm"], scales)]
    eye = np.eye(count)
    form = (n*n-c*c)*np.kron(x,y) - (np.kron(dx,eye)+np.kron(eye,dy))/k**2
    margin, v = np.linalg.eigh(form)
    margin, v = margin[::-1], v[:,::-1]
    v *= np.sign(v[np.argmax(abs(v), axis=0),np.arange(len(v))])
    b = np.sqrt((margin+c*c).astype(complex))
    if np.min(abs(b)) < 1e-8*c:
        raise ValueError("unresolved grazing channel")
    guided = margin > 1e-12*n*n
    if np.any(abs(margin) <= 1e-12*n*n):
        raise ValueError("unresolved cladding threshold")
    return v, b, guided


def _pair_complex(z):
    return [float(z.real), float(z.imag)]


def _match(sides, scale, k, count):
    modes = [_side(s, scale, k, count) for s in sides]
    ports = [(i,int(j)) for i,(_,_,g) in enumerate(modes) for j in np.flatnonzero(g)]
    result = dict(terms_per_axis=count, scale_nm=scale,
                  ports=[dict(side=["left","right"][i], order=j,
                              n_eff=float(modes[i][1][j].real)) for i,j in ports])
    if not ports:
        return dict(result, status="no_guided_trial", S=None, drives=[])
    # Scalar continuity and outgoing Dirichlet-to-Neumann maps at z=0.
    operators = [(v*b) @ v.T for v,b,_ in modes]
    incident = np.column_stack([modes[i][0][:,j]/math.sqrt(modes[i][1][j].real)
                                for i,j in ports])
    rhs = np.column_stack([2*operators[i] @ incident[:,a] for a,(i,_) in enumerate(ports)])
    field = np.linalg.solve(sum(operators), rhs)
    out = []
    drives = [dict(left={},right={}) for _ in ports]
    for i,(v,b,guided) in enumerate(modes):
        launched = np.array([p == i for p,_ in ports])
        coeff = v.T @ (field - incident*launched)
        waves = np.sqrt(b.real[:,None])*coeff
        out.append(waves[guided])
        for a,drive in enumerate(drives):
            data = drive[["left","right"][i]]
            data.update(guided_W=float(np.linalg.norm(waves[guided,a])**2),
                        radiation_W=float(np.linalg.norm(waves[~guided,a])**2),
                        evanescent_trace_norm2=float(np.linalg.norm(coeff[b.imag>0,a])**2))
    for drive in drives:
        drive["balance_W"] = 1-sum(drive[s][key] for s in ("left","right")
                                   for key in ("guided_W","radiation_W"))
    S = np.vstack(out)
    return dict(result, status="computed", drives=drives,
                reciprocity_error=float(np.max(abs(S-S.T))),
                S=[list(map(_pair_complex,row)) for row in S])


def solve(*, left, right, wavelength_nm, scale_nm, terms):
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    if not (_positive(wavelength_nm) and _pair(scale_nm) and type(terms) is int and 4 <= terms <= 18):
        raise ValueError("positive vacuum wavelength and scales, 4 to 18 even functions per axis")
    k = math.tau/wavelength_nm
    trials = [_match((left,right), scale, k, n) for scale,n in
              ((scale_nm,terms-2),(scale_nm,terms),([1.25*x for x in scale_nm],terms))]
    base,fine,wide = trials
    signature = lambda r: [p["side"] for p in r["ports"]]
    status = fine["status"]
    if any(signature(r) != signature(fine) for r in trials):
        status = "unstable_port_count"
    return dict(status=status, base=base, fine=fine, wide=wide, phase="exp(-iwt)",
                model="scalar_even_even", wavelength_nm=wavelength_nm)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
