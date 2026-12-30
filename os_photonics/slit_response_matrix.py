"""Piecewise constant complex field response over each finite angular slit."""
from math import cos, sin, radians, isfinite, sqrt, fsum
from .complex_gain import _pair, _real


def _energy(edges,weights,errors,upper):
    """Upper bound on energy orthogonal to piecewise constants, dx/2."""
    if (len(errors)!=len(edges)-1 or len(weights)!=len(errors) or _real(upper)<0
            or any(_real(e)<0 for e in errors) or edges[0]!=-1 or edges[-1]!=1
            or any(_real(a)>=_real(b) for a,b in zip(edges,edges[1:]))):
        raise ValueError("expected increasing bins, nonnegative disks and energy")
    projected = fsum(2*max(0.,abs(complex(*_pair(w)))-e)**2/(b-a)
                     for a,b,w,e in zip(edges,edges[1:],weights,errors))
    return upper-projected


def calibrate(*,source,angles,edges,pilots,power,alpha,ideal_steps,stationary,independent_poisson,
              matched,pilot_margin=0.):
    """Measure one common complex slit response and its unresolved energy."""
    from .slit_reference import _disk
    from .slit_energy import monitor
    if (not 1<=len(pilots)<=256 or len(edges)!=len(pilots)+1 or _real(pilot_margin)<0
            or not 2e-12*(1+len(pilots))<=_real(alpha)<1 or not 2<=len(angles)<=65):
        raise ValueError("invalid angular or pilot count, margin or risk")
    if not all(v is True for v in (ideal_steps,stationary,independent_poisson,matched)):
        return dict(status="unresolved",reason="require matched ideal independent calibration frames")
    risk = alpha/(2*(1+len(pilots)))
    energy = monitor(**power,risk=risk)
    if energy["status"]!="bounded":
        return energy
    disks = [_disk(frame,risk,source) for frame in pilots]
    weights = [[w.real,w.imag] for w,e in disks]
    errors = [e+pilot_margin for w,e in disks]
    upper = energy["energy"][1]
    residual = _energy(edges,weights,errors,upper)
    if residual<0:
        return dict(status="incompatible",reason="coherent bins exceed total energy")
    return dict(status="bounded",energy=energy["energy"],residual=residual,alpha=alpha,source=source,
                response=dict(edges=edges,weights=[weights for _ in angles],bin_errors=errors,energy_upper=upper))


def _polynomial(angles,half_deg,motion,n,weights,errors,caps):
    """Propagate full-slit Legendre pilots using a Taylor remainder in L2."""
    if (errors is None or len(errors) not in (2,3) or any(_real(v)<0 for v in errors)
            or len(weights)!=len(angles) or any(len(w)!=len(errors) for w in weights)):
        raise ValueError("expected two or three slit moments per pixel")
    upper = caps if isinstance(caps,list) else [caps]*len(angles)
    if len(upper)!=len(angles) or any(_real(v)<0 for v in upper):
        raise ValueError("expected one energy cap per pixel")
    B = []
    costs = [0.]*n
    for t,row,E in zip(angles,weights,upper):
        values = [complex(*_pair(w)) for w in row]
        if _projected(values,errors)>E:
            raise ValueError("pixel moments exceed energy")
        basis = []
        for m in range(n):
            u,v = radians(m*t),radians(m*half_deg)
            factors = [cos(u),-v*sin(u)]
            rem = v*v/(2*sqrt(5))
            if len(errors)==3:
                factors[0] *= 1-v*v/6
                factors.append(-v*v*cos(u)/3)
                rem = v**3/(6*sqrt(7))
            basis.append(sum(f*w for f,w in zip(factors,values)))
            cost = fsum(abs(f)*e for f,e in zip(factors,errors))+sqrt(E)*rem
            costs[m] = max(costs[m],cost)
        B.append(basis)
    mass = sqrt(max(upper))
    angular = [e+radians(m*motion)*mass for m,e in enumerate(costs)]
    return B,dict(mass_bound=mass,radius=None,mode_errors=angular,kernel_errors=costs)


def _projected(values,errors):
    return fsum((2*j+1)*max(0.,abs(v)-e)**2 for j,(v,e) in enumerate(zip(values,errors)))


def _operator(angles,half_deg,motion,order,/,*,edges,weights,radius=None,bin_errors=None,energy_upper=None,flat_bins=False):
    """Return the nominal angular response and per-mode error bounds."""
    n = len(angles) if order is None else order+1
    if edges is None:
        if flat_bins is not False or radius is not None or energy_upper is None:
            raise ValueError("full-slit moments require energy only")
        return _polynomial(angles,half_deg,motion,n,weights,bin_errors,energy_upper)
    if (not 2<=len(edges)<=257 or edges[0]!=-1 or edges[-1]!=1
            or any(_real(a)>=_real(b) for a,b in zip(edges,edges[1:]))
            or len(weights)!=len(angles)
            or any(len(row)!=len(edges)-1 for row in weights)):
        raise ValueError("expected increasing slit edges and complex integrated bin weights")
    rows = [[complex(*_pair(w)) for w in r] for r in weights]
    if type(flat_bins) is not bool:
        raise ValueError("flat_bins must be boolean")
    if flat_bins:
        if radius is not None or energy_upper is not None or bin_errors is None or len(bin_errors)!=len(edges)-1 or any(_real(v)<0 for v in bin_errors):
            raise ValueError("flat cells require bin uncertainties alone")
        errors = [fsum(bin_errors)]*n
        mass = max(sum(map(abs,row)) for row in rows)+errors[0]
    elif radius is not None:
        if bin_errors is not None or energy_upper is not None or _real(radius)<0:
            raise ValueError("choose integrated radius or calibrated energy")
        errors = [radius]*n
        mass = max(sum(map(abs,row)) for row in rows)+radius
    else:
        if bin_errors is None or energy_upper is None:
            raise ValueError("require both bin errors and energy")
        caps = energy_upper if isinstance(energy_upper,list) else [energy_upper]*len(weights)
        if len(caps)!=len(weights):
            raise ValueError("expected one energy bound per angle")
        residuals = [_energy(edges,row,bin_errors,upper) for row,upper in zip(weights,caps)]
        energy = max(residuals)
        if min(residuals)<0:
            raise ValueError("bin means exceed total energy")
        # For Lipschitz f, Var(f(X)) <= Lip² Var(X) by independent copies.
        variance = fsum((b-a)**3/24 for a,b in zip(edges,edges[1:]))
        errors = [fsum(bin_errors)+sqrt(energy*variance)*radians(m*half_deg) for m in range(n)]
        mass = sqrt(max(caps))
    def entry(t,row,m):
        total = 0j
        for a,b,w in zip(edges,edges[1:],row):
            u = radians(m*(t+half_deg*(a+b)/2))
            v = radians(m*half_deg*(b-a)/2)
            total += w*cos(u)*(sin(v)/v if v else 1.)
        return total
    B = [[entry(t,row,m) for m in range(n)] for t,row in zip(angles,rows)]
    angular = [e+radians(m*motion)*mass for m,e in enumerate(errors)]
    return B,dict(mass_bound=mass,radius=radius,mode_errors=angular,kernel_errors=errors)


def inverse(angles,half_deg,motion=0.,order=None,**model):
    """Return an approximate left inverse, its defect and angular error bounds."""
    B,info = _operator(angles,half_deg,motion,order,**model)
    n = len(B[0])
    if n>len(B):
        return None
    D = _square(B,n) if len(B)==n else _left(B,n)
    if D is None:
        return None
    defect = max(sum(abs((i==j)-sum(x*y for x,y in zip(row,col)))
                     for j,col in enumerate(zip(*B))) for i,row in enumerate(D))
    norm = max(sum(map(abs,row)) for row in D)
    contraction = defect+fsum(info["mode_errors"])*norm
    if not isfinite(contraction) or contraction>=1:
        return None
    return D,dict(inverse_norm=norm,inverse_defect=defect,contraction=contraction,
                  **info)


def _square(B,n):
    A = [row+[float(i==k) for k in range(n)] for i,row in enumerate(B)]
    for i in range(n):
        j = max(range(i,n),key=lambda j:abs(A[j][i]))
        A[j],A[i] = A[i],A[j]
        pivot = A[i][i]
        if not abs(pivot)>0:
            return None
        A[i] = [v/pivot for v in A[i]]
        for j in range(n):
            if j!=i:
                A[j] = [v-A[j][i]*w for v,w in zip(A[j],A[i])]
    D = [row[n:] for row in A]
    return D


def _left(B,n):
    """Reorthogonalized complex QR. The caller checks the actual left defect."""
    Q = []
    R = [[0j]*n for _ in range(n)]
    for j,column in enumerate(zip(*B)):
        v = list(column)
        for _ in range(2):
            for k,q in enumerate(Q):
                r = sum(x.conjugate()*y for x,y in zip(q,v))
                R[k][j] += r
                v = [y-r*x for x,y in zip(q,v)]
        d = sqrt(fsum(abs(x)**2 for x in v))
        if not d>0:
            return None
        R[j][j] = d
        Q.append([x/d for x in v])
    D = [[v.conjugate() for v in q] for q in Q]
    for j in reversed(range(n)):
        for k in range(j+1,n):
            D[j] = [u-R[j][k]*v for u,v in zip(D[j],D[k])]
        D[j] = [v/R[j][j] for v in D[j]]
    return D


def common_cost(response,angles,half_deg,terms,growth,calibration,pointing,differential):
    """Bound the shared detector contribution to a signed field derivative."""
    edges = response["edges"]
    errors = response["bin_errors"]
    weights = response["weights"][0]
    cap = response["energy_upper"]
    residual = _energy(edges,weights,errors,min(cap) if isinstance(cap,list) else cap)
    # The same response error multiplies Q(x) = sum_i w_i F_i(x).
    # Reduce Q to sine and cosine harmonics before bounding its derivative.
    n = len(calibration["mode_errors"])
    a,b = [0j]*n,[0j]*n
    rest = 0.
    for slopes,coefficients,error in terms:
        rest += sum(map(abs,slopes))*sum(calibration["mode_errors"])*error
        for m,c in enumerate(coefficients):
            a[m] += c*sum(w*cos(radians(m*t)) for w,t in zip(slopes,angles))
            b[m] -= c*sum(w*sin(radians(m*t)) for w,t in zip(slopes,angles))
    h = radians(half_deg)
    lip = h*fsum(m*(abs(u)+abs(v)) for m,(u,v) in enumerate(zip(a,b)))
    variance = fsum((y-x)**3/24 for x,y in zip(edges,edges[1:]))
    central = lip*sqrt(residual*variance)
    for x,y,e in zip(edges,edges[1:],errors):
        mean = 0j
        for m,(u,v) in enumerate(zip(a,b)):
            t = m*h*(x+y)/2
            d = m*h*(y-x)/2
            mean += (u*cos(t)+v*sin(t))*(sin(d)/d if d else 1.)
        central += e*abs(mean)
    if pointing or differential:
        rest += _pointing(angles,terms,growth,calibration,edges,weights,h,pointing,differential)
    return growth*central+rest


def _pointing(angles,terms,growth,calibration,edges,weights,h,common,individual):
    """Real shared shift and independent offsets, both in degrees."""
    motion = radians(common+individual)
    error = calibration["kernel_errors"]
    mass = calibration["mass_bound"]
    def derivative(m,t):
        out = 0j
        for x,y,w in zip(edges,edges[1:],weights):
            u = m*(radians(t)+h*(x+y)/2)
            d = m*h*(y-x)/2
            out -= m*complex(*w)*sin(u)*(sin(d)/d if d else 1.)
        return out
    matrix = [[derivative(m,t) for m in range(len(error))] for t in angles]
    total = 0j
    cost = 0.
    def support(v):
        return abs(v.real)+(growth-1)*abs(v)
    for slopes,coefficients,_ in terms:
        for w,row in zip(slopes,matrix):
            v = w*sum(d*c for d,c in zip(row,coefficients))
            total += v
            cost += radians(individual)*support(v)
        # Kernel uncertainty applies also to sines. The second derivative
        # of the true shifted response is bounded by m² times its mass.
        cost += growth*sum(map(abs,slopes))*fsum(
            abs(c)*m*motion*(error[m]+m*motion*mass/2) for m,c in enumerate(coefficients))
    return cost+radians(common)*support(total)


def calibrate_pixels(*,source,edges,pilots,alpha,ideal_steps,stationary,
                     independent_poisson,matched,flat_bins,pilot_margin=0.,pool_energy=False,pixel_masks=None):
    """Per-angle and polarization calibration, with flat bins or local energy."""
    from .slit_energy import monitor
    from .slit_reference import _disk
    if pixel_masks is not None:
        if (edges is not None or flat_bins or len(pixel_masks) not in (2,3)
                or any(_real(v)<0 for v in pixel_masks)):
            raise ValueError("use full-slit mask errors with energy and no edges")
        bins = len(pixel_masks)
    else:
        if edges is None or not 2<=len(edges)<=257 or edges[0]!=-1 or edges[-1]!=1 or any(
                _real(a)>=_real(b) for a,b in zip(edges,edges[1:])):
            raise ValueError("invalid pixel edges")
        bins = len(edges)-1
    n = len(pilots)
    if (not 2<=n<=65
            or not 4*n*bins*1e-12<=_real(alpha)<1 or _real(pilot_margin)<0):
        raise ValueError("invalid detector grid, margin or risk")
    angles = [row["angle_deg"] for row in pilots]
    if (not 0<=_real(angles[0]) or not _real(angles[-1])<=180
            or any(_real(a)>=_real(b) for a,b in zip(angles,angles[1:]))):
        raise ValueError("expected ordered polar calibration angles")
    if type(flat_bins) is not bool or type(pool_energy) is not bool:
        raise ValueError("expected boolean pixel model choices")
    if not all(v is True for v in (ideal_steps,stationary,independent_poisson,matched)):
        return dict(status="unresolved",reason="need matched ideal independent calibration")
    keys = {"angle_deg","S1","S2"}
    if not flat_bins:
        keys.update(("S1_power","S2_power"))
        if any(not keys<=set(row) for row in pilots):
            return dict(status="unresolved",reason="nonflat pixels need matched power")
    risk = alpha/(4*n*(bins+int(not flat_bins)))
    if risk<1e-12:
        raise ValueError("insufficient pixel risk allocation")
    energy = {}
    response = dict(angles=angles)
    for channel in ("S1","S2"):
        weights = []
        radius = 0.
        errors = [0.]*bins
        energy[channel] = []
        for row in pilots:
            if set(row)!=keys or len(row[channel])!=bins:
                raise ValueError("expected a pilot for every angle, channel and bin")
            disks = [_disk(frame,risk,source) for frame in row[channel]]
            weights.append([[z.real,z.imag] for z,e in disks])
            radius = max(radius,fsum(e+pilot_margin for z,e in disks))
            if not flat_bins:
                meter = monitor(**row[channel+"_power"],risk=risk)
                if meter["status"]!="bounded":
                    return meter
                energy[channel].append(meter["energy"])
                local = [e+pilot_margin for z,e in disks]
                cap = meter["energy"][1]
                if pixel_masks is not None:
                    local = [e+sqrt(cap)*a for e,a in zip(local,pixel_masks)]
                    residual = cap-_projected([z for z,e in disks],local)
                else:
                    residual = _energy(edges,weights[-1],local,cap)
                if residual<0:
                    return dict(status="incompatible",reason="pixel means exceed measured power")
                errors = [max(x,y) for x,y in zip(errors,local)]
        if flat_bins:
            response[channel] = dict(edges=edges,weights=weights,radius=radius)
        else:
            caps = [hi for lo,hi in energy[channel]]
            response[channel] = dict(edges=edges,weights=weights,bin_errors=errors,
                                     energy_upper=max(caps) if pool_energy else caps)
    result = dict(status="bounded",source=source,alpha=alpha,response=response)
    if not flat_bins:
        result["energy"] = energy
    return result
