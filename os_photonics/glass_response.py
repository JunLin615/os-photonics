"""Build and replay a finite glass-pupil power operator (standard library)."""
from copy import deepcopy
from math import isfinite, radians, sqrt, sin, cos, pi

FORMAT = "os-photonics/glass-pupil-power"
TOL = 1e-8


def _complex(z):
    if not isinstance(z, list) or len(z) != 2 or not all(
            type(v) in (float, int) and isfinite(v) for v in z):
        raise ValueError("expected finite [real, imaginary]")
    return complex(*z)


def _channels(n):
    return ["upper", "absorbed"] + [f"glass_{i}" for i in range(n)]


def _checked(model):
    if (model["format"] != FORMAT or
            model["convention"] != "exp(-iwt), c* H c, sqrt(W)"):
        raise ValueError("unknown power operator")
    n = len(model["input"]["ranges_deg"])
    channels = _channels(len(model["input"]["glass_edges_deg"])-1)
    if not 1 <= n <= 6 or set(model["matrices"]) != set(channels):
        raise ValueError("unexpected basis or detector count")
    matrices = {}
    for name, raw in model["matrices"].items():
        if len(raw) != n or any(len(row) != n for row in raw):
            raise ValueError("matrix size")
        H = [[_complex(z) for z in row] for row in raw]
        if any(abs(H[i][j]-H[j][i].conjugate()) > 1e-12
               for i in range(n) for j in range(n)):
            raise ValueError("non-Hermitian response")
        # Test H + TOL I without changing the actual saved coefficients.
        L = [[0j]*n for _ in range(n)]
        for i in range(n):
            for j in range(i+1):
                a = H[i][j]-sum(L[i][k]*L[j][k].conjugate() for k in range(j))
                if i == j:
                    if not a.real > -TOL:
                        raise ValueError("negative detector power")
                    L[i][j] = sqrt(a.real+TOL)
                else:
                    L[i][j] = a/L[j][j]
        matrices[name] = H
    closure = max(abs(sum(H[i][j] for H in matrices.values())-int(i == j))
                  for i in range(n) for j in range(n))
    if not closure <= TOL:
        raise ValueError("detector powers do not close")
    return matrices, closure


def predict(model, modes):
    """Each row is a coherent vector in sqrt(W). Different rows add in power."""
    matrices, closure = _checked(model)
    n = len(model["input"]["ranges_deg"])
    if not modes or any(len(row) != n for row in modes):
        raise ValueError("wrong number of angular coefficients")
    watts = {name: 0. for name in matrices}
    incident = 0.
    for row in modes:
        c = [_complex(z) for z in row]
        incident += sum(abs(z)**2 for z in c)
        for name, H in matrices.items():
            watts[name] += sum(c[i].conjugate()*H[i][j]*c[j]
                               for i in range(n) for j in range(n)).real
    if not all(isfinite(x) for x in [incident, *watts.values()]):
        raise ValueError("invalid power scale")
    return dict(incident_W=incident, outputs_W=watts,
                residual_W=sum(watts.values())-incident, matrix_closure=closure)


def build(spec):
    """Polarization identity on nonoverlapping angular bins with a held-out drive."""
    from os_photonics import session
    spec = deepcopy(spec)
    allowed = {"source","device","ranges_deg","glass_edges_deg","length_y_m",
               "focus_nm","panels","atol"}
    if set(spec)-allowed:
        raise ValueError("use angular ranges without preset amplitudes or power")
    ranges = spec["ranges_deg"]
    n = len(ranges)
    if not 1 <= n <= 6 or spec["device"].get("incidence_side") != "substrate":
        raise ValueError("expected one to six glass pupil bins")
    widths = [radians(b-a) for a,b in ranges]
    if not all(isfinite(w) and w > 0 for w in widths):
        raise ValueError("invalid angular width")
    channels = _channels(len(spec["glass_edges_deg"])-1)
    H = {name:[[0j]*n for _ in range(n)] for name in channels}
    changes = []
    with session() as run:
        def response(c):
            pupil = []
            for span,w,z in zip(ranges,widths,c):
                a = z/sqrt(w)
                pupil.append(dict(range_deg=span,amplitude=[a.real,a.imag]))
            q = dict(spec,task="subfocus",power_W=1.,pupil=pupil)
            del q["ranges_deg"]
            r = run(q)["result"]
            if r["status"] != "computed":
                raise ValueError("unresolved angular integration")
            changes.append(r["diagnostics"]["metric"])
            return [r["upper"]["total"],r["absorbed_W"]]+[
                x["total_W"] for x in r["glass_bins"]]

        for i in range(n):
            c = [0j]*n
            c[i] = 1
            for key,value in zip(channels,response(c)):
                H[key][i][i] = value
        for i in range(n):
            for j in range(i+1,n):
                c = [0j]*n
                c[i] = c[j] = 1
                real = response(c)
                c[j] = 1j
                imaginary = response(c)
                for key,r,s in zip(channels,real,imaginary):
                    h = H[key]
                    mid = (h[i][i]+h[j][j])/2
                    h[i][j] = complex(r-mid,mid-s)
                    h[j][i] = h[i][j].conjugate()
        test = [complex(i+1,(-1)**i) for i in range(n)]
        direct = response(test)
    model = dict(format=FORMAT,input=spec,convention="exp(-iwt), c* H c, sqrt(W)",
                 matrices={key:[[[z.real,z.imag] for z in row] for row in h]
                           for key,h in H.items()})
    drive = [[z.real,z.imag] for z in test]
    replay = predict(model,[drive])
    errors = {k:replay["outputs_W"][k]/replay["incident_W"]-v
              for k,v in zip(channels,direct)}
    model["validation"] = dict(held_out=drive,error_fraction=errors,
                               max_solver_metric=max(changes),matrix_closure=replay["matrix_closure"])
    if max(map(abs,errors.values())) > TOL:
        raise ValueError("held-out response failed")
    return model


def _basis(spec):
    d = spec["device"]
    return (spec["ranges_deg"], spec["glass_edges_deg"], spec.get("focus_nm",[0,0]),
            spec["length_y_m"], d["wavelength_nm"], d.get("polarization","TE"),
            d.get("background_n",1), d["substrate_n"], d["incidence_side"])


def _failure_direction(H, shift, sign):
    """A failed pivot of shift I - sign H supplies a Rayleigh witness."""
    n = len(H)
    L = [[0j]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            z = -sign*H[i][j]-sum(L[i][k]*L[j][k].conjugate() for k in range(j))
            if i != j:
                L[i][j] = z/L[j][j]
            elif shift+z.real > 0:
                L[i][j] = sqrt(shift+z.real)
            else:
                # Eliminate the positive leading block. The quadratic
                # form on this vector equals the nonpositive Schur pivot.
                c = [0j]*n
                c[i] = 1
                for k in range(i-1,-1,-1):
                    c[k] = -sum(L[r][k].conjugate()*c[r]
                                for r in range(k+1,i+1))/L[k][k]
                length = sqrt(sum(abs(v)**2 for v in c))
                return [v/length for v in c]
    return None


def compare(reference, candidate, channel):
    """Worst absolute change per incident watt on a common angular basis."""
    A,_ = _checked(reference)
    B,_ = _checked(candidate)
    if channel not in A or _basis(reference["input"]) != _basis(candidate["input"]):
        raise ValueError("incompatible illumination or receiver channels")
    H = [[y-x for x,y in zip(row,col)] for row,col in zip(A[channel],B[channel])]
    radius = max(sum(map(abs,row)) for row in H)
    upper = 0.
    best = None
    for sign in (-1,1):
        lo,hi = -radius-1e-12,radius+1e-12
        vector = _failure_direction(H,lo,sign)
        for _ in range(48):
            mid = (lo+hi)/2
            fail = _failure_direction(H,mid,sign)
            if fail is None:
                hi = mid
            else:
                vector,lo = fail,mid
        upper = max(upper,hi)
        modes = [[[z.real,z.imag] for z in vector]]
        a,b = [predict(model,modes)["outputs_W"][channel] for model in (reference,candidate)]
        if best is None or abs(b-a)>abs(best["signed_fraction"]):
            best = dict(channel=channel,modes=modes,signed_fraction=b-a,
                        reference_fraction=a,candidate_fraction=b)
    value = abs(best["signed_fraction"])
    if not abs(value-upper)<1e-10:
        raise ValueError("unresolved operator extremum")
    return dict(best,absolute_interval=[value,max(value,upper)+1e-12])


def constrain(model, request):
    """Bound outputs for two populated angular modes with unknown correlation."""
    H,_ = _checked(model)
    powers = request["powers_W"]
    readings = request["readings"]
    if not (isinstance(request["source"],str) and request["source"].strip()
            and len(powers)==len(model["input"]["ranges_deg"])
            and all(type(v) in (int,float) and isfinite(v) and v>=0 for v in powers)
            and isfinite(sum(powers)) and sum(v>0 for v in powers)==2
            and isinstance(readings,list) and len(readings)<=42):
        raise ValueError("supply two positive mode powers and ≤42 readings")
    i,j = [k for k,x in enumerate(powers) if x>0]
    total = sum(powers)
    p,q = powers[i]/total,powers[j]/total
    # gamma = E[conj(c_i)*c_j]/sqrt(P_i P_j).
    def affine(A):
        z = 2*sqrt(p)*sqrt(q)*A[i][j]
        return (p*A[i][i].real+q*A[j][j].real,z.real,-z.imag)

    response = {name:affine(A) for name,A in H.items()}
    # Combine detector responses before imposing measurements or taking
    # extrema. All channels share a single unknown complex correlation.
    combinations = request.get("readouts",{})
    if not isinstance(combinations,dict) or len(combinations)>42:
        raise ValueError("expected named linear readouts")
    for name,weights in combinations.items():
        if (not name or name in H or not isinstance(weights,dict) or not weights
                or any(k not in H or type(w) not in (int,float)
                       or not isfinite(w) or abs(w)>1 for k,w in weights.items())):
            raise ValueError("use distinct readout names and signed channel fractions")
        response[name] = tuple(sum(w*response[k][r] for k,w in weights.items())
                               for r in range(3))
    cuts = []
    impossible = False
    uncertain = False
    for reading in readings:
        if reading.get("saturated") is not False:
            return dict(status="unresolved",reason="unknown or clipped response")
        l,h = reading["range_W"]
        name = reading["channel"]
        if not (name in response and isfinite(l) and l <= h and isfinite(h)
                and (name in combinations or l >= 0)):
            raise ValueError("expected hard power interval")
        base,x,y = response[reading["channel"]]
        phase = reading.get("phase_rad",0)
        if not (type(phase) in (int,float) and abs(phase)<=2*pi):
            raise ValueError("expected a known relative phase in [-2pi,2pi]")
        # The higher-index coefficient is multiplied by exp(+i phase).
        # Rotate the constraint back into the common, unstepped disk.
        x,y = x*cos(phase)+y*sin(phase),y*cos(phase)-x*sin(phase)
        length = abs(complex(x,y))
        for a,b,c in [(x,y,h/total-base),(-x,-y,base-l/total)]:
            if c < -length-1e-13:
                impossible = True
            elif c < -length:
                uncertain = True
            elif c < length:
                cuts.append((a/length,b/length,c/length))
    if impossible:
        return dict(status="incompatible")
    if uncertain:
        return dict(status="unresolved",reason="constraint outside disk at roundoff scale")
    # Candidate extrema on the disk: smooth supports, circle-line
    # contacts and pairwise intersections. Include the origin for flats.
    points = [(0.,0.),(1.,0.),(-1.,0.),(0.,1.),(0.,-1.)]
    for _,x,y in response.values():
        r = abs(complex(x,y))
        if r:
            points.extend([(x/r,y/r),(-x/r,-y/r)])
    for index,(a,b,c) in enumerate(cuts):
        t = sqrt(max(0.,1-c*c))
        points.extend([(a*c-b*t,b*c+a*t),(a*c+b*t,b*c-a*t)])
        for d,e,f in cuts[:index]:
            det = a*e-b*d
            if det:
                points.append(((c*e-b*f)/det,(a*f-c*d)/det))
    allowed = [(x,y) for x,y in points if x*x+y*y<=1+1e-12 and
               all(a*x+b*y<=c+1e-12 for a,b,c in cuts)]
    if not allowed:
        # A nonnegative sum of halfplanes n.g <= c can contradict
        # |g| <= 1 even when each measurement is plausible in isolation.
        from itertools import combinations
        def det(a,b):
            return a[0]*b[1]-a[1]*b[0]
        for a,b,c in combinations(cuts,3):
            weights = [det(b,c),det(c,a),det(a,b)]
            if max(weights)<=0:
                weights = [-w for w in weights]
            if min(weights)<0 or sum(weights)<1e-12:
                continue
            weights = [w/sum(weights) for w in weights]
            planes = [a,b,c]
            x,y,rhs = [sum(w*v for w,v in zip(weights,col)) for col in zip(*planes)]
            margin = -abs(complex(x,y))-rhs
            if margin>1e-11:
                return dict(status="incompatible",certificate=dict(
                    planes=planes,weights=weights,margin=margin))
        return dict(status="unresolved",reason="no feasible witness at working precision")
    def bounds(coeff):
        base,u,v = coeff
        pairs = [(total*(base+u*x+v*y),[x,y]) for x,y in allowed]
        lo,hi = min(pairs),max(pairs)
        return dict(range_W=[lo[0],hi[0]],gamma_at_limits=[lo[1],hi[1]])
    return dict(status="bounded",indices=[i,j],source=request["source"],
                channels={name:bounds(c) for name,c in response.items()})


def register(model, request):
    """Bracket absorption for two unknown-correlated inputs and a common angular offset."""
    H,_ = _checked(model)
    edges = model["input"]["glass_edges_deg"]
    grid = request["offsets_deg"]
    windows = request["windows"]
    errors = request.get("step_errors_rad",[0.])
    def ordered(a):
        return (isinstance(a,list) and all(type(v) in (float,int) and isfinite(v) for v in a)
                and all(y-x>1e-10 for x,y in zip(a,a[1:])))
    if not (ordered(grid) and 2<=len(grid)<=65 and ordered(edges)
            and edges[0]==-90 and edges[-1]==90 and 1<=len(windows)<=16
            and ordered(errors) and 1<=len(errors)<=33 and errors[0]>=-pi and errors[-1]<=pi
            and len(errors)*len(grid)<=256
            and set(request)-{"step_errors_rad"}=={"powers_W","source","windows","offsets_deg"}):
        raise ValueError("expected ordered offsets, detector edges and calibrated windows")
    common = dict(source=request["source"],powers_W=request["powers_W"])
    baseline = constrain(model,dict(common,readings=[]))
    # The set inclusions below rely on nonnegative angular density.
    total = sum(common["powers_W"])
    if any(baseline["channels"][name]["range_W"][0]<-1e-14*total
           for name in H if name.startswith("glass_")):
        raise ValueError("negative glass response")
    def locate(x):
        hits = [k for k,t in enumerate(edges) if abs(x-t)<1e-12]
        if len(hits)!=1:
            raise ValueError("build with every shifted window edge")
        return hits[0]
    pairs = []
    for w in windows:
        if w.get("saturated") is not False:
            return dict(status="unresolved",reason="unknown or clipped response")
        lo,hi = w["range_W"]
        span = w["range_deg"]
        if not (ordered(span) and len(span)==2 and 0<=lo<=hi and isfinite(hi)):
            raise ValueError("expected angular window and hard power interval")
        pairs.append([(locate(span[0]+d),locate(span[1]+d)) for d in grid])

    first,second = baseline["indices"]
    product = 2*sqrt(common["powers_W"][first])*sqrt(common["powers_W"][second])
    for w in windows:
        phase = w.get("phase_rad",0)
        if not (type(phase) in (float,int) and abs(phase)<=pi*2):
            raise ValueError("bad nominal phase")

    def fit(i,j,error,radius=0.):
        readouts,readings = {},[]
        for w,row in zip(windows,pairs):
            a,b = row[i]
            c,d = row[j]
            lo,hi = w["range_W"]
            # Core lies inside every window. Envelope contains every window.
            for l,h,L,U in [(c,b,-total,hi),(a,d,lo,2*total)]:
                if l>=h:
                    continue
                name = f"window_{len(readings)}"
                readouts[name] = {f"glass_{idx}":1 for idx in range(l,h)}
                phase = drift = 0.
                if "phase_rad" in w:
                    phase = (w["phase_rad"]+error+pi)%(2*pi)-pi
                    coupling = sum(H[key][first][second] for key in readouts[name])
                    drift = product*abs(coupling)*2*sin(radius/2)
                readings.append(dict(channel=name,range_W=[L-drift,U+drift],saturated=False,
                                     phase_rad=phase))
        return constrain(model,dict(common,readouts=readouts,readings=readings))

    cells,witnesses,excluded = [],[],[]
    # Search the nominal phase as well, without subdividing the outer
    # relaxation. The endpoints need not themselves match the data.
    probes = sorted(set(errors)|{0.}) if errors[0]<=0<=errors[-1] else errors
    for e in probes:
        for j,x in enumerate(grid):
            exact = fit(j,j,e)
            if exact["status"]=="bounded":
                witnesses.append(dict(offset_deg=x,step_error_rad=e,**exact["channels"]["absorbed"]))
    intervals = list(zip(errors,errors[1:])) or [(errors[0],errors[0])]
    for l,h in intervals:
        for j in range(1,len(grid)):
            box = dict(offset_deg=grid[j-1:j+1],step_error_rad=[l,h])
            outer = fit(j-1,j,(l+h)/2,(h-l)/2)
            if outer["status"]=="incompatible":
                excluded.append(dict(**box,certificate=outer.get("certificate")))
                continue
            bounds = outer.get("channels",baseline["channels"])["absorbed"]["range_W"]
            cells.append(dict(**box,outer_W=bounds,relaxed_status=outer["status"]))
    if not cells:
        return dict(status="unresolved" if witnesses else "incompatible",witnesses=witnesses,excluded=excluded)
    return dict(status="bracketed" if witnesses else "unresolved",source=request["source"],
                outer_W=[min(c["outer_W"][0] for c in cells),max(c["outer_W"][1] for c in cells)],
                cells=cells,witnesses=witnesses,excluded=excluded)


def _poisson(k,t):
    """Invert two one-sided Poisson Chernoff bounds outwards."""
    from math import log1p
    if type(k) is not int or not 0 <= k <= 10**9:
        raise ValueError("expected a raw nonnegative photoelectron count")
    if not k:
        return [0.,t]
    def excess(x):
        return (x-k)-k*log1p((x-k)/k)-t
    a,b = 0.,float(k)
    c,d = float(k),2*(k+t)
    while excess(d)<0:
        d *= 2
    for _ in range(64):
        mid = (a+b)/2
        if excess(mid)>0:
            a = mid
        else:
            b = mid
        mid = (c+d)/2
        if excess(mid)>0:
            d = mid
        else:
            c = mid
    return [max(0.,a-k*1e-12),d+k*1e-12]


def count(model,request):
    """Two-bin inference with a common unknown quantum efficiency."""
    from math import log
    alpha = request["alpha"]
    low,high = request["shared_qe"]
    frames = request["frames"]
    if not (1e-12<=alpha<1 and 0<low<=high<=1 and 1<=len(frames)<=6
            and request["noise"]=="poisson"):
        raise ValueError("expected Poisson counts with common QE bounds")
    if request.get("stationary") is not True or any(
            f.get("saturated") is not False for f in frames):
        return dict(status="unresolved",reason="stationarity or clipping")
    ref = request.get("reference")
    if ref is not None and ref.get("saturated") is not False:
        return dict(status="unresolved",reason="reference clipping unknown or present")
    t = log(2*(len(frames)+int(ref is not None))/alpha)
    energy = 6.62607015e-34*299792458/(model["input"]["device"]["wavelength_nm"]*1e-9)
    def signal(f):
        seconds = f["seconds"]
        d0,d1 = f["dark_mean_e"]
        if not (0<seconds and isfinite(seconds) and 0<=d0<=d1 and isfinite(d1)):
            raise ValueError("check exposure and dark mean")
        l,h = _poisson(f["electrons"],t)
        if h < d0:
            return None
        a,b = max(0.,l-d1)*energy/seconds,(h-d0)*energy/seconds
        if not (isfinite(a) and isfinite(b)):
            raise ValueError("unresolved count scale")
        return a,b

    evidence = {}
    if ref is not None:
        p0,p1 = ref["power_W"]
        drift = ref["max_qe_change"]
        if not (isinstance(ref["source"],str) and ref["source"].strip() and
                ref["wavelength_nm"] == model["input"]["device"]["wavelength_nm"] and
                0<p0<=p1 and isfinite(p1) and 0<=drift<=1):
            raise ValueError("check reference source, line, power and absolute QE drift")
        measured = signal(ref)
        if measured is None:
            return dict(status="incompatible",reason="reference below dark mean")
        l,h = measured
        a,b = l/p1,min(1.,h/p0)
        if a>b:
            return dict(status="incompatible",reason="no physical reference QE")
        evidence = dict(reference_qe=[a,b],reference_source=ref["source"])
        low,high = max(low,a-drift),min(high,b+drift)
        if low>high:
            return dict(status="incompatible",reason="QE calibration conflict",**evidence)
    intervals = {}
    pickup = {}
    calibrated = any("pickup" in frame for frame in frames)
    if calibrated and not (isinstance(request.get("pickup_source"),str)
                           and request["pickup_source"].strip()):
        raise ValueError("missing pickup calibration source")
    for f in frames:
        key = f["channel"]
        if key in intervals or key=="absorbed" or key not in model["matrices"]:
            raise ValueError("expected distinct optical channels")
        row = f.get("pickup",{key:1.})
        if not isinstance(row,dict) or not row:
            raise ValueError("empty pickup")
        pairs = {}
        for k,w in row.items():
            span = w if isinstance(w,list) else [w,w]
            if (k not in model["matrices"] or k=="absorbed" or len(span)!=2 or
                    not all(type(v) in (float,int) for v in span) or not 0<=span[0]<=span[1]<=1):
                raise ValueError("supply optical pickup fractions or ordered intervals")
            pairs[k] = span
        pickup[key] = pairs
        interval = signal(f)
        if interval is None:
            return dict(status="incompatible",reason="dark mean exceeds count interval")
        intervals[key] = interval
    # For P_i >= 0 and l_i <= QE P_i <= h_i, a common QE exists iff
    # each interval meets the specified QE range and all pairs intersect.
    for channel in model["matrices"]:
        if sum(row.get(channel,[0,0])[1] for row in pickup.values()) > 1+1e-14:
            raise ValueError("duplicate collection of optical power")
    if calibrated:
        evidence.update(pickup=pickup,pickup_source=request["pickup_source"])
    weights,readings = {},[]
    total = sum(request["powers_W"])
    for key,(a,b) in intervals.items():
        # Independent intervals give a continuous range of incident powers
        # at each detector. Require intersection with its count interval.
        for j,limits in enumerate(([0.,b/low],[a/high,max(total*2,a/high)])):
            tag = f"pickup_{j}_{key}"
            weights[tag] = {k:v[j] for k,v in pickup[key].items()}
            readings.append(dict(channel=tag,range_W=limits,saturated=False))
    for i,(li,_) in intervals.items():
        for j,(_,hj) in intervals.items():
            if i==j or li==0:
                continue
            name = "pair_"+str(len(weights))
            scale = max(li,hj)
            weights[name] = {k:(li/scale)*pickup[j].get(k,[0,0])[0]-(hj/scale)*pickup[i].get(k,[0,0])[1]
                             for k in set(pickup[i])|set(pickup[j])}
            readings.append(dict(channel=name,range_W=[-2*sum(request["powers_W"]),0.],
                                 saturated=False))
    result = constrain(model,dict(source=request["source"],powers_W=request["powers_W"],
                                  readings=readings,readouts=weights))
    for key in weights:
        result.get("channels",{}).pop(key,None)
    # Reject ill-conditioned disk candidates that cannot be realized
    # with a single physical efficiency, even in extremely dark channels.
    if result["status"] == "bounded":
        H,_ = _checked(model)
        i,j = result["indices"]
        p,q = (request["powers_W"][index] for index in (i,j))
        for output in result["channels"].values():
            output["qe_at_limits"] = []
            for x,y in output["gamma_at_limits"]:
                lower,upper = low,high
                for key,(a,b) in intervals.items():
                    small,large = 0.,0.
                    for channel,(l,h) in pickup[key].items():
                        A = H[channel]
                        watts = (p*A[i][i].real+q*A[j][j].real+
                                 2*sqrt(p)*sqrt(q)*(A[i][j]*complex(x,y)).real)
                        if watts<0:
                            return dict(status="unresolved",reason="negative channel at endpoint")
                        small += l*watts
                        large += h*watts
                    if large:
                        lower = max(lower,a/large)
                    elif a>0:
                        return dict(status="unresolved",reason="dark channel at endpoint")
                    if small:
                        upper = min(upper,b/small)
                if lower>upper+1e-10:
                    return dict(status="unresolved",reason="no common QE at endpoint")
                output["qe_at_limits"].append((lower+upper)/2)
    return dict(result,alpha=alpha,qe_weighted_W=intervals,shared_qe=[low,high],**evidence)


if __name__ == "__main__":
    import json
    import sys
    data = json.load(sys.stdin)
    if sys.argv[1:] == ["build"]:
        result = build(data)
    elif sys.argv[1:] == ["predict"]:
        result = predict(data["model"], data["modes"])
    elif sys.argv[1:] == ["register"]:
        result = register(data["model"],data["request"])
    elif sys.argv[1:] == ["count"]:
        result = count(data["model"],data["request"])
    elif sys.argv[1:] == ["constrain"]:
        result = constrain(data["model"],data["request"])
    elif sys.argv[1:] == ["compare"]:
        result = compare(data["reference"],data["candidate"],data["channel"])
    else:
        raise SystemExit("choose build, predict, compare, constrain, register or count")
    print(json.dumps(result,allow_nan=False))
