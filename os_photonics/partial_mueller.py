"""Power-conversion bounds from a partial M11-normalized Mueller matrix."""
from math import hypot, isfinite, sqrt


def axis_test(*, spectra, source, axis_limit_deg=None):
    """Necessary rank condition for diagonal optics with fixed port rotations."""
    if (not isinstance(source,str) or not source.strip() or not 1<=len(spectra)<=4096 or
            any(len(row)!=6 or not all(type(x) in (int,float) and isfinite(x)
                    for x in row) for row in spectra)):
        raise ValueError("supply source and rows of six finite normalized measurements")
    pairs = []
    determinants = []
    for a,b,c,d,e,f in spectra:
        pairs.extend(((a,b),(-f,e)))
        determinants.append(a*e+b*f)
    # The least singular value is the minimum L2 change to rank <= 1.
    from math import atan2, sin, cos, fsum
    xx = fsum(x*x for x,y in pairs)
    yy = fsum(y*y for x,y in pairs)
    xy = fsum(x*y for x,y in pairs)
    phi = .5*atan2(2*xy,xx-yy)
    l2 = hypot(*(x*sin(phi)-y*cos(phi) for x,y in pairs))

    constrained = axis_limit_deg is not None
    if constrained:
        from math import cos, radians
        if (type(axis_limit_deg) not in (int,float) or not 0<=axis_limit_deg<45
                or len(spectra)>128):
            raise ValueError("use 0 to below 45 degrees and at most 128 wavelengths")
        bound = cos(radians(2*axis_limit_deg))
        if bound<1e-6:
            raise ValueError("poorly conditioned near 45 degrees")
    def feasible(error):
        # Directions (1-t,sign*t) include the vertical and both slope signs.
        for sign in ((1,) if constrained else (1,-1)):
            low,high = (bound/(1+bound),1/(1+bound)) if constrained else (0.,1.)
            for x,y in pairs:
                slope = y+sign*x
                if not slope:
                    if abs(y)>error:
                        break
                    continue
                a,b = (y-error)/slope,(y+error)/slope
                low,high = max(low,min(a,b)),min(high,max(a,b))
                if low>high:
                    break
            else:
                t = (low+high)/2
                return [1-t,sign*t]

    lo,hi = 0.,max(max(abs(x),abs(y)) for x,y in pairs)
    for _ in range(56):
        mid = (lo+hi)/2
        if feasible(mid) is None:
            lo = mid
        else:
            hi = mid
    direction = feasible(hi)
    extra = {}
    if constrained:
        extra = _axis_witness(spectra,direction,bound,lo,hi)
        pure = _axis_witness(spectra,direction,bound,lo,hi,pure=True)
        extra.update(jones_entry=pure["diagonal_entry"],jones_witness=pure["witness"])
        extra["axis_limit_deg"] = axis_limit_deg
    return dict(source=source,determinants=determinants,rank_l2=l2,
                rank_entry=[lo,hi],direction=direction,
                scope="rank_and_witness" if constrained else "necessary_only",
                instrument_error="unknown",**extra)


def _fixed_models(rows,x,y,h,error,pure):
    # Intersect the two intervals in each intrinsic coordinate,
    # then take the point nearest the origin in the resulting box.
    models = []
    for a,b,c,d,e,f in rows:
        lower = [max((a-error)/x,(b-error)/y),
                 max((-f-error)/x,(e-error)/y),max(d-error,(c-h-error)/(x*y))]
        upper = [min((a+error)/x,(b+error)/y),
                 min((-f+error)/x,(e+error)/y),min(d+error,(c-h+error)/(x*y))]
        if any(i>j for i,j in zip(lower,upper)):
            return None
        p,q,r = [max(i,min(j,0.)) for i,j in zip(lower,upper)]
        if hypot(p,q,r)>1:
            return None
        extra = {}
        if pure:
            far = [max((i,j),key=abs) for i,j in zip(lower,upper)]
            if hypot(*far)<1:
                return None
            near = [p,q,r]
            minimum = sum(v*v for v in near)
            gap = sum(v*v for v in far)-minimum
            t = min(1.,max(0.,(1-minimum)/gap)) if gap>0 else 0.
            p,q,r = [(1 if b>=0 else -1)*hypot(sqrt(1-t)*a,sqrt(t)*b)
                     for a,b in zip(near,far)]
            # V = 2 Im(Ep Es*). Fix the larger amplitude to 1.
            if p>=0:
                pair = [[1.,0.],[r/(1+p),q/(1+p)]]
            else:
                pair = [[r/(1-p),-q/(1-p)],[1.,0.]]
            extra["jones_ps"] = pair
        models.append(dict(diagonal=[p,q,r],elements=[p*x,p*y,h+r*x*y,r,q*y,-q*x],
                           **extra))
    return models

def _axis_witness(rows,direction,bound,lo,hi,pure=False):
    """Test exact fixed angles. Direction search gives an upper bound only."""
    from math import acos, degrees
    ratio = direction[1]/direction[0]
    start,end = max(bound,bound/ratio),min(1.,1/ratio)
    best = None

    def fit(x,y,h,error):
        return _fixed_models(rows,x,y,h,error,pure)

    candidates = [(1.,1.,1)]
    for i in range(33):
        x = min(1.,max(bound,start+(end-start)*i/32))
        y = min(1.,max(bound,x*ratio))
        candidates.extend([(x,y,-1),(x,y,1)])
    for x,y,sign in candidates:
        h = sign*sqrt((1-x*x)*(1-y*y))
        bottom = lo
        top = best["error"] if best else max(abs(z) for r in rows for z in r)+2
        if fit(x,y,h,top) is None:
            continue
        for _ in range(46):
            mid = (bottom+top)/2
            if fit(x,y,h,mid) is None:
                bottom = mid
            else:
                top = mid
        models = fit(x,y,h,top)
        error = max(abs(a-b) for r,m in zip(rows,models)
                    for a,b in zip(r,m["elements"]))
        if not best or error<best["error"]:
            best = dict(error=error,angles_deg=[degrees(acos(x))/2,sign*degrees(acos(y))/2],
                        models=models)
        if best["error"]<=hi+1e-12:
            break
    return dict(diagonal_entry=[max(0.,lo-1e-12),best["error"]+1e-12],witness=best)


def physical_bias(*, spectra, source, frozen_deg, entry_error, bias_limit, steps=768):
    """A common six-element additive bias and independent diagonal mixtures."""
    from math import cos, radians, sin
    if type(steps)!=int or not 1<=steps<=4096 or len(spectra)*steps>65536:
        raise ValueError("use a bounded iteration count and a small spectral slice")
    paired = axis_bias(spectra=spectra,source=source,frozen_deg=frozen_deg,
                       entry_error=entry_error,bias_limit=bias_limit)
    a,b = [radians(2*v) for v in frozen_deg]
    x,y,h = cos(a),cos(b),sin(a)*sin(b)
    data = [[u,v,w-h,r,e,f] for u,v,w,r,e,f in spectra]

    def apply(z):
        d,f,r = z
        return [x*d,y*d,x*y*r,r,y*f,-x*f]

    def adjoint(p):
        u,v,w,r,e,f = p
        return [x*u+y*v,y*e-x*f,x*y*w+r]

    def ball(z):
        scale = max(1.,hypot(*z))
        return [v/scale for v in z]

    norm = [x*x+y*y,x*x+y*y,1+(x*y)**2]
    states = [ball([v/n for v,n in zip(adjoint(row),norm)]) for row in data]
    bias = [0.]*6
    low,high = 0.,float("inf")
    certificate = None
    for k in range(steps):
        net = [0.]*6
        loss = support = peak = 0.
        dual,grad = [],[]
        for row,z in zip(data,states):
            p = []
            for j,v in enumerate(apply(z)):
                residual = row[j]-v-bias[j]
                peak = max(peak,abs(residual))
                delta = max(0.,abs(residual)-.995*entry_error)
                value = delta if residual>0 else -delta
                net[j] += value
                loss += delta
                p.append(value)
            g = adjoint(p)
            grad.append(g)
            dual.append(p)
            support += sum(i*j for i,j in zip(row,p))-hypot(*g)
        if peak<high:
            high = peak
            witness = dict(offsets=bias,diagonal=states)
        if loss>0:
            lower = (support-bias_limit*sum(map(abs,net)))/loss
            if lower>low:
                low = lower
                certificate = [[v/loss for v in p] for p in dual]
        if high<entry_error-1e-11 or low>entry_error+1e-11:
            break
        states = [ball([v+d/3 for v,d in zip(z,g)]) for z,g in zip(states,grad)]
        bias = [min(bias_limit,max(-bias_limit,v+d/(3*len(data))))
                for v,d in zip(bias,net)]
    low,high = max(0.,low-1e-11),high+1e-11
    status = ("excluded" if low>entry_error else
              "witness" if high<=entry_error else "unresolved")
    return dict(source=source,frozen_deg=frozen_deg,entry_error=entry_error,
                bias_limit=bias_limit,paired=paired,status=status,iterations=k+1,
                physical_entry=[low,high],witness=witness,dual=certificate)


def axis_bias(*, spectra, source, frozen_deg, entry_error, bias_limit):
    """Fixed axes and per-element zero offsets shared by all rows."""
    from math import cos, radians
    if (not isinstance(source,str) or not source.strip() or len(frozen_deg)!=2 or
            not all(type(v) in (int,float) and abs(v)<=44.9 for v in frozen_deg)
            or not all(type(v) in (int,float) and isfinite(v) and v>=0
                       for v in (entry_error,bias_limit))
            or not 1<=len(spectra)<=4096 or any(len(row)!=6 or not all(
                type(x) in (int,float) and isfinite(x) for x in row) for row in spectra)):
        raise ValueError("supply fixed angles, sourced six-entry rows and nonnegative limits")
    x,y = [cos(radians(2*v)) for v in frozen_deg]
    t = y/(x+y)

    def pair(values):
        low,high = min(values),max(values)
        spread = (high-low)/2
        peak = max(abs(low),abs(high))
        minimum = max(spread,peak-bias_limit)
        offset = max(-bias_limit,min(bias_limit,(low+high)/2))
        required = None if spread>entry_error+1e-13 else max(0.,peak-entry_error)
        return dict(residual_range=[low,high],scatter_floor=spread,
                    minimum_entry_error=minimum,minimum_bias=required,
                    witness_offset=offset)
    first = pair([(1-t)*b-t*a for a,b,_,_,_,_ in spectra])
    second = pair([(1-t)*e+t*f for _,_,_,_,e,f in spectra])
    u,v = first["witness_offset"],second["witness_offset"]
    floor = max(first["minimum_entry_error"],second["minimum_entry_error"])
    return dict(source=source,frozen_deg=frozen_deg,entry_error=entry_error,
                bias_limit=bias_limit,pair_12_21=first,pair_34_43=second,
                minimum_entry_error=floor,bias_12_21_34_43=[-u,u,v,v],
                status="excluded" if floor>entry_error+1e-13 else "not_excluded",
                scope="paired_equations_only")


def axis_bands(*, training, predictors, source, axis_limit_deg, training_error):
    """Predict observed M21,M43 intervals without using either target."""
    from math import cos,radians
    if (not isinstance(source,str) or not source.strip() or
            type(axis_limit_deg) not in (int,float) or not 0<=axis_limit_deg<=44.9 or
            type(training_error) not in (int,float) or not isfinite(training_error)
            or training_error<0 or not 1<=len(training)<=4096 or not 1<=len(predictors)<=4096):
        raise ValueError("use sourced training spectra, predictor pairs and fixed bounds")
    for rows,n in ((training,6),(predictors,2)):
        if any(len(row)!=n or not all(type(x) in (float,int) and isfinite(x)
                                      for x in row) for row in rows):
            raise ValueError("expected six training elements and two holdout predictors per row")
    bound = cos(radians(2*axis_limit_deg))
    low,high = bound,1/bound
    info = dict(source=source,axis_limit_deg=axis_limit_deg,training_error=training_error)
    error = training_error+1e-13
    for a,b,c,d,e,f in training:
        for x,y in ((a,b),(-f,e)):
            # (x-error) r <= y+error and -(x+error) r <= error-y.
            for slope,rhs in ((x-error,y+error),(-x-error,error-y)):
                if slope>0:
                    high = min(high,rhs/slope)
                elif slope<0:
                    low = max(low,rhs/slope)
                elif rhs<0:
                    return dict(info,status="incompatible_training")
    if low>high:
        return dict(info,status="incompatible_training")
    def band(value,start,end):
        limits = [(value+sign*error)*r for r in (start,end) for sign in (-1,1)]
        return [min(limits)-error,max(limits)+error]
    return dict(info,status="outer",ratio=[low,high],rows=[
        dict(M21=band(a,low,high),M43=band(-e,1/high,1/low)) for a,e in predictors])


def axis_holdout(*, spectra, source, frozen_deg, training_error):
    """Use two fixed frame offsets without refitting them on the holdout."""
    from math import cos, radians, sin
    if (len(frozen_deg)!=2 or not all(type(v) in (int,float) and abs(v)<=44.9
                                      for v in frozen_deg)
            or type(training_error) not in (int,float) or not isfinite(training_error)
            or training_error<0 or not 1<=len(spectra)<=128 or not isinstance(source,str)
            or not source.strip() or any(len(row)!=6 or not all(type(x) in (int,float)
            and isfinite(x) for x in row) for row in spectra)):
        raise ValueError("supply fixed offsets, training error, source and six elements per row")
    alpha,beta = [radians(2*v) for v in frozen_deg]
    x,y = cos(alpha),cos(beta)
    h = sin(alpha)*sin(beta)
    results = []
    for row in spectra:
        a,b,c,d,e,f = row
        predicted = [a*y/x,-e*x/y]
        residuals = [b-predicted[0],f-predicted[1]]
        needed = [abs(residuals[0])*x/(x+y),abs(residuals[1])*y/(x+y)]
        lo,hi = 0.,max(abs(v) for v in row)+2
        for _ in range(52):
            mid = (lo+hi)/2
            if _fixed_models([row],x,y,h,mid,True) is None:
                lo = mid
            else:
                hi = mid
        model = _fixed_models([row],x,y,h,hi,True)[0]
        results.append(dict(predicted_21_43=predicted,residuals=residuals,
                            required_pair_error=needed,
                            pair_exceeds=[v>training_error+1e-12 for v in needed],
                            jones_entry=[max(0.,lo-1e-12),hi+1e-12],witness=model))
    return dict(source=source,frozen_deg=frozen_deg,training_error=training_error,
                rows=results,instrument_error="unknown")


def consistency(a,b,c,d,e,f):
    """Lengths in the co and cross sectors plus correction lower bounds."""
    co = hypot(a+b,c+d,e-f)/2
    cross = hypot(a-b,c-d,e+f)/2
    excess = max(0.,co+cross-1)
    return co,cross,excess,excess/sqrt(6)


def entry_thresholds(elements):
    """Uniform entry error for mixtures, with a primal and dual bracket."""
    a,b,c,d,e,f = elements
    pairs = [(abs(p+q)/2,abs(p-q)/2) for p,q in ((a,b),(c,d),(e,-f))]

    def allocate(error):
        # Within each pair |du|+|dv|<=error. Discard signs and
        # reduce both components as far as possible jointly.
        lo,hi = 0.,1.
        for _ in range(48):
            x = (lo+hi)/2
            u,v = [],[]
            for p,q in pairs:
                t = max(0.,p+q-error)
                u.append(min(p,max(t-q,(1-x)*t)))
                v.append(min(q,max(t-p,x*t)))
            U,V = hypot(*u),hypot(*v)
            if U*x>=V*(1-x):
                hi = x
            else:
                lo = x
        scale = max(U/(1-x),V/x)
        if not scale:
            return 0.,0.
        # Any two vectors of lengths <=1 give a separating functional.
        w = [i/(1-x)/scale for i in u]
        z = [j/x/scale for j in v]
        value = sum(i*p+j*q for (p,q),i,j in zip(pairs,w,z))
        cost = sum(max(i,j) for i,j in zip(w,z))
        return U+V,max(0.,(value-1)/cost)

    def bracket(diagonal):
        lo,hi = 0.,max(p+q for p,q in pairs)
        if diagonal:
            lo = max(q for p,q in pairs)
        lower = lo
        for _ in range(46):
            trial = (lo+hi)/2
            if diagonal:
                value = hypot(*(max(0.,p+q-trial) for p,q in pairs))
            else:
                value,bound = allocate(trial)
                lower = max(lower,bound)
            if value<=1:
                hi = trial
            else:
                lo = trial
        return [max(0.,(lo if diagonal else lower)-1e-13),hi+1e-13]
    return dict(mixture=bracket(False),diagonal_mixture=bracket(True))


def _block_limit(co,cross,r):
    """Maximize the completion norm using one shared six-entry budget."""
    total,delta = co+cross,abs(co-cross)
    if r>=hypot(total-1,delta):
        return sqrt(2.)
    excess = max(0.,total-1)
    lo = max(0.,delta-sqrt(max(0.,(r-excess)*(r+excess))))
    hi = min(delta,1.)

    def at(y):
        gap = delta-y
        width = sqrt(max(0.,(r-gap)*(r+gap)))
        s = min(1.,total+width)
        # At s=1 take the right derivative of the plateau.
        if s==1:
            return s,False
        # Multiply half the derivative by width, avoiding singular
        # slopes at the edge of the disk.
        h = max(0.,s+y-1)
        return s,(s-h)*gap>(y+h)*width

    for _ in range(64):
        y = (lo+hi)/2
        if at(y)[1]:
            lo = y
        else:
            hi = y
    # Monotone in s and antitone in y. Use opposite bracket ends.
    s = at(hi)[0]
    return sqrt(max(0.,1+s*s-lo*lo-max(0.,s+lo-1)**2))


def _project_pairs(pairs,t):
    # Weighted projection of zero in (half-sum, half-difference).
    # The minimum is interior only if the rectangle contains zero.
    def closest(A,B):
        if A[0]<=0<=A[1] and B[0]<=0<=B[1]:
            return 0.,0.
        def partner(x,I):
            return min(I[1],max(I[0],(1-2*t)*x))
        edges = [(x,partner(x,B)) for x in A]+[(partner(y,A),y) for y in B]
        candidates = [((x+y)/2,(x-y)/2) for x,y in edges]
        return min(candidates,key=lambda z:t*z[0]**2+(1-t)*z[1]**2)
    u,v = zip(*(closest(A,B) for A,B in pairs))
    U,V = hypot(*u),hypot(*v)
    # Bound a linear form on all entries for the caller's sector caps.
    support = 0.
    for (A,B),p,q in zip(pairs,u,v):
        left,right = (t*p+(1-t)*q)/2,(t*p-(1-t)*q)/2
        support += min(left*h for h in A)+min(right*h for h in B)
    return U,V,t*U,(1-t)*V,support


def _box_conversion(box):
    """Independent absolute calibration intervals in reported entry order."""
    if (not isinstance(box,(list,tuple)) or len(box)!=6 or any(
            not isinstance(b,(list,tuple)) or len(b)!=2 or
            not all(type(z) in (float,int) and isfinite(z) and abs(z)<=10 for z in b)
            or b[0]>b[1] for b in box)):
        raise ValueError("supply six ordered normalized entry intervals")
    a,b,c,d,e,f = box
    pairs = [(a,b),(c,d),(e,(-f[1],-f[0]))]

    def project(t):
        return _project_pairs(pairs,t)

    lo,hi = 0.,1.
    for _ in range(48):
        mid = (lo+hi)/2
        U,V,A,B,L = project(mid)
        if A>=B:
            hi = mid
        else:
            lo = mid
    if L>max(A,B)+1e-13:
        return dict(status="incompatible")
    if U+V>1:
        return dict(status="unresolved_boundary")

    def endpoint(end):
        good,bad = mid,end
        for _ in range(48):
            trial = (good+bad)/2
            u,v,*_ = project(trial)
            if u+v<=1:
                good = trial
            else:
                bad = trial
        u,v,*_ = project(good)
        _,_,a,b,support = project(bad)
        if end==0:
            lower = (support-a-1e-13)/(b-a) if b>a else 0.
            return max(0.,lower),v
        upper = (a-support+1e-13)/(a-b) if a>b else 1.
        return min(1.,upper),1-u

    low,left = endpoint(0.)
    high,right = endpoint(1.)
    if not low<=left<=right<=high:
        return dict(status="unresolved_boundary")
    return dict(status="compatible",cross_power_fraction=[low,high],
                feasible_fraction=[left,right])


def conversion(elements, *, source, radius=None, entry_box=None):
    """Bound crossed power / total return under an absolute six-vector L2 budget."""
    if not isinstance(source,str) or not source.strip():
        raise ValueError("supply data and error provenance")
    if (len(elements)!=6 or
            any(type(x) not in (int,float) or not isfinite(x) or abs(x)>10 for x in elements)):
        raise ValueError("expected six finite normalized entries in [-10,10]")
    co,cross,excess,_ = consistency(*elements)
    # At given fraction x each three-vector is constrained to a ball.
    def distance(x):
        return sqrt(2)*hypot(max(0.,co-(1-x)),max(0.,cross-x))

    center = min(1.,max(0.,(1+cross-co)/2))
    minimum = distance(center) if excess else 0.
    # With a single deterministic Jones map the two radii are
    # prescribed lengths rather than upper bounds. The same center
    # minimizes the resulting quadratic on [0,1].
    def pure_distance(x):
        return sqrt(2)*hypot(co-(1-x),cross-x)

    result = dict(source=source,minimum_l2=minimum,radius=radius,
                  thresholds_l2=dict(mixture=minimum,single=pure_distance(center),
                                     diagonal_mixture=distance(0.),
                                     diagonal_single=pure_distance(0.)))
    result["uniform_error_brackets"] = entry_thresholds(elements)
    if entry_box is not None:
        if radius is not None:
            raise ValueError("choose one calibration error model")
        return dict(result,entry_box=entry_box,**_box_conversion(entry_box))
    if radius is None:
        return dict(result,status="unknown_error")
    if type(radius) not in (int,float) or not isfinite(radius) or radius<0:
        raise ValueError("expected a nonnegative absolute L2 bound")
    if radius<minimum-1e-13:
        return dict(result,status="incompatible")
    def compatible(low,high):
        # Any completion can be averaged with its conjugation by
        # diag(1,-1) on both sides, cancelling the missing blocks.
        x = min(high,max(low,.5))
        product = x*(1-x)
        limit = _block_limit(co,cross,radius) if radius else 2*sqrt(product+co*cross)
        return dict(result,status="compatible",cross_power_fraction=[low,high],
                    cross_block_norm=[0.,limit],
                    cross_block_bound="exact_range" if not radius else "outer_range")

    if radius==0:
        if cross>1-co:
            return dict(result,status="unresolved_boundary")
        return compatible(cross,1-co)
    if radius-minimum<=1e-13:
        return dict(result,status="unresolved_boundary")

    def edge(end):
        if distance(end)<=radius:
            return end
        good = center
        for _ in range(60):
            mid = (good+end)/2
            if distance(mid)<=radius:
                good = mid
            else:
                end = mid
        return end
    interval = [edge(0.),edge(1.)]
    return compatible(*interval)



def analyzer_power(*,elements,source,incident,analyzer,radius=None):
    """Pure input and analyzer. Intensity divided by the unpolarized return."""
    def state(values):
        if not isinstance(values,(tuple,list)) or len(values)!=2:
            raise ValueError("expected two complex Jones components")
        out = []
        for z in values:
            if (not isinstance(z,(list,tuple)) or len(z)!=2 or
                    not all(type(v) in (int,float) and isfinite(v) for v in z)):
                raise ValueError("expected finite [real,imaginary] pairs")
            out.append(complex(*z))
        length = hypot(*[v for z in values for v in z])
        if abs(length-1)>1e-12:
            raise ValueError("expected unit Jones vectors")
        return [z/length for z in out]

    p,s = state(incident)
    x,y = [z.conjugate() for z in state(analyzer)]
    out = conversion(elements,source=source,radius=radius)
    out.update(incident=incident,analyzer=analyzer,power_over_M11=None)
    if out["status"]!="compatible":
        return out
    lo,hi = out["cross_power_fraction"]
    a,b,c,d,e,f = elements

    def sector(u,v,diff,corr):
        weight = abs(u)**2+abs(v)**2
        offset = (abs(u)**2-abs(v)**2)*diff+2*(u*v.conjugate()*corr).real
        return weight,offset

    # corr = twice the normalized covariance of the two entries.
    A,U = sector(x*p,y*s,(a+b)/2,complex(c+d,f-e)/2)
    B,V = sector(x*s,y*p,(b-a)/2,complex(c-d,e+f)/2)
    err = min(radius,32.)/sqrt(2)  # beyond this every normalized row fits
    def co(t,sign):
        return sqrt(max(0.,A*(1-t+sign*err)+U))
    def cross(t,sign):
        return sqrt(max(0.,B*(t+sign*err)+V))
    lower = max(0.,co(hi,-1)-cross(hi,1),cross(lo,-1)-co(lo,1))**2
    points = [lo,hi]
    if A*B>0:
        # Interior maximum of sqrt(co power)+sqrt(cross power).
        t = (B*B*(A*(1+err)+U)-A*A*(B*err+V))/(A*B*(A+B))
        points.append(max(lo,min(hi,t)))
    upper = min(2.,max((co(t,1)+cross(t,1))**2 for t in points))
    if lower>upper+1e-12:
        raise ArithmeticError("unresolved analyzer interval")
    return dict(out,power_over_M11=[min(lower,upper),upper],
                analyzer_bound="outer_range" if radius else "exact_range")




def _state(v):
    if (not isinstance(v,(list,tuple)) or len(v)!=3 or
            not all(type(x) in (int,float) and isfinite(x) for x in v)
            or hypot(*v)>1+1e-12):
        raise ValueError("expected normalized Q,U,V in the unit ball")
    q,u,w = (x/max(1.,hypot(*v)) for x in v)
    return [[(1+q)/2,complex(u,w)/2],[complex(u,-w)/2,(1-q)/2]]

def _mixed_support(elements,radius,out,rho,H):
    # Valid for Hermitian H of trace norm at most one, including H-tI
    # for a trace-one analyzer and 0 <= t <= 1.
    lo,hi = out["cross_power_fraction"]
    a,b,c,d,e,f = elements
    delta = min(radius,32.)/sqrt(2)
    pairs = [(0,0),(1,1),(0,1),(1,0)]
    G = [[H[i][j]*rho[l][k] for j,l in pairs] for i,k in pairs]
    idx = range(2)
    C = [row[2:] for row in G[:2]]
    def det(M):
        return M[0][0]*M[1][1]-M[0][1]*M[1][0]
    def block(t,q,z):
        return [[t+q,z],[z.conjugate(),t-q]]
    def center(P,S):
        return sum((G[i][j]*P[j][i]+G[i+2][j+2]*S[j][i]).real
                   for i in idx for j in idx)
    def extent(P,S):
        # Twice the sum of singular values of sqrt(P) C sqrt(S).
        sq = sum((P[i][j]*C[j][k]*S[k][l]*C[i][l].conjugate()).real
                 for i in idx for j in idx for k in idx for l in idx)
        prod = abs(det(C))*sqrt(max(0.,det(P).real)*max(0.,det(S).real))
        return 2*sqrt(max(0.,sq+2*prod))
    def co(x):
        return block(1-x+delta,(a+b)/2,complex(c+d,f-e)/2)
    def cross(x):
        return block(x+delta,(b-a)/2,complex(c-d,e+f)/2)
    shift = delta*(H[0][0]+H[1][1])
    def support(sign):
        def value(x):
            P,S = co(x),cross(x)
            return sign*(center(P,S)-shift)+delta+extent(P,S)
        # The PSD completion set is convex, so each signed support is
        # concave in the crossed fraction. Enclose the final short interval
        # via the largest blocks in positive semidefinite order.
        left,right = lo,hi
        for _ in range(80):
            u = left+(right-left)/3
            v = right-(right-left)/3
            if u>=v:
                break
            if value(u)<value(v):
                left = u
            else:
                right = v
        bound = max(sign*(center(co(x),cross(x))-shift) for x in (left,right))
        return max(value(lo),value(hi),bound+delta+extent(co(left),cross(right)))

    return support


def mixed_analyzer(*,elements,source,stokes_quv,analyzer_quv,radius=None):
    """Normalized Stokes input and trace-one analyzer, same completion for all components."""
    rho,H = _state(stokes_quv),_state(analyzer_quv)
    out = conversion(elements,source=source,radius=radius)
    out.update(stokes_quv=stokes_quv,analyzer_quv=analyzer_quv,power_over_M11=None)
    if out["status"]!="compatible":
        return out
    support = _mixed_support(elements,radius,out,rho,H)
    cap = (1+min(1.,hypot(*stokes_quv)))*(1+min(1.,hypot(*analyzer_quv)))/2
    lower,upper = max(0.,-support(-1)),min(cap,support(1))
    if lower>upper+1e-10:
        raise ArithmeticError("unresolved mixed analyzer range")
    return dict(out,power_over_M11=[min(lower,upper),upper],
                analyzer_bound="outer_range" if radius else "exact_range")


def reflected_share(*,elements,source,stokes_quv,analyzer_quv,radius=None,unpolarized_return=None):
    """Trace-one analyzer power divided by total reflected power for this same state."""
    rho,H = _state(stokes_quv),_state(analyzer_quv)
    out = conversion(elements,source=source,radius=radius)
    out.update(stokes_quv=stokes_quv,analyzer_quv=analyzer_quv,share=None)
    if out["status"]!="compatible":
        return out
    half = _mixed_support(elements,radius,out,rho,_state([0,0,0]))
    lower = max(0.,-2*half(-1))
    calibrated = []
    if unpolarized_return is not None:
        total = total_return(elements=elements,source=source,stokes_quv=stokes_quv,
                             radius=radius,unpolarized_return=unpolarized_return)
        out["unpolarized_return"] = unpolarized_return
        if total["status"]!="compatible":
            return dict(out,status=total["status"])
        floor,ceiling = total["total_over_M11"]
        lower = max(lower,floor)
        if lower>ceiling+1e-10:
            return dict(out,status="incompatible_passivity")
        # Other tangent slopes also constrain the power difference.
        for h in (0.,.5,1.):
            shifted = [[H[0][0]-h,H[0][1]],[H[1][0],H[1][1]-h]]
            support = _mixed_support(elements,radius,out,rho,shifted)
            calibrated.append((h,{-1:support(-1),1:support(1)}))
    out["total_lower_over_M11"] = lower
    if lower<=1e-11:
        return dict(out,share_bound="unresolved_denominator")
    width = min(1.,hypot(*analyzer_quv))
    limits = []
    for sign in (-1,1):
        left,right = (1-width)/2,(1+width)/2
        for _ in range(36):
            t = (left+right)/2
            check = [[H[0][0]-t,H[0][1]],[H[1][0],H[1][1]-t]]
            upper = _mixed_support(elements,radius,out,rho,check)(sign)
            for h,values in calibrated:
                slope = sign*(h-t)
                upper = min(upper,values[sign]+slope*(ceiling if slope>0 else lower))
            if (upper>0)==(sign>0):
                left = t
            else:
                right = t
        limits.append(left if sign<0 else right)
    if limits[0]>limits[1]:
        raise ArithmeticError("inconsistent share bounds")
    return dict(out,share=limits,share_bound="outer_range")


def _disk_ellipse(aa,ab,bb,u,v,r):
    """Support along (u,v) for a centered ellipse clipped by a disk."""
    from math import atan2,cos,sin
    gap = hypot(aa-bb,2*ab)
    L = max(0.,(aa+bb+gap)/2)
    S = max(0.,(aa+bb-gap)/2)
    angle = atan2(2*ab,aa-bb)/2
    x,y = abs(u*cos(angle)+v*sin(angle)),abs(v*cos(angle)-u*sin(angle))
    if not S:
        return x*min(r,sqrt(L))
    norm = hypot(x,y)
    whole = hypot(sqrt(L)*x,sqrt(S)*y)
    if r*r>=L or not norm or hypot(L*x,S*y)<=r*whole:
        return whole
    if r*r<=S or r*hypot(x/sqrt(L),y/sqrt(S))<=norm:
        return r*norm
    # Both boundaries active, with signs chosen in the principal frame.
    return x*sqrt(L*(r*r-S)/(L-S))+y*sqrt(S*(L-r*r)/(L-S))


def total_return(*,elements,source,stokes_quv,radius=None,unpolarized_return=None):
    """All output polarizations for one prescribed normalized input Stokes state."""
    if (not isinstance(stokes_quv,(list,tuple)) or len(stokes_quv)!=3 or
            not all(type(v) in (int,float) and isfinite(v) for v in stokes_quv)
            or hypot(*stokes_quv)>1+1e-13):
        raise ValueError("expected a normalized physical Q,U,V triple")
    out = conversion(elements,source=source,radius=radius)
    R = unpolarized_return
    if R is not None:
        if type(R) not in (int,float) or not 0<R<=1:
            raise ValueError("absolute unpolarized power return required in (0,1]")
        out.update(unpolarized_return=R,power_fraction=None)
    out.update(stokes_quv=stokes_quv,total_over_M11=None)
    if out["status"]!="compatible":
        return out
    q,u,v = stokes_quv
    a,_,c,d,e,f = elements
    h = hypot(u,v)
    # Unknown M13 U + M14 V. Equal determinants of the two
    # coherency blocks attain the support maximum for exact entries.
    residual = max(0.,hypot(u*d-v*f,v*c-u*e)-h*radius)
    floor = max(0.,abs(a)-radius)
    width = sqrt(max(0.,h*h*(1-floor*floor)-residual*residual))
    if R is not None:
        # A passive collected port must be a contraction for *every*
        # polarized input, not just this one.
        limit = 1. if R<=.5 else (1-R)/R
        if floor>limit+1e-13:
            return dict(out,status="incompatible_passivity")
        r = sqrt(max(0.,limit*limit-floor*floor))
        if radius:
            width = min(width,h*r)
        elif R>.5:
            width = _disk_ellipse(1-a*a-d*d-e*e,d*f+e*c,1-a*a-f*f-c*c,u,v,r)
    center = 1+a*q
    width += abs(q)*radius
    degree = min(1.,hypot(q,u,v))
    lo,hi = max(1-degree,center-width),min(1+degree,center+width)
    if lo>hi+1e-12:
        raise ArithmeticError("unresolved total return")
    if R is not None:
        hi = min(hi,1/R)
        if lo>hi+1e-12:
            return dict(out,status="incompatible_passivity")
        out["power_fraction"] = [R*min(lo,hi),R*hi]
    return dict(out,total_over_M11=[min(lo,hi),hi],
                total_bound="outer_range" if radius else "exact_range")


if __name__=="__main__":
    import json
    import sys
    data = json.load(sys.stdin)
    method = axis_holdout if "frozen_deg" in data else (axis_test if "spectra" in data else conversion)
    if "predictors" in data:
        method = axis_bands
    if "bias_limit" in data:
        method = physical_bias if "steps" in data else axis_bias
    if "analyzer" in data:
        method = analyzer_power
    if "stokes_quv" in data:
        method = mixed_analyzer if "analyzer_quv" in data else total_return
    if data.pop("reflected_share",False):
        method = reflected_share
    print(json.dumps(method(**data),allow_nan=False))
