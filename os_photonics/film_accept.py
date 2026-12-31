"""Continuous spectral checks by independent flux-normalized transfer products."""
from bisect import bisect_left
import cmath
from cmath import exp
from collections import deque
from math import cos, hypot, asin, remainder, cosh, exp as real_exp, isfinite, log, pi, radians, sin, sinh, sqrt

from .finite_aperture import _number


def _index(spec, cuts):
    if isinstance(spec, dict):
        rows = spec.get("samples", [])
        if spec.get("model") or not rows or not spec.get("source"):
            raise ValueError("use sourced linear index tables")
        ws, ns, ks = zip(*rows)
        if (not all(_number(x) and x>0 for x in ws+ns) or any(not _number(k) or k<0 for k in ks)
                or any(a>=b for a,b in zip(ws,ws[1:]))
                or ws[0]>min(cuts) or ws[-1]<max(cuts)):
            raise ValueError("use ordered passive tables covering the band")
        low,high = min(cuts),max(cuts)
        cuts.update(w for w in ws if low<w<high)

        if any(ks):
            ns = tuple(complex(n,k) for n,k in zip(ns,ks))

        def interpolate(w):
            i = bisect_left(ws,w)
            if w==ws[i]:
                return ns[i]
            return ns[i-1]+(ns[i]-ns[i-1])*(w-ws[i-1])/(ws[i]-ws[i-1])
        return interpolate
    if isinstance(spec,list) and len(spec)==2 and all(map(_number,spec)):
        n,k = spec
        if n>0 and k>0:
            return lambda w:complex(n,k)
        if k==0:
            spec = n
    if not _number(spec) or spec<=0:
        raise ValueError("passive positive indices required")
    return lambda w:spec


def _depths(ds,box):
    """Layer endpoints with independent additive errors after common scaling."""
    thin,thick = box[2]
    yield 0.,0.
    for i,d in enumerate(ds[1:-1]):
        lo,hi = box[i+3] if len(box)>3 else (0.,0.)
        yield d*thin+lo,d*thick+hi
    yield 0.,0.


def _panel(indices,ds,pol,box):
    (a,b),(left,right),_ = box[:3]
    n0 = indices[0](a)
    def transverse(theta):
        return n0*abs(sin(radians(theta)))
    x = transverse((left+right)/2)
    xl,xh = sorted((transverse(left),transverse(right)))
    if left<=0<=right:
        xl = 0.
    mid = (a+b)/2
    # log admittance and phase at the center, with independent radii.
    waves = []
    for index,(thin,thick) in zip(indices,_depths(ds,box)):
        low,high = sorted((index(a),index(b)))
        def q(n,t):
            return sqrt((n-t)*(n+t))
        def y(n,t):
            return log(q(n,t) if pol=="s" else n*n/q(n,t))
        # For fixed n both admittances are monotone in transverse magnitude.
        extrema = []
        for t in (xl,xh):
            extrema.extend((y(low,t),y(high,t)))
            critical = sqrt(2)*t
            if pol=="p" and low<critical<high:
                extrema.append(y(critical,t))
        n = index(mid)
        u = y(n,x)
        phase = pi*(thin+thick)*q(n,x)/mid
        spread = max(phase-2*pi*thin*q(low,xh)/b,2*pi*thick*q(high,xl)/a-phase)
        waves.append((u,max(abs(v-u) for v in extrema),phase,spread))

    # Traverse from a unit exit wave. Each interface has singular values
    # exp(±eta), each propagation is unitary. Telescope product differences.
    f,r = 1,0
    growth = variation = rounding = 0.
    for i in range(len(waves)-2,-1,-1):
        u,du,phase,dp = waves[i]
        v,dv,_,_ = waves[i+1]
        eta,de = (u-v)/2,(du+dv)/2
        growth += abs(eta)+de
        variation += de+dp
        rounding += 1e-13*(1+abs(phase)+abs(u)+abs(v))
        if growth>350 or not isfinite(growth+variation+rounding):
            return [0.,1.],[0.,1.],None
        c,s = cosh(eta),sinh(eta)
        p = exp(-1j*phase)
        f,r = p*(c*f+s*r),p.conjugate()*(s*f+c*r)
    # |f|²−|r|²=1. Using only r avoids loss of accuracy near perfect T.
    norm = real_exp(growth)
    def bounds(radius):
        return [1/(1+z*z) for z in (abs(r)+radius,max(0.,abs(r)-radius))]
    return bounds(norm*(variation+rounding)),bounds(norm*rounding),1/(1+abs(r)**2)


def _passive(indices,ds,pol,box,quantity,*,depths=None,entrance=None):
    """Flux-normalized transfer with complex internal wave admittances."""
    (a,b),(left,right),_ = box[:3]
    n0 = indices[0](a) if entrance is None else entrance
    def x2(angle):
        return (n0*sin(radians(angle)))**2
    u = x2((left+right)/2)
    ul,uh = sorted((x2(left),x2(right)))
    if left<=0<=right:
        ul = 0.
    du = max(u-ul,uh-u)
    mid = (a+b)/2
    waves = []
    for index,(thin,thick) in zip(indices,depths if depths is not None else _depths(ds,box)):
        n = index(mid)
        h = (thin+thick)/(2*mid)
        dh = max(h-thin/b,thick/a-h)
        ends = index(a),index(b)
        dn = max(abs(v-n) for v in ends)
        low = min(v.real for v in ends)
        high = max(map(abs,ends))
        # Along a straight path in (n, transverse²), |q²| >= Re(n)²-u
        # for Re(n)>sqrt(u), since |n²-u| = |n-sqrt(u)| |n+sqrt(u)|.
        floor2 = max(low*low-uh,2*low*min(v.imag for v in ends))
        q = cmath.sqrt(n*n-u)
        change = high*dn+du/2
        dq = change/sqrt(floor2)
        dy = change/floor2
        y = cmath.log(q)
        if pol=="p":
            y = 2*cmath.log(n)-y
            dy += 2*dn/low
        phase = 2*pi*h*q
        dp = 2*pi*(dh*abs(q)+thick/a*dq)
        waves.append((y,dy,phase,dp))

    f,r = 1,0
    growth = variation = rounding = 0.
    for i in range(len(waves)-2,-1,-1):
        y,dy,phase,dp = waves[i]
        v,dv,_,_ = waves[i+1]
        eta,de = (y-v)/2,(dy+dv)/2
        growth += abs(eta.real)+de+abs(phase.imag)+dp
        variation += de+dp
        rounding += 1e-13*(1+abs(phase)+abs(y)+abs(v))
        if growth>350 or not isfinite(growth+variation+rounding):
            if quantity=="amplitudes":
                return None
            return [0.,1.],[0.,1.],None
        c,s = cmath.cosh(eta),cmath.sinh(eta)
        p = exp(-1j*phase)
        f,r = p*(c*f+s*r),(s*f+c*r)/p

    if quantity=="amplitudes":
        if abs(f)<.5 or abs(r)>2*abs(f):
            return None
        def disks(delta):
            error = real_exp(growth)*delta
            lower = max(1.,abs(f)-error)
            return ((r/f,min(1+abs(r/f),error*(1+abs(r/f))/lower)),
                    (1/f,min(1+abs(1/f),error/(abs(f)*lower))))
        return disks(variation+rounding),disks(rounding),disks(0.)

    def bounds(delta):
        radius = real_exp(growth)*delta
        # Passivity with transparent ports implies |f| >= 1.
        l,h = max(1.,abs(f)-radius),abs(f)+radius
        if h<l or not isfinite(h):
            return [0.,1.]
        t0,t1 = (1/h)**2,(1/l)**2
        r0,r1 = min(1.,max(0.,abs(r)-radius)/h)**2,min(1.,(abs(r)+radius)/l)**2
        return dict(T=[t0,t1],R=[r0,r1],A=[max(0.,1-t1-r1),max(0.,1-t0-r0)])[quantity]
    return bounds(variation+rounding),bounds(rounding),bounds(0.)[0]


def _partial(indices,ds,pol,box,quantity,split,d,mu,alpha):
    """Enclose moments of a geometric return train using flux-amplitude disks."""
    (a,b),(l,h) = box[:2]
    mid = (a+b)/2
    n0 = indices[0](a)
    index = indices[split]
    ns = index(mid).real
    x = n0*abs(sin(radians((l+h)/2)))
    low,high = sorted(n0*abs(sin(radians(t))) for t in (l,h))
    if l<=0<=h:
        low = 0
    nmin,nmax = sorted(index(w).real for w in (a,b))
    # Matched one-way power loss. Snell refraction sets the path length.
    def power(ratio):
        return real_exp(-alpha*d*1e-9/sqrt(1-ratio**2))
    p = power(x/ns)
    dp = max(p-power(high/nmin),power(low/nmax)-p)
    phase = spread = 0.
    if mu:
        phase = 4*pi*d*sqrt(ns**2-x**2)/mid
        spread = max(phase-4*pi*d*sqrt(nmin**2-high**2)/b,
                     4*pi*d*sqrt(nmax**2-low**2)/a-phase)
    depths = list(_depths(ds,box))
    depths.insert(split,(0.,0.))
    def face(part):
        return _passive(indices[part],ds,pol,box,"amplitudes",depths=depths[part],entrance=n0)
    faces = [face(part) for part in (slice(None,split+1),slice(split,None,-1),slice(split,None))]
    if None in faces or not isfinite(phase+spread):
        return [0.,1.],[0.,1.],None

    def multiply(*args):
        value,radius = 1.,0.
        for v,r in args:
            radius = radius*(abs(v)+r)+abs(value)*r
            value *= v
        return value,radius

    def interval(pair):
        c,r = pair
        return max(0.,abs(c)-r)**2,min(1.,abs(c)+r)**2

    def evaluate(i):
        (r,t),(u,_),(v,w) = [face[i] for face in faces]
        guard = 1e-13*(1+phase) if i!=2 else 0.
        path = (p*exp(1j*phase),(dp+p*min(2.,spread) if i==0 else 0.)+guard)
        g = multiply(u,v,path)
        gl,gh = interval(g)
        denominator = 1-mu*g[0]
        radius = mu*g[1]+guard
        floor = abs(denominator)-radius
        if floor<=0 or (mu<1 and gh>=1):
            return [0.,1.] if i!=2 else None
        inverse = (1/denominator,radius/(abs(denominator)*floor))
        returned = multiply(t,t,v,path,(mu,0),inverse)
        reflection = interval((r[0]+returned[0],r[1]+returned[1]+guard))
        tl,th = interval(t)
        vl,vh = interval(v)
        wl,wh = interval(w)
        dr = (dp if i==0 else 0.)+guard
        powers = (max(0.,p-dr),min(1.,p+dr))
        # The fluctuation variance and mean share the same feedback denominator.
        def end(j,t2,v2,w2,g2,den):
            var = 0. if mu==1 else (1-mu**2)/((1-g2)*den**2)
            R = reflection[j]+t2*t2*v2*powers[j]**2*var
            T = t2*w2*powers[j]*(1/den**2+g2*var)
            return min(1.,R),min(1.,T)
        rl,tl = end(0,tl,vl,wl,gl,abs(denominator)+radius)
        rh,th = end(1,th,vh,wh,gh,floor)
        values = dict(R=[rl,rh],T=[tl,th],A=[max(0.,1-rh-th),max(0.,1-rl-tl)])[quantity]
        return values if i!=2 else values[0]
    return evaluate(0),evaluate(1),evaluate(2)


def _plate(indices,ds,pol,box,quantity,split,thickness,coherent):
    # Keep substrate thickness independent of coating process errors.
    depths = list(_depths(ds,box))
    depths.insert(split,(thickness,thickness))
    if coherent:
        return _passive(indices,ds,pol,box,quantity,depths=depths)

    # Use the same transverse wave number even for the reverse traversal.
    depths[split] = (0.,0.)
    def face(part,q):
        return _passive(indices[part],ds,pol,box,q,depths=depths[part],
                        entrance=indices[0](box[0][0]))
    front,reverse,back = slice(None,split+1),slice(split,None,-1),slice(split,None)
    # Reciprocity in flux normalization makes the two front transmissions equal.
    channels = [face(front,"T"),face(front,"R"),face(reverse,"R"),face(back,"R"),face(back,"T")]
    def combine(i):
        def end(j):
            t,r,u,v,w = (ch[i][j] for ch in channels)
            denom = 1-u*v
            if denom<=0:
                return float(j),float(j)
            return min(1.,r+t*t*v/denom),min(1.,t*w/denom)
        rl,tl = end(0)
        rh,th = end(1)
        return dict(R=[rl,rh],T=[tl,th],A=[max(0.,1-rh-th),max(0.,1-rl-tl)])[quantity]
    outer,point = combine(0),combine(1)
    if any(ch[2] is None for ch in channels):
        return outer,point,None
    t,r,u,v,w = (ch[2] for ch in channels)
    if u*v>=1:
        return outer,[0.,1.],None
    reflection,transmission = r+t*t*v/(1-u*v),t*w/(1-u*v)
    return outer,point,dict(R=reflection,T=transmission,A=1-reflection-transmission)[quantity]


def _phase_error(indices, ds, pol, box, channel, target, delay, split, thickness):
    """Absolute circular distance from a constant or linear-frequency phase law."""
    depths = list(_depths(ds,box))
    if thickness is not None:
        depths.insert(split,(thickness,thickness))
    fields = [_passive(indices,ds,p,box,"amplitudes",depths=depths) for p in pol]
    a,b = box[0]
    mid = (a+b)/2
    slope = 2*pi*299.792458*delay
    offset = slope/mid
    spread = abs(slope)*max(1/a-1/mid,1/mid-1/b)

    def arc(i):
        angle = -target-offset
        radius = 1e-13*(1+abs(offset)+abs(target)) + (spread if i==0 else 0.)
        for sign,field in zip((1,-1),fields):
            if field is None:
                return None
            z,r = field[i][channel]
            if abs(z)<=r:
                return None
            angle += sign*cmath.phase(z)
            radius += asin(r/abs(z))
        error = abs(remainder(angle,2*pi))
        return [max(0.,error-radius),min(pi,error+radius)],error

    panel,point = arc(0),arc(1)
    return (panel[0] if panel else None,point[0] if point else [0.,pi],
            point[1] if point else None)


def _unit(vector):
    if (not isinstance(vector,(list,tuple)) or len(vector)!=2
            or any(not isinstance(z,(list,tuple)) or len(z)!=2 or not all(map(_number,z))
                   for z in vector)):
        raise ValueError("supply s,p Jones vector of real and imaginary pairs")
    norm = hypot(*(v for z in vector for v in z))
    if not 0<norm<float("inf"):
        raise ValueError("supply nonzero Jones vector")
    return [complex(*z)/norm for z in vector]


def _retarder(spec):
    if (not isinstance(spec,dict) or set(spec)!={"axis_deg","opd_nm"}
            or any(not isinstance(span,(list,tuple)) or len(span)!=2
                   or not all(map(_number,span)) or span[0]>span[1] for span in spec.values())):
        raise ValueError("supply ordered axis_deg and opd_nm ranges per retarder")
    return spec["axis_deg"],spec["opd_nm"]


def _analyzer_row(states, box):
    incident,analyzer,plates = states
    row = [z.conjugate() for z in analyzer]
    error = 0.
    a,b = box[0]
    mid = (a+b)/2
    for (left,right),(low,high) in reversed(plates):
        angle = radians((left+right)/2)
        axis = cos(angle),sin(angle)
        phase = pi*(low+high)/mid
        factor = exp(1j*phase)-1
        projection = sum(x*y for x,y in zip(row,axis))
        row = [x+factor*projection*y for x,y in zip(row,axis)]
        # Sum unitary operator differences. The norm of the difference
        # of two rank-one real projectors is |sin(delta angle)|.
        excursion = max(abs(2*pi*d/w-phase) for d in (low,high) for w in (a,b))
        error += (2*sin(min(pi,excursion)/2)
                  +abs(factor)*sin(min(pi,radians(right-left))/2))
    return [u*v for u,v in zip(incident,row)],error


def _project(indices, ds, box, channel, states, spread, split, thickness):
    weights,mixing_error = _analyzer_row(states,box)
    depths = list(_depths(ds,box))
    if thickness is not None:
        depths.insert(split,(thickness,thickness))
    fields = [_passive(indices,ds,p,box,"amplitudes",depths=depths) for p in "sp"]
    if None in fields:
        return [0.,1.],[0.,1.],None

    def bound(i):
        (s,ds),(p,dp) = [field[i][channel] for field in fields]
        a,b = weights
        value = abs(a*s+b*p)
        radius = 1e-13+abs(a)*ds+abs(b)*dp
        if i==0:
            radius += 2*sin(spread/2)*abs(b*p)+mixing_error
        return [max(0.,value-radius)**2,min(1.,value+radius)**2],value**2
    outer,_ = bound(0)
    point,value = bound(1)
    return outer,point,value


def check(stack, *, id, range_nm, angle_deg, polarization, quantity, limits, max_intervals=1024,
          angle_range_deg=None, scale_range=(1.,1.), layer_errors_nm=None,
          target_rad=None, delay_fs=0., analyzer=None, phase_halfwidth_rad=0.,
          max_fraction_width=None, retarders=()):
    """Check inclusive pointwise limits on a wavelength, angle and thickness box."""
    projected = quantity in ("r_analyzed","t_analyzed")
    if projected:
        if (not _number(phase_halfwidth_rad) or not 0<=phase_halfwidth_rad<=pi
                or (max_fraction_width is not None and
                    (not _number(max_fraction_width) or not 0<max_fraction_width<=1))):
            raise ValueError("supply p phase halfwidth in [0,pi] and positive fraction width <=1")
        states = _unit(polarization),_unit(analyzer),list(map(_retarder,retarders))
    elif retarders or analyzer is not None or phase_halfwidth_rad!=0 or max_fraction_width is not None:
        raise ValueError("analyzer options require r_analyzed or t_analyzed")
    phase = quantity in ("r_error_rad","t_error_rad")
    derivative = quantity in ("r_gd_fs","t_gd_fs","r_gdd_fs2","t_gdd_fs2")
    if phase:
        if not _number(target_rad) or not _number(delay_fs):
            raise ValueError("supply a finite phase target and delay")
    elif (not projected and not derivative and quantity not in ("R","T","A")) or target_rad is not None or delay_fs!=0:
        raise ValueError("use power, phase or delay limits")
    if (not isinstance(id,str) or not id.strip()
            or not _number(angle_deg) or abs(angle_deg)>=90
            or (not projected and polarization not in (("s","p","ps") if phase or derivative else ("s","p")))
            or len(range_nm)!=2 or not all(map(_number,range_nm)) or not 0<range_nm[0]<range_nm[1]
            or len(limits)!=2 or not all(map(_number,limits)) or limits[0]>limits[1]
            or (not derivative and not 0<=limits[0]<=limits[1]<=(pi if phase else 1))
            or type(max_intervals)!=int or max_intervals<1):
        raise ValueError("supply band, inclusive limits, direction, polarization and positive budget")
    plate = "substrate_thickness_nm" in stack
    keys = {"incident_n","substrate_n","layers"}
    layers = list(stack.get("layers",[]))
    split = len(layers)+1
    if plate:
        keys.update(("substrate_thickness_nm","exit_n","back_layers","coherence","alpha_power_m_inv"))
        d = stack["substrate_thickness_nm"]
        mu = stack.get("coherence")
        alpha = stack.get("alpha_power_m_inv",0)
        if (not _number(d) or d<=0 or not _number(mu) or not 0<=mu<=1
                or not _number(alpha) or alpha<0):
            raise ValueError("require positive thickness, coherence in [0,1] and nonnegative attenuation")
        if (phase or derivative or projected) and (mu!=1 or alpha):
            raise ValueError("complex amplitudes require a coherent plate without matched attenuation")
        layers.extend(stack.get("back_layers",[]))
    if set(stack)-keys or isinstance(stack.get("incident_n"),dict):
        raise ValueError("use a constant entrance and supported film or plate fields")
    cuts = set(range_nm)
    media = [stack.get("incident_n",1),*(l["n"] for l in layers)]
    media.insert(split,stack["substrate_n"])
    if plate:
        media.append(stack.get("exit_n",1))
    indices = [_index(s,cuts) for s in media]
    ds = [0]+[l["thickness_nm"] for l in layers]+[0]
    if not all(_number(d) and d>=0 for d in ds):
        raise ValueError("invalid thickness")
    angles = (angle_deg,angle_deg) if angle_range_deg is None else angle_range_deg
    if (len(angles)!=2 or not all(map(_number,angles)) or not -90<angles[0]<=angle_deg<=angles[1]<90
            or len(scale_range)!=2 or not all(map(_number,scale_range)) or not 0<scale_range[0]<=scale_range[1]):
        raise ValueError("supply an angle range containing incidence and a positive thickness scale range")
    errors = ()
    if layer_errors_nm is not None:
        errors = tuple(tuple(pair) for pair in layer_errors_nm)
        if len(errors)!=len(ds)-2 or any(len(pair)!=2 or not all(map(_number,pair))
                                       or pair[0]>pair[1] for pair in errors):
            raise ValueError("supply one ordered additive error interval per layer")
    domain = (None,tuple(angles),tuple(scale_range),*errors)
    for layer,(low,high) in zip(layers,list(_depths(ds,domain))[1:-1]):
        l,h = layer.get("bounds_nm",(0,float("inf")))
        if not max(0,l)<=low<=high<=h or not isfinite(high):
            raise ValueError("scaled process must remain inside manufacturing limits")
    if any(index(w).imag for index in (indices[0],indices[split],indices[-1]) for w in cuts):
        raise ValueError("transparent exterior media required")
    if isinstance(indices[-1](range_nm[0]),complex):
        substrate = indices[-1]
        indices[-1] = lambda w:substrate(w).real
    passive = any(isinstance(index(w),complex) for index in indices for w in cuts)
    xmax = indices[0](range_nm[0])*sin(radians(max(map(abs,angles))))
    if any(index(w).real<=xmax and index(w).imag==0 for index in indices for w in cuts):
        raise ValueError("require propagating media throughout the domain")
    knots = sorted(cuts)
    if any(min(index(a).real,index(b).real)<=xmax and min(index(a).imag,index(b).imag)==0
           for index in indices for a,b in zip(knots,knots[1:])):
        raise ValueError("cannot bound longitudinal wavenumber across this segment")

    if derivative:
        from .film_delay_box import slope_disks, enclose
        if len(knots)>2:
            raise ValueError("split delay bands at material knots for one-sided derivatives")
        slopes = slope_disks(indices,media,*knots)

        def depths(box):
            spans = list(_depths(ds,box))
            if plate:
                spans.insert(split,(d,d))
            return spans

    def evaluate(box):
        if projected:
            return _project(indices,ds,box,int(quantity=="t_analyzed"),states,
                            phase_halfwidth_rad,split,d if plate else None)
        if derivative:
            return enclose(indices,polarization,box,quantity,slopes,depths)
        if phase:
            return _phase_error(indices,ds,polarization,box,int(quantity=="t_error_rad"),
                                target_rad,delay_fs,split,d if plate else None)
        if plate:
            if alpha or 0<mu<1:
                return _partial(indices,ds,polarization,box,quantity,split,d,mu,alpha)
            return _plate(indices,ds,polarization,box,quantity,split,d,mu)

        if passive:
            return _passive(indices,ds,polarization,box,quantity)
        if quantity=="A":
            return [0.,0.],[0.,0.],0.
        return _panel(indices,ds,polarization,box)
    todo = deque(((a,b),*domain[1:]) for a,b in zip(knots,knots[1:]))
    if len(todo)>max_intervals:
        raise ValueError("budget must cover all material segments")
    unresolved = []
    lo,hi = float("inf"),-float("inf")
    unbounded = False
    count = 0
    while todo:
        box = todo.popleft()
        center = [sum(pair)/2 for pair in box]
        outer,point,value = evaluate(box)
        if not plate and not passive and quantity=="R":
            outer,point = ([1-y,1-x0] for x0,y in (outer,point))
            value = None if value is None else 1-value
        if point is not None and (point[0]>limits[1] or point[1]<limits[0]):
            return dict(id=id,status="fail",wavelength_nm=center[0],angle_deg=center[1],
                        scale=center[2],value=value,point_range=point,
                        **(dict(layer_errors_nm=center[3:]) if errors else {}))
        undefined = outer is None
        if undefined:
            outer = [0.,pi]
        if (undefined or outer[0]<limits[0] or outer[1]>limits[1]
                or (max_fraction_width is not None and outer[1]-outer[0]>max_fraction_width)):
            choices = [i for i,(a,b) in enumerate(box) if a<center[i]<b]
            if count+len(todo)+2<=max_intervals and choices:
                # Split along the axis producing the widest range by itself.
                def width(i):
                    line = tuple(pair if i==j else (center[j],center[j]) for j,pair in enumerate(box))
                    bound,_,_ = evaluate(line)
                    return (float("inf") if derivative else pi) if bound is None else bound[1]-bound[0]
                i = max(choices,key=width) if len(choices)>1 else choices[0]
                a,b = box[i]
                for half in ((a,center[i]),(center[i],b)):
                    todo.append(box[:i]+(half,)+box[i+1:])
                continue
            unbounded |= undefined and derivative
            unresolved.append(dict(range_nm=list(box[0]),angle_range_deg=list(box[1]),
                                   scale_range=list(box[2]),
                                   **(dict(layer_errors_nm=list(map(list,box[3:]))) if errors else {})))
        count += 1
        lo,hi = min(lo,outer[0]),max(hi,outer[1])
    return dict(id=id,status="unresolved" if unresolved else "pass",intervals=count,
                outer=None if unbounded else [lo,hi],unresolved_nm=[b["range_nm"] for b in unresolved],
                unresolved_boxes=unresolved)


def _readout_box(stack, bins, scale_range, layer_errors_nm):
    rows = []
    seen = set()
    for item in bins:
        band = dict(item)
        power = band.pop("incident_W")
        response = band.pop("responsivity_A_W")
        if (not _number(power) or power<=0 or len(response)!=2 or not all(map(_number,response))
                or not 0<=response[0]<=response[1] or band["id"] in seen
                or band["quantity"] not in ("r_analyzed","t_analyzed")):
            raise ValueError("supply unique analyzed bins with power and nonnegative response bounds")
        seen.add(band["id"])
        result = check(stack,**band,limits=[0.,1.],scale_range=scale_range,layer_errors_nm=layer_errors_nm)
        current = [power*f*r for f,r in zip(result["outer"],response)]
        rows.append(dict(bin=item,fraction=result,current_A=current))
    low,high = [sum(row["current_A"][i] for row in rows) for i in (0,1)]
    if not isfinite(high):
        raise ArithmeticError("current overflow")
    return dict(current_A=[low,high],bins=rows,scale_range=list(scale_range),
                layer_errors_nm=layer_errors_nm)


def readout(stack, *, source, bins, limits_A, scale_range=(1.,1.), layer_errors_nm=None,
            max_process_boxes=1):
    """Sum incoherent incident bins with arbitrary distributions inside each bin."""
    if (not isinstance(source,str) or not source.strip() or not bins
            or len(limits_A)!=2 or not all(map(_number,limits_A)) or not 0<=limits_A[0]<=limits_A[1]):
        raise ValueError("supply source, illumination and inclusive current limits")
    if type(max_process_boxes)!=int or max_process_boxes<1:
        raise ValueError("supply positive integer process budget")
    bins = list(bins)
    if not bins:
        raise ValueError("supply nonempty bins")
    root = _readout_box(stack,bins,scale_range,layer_errors_nm)
    lo,hi = limits_A
    thicknesses = [layer["thickness_nm"] for side in ("layers","back_layers")
                   for layer in stack.get(side,())]
    leaves = [root]
    splits = 0
    while True:
        low = min(cell["current_A"][0] for cell in leaves)
        high = max(cell["current_A"][1] for cell in leaves)
        status = "pass" if lo<=low<=high<=hi else "fail" if high<lo or low>hi else "unresolved"
        if status!="unresolved" or len(leaves)>=max_process_boxes:
            break
        candidates = []
        for j,cell in enumerate(leaves):
            left,right = cell["current_A"]
            if lo<=left<=right<=hi:
                continue
            spans = [cell["scale_range"],*(cell["layer_errors_nm"] or [])]
            for i,(a,b) in enumerate(spans):
                if a<(a+b)/2<b:
                    # Compare physical spans in nm, counting every affected layer.
                    size = (b-a)*(sum(thicknesses) if i==0 else 1.)
                    if size:
                        candidates.append((right-left,size,j,i))
        if not candidates:
            break
        _,_,j,i = max(candidates)
        parent = leaves.pop(j)
        spans = [parent["scale_range"],*(parent["layer_errors_nm"] or [])]
        a,b = spans[i]
        for pair in ([a,(a+b)/2],[(a+b)/2,b]):
            spans[i] = pair
            child = _readout_box(stack,bins,spans[0],spans[1:] or None)
            # Both parent and child enclose this subset, even when optical
            # subdivision chooses different axes in the child.
            l,h = child["current_A"]
            left,right = parent["current_A"]
            child["current_A"] = [max(l,left),min(h,right)]
            if child["current_A"][0]>child["current_A"][1]:
                raise ArithmeticError("inconsistent readout bounds")
            leaves.append(child)
        splits += 1
    result = dict(source=source,status=status,current_A=[low,high],limits_A=limits_A,
                  bins=root["bins"],process_splits=splits)
    if splits:
        result["process_boxes"] = leaves
    return result
