"""Phase-averaged transmission of two fixed passive power-port sections."""
from math import isfinite


def _series(num,den):
    """Truncated quotient in ascending powers."""
    result = []
    for k,x in enumerate(num):
        result.append((x-sum(v*den[k-j] for j,v in enumerate(result)))/den[0])
    return result


def _parameters(moments):
    series = _series(moments,[1,*moments])
    params = []
    while series:
        g = series[0]
        if abs(g)>1+1e-11:
            raise ValueError("inconsistent phase moments")
        if abs(g)>=1-1e-12:
            if any(abs(z)>1e-10 for z in series[1:]):
                raise ValueError("inconsistent or unresolved singular moment sequence")
            if abs(g)!=1:
                return None
            params.append(g)
            break
        params.append(g)
        if len(series)==1:
            break
        if 1-abs(g)<1e-7:
            return None
        series = _series(series[1:],[1-abs(g)**2]+[-g.conjugate()*x for x in series[1:]])
    return params


def transmission(*, sections, basis, wavelength_nm, moments, source, run=None):
    """Sharp mean output fraction over laws with the given exact E[z**j].

    z multiplies the round-trip amplitude, with a single independent
    realization per steady exposure. Two port sections ordered front to back.
    """
    if not (isinstance(source,str) and source.strip() and len(sections)==2 and
            len(moments)<=12 and all(len(z)==2 and all(isfinite(x) for x in z) for z in moments)):
        raise ValueError("provide two port sections and up to twelve labeled phase moments")
    if run is None:
        from . import solve as run
    checks = run([dict(task="ports",wavelength_nm=wavelength_nm,basis=basis,
                       sections=[s],tolerance=1e-11) for s in sections])
    front,back = [item["result"] for item in checks]
    if not front["passive"] or not back["passive"]:
        raise ValueError("passive ports required")
    f,b = front["S"],back["S"]
    w = complex(*f[1][1])*complex(*b[0][0])
    single = abs(complex(*f[1][0])*complex(*b[1][0]))**2
    info = dict(source=source,basis=basis,wavelength_nm=wavelength_nm,sections=sections,
                moments=moments,loop=[w.real,w.imag],single_pass=single)
    params = _parameters([complex(*v) for v in moments])
    if params is None or abs(w)>=1-1e-7:
        return dict(info,status="unresolved")
    # Compose F=(1+w S)/(1-w S) with successive inverse Schur maps.
    a,b,c,d = w,1.,-w,1.
    determinant = 2*abs(w)
    for g in params:
        a,b,c,d = (w*(a+b*g.conjugate()),a*g+b,
                   w*(c+d*g.conjugate()),c*g+d)
        determinant *= abs(w)*(1-abs(g)**2)
    den = abs(d)**2-abs(c)**2
    if den<=1e-12*(abs(c)**2+abs(d)**2) or not den>1e-24:
        return dict(info,status="unresolved")
    center = (b*d.conjugate()-a*c.conjugate())/den
    radius = determinant/den
    scale = single/(1-abs(w)**2)
    result = [(center.real+s*radius)*scale for s in (-1,1)]
    if not -1e-10<=result[0]<=result[1]<=1+1e-10:
        return dict(info,status="unresolved")
    return dict(info,status="bounded",transmission=[max(0.,result[0]),min(1.,result[1])],
                center=[center.real,center.imag],radius=radius,
                parameters=[[v.real,v.imag] for v in params])


def shutter(request, *, sections, basis, order=4, run=None):
    """Integrate a quasi-static cavity driven by the piston displacement.

    The two port phases include the reference gap at zero displacement.
    The piston theta and electron rate belong to a separate reference
    interferometer and do not enter this cavity transmission fraction.
    """
    from cmath import phase, exp
    from math import atan2, sin, cos, pi, tau, fsum
    if request.get("task")!="piston" or type(order)!=int or not 1<=order<=12:
        raise ValueError("use a piston exposure and 1 to 12 harmonics")
    if any(k in request for k in ("motion_bound","clock_offset","gate")):
        raise ValueError("expected synchronous rectangular exposure with prescribed linear segments")
    if run is None:
        from . import solve as run
    observed = run(request)["result"]
    if observed["status"]!="integrated":
        return observed
    start,end = request["window_s"]
    history = request["history_s_nm"]
    scale = 4*pi/request["wavelength_nm"]
    pieces = []
    for (a,u),(b,v) in zip(history,history[1:]):
        left,right = max(a,start),min(b,end)
        if right<=left:
            continue
        x = u+(v-u)*((left-a)/(b-a))
        y = u+(v-u)*((right-a)/(b-a))
        pieces.append(((right-left)/(end-start),scale*(x+y)/2,scale*abs(y-x)))
    harmonics = []
    for j in range(1,order+1):
        samples = [p*exp(1j*j*m)*(sin(j*d/2)/(j*d/2) if d else 1.) for p,m,d in pieces]
        harmonics.append([fsum(z.real for z in samples),fsum(z.imag for z in samples)])
    if abs(complex(*harmonics[0])-complex(*observed["coherence"]))>1e-9:
        return dict(status="unresolved",reason="phase_precision")
    estimate = transmission(sections=sections,basis=basis,wavelength_nm=request["wavelength_nm"],
                            moments=harmonics,source=request["source"],run=run)
    w = complex(*estimate["loop"])
    r = abs(w)
    if 1-r<1e-7 or max(abs(m)+d for _,m,d in pieces)*2e-15>1e-7*(1-r):
        return dict(status="unresolved",reason="feedback_precision")
    def average(m,d):
        # Mean Poisson kernel. Remove whole windings, then integrate
        # the remaining arc by the half-angle phase of a disk map.
        if d==0:
            return (1-r*r)/abs(1-w*exp(1j*m))**2
        turns,remain = divmod(d,tau)
        x = m+phase(w)-turns*pi
        h = remain/2
        real = (1-r)**2*cos(h)+4*r*sin((x+h)/2)*sin((x-h)/2)
        imag = (1-r*r)*sin(h)
        return (turns*tau+2*atan2(imag,real))/d
    value = estimate["single_pass"]/(1-r*r)*fsum(p*average(m,d) for p,m,d in pieces)
    if not 0<=value<=1+1e-9:
        return dict(status="unresolved",reason="feedback_balance")
    if estimate["status"]=="bounded":
        lo,hi = estimate["transmission"]
        if value<lo-1e-9 or value>hi+1e-9:
            return dict(status="unresolved",reason="inconsistent_moments")
    return dict(status="integrated",transmitted_fraction=value,moment_bounds=estimate,
                reference=observed,exposure=request)
