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
