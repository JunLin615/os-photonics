"""Continuous, pointwise coherent polarization with independent phase evidence."""
from cmath import exp
from itertools import product
from math import fsum, pi, sin, sqrt

from .supplier_area import _box, _cells, _moments, _weights
from .supplier_phase import _key, _number, register, joint


def _unit(values):
    s,p = (complex(*map(_number,z)) for z in values)
    if not abs(abs(s)**2+abs(p)**2-1)<1e-12:
        raise ValueError("expected flux-normalized s,p pair")
    return dict(s=s,p=p)


def _rule(rate):
    # Integrate exp(i rate t) times a cubic on [-1,1], normalized by 2.
    # Project the polynomial onto P0..P3 by four-point Gauss quadrature.
    from scipy.special import spherical_jn
    moments = [(2*k+1)*(1j if rate>=0 else -1j)**k*spherical_jn(k,abs(rate))
               for k in range(4)]
    for sign,k in product((-1,1),repeat=2):
        t = sign*sqrt((15+2*k*sqrt(30))/35)
        w = (18-k*sqrt(30))/72
        yield t,w*sum(m*p for m,p in zip(moments,(1,t,(3*t*t-1)/2,(5*t**3-3*t)/2)))


def _integral(cell,beam,density,left,right):
    l,h,s,t = cell
    x,y = (l+h)/2,(s+t)/2
    dx,dy = (h-l)/2,(t-s)/2
    def phase(term):
        a,b,c,d = term[0]
        phi,wx,wy = term[2]
        return phi+wx*(x-a)+wy*(y-c),wx,wy
    phi,u,v = (a-b for a,b in zip(phase(left),phase(right)))
    def value(rect,data,x,y):
        return fsum(w*z for w,z in zip(_weights(rect,x,y),data))
    total = 0j
    for (i,p),(j,q) in product(_rule(u*dx),_rule(v*dy)):
        X,Y = x+i*dx,y+j*dy
        total += p*q*value(beam,density,X,Y)*value(*left[:2],X,Y)*value(*right[:2],X,Y)
    return float((4*dx*dy*left[3]*right[3].conjugate()*exp(1j*phi)*total).real)


def solve(*,table,patches,beams):
    """Return conditional bounds for independent single-port analyzer exposures."""
    if not beams or table["spectrum"].get("resolved_outputs") is not True:
        raise ValueError("require resolved channels and exposures")
    data = register(spectrum=table["spectrum"],phase=table["phase"])
    index = {_key(r):r for r in data["channels"]}
    for w,a in {key[:2] for key in index}:
        check = joint(table=data,wavelength_nm=w,angle_deg=a,
                      incident_sqrt_W=dict(s=[1,0],p=[0,0]))
        if check["status"]=="incompatible":
            return dict(status="incompatible",wavelength_nm=w,angle_deg=a)
    surfaces = []
    for patch in patches:
        box = a,b,c,d = _box(patch)
        key = _key(dict(patch,wavelength_nm=a,angle_deg=c))[2:]
        rows = [index[(x,y)+key] for x,y in product((a,b),(c,d))]
        error = _number(patch["amplitude_error"])
        if error<0 or not patch["source"].strip():
            raise ValueError("require amplitude error and surface source")
        law = patch.get("phase_law")
        phase = None
        if law is not None:
            anchor = rows[0]["phase"]
            width = _number(law["error_rad"])
            if anchor is None or width<0 or not law["source"].strip():
                raise ValueError("need independently registered phase anchor and slope evidence")
            phase = (anchor["phase_rad"],_number(law["rad_nm"]),_number(law["rad_deg"]))
            width += anchor["error_rad"]
        surfaces.append((box,key,rows,(error,phase,width if phase else None)))
    reports = []
    for beam in beams:
        box = _box(beam)
        density = list(map(_number,beam["density_W_nm_deg"]))
        inc,det = map(_unit,(beam["incident"],beam["analyzer"]))
        port = beam["quantity"]
        if port not in ("R","T") or len(density)!=4 or min(density)<0:
            raise ValueError("need port and four nonnegative densities")
        cells = []
        for cell,active in _cells(box,surfaces):
            nodes = list(_moments(box,density,cell))
            power = fsum(z for x,y,z in nodes)
            if not power:
                continue
            terms,free,missing,unknown = [],[],[],[]
            radius = 0.
            for p,o in product("sp",repeat=2):
                factor = inc[p]*det[o].conjugate()
                if not factor:
                    continue
                key = p,o,port
                label = "_".join((port,o,p))
                if key not in active:
                    missing.append(label)
                    free.append((0.,abs(factor)*sqrt(power)))
                    continue
                rect,rows,(error,phase,width) = active[key]
                lo,hi = zip(*([sqrt(x) for x in r["fraction"]] for r in rows))
                if max(hi)+error==0:
                    continue
                mid = [(a+b)/2 for a,b in zip(lo,hi)]
                unit = (rect,mid,(0,0,0),factor)
                norm = sqrt(max(0.,_integral(cell,box,density,unit,unit)))
                spread = abs(factor)*sqrt(power)*(error+max(b-a for a,b in zip(lo,hi))/2)
                if phase is None:
                    unknown.append(label)
                    free.append((max(0.,norm-spread),norm+spread))
                else:
                    terms.append((rect,mid,phase,factor))
                    radius += spread+2*norm*sin(min(pi,width)/2)
            known = fsum(_integral(cell,box,density,i,j) for i,j in product(terms,repeat=2))
            norm = sqrt(max(0.,known))
            parts = free+[(max(0.,norm-radius),norm+radius)]
            high = fsum(b for a,b in parts)
            low = max([0.]+[a-(high-b) for a,b in parts])
            if low**2>power*(1+1e-11):
                return dict(status="incompatible",region=cell)
            cells.append(dict(region=cell,incident_W=power,no_power=missing,no_phase=unknown,
                              known_component_W=known,error_sqrt_W=radius,
                              detected_W=[min(power,low**2),min(power,high**2)]))
        reports.append(dict(cells=cells,incident_W=fsum(r["incident_W"] for r in cells),
            missing_power_W=fsum(r["incident_W"] for r in cells if r["no_power"]),
            missing_phase_W=fsum(r["incident_W"] for r in cells if r["no_phase"]),
            detected_W=[fsum(r["detected_W"][i] for r in cells) for i in range(2)]))
    return dict(status="conditional",beams=reports)


def example():
    meta = dict(specimen="retarder",side="front",planes="faces",basis="flux sp",
                source="synthetic",instrument="ideal",kind="synthetic")
    rows,phases,patches = [],[],[]
    for p in "sp":
        for w,a in product((500,502),(0,1)):
            rows.append(dict(wavelength_nm=w,angle_deg=a,polarization=p,
                             T_s=[int(p=="s")]*2,T_p=[int(p=="p")]*2))
        for o in "sp":
            patch = dict(wavelength_nm=[500,502],angle_deg=[0,1],polarization=p,
                         output=o,quantity="T",source="synthetic",amplitude_error=0.)
            if p==o:
                phases.append(dict(wavelength_nm=500,angle_deg=0,polarization=p,output=o,
                                   quantity="T",phase_rad=0,error_rad=0,extra_opl_nm=0))
                patch["phase_law"] = dict(rad_nm=pi/4 if p=="p" else 0,rad_deg=0,
                                          error_rad=0,source="synthetic")
            patches.append(patch)
    table = register(spectrum=dict(meta,passive_bounds=True,resolved_outputs=True,rows=rows),
                     phase=dict(meta,time="-iwt",rows=phases))
    a = sqrt(.5)
    beam = dict(wavelength_nm=[500,502],angle_deg=[0,1],density_W_nm_deg=[.5]*4,
                incident=[[a,0],[a,0]],analyzer=[[a,0],[0,a]],quantity="T")
    return dict(table=table,patches=patches,beams=[beam])
