"""Conditional axial force intervals of a uniform sphere under slit observations."""
import json
import sys
from math import pi, sqrt, isfinite, radians, cos
from .complex_gain import _real, _pair
from .slit_family import bound, _coefficients, _field, _peak


def _force(report,wave,z,irradiance):
    """Write F = center + radius*x + Re(index*u) + remainder in SI."""
    entries = {}
    derivative = {}
    scatter = quadratic = recoil = 0.
    for term in report["terms"]:
        l = term["l"]
        h = (2*l+1)/2
        for j,key in enumerate(("a","b")):
            phase = (-1)**(l+1+j)
            drive = 1+phase*z
            f = term[key]
            c,r,d = (complex(*f[name]) for name in ("center","radius","index"))
            width = abs(r)+abs(d)+f["error"]
            entries[l,j] = (c,r,d,width,f["error"],drive)
            # Signed extinction at the two incident directions.
            derivative[l,j] = h*(1-abs(z)**2+phase*(z-z.conjugate()))
            scatter += h*(abs(drive)*(abs(c)+width))**2
    extinction = sum(v*entries[key][0] for key,v in derivative.items()).real
    for (l,j),(c,_,_,width,_,drive) in entries.items():
        partners = [((l+1,j),l*(l+2)/(l+1))]
        if j==0:
            partners.append(((l,1),(2*l+1)/(l*(l+1))))
        for key,factor in partners:
            if key not in entries:
                continue
            b,_,_,span,_,other = entries[key]
            w = factor*drive*other.conjugate()
            recoil += (w*c*b.conjugate()).real
            derivative[l,j] -= w*b.conjugate()
            derivative[key] -= w.conjugate()*c.conjugate()
            quadratic += abs(w)*width*span
    r = d = 0j
    defect = 0.
    for key,v in derivative.items():
        _,x,u,_,error,_ = entries[key]
        r += v*x
        d += v*u
        defect += abs(v)*error
    # Normalized angular power of the omitted terms is at most tail².
    tail = (1+abs(z))*report["amplitude_tail"]
    omitted = tail*(1+abs(z)+2*sqrt(scatter)+tail)
    factor = wave**2/pi*irradiance*1e-18/299792458
    return ((extinction-recoil)*factor,r.real*factor,d*factor,
            dict(coefficient_N=defect*factor,quadratic_N=quadratic*factor,tail_N=omitted*factor))


def _upper(center,r,d,b,p,q,e,h,v):
    # For any lambda >= 0, add lambda*(p*x+Re(q*u)-b) to the objective.
    # Every iterate is a valid bound even if the minimizer is missed.
    def evaluate(lam):
        return center+abs(r+lam*p)+abs(d+lam*q)+abs(h+lam*v)-lam*b+e
    left = 0.
    if not abs(p)+abs(q)+abs(v):
        return evaluate(0),0.
    right = 2*(abs(r)+abs(d)+abs(h))/(abs(p)+abs(q)+abs(v))
    for _ in range(8):
        if evaluate(right)>=evaluate(right/2):
            break
        right *= 2
    for _ in range(64):
        a = (2*left+right)/3
        c = (left+2*right)/3
        if evaluate(a)<=evaluate(c):
            right = c
        else:
            left = a
    return min((evaluate(x),x) for x in (0.,left,right))


def _illumination(study,report,delta,A,disk=0.,groups=None):
    # Under reversal, S1 samples the complementary angle and S2 also
    # flips sign. The angle uncertainty is symmetric, including drift.
    slope = 0j
    residual = norm = 0.
    linked = {}
    for i,row in enumerate(study["readings"]):
        w = complex(*row["weight"])
        norm += abs(w)
        j = int(row["channel"]=="S2")
        v = w*complex(*row["counter"])*(-1)**j
        c,r,d,a,g,e = _field(report,0,180-row["angle_deg"],j,study["slit_half_deg"],
                             study["offset_limit_deg"]+study.get("differential_offset_deg",0),
                             study["gain_error"],-study.get("slit_slope",0),
                             phase_rad=-study.get("slit_phase_rad",0))
        width = abs(r)+abs(d)+abs(a)+abs(g)+e
        if study.get("slope_error",0):
            odd = _field(report,0,180-row["angle_deg"],j,study["slit_half_deg"],
                         study["offset_limit_deg"]+study.get("differential_offset_deg",0),
                         study["gain_error"],first=True,phase_rad=-study.get("slit_phase_rad",0))
            width += study["slope_error"]*sum(map(abs,odd))
        if study.get("phase_error_rad",0):
            width += study["phase_error_rad"]*_peak(report,0,j)*(1+study["gain_error"])/2
        width += study.get("differential_gain",0)*(abs(c)+width)
        if groups is not None:
            label = groups["labels"][i]
            disk = groups["radii"][label]
            linked[label] = linked.get(label,0j)+v*c
        slope += v*c
        residual += abs(v)*(abs(c)*(delta**2/2+A*delta)+width*(A+delta+disk))
    if groups is not None:
        return 0.,(sum(abs(v)*groups["radii"][k] for k,v in linked.items())+residual)/norm
    if disk:
        return 0.,(abs(slope)*disk+residual)/norm
    return A*slope.real/norm,(abs(slope.imag)*delta+residual)/norm


def interval(*, study, counter, irradiance_W_m2, common_phase_deg=0, common_amplitude_error=0,
             common_complex_error=0, beam_groups=None):
    """Study uses slit_family weights. The result does not imply feasibility."""
    z = complex(*_pair(counter))
    if _real(irradiance_W_m2)<=0:
        raise ValueError("expected positive forward irradiance")
    A = common_amplitude_error
    if not 0<=_real(A)<1:
        raise ValueError("expected relative amplitude uncertainty in [0,1)")
    if not 0<=_real(common_phase_deg)<=90 or ((common_phase_deg or A) and z not in (1j,-1j)):
        raise ValueError("phase uncertainty requires quadrature force illumination and 0–90 degrees")
    disk = common_complex_error
    if not 0<=_real(disk)<1 or (disk and (A or common_phase_deg)):
        raise ValueError("choose a relative complex disk below one or amplitude/phase errors")
    if beam_groups is not None:
        if (A or common_phase_deg or set(beam_groups)!={"labels","radii"}
                or not isinstance(beam_groups["labels"],list)
                or len(beam_groups["labels"])!=len(study["readings"])
                or not all(isinstance(k,str) and k.strip() for k in beam_groups["labels"])
                or set(beam_groups["labels"])!=set(beam_groups["radii"])
                or not all(0<=_real(v)<1 for v in beam_groups["radii"].values())):
            raise ValueError("assign a complex disk to each reading group")
    delta = radians(common_phase_deg)
    projection = bound(**study)
    if "lower" not in projection:
        return dict(status="unresolved",reason="coefficient_range")
    report = _coefficients(**{k:study[k] for k in ("wavelength_nm","radius_nm","n",
                                                  "max_order","radius_error_nm","index_radius")})
    v,cost_phase = 0.,0.
    if delta or A or disk or beam_groups is not None:
        v,cost_phase = _illumination(study,report,delta,A,disk,beam_groups)
        # The amplitude slope is an independent support only for the
        # preliminary exclusion. Keep it signed in the force calculation.
        projection = bound(**dict(study,margin=study["margin"]+cost_phase+abs(v)))
    if projection["status"]=="excluded":
        return dict(status="excluded",projection=projection,phase_cost=cost_phase)
    c,r,d,expenses = _force(report,study["wavelength_nm"],z,irradiance_W_m2)
    h = 0.
    if A:
        single,x,y,rest = _force(report,study["wavelength_nm"],0,irradiance_W_m2)
        change = abs(r)+abs(d)+sum(expenses.values())
        single_change = abs(x)+abs(y)+sum(rest.values())
        h = A*(c-2*single)
        expenses["illumination_N"] = (A*change+A*A*abs(single)+(2*A+A*A)*single_change
                                      +(1+A)*delta**2/2*(abs(c)+change))
    if disk:
        # F(z) = (1-|z|²) F(0) + Im(z) F(i) by reversal symmetry.
        def peak(counter):
            base,x,y,rest = _force(report,study["wavelength_nm"],counter,irradiance_W_m2)
            return abs(base)+abs(x)+abs(y)+sum(rest.values())
        expenses["illumination_N"] = disk*abs(z)*((2+disk)*abs(z)*peak(0)+peak(1j))
    e = sum(expenses.values())
    p = q = 0j
    norm = sum(abs(complex(*row["weight"])) for row in study["readings"])
    for row in study["readings"]:
        w = complex(*row["weight"])/norm
        _,x,u,*_ = _field(report,complex(*row["counter"]),row["angle_deg"],
                           int(row["channel"]=="S2"),study["slit_half_deg"],0,0,study.get("slit_slope",0),
                           phase_rad=study.get("slit_phase_rad",0))
        p += w*x
        q += w*u
    cost = projection["cost"]
    b = projection["projection"]-study["error"]-study["margin"]-cost_phase
    b -= sum(v for k,v in cost.items() if k not in ("radius","index"))
    hi,m = _upper(c,r,d,b,p.real,q,e,h,v)
    neg,n = _upper(-c,-r,-d,b,p.real,q,e,-h,v)
    if not all(map(isfinite,(neg,hi,m,n))) or -neg>hi:
        return dict(status="unresolved",reason="invalid interval")
    span = abs(r)+abs(d)+e+abs(h)
    # For equal beam intensities only Im(counter) survives in signed
    # extinction and recoil. From quadrature both scale by cos(error).
    low = 1. if A else (0. if common_phase_deg==90 else cos(delta))
    def hull(a,b):
        return [min(a,a*low),max(b,b*low)]
    conditional = hull(-neg,hi)
    return dict(status="bounded",source=study["source"],center_N=c,remainder=expenses,
                projection=projection,
                projection_plane=[b-abs(v),p.real,q.real,q.imag],
                phase_cost=cost_phase,amplitude_slope_N=h,prior_N=hull(c-span,c+span),
                conditional_N=conditional,multipliers_N=[n,m],
                sign="positive" if conditional[0]>0 else "negative" if conditional[1]<0 else "unresolved")


if __name__=="__main__":
    json.dump(interval(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
