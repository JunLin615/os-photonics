"""Directional lower bound on the largest complex residual of a uniform sphere."""
import json
import sys
from math import cos, radians, pi, isfinite
from functools import lru_cache
from . import solve
from .slit_kernel import harmonic
from .complex_gain import _real, _pair


@lru_cache(maxsize=16)
def _basis(order):
    """Cosine coefficients of normalized pi_l and tau_l by interpolation."""
    theta = [pi*(i+.5)/(order+1) for i in range(order+1)]
    p, prev = [1.] * len(theta), [0.] * len(theta)
    out = []
    for l in range(1,order+1):
        tau = [l*cos(t)*x-(l+1)*y for t,x,y in zip(theta,p,prev)]
        norm = (2*l+1)/(l*(l+1)*len(theta))
        out.append([[norm*(1 if m==0 else 2)*sum(x*cos(m*t) for x,t in zip(values,theta))
                     for m in range(l+1)] for values in (p,tau)])
        prev,p = p,[((2*l+1)*cos(t)*x-(l+1)*y)/l for t,x,y in zip(theta,p,prev)]
    return out


def _field(report, counter, angle, component, half, offset, gain, slope=0., first=False, phase_rad=0.):
    center = radius = index = pointing = 0j
    rem = report["amplitude_tail"]*(1+abs(counter))
    for row, basis in zip(report["terms"],_basis(len(report["terms"]))):
        for j,key in enumerate(("a","b")):
            f = row[key]
            c,r,n = (complex(*f[k]) for k in ("center","radius","index"))
            phase = 1+(-1)**(row["l"]+1+j)*counter
            w = dw = second = 0.
            for m,v in enumerate(basis[j^component]):
                h = radians(m*half)
                t,d = radians(m*angle),radians(m*offset)
                basis_value,derivative,cap = harmonic(h,t,slope,first,phase_rad)
                w += v*basis_value
                dw += v*derivative*d
                second += abs(v)*cap*d*d/2
            center += phase*w*c
            radius += phase*w*r
            index += phase*w*n
            pointing += phase*dw*c
            rem += abs(phase)*(abs(w)*f["error"]+second*abs(c)
                               +(abs(dw)+second)*(abs(r)+abs(n)+f["error"]))
    rem += gain*(abs(radius)+abs(index)+abs(pointing)+rem)
    return center,radius,index,pointing,gain*center,rem


def _peak(report,z,j):
    # Absolute cap before receiver gain or phase, uniform over all angles.
    peak = report["amplitude_tail"]*(1+abs(z))
    for row,basis in zip(report["terms"],_basis(len(report["terms"]))):
        for k,key in enumerate(("a","b")):
            f = row[key]
            cap = sum(abs(complex(*f[u])) for u in ("center","radius","index"))+f["error"]
            peak += abs(1+(-1)**(row["l"]+1+k)*z)*cap*sum(map(abs,basis[k^j]))
    return peak


def _coefficients(wavelength_nm,radius_nm,n,max_order,radius_error_nm,index_radius):
    case = dict(task="mie",wavelength_nm=wavelength_nm,radius_nm=radius_nm,n=n,
                max_order=max_order,counter=dict(amplitude=[0,1]),force_irradiance_W_m2=1,
                coefficient_range=dict(radius_error_nm=radius_error_nm,index_radius=index_radius))
    return solve(case)["result"]["standing"]["coefficient_range"]


def transport(*, wavelength_nm, radius_nm, n, max_order, radius_error_nm, index_radius,
              slit_half_deg, offset_limit_deg, design):
    """Project prior weights away from first-order index and pointing variation."""
    if not design or _real(slit_half_deg)<0 or _real(offset_limit_deg)<0:
        raise ValueError("expected nonempty design and nonnegative slit and offset")
    report = _coefficients(wavelength_nm,radius_nm,n,max_order,radius_error_nm,index_radius)
    if report["status"] != "bounded":
        return dict(status="unresolved",reason="coefficient_range")
    index = []
    pointing = {}
    seed = []
    for i,row in enumerate(design):
        if set(row) != {"group","counter","angle_deg","channel","weight"}:
            raise ValueError("use design rows without observations")
        t,group = row["angle_deg"],row["group"]
        edge = _real(slit_half_deg)+_real(offset_limit_deg)
        if not edge <= _real(t) <= 180-edge or row["channel"] not in ("S1","S2"):
            raise ValueError("invalid angle or component")
        if not isinstance(group,str) or not group.strip():
            raise ValueError("expected named groups")
        z = complex(*_pair(row["counter"]))
        _,_,d,a,_,_ = _field(report,z,t,int(row["channel"]=="S2"),slit_half_deg,offset_limit_deg,0)
        index.append(d.conjugate())
        # Real dot product of complex vectors uses conjugation on the normal.
        pointing.setdefault(group,[0j]*len(design))[i] = a.conjugate()
        seed.append(complex(*_pair(row["weight"])))

    def dot(x,y):
        return sum((a.conjugate()*b).real for a,b in zip(x,y))

    basis = []
    def remove(v):
        for _ in range(2):
            for unit in basis:
                factor = dot(v,unit)
                v = [x-factor*y for x,y in zip(v,unit)]
        return v

    for normal in (*pointing.values(),index,[1j*x for x in index]):
        v = remove(normal)
        length = dot(v,v)**.5
        if length > 1e-12*dot(normal,normal)**.5:
            basis.append([x/length for x in v])
    v = remove(seed)
    if not dot(v,v) > 1e-24*dot(seed,seed):
        return dict(status="unresolved",reason="vanishing_projection")
    return dict(status="computed",rank=len(basis),weights=[[x.real,x.imag] for x in v])


def _links(groups, supplied):
    if supplied is None:
        return {g:g for g in groups}
    if (not isinstance(supplied,dict) or set(supplied)!=set(groups)
            or any(not isinstance(g,str) or not g.strip() for g in supplied.values())):
        raise ValueError("link every group to a nonempty parameter name")
    return supplied


def bound(*, source, wavelength_nm, radius_nm, radius_error_nm, n, index_radius,
          max_order, slit_half_deg, offset_limit_deg, gain_error, readings, margin, error,
          observation_error=0, differential_gain=0, differential_offset_deg=0,
          gain_links=None, offset_links=None, correlated=False,
          slit_slope=0, slope_error=0, shared_slope=True, slit_phase_rad=0, phase_error_rad=0):
    """One wavelength. Each group shares a gain disk and pointing interval."""
    if not isinstance(source,str) or not source.strip() or not readings:
        raise ValueError("expected a source and weighted readings")
    for v in (slit_half_deg,offset_limit_deg,gain_error,margin,error,
              observation_error,differential_gain,differential_offset_deg):
        if _real(v)<0:
            raise ValueError("negative width, prior or error")
    if (_real(slope_error)<0 or abs(_real(slit_slope))+_real(slope_error)>1
            or type(shared_slope) is not bool):
        raise ValueError("expected nonnegative slit weights throughout uncertainty")
    if (_real(phase_error_rad)<0 or abs(_real(slit_phase_rad))+_real(phase_error_rad)>pi
            or ((slit_phase_rad or phase_error_rad) and not slit_half_deg)):
        raise ValueError("phase requires positive half width and at most pi radians")
    motion = _real(offset_limit_deg)+_real(differential_offset_deg)
    fraction = float(_real(differential_offset_deg)/motion) if motion else 0.
    clearance = _real(slit_half_deg)+motion
    rows = []
    norm = 0.
    for row in readings:
        if set(row) != {"group","counter","angle_deg","channel","observed","weight"}:
            raise ValueError("unexpected reading format")
        t = row["angle_deg"]
        if not clearance <= _real(t) <= 180-clearance:
            raise ValueError("shifted slit leaves polar range")
        group = row["group"]
        if not isinstance(group,str) or not group.strip() or row["channel"] not in ("S1","S2"):
            raise ValueError("expected group and S1 or S2")
        z,y,w = (complex(*_pair(row[k])) for k in ("counter","observed","weight"))
        norm += abs(w)
        rows.append((group,z,t,int(row["channel"]=="S2"),y,w))
    names = {row[0] for row in rows}
    gain_links = _links(names,gain_links)
    offset_links = _links(names,offset_links)
    if not isfinite(norm) or not norm:
        raise ValueError("expected finite nonzero weight norm")
    report = _coefficients(wavelength_nm,radius_nm,n,max_order,radius_error_nm,index_radius)
    if report["status"] != "bounded":
        return dict(source=source,status="unresolved",reason="coefficient_range")
    signal = radius = rem = drift = scale = tilt = tilt_width = 0.
    phase_linear = phase_rem = 0.
    index = 0j
    angles,gains = {},{}
    for group,z,t,j,y,w in rows:
        w /= norm
        c,r,d,a,g,e = _field(report,z,t,j,slit_half_deg,float(motion),gain_error,slit_slope,phase_rad=slit_phase_rad)
        if slope_error or phase_error_rad:
            extra = _field(report,z,t,j,slit_half_deg,float(motion),gain_error,first=True,phase_rad=slit_phase_rad)
            term = (w*extra[0]).real
            tilt += term if shared_slope else abs(term)
            tilt_width += abs(w)*sum(abs(x) for x in extra[1:])
            scale += abs(w)*differential_gain*slope_error*sum(abs(x) for x in extra)
        if phase_error_rad:
            second = _field(report,z,t,j,slit_half_deg,float(motion),gain_error,
                            first=2,phase_rad=slit_phase_rad)
            derivative = 1j*(extra[0]+slit_slope*second[0])
            phase_linear += (w*derivative).real
            variation = sum(map(abs,extra[1:]))+abs(slit_slope)*sum(map(abs,second[1:]))
            peak = _peak(report,z,j)*(1+gain_error)
            # ∫ x²(1+beta*x) dx/2 = 1/3, even at the perturbed slope.
            phase_rem += abs(w)*(variation+slope_error*sum(map(abs,second))
                                 +phase_error_rad*peak/6+differential_gain*peak/2)
        # Expand about the full angular interval, then partition the
        # derivative into shared and component-specific real shifts.
        drift += abs((w*a).real)*fraction
        cap = abs(c)+abs(r)+abs(d)+abs(a)+abs(g)+e
        scale += abs(w)*differential_gain*cap
        signal += (w*(y-c)).real
        radius += (w*r).real
        index += w*d
        p,h = offset_links[group],gain_links[group]
        angles[p] = angles.get(p,0.)+(w*a).real*(1-fraction)
        gains[h] = gains.get(h,0j)+w*g
        rem += abs(w)*e
    cost = dict(radius=abs(radius),index=abs(index),offset=sum(map(abs,angles.values())),
                gain=sum(map(abs,gains.values())),remainder=rem,
                observation=observation_error,differential_gain=scale,differential_offset=drift)
    if slope_error:
        cost["slope"] = slope_error*(abs(tilt)+tilt_width)
    if phase_error_rad:
        cost["phase"] = phase_error_rad*(abs(phase_linear)+phase_rem)
    if type(correlated) is not bool:
        raise ValueError("correlated must be boolean")
    if correlated:
        from .slit_remainder import correlated_cost
        directional = correlated_cost(report,rows,norm,slit_half_deg,float(motion),fraction,
                                      gain_error,gain_links,offset_links,slit_slope,slit_phase_rad)
        cost["remainder"] = min(rem,directional)
    floor = signal-sum(cost.values())-margin
    if not isfinite(floor):
        raise ArithmeticError("nonfinite projection")
    return dict(source=source,projection=signal,cost=cost,signed_lower=floor,lower=max(0.,floor),
                status="excluded" if floor>error else "unresolved")


if __name__ == "__main__":
    request = json.load(sys.stdin)
    fn = transport if "design" in request else bound
    json.dump(fn(**request),sys.stdout,allow_nan=False)
