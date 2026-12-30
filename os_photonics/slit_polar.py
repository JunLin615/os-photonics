"""Direct axial force from coherent, polar-angle averaged S1 and S2 disks."""
from math import cos, sin, radians, pi, isfinite, fsum
import json
import sys
from .complex_gain import _pair, _real


def nodes(order):
    """Polar slit centers in degrees, increasing from the forward direction."""
    if type(order) is not int or not 1<=order<=64:
        raise ValueError("expected angular order 1 through 64")
    return [(i+.5)*180/(order+1) for i in range(order+1)]


def lobatto(count,first_deg,last_deg):
    """Chebyshev extrema in the accessible cosine range, including both ends."""
    from math import acos,degrees
    if type(count) is not int or not 2<=count<=65 or not 0<=_real(first_deg)<_real(last_deg)<=180:
        raise ValueError("expected 2 to 65 centers inside an increasing polar range")
    a,b = cos(radians(first_deg)),cos(radians(last_deg))
    angles = [first_deg]
    for i in range(1,count-1):
        w = sin(pi*i/(2*(count-1)))**2
        angles.append(degrees(acos(max(-1.,min(1.,a+(b-a)*w)))))
    angles.append(last_deg)
    if any(t>=u for t,u in zip(angles,angles[1:])):
        raise ArithmeticError("unresolved polar spacing")
    return angles


def _moment(j,k):
    # Integral mu T_j(mu) T_k(mu) dmu on [-1,1].
    def integral(m):
        return 0. if m%2 else 2/(1-m*m)
    return sum(integral(j+s*k+t) for s in (-1,1) for t in (-1,1))/4


def _gain_range(extinction,recoil,radius,power,phase_window=None):
    """Signed shift extrema on a unit-centered disk intersected with an annulus."""
    from math import sqrt,remainder
    from cmath import phase,exp
    slope = extinction-2*recoil
    if power is None and phase_window is None:
        def support(sign):
            bend = sign*recoil
            r = min(radius,abs(slope)/(2*bend)) if bend>0 else radius
            return r*(abs(slope)-bend*r)
        return [-support(-1),support(1)]
    if phase_window is not None:
        angle,half = phase_window
        if not -pi<=_real(angle)<=pi or not 0<=_real(half)<=pi:
            raise ValueError("expected phase center and half width in radians")
    a,b = (0.,4.) if power is None else power
    if not 0<=_real(a)<=_real(b):
        raise ValueError("expected nonnegative gain power bounds")
    lo,hi = max(1-radius,sqrt(a)),min(1+radius,sqrt(b))
    if lo>hi:
        return None
    # Enumerate a possible interior stationary point, the three boundary
    # circles' stationary points, and ends of the feasible arcs.
    values = []
    def add(d):
        if phase_window is not None and abs(remainder(phase(1+d)-angle,2*pi))>half+1e-14:
            return
        if abs(d)<=radius+1e-14 and lo-1e-14<=abs(1+d)<=hi+1e-14:
            values.append((d*slope).real-recoil*abs(d)**2)
    if recoil:
        add(slope.conjugate()/(2*recoil))
    if abs(slope):
        for s in (-1,1):
            add(s*radius*slope.conjugate()/abs(slope))
    for rho in (lo,hi):
        add(rho-1)
        if abs(extinction):
            for s in (-1,1):
                add(s*rho*extinction.conjugate()/abs(extinction)-1)
        x = ((rho-1)*(rho+1)-radius**2)/2
        if abs(x)<=radius+1e-14:
            y = sqrt(max(0.,(radius-x)*(radius+x)))
            add(complex(x,y))
            add(complex(x,-y))
    if phase_window is not None:
        # On the two boundary rays, check both ends of the feasible
        # radial segment and the stationary point of its quadratic.
        for t in (angle-half,angle+half):
            u = exp(1j*t)
            discriminant = (radius-u.imag)*(radius+u.imag)
            if discriminant< -1e-14:
                continue
            width = sqrt(max(0.,discriminant))
            add(max(lo,u.real-width)*u-1)
            add(min(hi,u.real+width)*u-1)
            if recoil:
                add(((u*extinction).real/(2*recoil))*u-1)
    return [min(values),max(values)] if values else None


def infer(**case):
    """Condition on a uniform cosine-series tail and absolute complex calibration."""
    return _infer(None,**case)


def retune(*,target,**case):
    """Predict force at one exact new reverse ratio from an existing scan."""
    return _infer(None,target=target,**case)


def _infer(shared, /, *,source,wavelength_nm,irradiance_W_m2,counter,half_deg,readings,
          amplitude_tail,margin_N,gain_radius=0.,counter_radius=0.,target=None,response=None,gain_power=None,gain_phase=None,common_detector=False,
          pointing_deg=0.,differential_deg=0.,center_deg=0.,order=None):
    """Condition on a uniform cosine-series tail and absolute complex calibration."""
    if not isinstance(source,str) or not source.strip():
        raise ValueError("require data provenance")
    angles = nodes(len(readings)-1)
    if order is not None:
        nodes(order)
        angles = [row["angle_deg"] for row in readings]
        if any(_real(a)>=_real(b) for a,b in zip(angles,angles[1:])):
            raise ValueError("expected strictly increasing polar centers")
        if len(angles)<=order:
            return dict(status="unresolved",reason="insufficient angular samples")
    if (not 0<=_real(half_deg)<=_real(angles[0]) or _real(amplitude_tail)<0 or _real(margin_N)<0
            or _real(wavelength_nm)<=0 or _real(irradiance_W_m2)<=0):
        raise ValueError("invalid slit width, scales or budgets")
    motion = _real(pointing_deg)+_real(differential_deg)
    if min(pointing_deg,differential_deg)<0 or motion+abs(_real(center_deg))+_real(half_deg)>_real(angles[0]):
        raise ValueError("expected nonnegative shifts inside the angular domain")
    if order is not None and motion+abs(_real(center_deg))+_real(half_deg)>180-_real(angles[-1]):
        raise ValueError("slit exceeds backward polar boundary")
    if (motion or center_deg or order is not None) and response is None:
        response = dict(edges=[-1,1],weights=[[[1,0]] for _ in angles],radius=0.)
    if not 0<=_real(gain_radius)<1 or _real(counter_radius)<0:
        raise ValueError("expected gain disk below one and nonnegative counter radius")
    z = complex(*_pair(counter))
    growth = 1+gain_radius
    for row,t in zip(readings,angles):
        if set(row)!={"angle_deg","S1","S2"} or _real(row["angle_deg"])!=_real(t):
            raise ValueError("use the ordered polar centers returned by nodes")
    pixels = response is not None and set(response)=={"angles","S1","S2"}
    if pixels and (common_detector or angles!=response["angles"]):
        raise ValueError("pixel calibration requires matching centers and separate detectors")
    angles = [t+center_deg for t in angles]
    samples = range(len(angles))
    modes = samples if order is None else range(order+1)
    def weight(m,t):
        h = radians(m*half_deg)
        return ((2 if m else 1)/len(angles))*cos(radians(m*t))*(h/sin(h) if h else 1.)
    report = None
    if response is None:
        D = [[weight(m,t) for t in angles] for m in modes]
        calibration = None
    else:
        from .slit_response_matrix import inverse
        solutions = {}
        for key in (("S1","S2") if pixels else ("both",)):
            model = response[key] if pixels else response
            solution = inverse(angles,half_deg,float(motion),order,**model)
            if solution is None:
                return dict(status="unresolved",reason="uncertain angular response inverse")
            solutions[key] = solution
        report = {k:v[1] for k,v in solutions.items()} if pixels else solutions["both"][1]
    if common_detector:
        if (not response or response.get("edges") is None or response.get("energy_upper") is None or
                any(row!=response["weights"][0] for row in response["weights"])):
            raise ValueError("common detector requires shared calibrated bin disks and energy")
    detector_terms = []
    detector_cost = 0.
    M = [[_moment(j,k) for k in modes] for j in modes]
    scale = pi*(wavelength_nm/(2*pi))**2*irradiance_W_m2*1e-18/299792458
    extinction = 0j
    recoil = linear = quadratic = cross = beam = inverse_error = 0.
    measured = z
    output_tail = amplitude_tail
    ratio_derivative = 0j
    ratio_remainder = 0.
    if target is not None:
        z = complex(*_pair(target))
        if min(abs(1+measured),abs(1-measured))<=counter_radius:
            return dict(status="unresolved",reason="source may suppress a parity sector")
        # The omitted series transforms as a sum of the original tail and
        # its mirror. Bound both even and odd sectors by the source tail.
        output_tail *= sum(abs(1+s*z)/(abs(1+s*measured)-counter_radius) for s in (-1,1))
    tail = 4*(1+abs(z))*output_tail
    combined = None
    for channel in ("S1","S2"):
        if response is not None:
            D,calibration = solutions[channel if pixels else "both"]
        data = [r[channel] for r in readings]
        if any(set(d)!={"center","radius"} or _real(d["radius"])<0 for d in data):
            raise ValueError("expected complex field disks")
        y = [complex(*_pair(d["center"])) for d in data]
        # The actual observations also include the omitted angular tail.
        omitted = amplitude_tail
        remainder = 0.
        if calibration is not None:
            # c_true = D (g*y + g*noise - tail - Delta B c_true) + (I-D B)c_true.
            # The infinity norm of Delta B is at most n times the L1 kernel error.
            omitted *= calibration["mass_bound"]
            coefficients = [sum(w*v for w,v in zip(row,y)) for row in D]
            nominal = list(map(abs,coefficients))
            central = max(nominal)
            noise = growth*max(d["radius"] for d in data)+omitted
            cap = (growth*central+calibration["inverse_norm"]*noise)/(1-calibration["contraction"])
            if calibration["radius"] is None:
                error = calibration["inverse_norm"]*noise+calibration["contraction"]*cap
                variation = fsum(r*min(cap,growth*v+error) for r,v in zip(calibration["mode_errors"],nominal))
                omitted += variation
            else:
                # The mode errors include both L1 response and pointing.
                omitted += fsum(calibration["mode_errors"])*cap
            remainder = calibration["inverse_defect"]*cap
        e = [growth*d["radius"]+omitted for d in data]
        parity = [(1 if channel=="S1" else -1)*(-1)**m for m in modes]
        factors = [(1+s*z)/(1+s*measured) if target is not None else 1. for s in parity]
        transform = [[a*w for w in row] for a,row in zip(factors,D)]
        c = [sum(w*v for w,v in zip(row,y)) for row in transform]
        dc = [fsum(abs(w)*r for w,r in zip(row,e))+abs(a)*remainder
              for a,row in zip(factors,transform)]
        p = [4*(1-(-1)**m*z.conjugate()) if channel=="S1" else 0j for m in modes]
        q = [sum(w*v.conjugate() for w,v in zip(row,c)) for row in M]
        inverse_error += remainder*fsum(abs(a*(u-2*v)) for a,u,v in zip(factors,p,q))
        extinction += sum(w*v for w,v in zip(p,c))
        if target is not None:
            for j,s in enumerate(parity):
                # True target mode is (g*c + noise)/(1 + u), u=s*dz/(1+s*measured).
                # Keep -g*c*u coherent across both polarizations.
                h = s/(1+s*measured)
                r = abs(h)*counter_radius
                if r>=1:
                    return dict(status="unresolved",reason="unstable parity denominator")
                ratio_derivative -= (p[j]-2*q[j])*c[j]*h
                ratio_remainder += abs(p[j]-2*q[j])*r*(growth*abs(c[j])*r+dc[j])/(1-r)
                dc[j] = (dc[j]+r*growth*abs(c[j]))/(1-r)
        elif channel=="S1":
            back = sum((-1)**m*c[m] for m in modes)
            beam = 4*counter_radius*(growth*abs(back)+sum(dc)+amplitude_tail)
        recoil += sum(w*v for w,v in zip(q,c)).real
        # Preserve signed extinction/recoil cancellation for each observation.
        slopes = [sum((p[j]-2*q[j])*transform[j][i] for j in modes) for i in samples]
        if common_detector:
            detector_terms.append((slopes,coefficients,error))
            detector_cost += variation*sum(map(abs,slopes))
            omitted = amplitude_tail*calibration["mass_bound"]
        linear += fsum((growth*data[i]["radius"]+omitted)*abs(slopes[i]) for i in samples)
        if shared is not None:
            for i,w in enumerate(slopes):
                step = shared[channel][i].scale(w)
                step.rem += abs(w)*omitted
                combined = step if combined is None else combined+step
        if target is None and calibration is None:
            cross += 2*gain_radius*fsum(e[i]*abs(sum(q[j]*D[j][i] for j in modes)) for i in modes)
        else:
            cross += 2*gain_radius*fsum(abs(v)*r for v,r in zip(q,dc))
        quadratic += fsum(dc[i]*abs(M[i][j])*dc[j] for i in modes for j in modes)
        # Integral |mu| dmu = 1. Charge the omitted field again at output.
        tail += output_tail*(2*(growth*sum(map(abs,c))+sum(dc))+output_tail)
    if combined is not None:
        # Shared term is a perturbation of the input field in detector
        # units. Growth also bounds its product with the common gain.
        linear = min(linear,growth*combined.radius())
    if common_detector:
        from .slit_response_matrix import common_cost
        joint = common_cost(response,angles,half_deg,detector_terms,growth,calibration,
                            pointing_deg,differential_deg)
        detector_cost = min(joint,detector_cost)
    if target is not None:
        beam = growth*abs(ratio_derivative)*counter_radius+ratio_remainder
    cost = dict(linear=scale*linear,quadratic=scale*quadratic,tail=scale*tail,numerical=margin_N)
    if common_detector:
        cost["detector"] = scale*detector_cost
    if calibration is not None:
        cost["inverse"] = scale*inverse_error
    if gain_radius:
        cost["gain_cross"] = scale*cross
    if counter_radius:
        cost["beam"] = scale*beam
    ext = extinction.real
    center = scale*(ext-recoil)
    radius = fsum(cost.values())
    # Extremize Re[d*(extinction-2*recoil)] - |d|² recoil on the disk.
    shifts = _gain_range(extinction,recoil,gain_radius,gain_power,gain_phase)
    if shifts is None:
        return dict(status="incompatible",reason="inconsistent gain calibration")
    gain = [scale*v for v in shifts]
    lo,hi = center-radius+gain[0],center+radius+gain[1]
    if not isfinite(lo) or not isfinite(hi) or scale<=0:
        raise ArithmeticError("unresolved force arithmetic")
    return dict(status="bounded",source=source,target=target,response=report,order=len(modes)-1,extinction_N=scale*ext,recoil_N=scale*recoil,
                center_N=center,cost_N=cost,gain_shift_N=gain,conditional_N=[lo,hi],
                sign="positive" if lo>0 else "negative" if hi<0 else "unresolved")


if __name__=="__main__":
    json.dump(infer(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
