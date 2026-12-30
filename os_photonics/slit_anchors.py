"""Sphere force with an independent absolute forward/backward field pair."""
from math import pi,fsum,isfinite,cos,radians
from .slit_polar import nodes,_moment
from .slit_response_matrix import _operator,_left
from .complex_gain import _real,_pair


def _inverse(B):
    # T_m - T_(m mod 2) vanishes at both poles. Fit its coordinates
    # after subtracting the line through the two measured poles.
    n = len(B[0])
    Z = [[r[m]-r[m%2] for m in range(2,n)] for r in B]
    fit = _left(Z,n-2)
    if fit is None:
        return None
    rest = [w+[-sum(u*(r[0]+s*r[1]) for u,r in zip(w,B))/2 for s in (1,-1)]
            for w in fit]
    D = []
    for j in (0,1):
        row = [0j]*len(B)+[.5,(-1)**j*.5]
        for w in rest[j::2]:
            row = [x-y for x,y in zip(row,w)]
        D.append(row)
    return D+rest


def _disk(d):
    if set(d)!={"center","radius"} or _real(d["radius"])<0:
        raise ValueError("expected absolute complex field disk")
    return complex(*_pair(d["center"])),d["radius"]


def infer(*,source,wavelength_nm,irradiance_W_m2,counter,half_deg,readings,order,
          response,amplitude_tail,margin_N,forward,backward,gain_radius=0.,
          residual_margin=0.,refinement="local",counter_radius=0.):
    """Point S1 poles in absolute units. Same measured drive, fixed centers, sphere symmetry."""
    if refinement not in ("uniform","modal","local"):
        raise ValueError("expected uniform, modal or local response propagation")
    nodes(order)
    nodes(len(readings)-1)
    angles = [r["angle_deg"] for r in readings]
    if (not isinstance(source,str) or not source.strip() or _real(wavelength_nm)<=0
            or _real(irradiance_W_m2)<=0 or _real(amplitude_tail)<0 or _real(margin_N)<0
            or _real(residual_margin)<0 or _real(counter_radius)<0 or not 0<=_real(gain_radius)<1
            or not 0<=_real(half_deg)<=min(_real(angles[0]),180-_real(angles[-1]))
            or any(_real(x)>=_real(y) for x,y in zip(angles,angles[1:]))
            or any(set(row)!={"angle_deg","S1","S2"} for row in readings)):
        raise ValueError("invalid scan, scale or error margin")
    pixels = set(response)=={"angles","S1","S2"}
    if pixels and angles!=response["angles"]:
        raise ValueError("expected matching calibrated centers")
    if len(angles)<order-1:
        return dict(status="unresolved",reason="insufficient angular samples")
    a,da = _disk(forward)
    b,db = _disk(backward)
    z = complex(*_pair(counter))
    scale = pi*(wavelength_nm/(2*pi))**2*irradiance_W_m2*1e-18/299792458
    ext = 4*(a-z.conjugate()*b).real
    cost = dict(observation=0.,gain=0.,tail=0.,quadratic=0.,inverse=0.,poles=4*(da+abs(z)*db))
    # The measured fields already contain the actual reverse beam.
    # Only extinction explicitly uses its incident complex ratio.
    if counter_radius:
        cost["beam"] = 4*counter_radius*(abs(b)+db)
    recoil = 0.
    report = {}
    modes = range(order+1)
    M = [[_moment(j,k) for k in modes] for j in modes]
    gain_slope = 0j
    for channel,s in (("S1",1),("S2",-1)):
        model = response[channel] if pixels else response
        B,info = _operator(angles,half_deg,0.,order,**model)
        D = _inverse(B)
        if D is None:
            return dict(status="unresolved",reason="singular residual fit")
        B.extend([[t**m for m in modes] for t in (1,-1)])
        norm = max(sum(map(abs,w[:-2])) for w in D)
        defect = max(sum(abs((i==j)-sum(x*y for x,y in zip(w,col)))
                         for j,col in enumerate(zip(*B))) for i,w in enumerate(D))
        contraction = defect+norm*fsum(info["mode_errors"])
        if not isfinite(contraction) or contraction>=1:
            return dict(status="unresolved",reason="uncertain angular inverse")
        data = [_disk(row[channel]) for row in readings]
        y = [v for v,r in data]+[a,s*b]
        c = [sum(u*v for u,v in zip(w,y)) for w in D]
        # y_true = y + common gain perturbation on visible samples
        # plus independent noise, omitted field and kernel uncertainty.
        noise = [(1+gain_radius)*r+info["mass_bound"]*amplitude_tail for v,r in data]
        e = noise+[da+amplitude_tail,db+amplitude_tail]
        def budget(w):
            return sum(abs(u)*v for u,v in zip(w,e))+gain_radius*abs(
                sum(u*v for u,v in zip(w[:-2],y)))
        cap = max(abs(v)+budget(w) for v,w in zip(c,D))/(1-contraction)
        variation = fsum(info["mode_errors"])*cap
        e = [r+variation for r in noise]+e[-2:]
        rem = defect*cap
        dc = [budget(w)+rem for w in D]
        steps = 0
        if refinement!="uniform":
            # Every iterate is an outer bound. Stop even without convergence.
            # The L1 error multiplies a single trigonometric polynomial
            # on each slit. Bound that polynomial by its midpoint plus
            # a derivative remainder, retaining a disk per coefficient.
            local = []
            if refinement=="local" and info["radius"] is not None:
                lip = radians(half_deg)*fsum(m*abs(v) for m,v in enumerate(c))
                local = [abs(sum(v*cos(radians(m*t)) for m,v in enumerate(c)))+lip
                         for t in angles]
            for steps in range(1,17):
                modes_bound = [min(cap,abs(v)+d) for v,d in zip(c,dc)]
                error = fsum(x*y for x,y in zip(modes_bound,info["mode_errors"]))
                if local:
                    spread = fsum(dc)
                    proposed = [r+min(error,info["radius"]*(v+spread))
                                for r,v in zip(noise,local)]
                else:
                    proposed = [r+error for r in noise]
                updated = [min(x,y) for x,y in zip(e,proposed)]+e[-2:]
                if updated==e:
                    break
                e = updated
                dc = [budget(w)+rem for w in D]
        # Project the data into the left nullspace. For finite defect
        # (I-BD) B c_true is bounded by the row mass times defect*cap.
        excess = []
        for i,row in enumerate(B):
            w = [(i==k)-sum(u*v for u,v in zip(row,col)) for k,col in enumerate(zip(*D))]
            excess.append(abs(sum(u*v for u,v in zip(w,y)))-budget(w)-sum(map(abs,row))*rem)
        if not all(map(isfinite,excess)):
            raise ArithmeticError("unresolved projection")
        report[channel] = dict(inverse_defect=defect,visible_norm=norm,contraction=contraction,
                               residual_excess=max(excess),steps=steps,
                               max_response_error=max(x-y for x,y in zip(e,noise)))
        if max(excess)>residual_margin:
            return dict(status="incompatible",channel=channel,reason="angular residual",
                        source=source,response=report)
        q = [sum(w*v.conjugate() for w,v in zip(row,c)) for row in M]
        recoil += sum(w*v for w,v in zip(q,c)).real
        slopes = [2*sum(w*v for w,v in zip(q,col)) for col in zip(*D)]
        gain_slope += sum(w*v for w,v in zip(slopes[:-2],y))
        cost["observation"] += fsum(abs(w)*r for w,r in zip(slopes,e))
        cost["inverse"] += 2*rem*sum(map(abs,q))
        cost["quadratic"] += fsum(dc[i]*abs(M[i][j])*dc[j] for i in modes for j in modes)
        cost["tail"] += amplitude_tail*(2*(sum(map(abs,c))+sum(dc))+amplitude_tail)
    cost["gain"] = gain_radius*abs(gain_slope)
    center = scale*(ext-recoil)
    radius = scale*fsum(cost.values())+margin_N
    lo,hi = center-radius,center+radius
    if not scale>0 or not isfinite(lo) or not isfinite(hi):
        raise ArithmeticError("unresolved force arithmetic")
    return dict(status="bounded",source=source,response=report,order=order,center_N=center,
                conditional_N=[lo,hi],cost_N=dict({k:v*scale for k,v in cost.items()},numerical=margin_N),
                sign="positive" if lo>0 else "negative" if hi<0 else "unresolved")
