"""Independent feasible optical extrema witnesses for processcover system bands."""
from fractions import Fraction as Q
import cmath
import json
import math
import sys

from . import solve as kernel
from .lot_receiver import _powers, _n


def _clip(vertices, a, b, c):
    """Clip a closed gain, dark polygon to a*g + b*d <= c."""
    result = []
    if vertices:
        x, y = vertices[-1]
        for u, v in vertices:
            s, t = a*x+b*y-c, a*u+b*v-c
            if (s > 0) != (t > 0):
                result.append((x+(u-x)*s/(s-t), y+(v-y)*s/(s-t)))
            if t <= 0:
                result.append((u, v))
            x, y = u, v
    return list(dict.fromkeys(result))


def _calibration(meter, readings):
    l, h = map(Q, meter["gain_counts"])
    a, b = map(Q, meter["dark_counts"])
    polygon = [(l,a),(h,a),(h,b),(l,b)]
    for row, power in [(r,r["power"]) for r in meter["references"]] + readings:
        v, e, p = Q(row["counts"]), Q(row["error_counts"]), Q(power)
        polygon = _clip(_clip(polygon, p, 1, v+e), -p, -1, e-v)
        if not polygon:
            return None
    gain, dark = polygon[0]
    return dict(gain_counts=str(gain), dark_counts=str(dark))


def _table(n):
    if isinstance(n, dict):
        if n.get("model"):
            raise ValueError("use constants or tabulated films")
        return [(w,complex(v,k)) for w,v,k in n["samples"]]
    index = complex(*n) if isinstance(n,list) else complex(n)
    return [(0,index),(sys.float_info.max,index)]


def _plate(stack, layers, ray, span):
    """Independent characteristic matrix, with one random round-trip phase."""
    w = ray["wavelength_nm"]
    x = _n(_table(stack.get("incident_n",1)),w).real*math.sin(math.radians(ray["angle_deg"]))

    def mode(n):
        q = cmath.sqrt(n*n-x*x)
        return q, q if ray["polarization"]=="s" else n*n/q

    def port(name):
        return mode(_n(_table(stack.get(name,1)),w))[1].real

    def propagate(films,e,h):
        fields = [(e,h)]
        for d,table in reversed(films):
            q,y = mode(_n(table,w))
            phase = 2*math.pi*d*q/w
            c,s = cmath.cos(phase), -1j*cmath.sin(phase)
            e,h = c*e+s*h/y, s*y*e+c*h
            fields.append((e,h))
        return fields[::-1]

    def flux(e,h):
        return (e*h.conjugate()).real

    y0 = port("incident_n")
    m = len(stack["layers"])
    if "substrate_thickness_nm" in stack:
        ye,ys = port("exit_n"),port("substrate_n")
        ns = _n(_table(stack["substrate_n"]),w).real
        q = mode(ns)[0].real
        d = stack["substrate_thickness_nm"]
        mu = ray.get("coherence",stack.get("coherence"))
        P = math.exp(-stack.get("alpha_power_m_inv",0)*d*1e-9*ns/q)
        phase = 4*math.pi*q*d/w if mu else 0
        rear = propagate(layers[m:],1,ye)
        e,h = rear[0]
        a,b = (e+h/ys)/2,(e-h/ys)/2*P*cmath.exp(1j*phase)
        # With unit outgoing E, front fields are proportional to A+B Z.
        # Incident E has the same form, so divide before averaging flux.
        A = propagate(layers[:m],a,ys*a)
        B = propagate(layers[:m],b,-ys*b)
    else:
        ye = port("substrate_n")
        A = propagate(layers,1,ye)
        B = [(0,0)]*len(A)
        mu,P = 0,1

    i0 = (A[0][0]+A[0][1]/y0)/2
    g = -(B[0][0]+B[0][1]/y0)/(2*i0)
    if "slit_nm" in ray:
        # Recover the prompt and delayed terms from the characteristic
        # numerator over i0 (1-g Z). Integrate each shifted pair by erf.
        waist = ray["waist_nm"]
        step = 2*d*x/q/waist
        lo,hi = (edge/waist for edge in ray["slit_nm"])

        def passed(paths,offset):
            if not abs(g)<1:
                raise ValueError("nondecaying slit returns")
            while abs(paths[-1]*g)/(1-abs(g))>1e-14:
                if len(paths)>=512:
                    raise ValueError("unresolved slit returns")
                paths.append(paths[-1]*g)
            def term(i,j):
                center = (offset+(i+j)/2)*step
                def edge(u):
                    return math.erf(math.sqrt(2)*(u-center))
                window = (edge(hi)-edge(lo))/2
                lag = abs(i-j)
                weight = window*mu**lag*math.exp(-.5*(lag*step)**2)
                return weight*(paths[i]*paths[j].conjugate()).real
            return math.fsum(term(i,j) for i in range(len(paths)) for j in range(len(paths)))

        prompt = (A[0][0]-A[0][1]/y0)/(2*i0)
        delayed = (B[0][0]-B[0][1]/y0)/(2*i0)+prompt*g
        return dict(R=passed([prompt,delayed],0),T=P*ye/y0*passed([1/i0],.5))
    D = abs(1-mu*g)**2
    variance = 0 if mu==1 else (1-mu**2)/((1-abs(g)**2)*D)
    moment = mu/(1-mu*g)
    if "waist_nm" in ray and x:
        # Correlate incident and returned characteristic fields at each lag.
        step = 2*d*x/q/ray["waist_nm"]
        moment = 0j
        term = mu
        for j in range(1,4097):
            v = j*step
            moment += term*math.exp(-.5*v*v)
            term *= g*mu
            if abs(g)<1 and abs(term)*math.exp(-.5*v*v)<1e-14*(1-abs(g)):
                break
        else:
            raise ValueError("unresolved Gaussian return sum")
        variance = (1+2*(g*moment).real)/(1-abs(g)**2)-abs(moment)**2
    weight = P*(abs(1+g*moment)**2+abs(g)**2*variance)/abs(i0)**2

    def front(i):
        mean = [(a+(b+a*g)*moment)/i0 for a,b in zip(A[i],B[i])]
        response = [(b+a*g)/i0 for a,b in zip(A[i],B[i])]
        return (flux(*mean)+variance*flux(*response))/y0

    R,T = 1-front(0),weight*ye/y0
    values = dict(R=R,T=T,A=1-R-T)
    if "substrate_thickness_nm" in stack:
        values["substrate_A"] = front(m)-weight*flux(*rear[0])/y0
    if span:
        l,h = span
        selected = front(l)-front(min(m,h)) if l<m else 0
        if h>m:
            selected += weight*(flux(*rear[max(0,l-m)])-flux(*rear[h-m]))/y0
        values["selected_A"] = selected
    return values


def _point(job, coords, roles):
    f, *delta = coords
    factors = {a["id"]:z for a,z in zip(job.get("error_axes",[]),delta[len(job["layer_radius_nm"]):])}
    devices = {}
    independent = iter(delta[len(job["layer_radius_nm"])+len(factors):])
    for device in job["stacks"]:
        stack = device["stack"]
        if "substrate_error" in device:
            e = device["substrate_error"]
            d = stack["substrate_thickness_nm"]+e["delta_nm"]*factors[e["axis"]]
            stack = dict(stack,substrate_thickness_nm=d)
        coatings = stack["layers"]+stack.get("back_layers",[])
        layers = [(layer["thickness_nm"]*f+(0 if axis is None else delta[axis]), _table(layer["n"]))
                  for axis, layer in zip(device["axes"],coatings)]
        if "layer_errors_nm" in device:
            layers = [(d+next(independent),table) for d,table in layers]
        for i, error in enumerate(device.get("index_errors", [])):
            if error is not None:
                shift = factors[error["axis"]]*complex(error.get("delta_n",0),error.get("delta_k",0))
                d, table = layers[i]
                layers[i] = d, [(w,n+shift) for w,n in table]
        devices[device["id"]] = stack, layers
    powers, readings = {}, {m["id"]:[] for m in job.get("instruments",[])}
    for row in job["rows"]:
        if row["role"] not in roles and row["role"] != "target":
            continue
        stack, layers = devices[row["device"]]
        def ray(r):
            if "coherence_error" in r:
                e = r["coherence_error"]
                mu = r.get("coherence",stack.get("coherence"))
                r = dict(r,coherence=mu+e["delta"]*factors[e["axis"]])
            if "substrate_thickness_nm" in stack or row["quantity"]=="selected_A":
                return _plate(stack,layers,r,row.get("layer_span"))[row["quantity"]]
            rt = _powers(stack, layers, r, r["polarization"])
            if row["quantity"] == "A":
                return 1-rt["R"]-rt["T"]
            if row["quantity"] not in rt:
                raise ValueError("receiver supports R, T or total A")
            return rt[row["quantity"]]
        samples = row["samples"]
        z = factors.get(row.get("response_axis"),0)
        weights = [r["weight"]*r.get("efficiency",1)*(1+z*r.get("relative_response",0)) for r in samples]
        norm = (math.fsum(r["weight"] for r in samples) if row.get("response_mode")=="absolute"
                else math.fsum(weights))
        value = math.fsum(ray(r)*a for r,a in zip(samples,weights))/norm
        if not math.isfinite(value):
            raise ValueError("nonfinite characteristic matrix result")
        powers[row["id"]] = value
        if row["role"] in roles:
            if "instrument" in row:
                readings[row["instrument"]].append((row,value))
            elif abs(value-row["value"]) > row["abs_error"]:
                return None
    meters = {m["id"]:_calibration(m,readings[m["id"]]) for m in job.get("instruments",[])}
    if None in meters.values():
        return None
    return dict(process=coords, fractions=powers, calibration=meters)


def solve(*, job, incident_W, conditioned=False):
    """Enclose minimum and maximum output watts for each target beam."""
    if job.get("task") != "processcover" or type(conditioned) is not bool:
        raise ValueError("supply a processcover job and boolean conditioned")
    result = kernel(job)["result"]
    targets = {r["id"]:i for i,r in enumerate(job["rows"]) if r["role"] == "target"}
    if targets.keys() != incident_W.keys() or any(type(v) not in (int,float) or not math.isfinite(v)
                                                or v <= 0 for v in incident_W.values()):
        raise ValueError("supply positive incident watts for every target")
    key = "conditioned" if conditioned else "initial"
    if key not in result:
        raise ValueError("conditioning requires verification rows")
    boxes = [b for b in result["boxes"] if not conditioned or b["verification"] != "excluded"]
    roles = {"fit","verify"} if conditioned else {"fit"}
    extrema = {name:[None,None] for name in targets}
    checked = feasible = 0
    discrepancy = 0.
    for box in boxes:
        for t in (0, None, 1):
            coords = [sum(span)/2 if t is None else span[t] for span in box["box"]]
            checked += 1
            point = _point(job,coords,roles)
            if point is None:
                continue
            feasible += 1
            for name, i in targets.items():
                value = point["fractions"][name]
                lo, hi = box["ranges"][i]
                discrepancy = max(discrepancy, lo-value, value-hi)
                for j, sign in enumerate((-1,1)):
                    prev = extrema[name][j]
                    if prev is None or sign*value > sign*prev["fractions"][name]:
                        extrema[name][j] = point
    bands = {}
    for name, i in targets.items():
        w = incident_W[name]
        low, high = extrema[name]
        outer = [min(b["ranges"][i][0] for b in boxes)*w,
                 max(b["ranges"][i][1] for b in boxes)*w] if boxes else None
        bands[name] = dict(incident_W=w, outer_W=outer, minimum_sample=low, maximum_sample=high,
                           sampled_W=[p["fractions"][name]*w for p in (low,high)] if feasible else None)
    return dict(source=result["source"], kind=result["kind"], conditioned=conditioned,
                **({"error_axes":result["error_axes"]} if "error_axes" in result else {}),
                process_summary=result[key], budget=result["budget"], bands=bands,
                points_checked=checked, feasible_samples=feasible, max_outside_fraction=discrepancy)


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
