"""Rigid coherent beam on a finite transparent substrate with a linear coating map."""
from cmath import exp as phase
from math import cos, erf, exp, isfinite, pi, radians, sin, sqrt

from . import solve


def _absorbing_ports(requests,run):
    # Reconstruct layer heat forms from the integrated fields for four
    # unit-flux excitations. Off-diagonal terms retain relative phase.
    probes = (((1,0),(0,0)),((0,0),(1,0)),((1,0),(1,0)),((1,0),(0,1)))
    for start in range(0,len(requests),32):
        batch = [dict(q,task="filmports",incident=p)
                 for q in requests[start:start+32] for p in probes]
        rows = iter(run(batch))
        for _ in range(len(batch)//4):
            cases = [next(rows)["result"] for p in probes]
            if max(abs(v["balance_error_W_m"]) for v in cases)>1e-8:
                raise ValueError("unresolved local heat balance")
            S = cases[0]["S"]
            losses = [(a,b,complex(u-a-b,a+b-v)/2)
                      for a,b,u,v in zip(*(f["layer_W_m"] for f in cases))]
            yield complex(*S[0][0]),complex(*S[1][0]),complex(*S[1][1]),losses


def _heating(terms,pair,inward):
    x,y = pair
    u,v = inward
    for a,b,c in terms:
        def form(g,h,i,j):
            return (a*g.conjugate()*i+b*h.conjugate()*j+
                    c*g.conjugate()*j+c.conjugate()*h.conjugate()*i)
        yield form(x,u,x,u).real,form(y,v,y,v).real,form(x,u,y,v)


def _extrema(a,z,beta,radius):
    # Level lines tangent to the coherence disk.
    h = z-a*beta
    k = 1-(radius*beta)**2
    center = a-radius**2*beta*h.real/k
    span = radius*sqrt(h.real**2+k*h.imag**2)/k
    return [center-span,center+span]


def _paired_response(chains,values,incident,rear,hop,weight,gamma,radius,overlap):
    # Each port stores the incoherent contribution and a complex coefficient.
    # Gamma multiplies conjugate(left)*right in the integrated intensity.
    blend = 2*sqrt(weight*(1-weight))
    ports = {name:[0.,0j] for name in ("R","T","side","intercepted")}

    layers,locations = [],[]
    def accumulate(name,dx,x,y):
        ports[name][0] += dx*((1-weight)*abs(x)**2+weight*abs(y)**2)
        ports[name][1] += dx*blend*x.conjugate()*y

    for dx,points in chains:
        inward = (0j,0j)
        for position,back_hit in points:
            r,t,reverse,losses = next(values)
            pair = incident(position)
            local = []
            for i,(left,right,cross) in enumerate(_heating(losses,pair,inward)):
                if i==len(layers):
                    layers.append([0.,0j])
                a,z = dx*((1-weight)*left+weight*right),dx*blend*cross
                layers[i][0] += a
                layers[i][1] += z
                local.append((a,z))
            if local:
                locations.append((position,local))
            accumulate("intercepted",dx,*pair)
            accumulate("R",dx,*(r*g+t*z for g,z in zip(pair,inward)))
            inward = tuple(t*g+reverse*z for g,z in zip(pair,inward))
            if not back_hit:
                break
            accumulate("T",dx*(1-rear**2),*inward)
            inward = tuple(z*rear*hop**2 for z in inward)
        accumulate("side",dx,*inward)

    beta = blend*overlap
    denominator = 1+beta*gamma.real
    if min(denominator,1-beta*radius)<1e-8:
        raise ValueError("possible cancellation of incident field")
    def summarize(a,z):
        return dict(value=(a+(gamma*z).real)/denominator,
                    range=_extrema(a,z,beta,radius),diagonal=a,cross=[z.real,z.imag])
    if layers:
        ports["A"] = [sum(v[k] for v in layers) for k in (0,1)]
    samples = [dict(x_nm=x,diagonal=sum(t[0] for t in terms),
                    cross=[sum(t[1].real for t in terms),sum(t[1].imag for t in terms)],
                    layer_fractions=[(a+(gamma*z).real)/denominator for a,z in terms])
               for x,terms in sorted(locations)]
    return ({name:summarize(*v) for name,v in ports.items()},beta,
            [summarize(*v) for v in layers],samples)


def project_heat(result, *, weights, source, monitor=None):
    """Optimize a linear response to cell absorption with one common coherence."""
    forms = result["spatial"]["cell_forms"]
    if (not isinstance(source,str) or not source.strip() or len(weights)!=len(forms)
            or any(type(v) not in (int,float) or not isfinite(v) for v in weights)):
        raise ValueError("specify sourced finite response per cell")
    beta = result.get("beta",0.)
    radius = result.get("partner",{}).get("radius",0.)
    a = sum(w*r["diagonal"] for w,r in zip(weights,forms))
    z = sum(w*complex(*r["cross"]) for w,r in zip(weights,forms))
    def evaluate(gamma):
        if abs(gamma)>radius:
            gamma *= (radius/abs(gamma))*(1-1e-15)
        cells = [(r["diagonal"]+(gamma*complex(*r["cross"])).real)/(1+beta*gamma.real)
                 for r in forms]
        value = sum(w*f for w,f in zip(weights,cells))
        return dict(value=value,gamma=[gamma.real,gamma.imag],cell_fractions=cells)

    def endpoint(sign):
        v = _extrema(a,z,beta,radius)[int(sign>0)]
        normal = z-v*beta
        gamma = sign*radius*normal.conjugate()/abs(normal) if normal else 0j
        row = evaluate(gamma)
        if abs(row["value"]-v)>1e-9*max(1.,abs(v)):
            raise ValueError("unresolved coherence endpoint")
        return row

    low,high = endpoint(-1),endpoint(1)
    result_info = dict(source=source,weights=weights,minimum=low,maximum=high,
                       range=[low["value"],high["value"]])
    if monitor is None:
        return result_info
    meters = monitor if isinstance(monitor,list) else [monitor]
    if ("partner" not in result or not 1<=len(meters)<=2 or any(
            not isinstance(m,dict) or m.get("port") not in ("T","R") or
            not isinstance(m.get("source"),str) or not m["source"].strip() for m in meters)
            or len({m["port"] for m in meters})!=len(meters)):
        raise ValueError("specify one or both paired-beam port monitors")
    info = dict(monitor=monitor,status="unresolved")
    result_info["conditioned"] = info
    pad = 1e-11
    candidates = [0j,complex(*low["gamma"]),complex(*high["gamma"])]
    chords = []
    for meter in meters:
        lower,upper = meter["range"]
        if (not all(type(v) in (int,float) and isfinite(v) for v in (lower,upper))
                or not 0<=lower<=upper<=1):
            raise ValueError("expected ordered power fractions")
        if meter.get("simultaneous") is not True or meter.get("saturated") is not False:
            return result_info
    for meter in meters:
        lower,upper = meter["range"]
        observed = result["ports"][meter["port"]]
        if observed["range"][1]<lower-pad or observed["range"][0]>upper+pad:
            info.update(status="incompatible")
            return result_info
        p,q = observed["diagonal"],complex(*observed["cross"])
        edges = []
        for v in (lower,upper):
            # Level v is the line Re(gamma*(q-v*beta))=v-p.
            normal = (q-v*beta).conjugate()
            length = abs(normal)
            if not length:
                continue
            distance = (v-p)/length
            if abs(distance)>radius+1e-13:
                continue
            unit = normal/length
            edges.append((unit,distance))
            half = sqrt(max(0.,radius**2-distance**2))
            candidates.extend(unit*complex(distance,sign*half) for sign in (-1,1))
        chords.append(edges)

    # A clipped chord may now end on the second monitor before it
    # reaches the circle. Retain interior corners as well.
    if len(chords)==2:
        for n1,d1 in chords[0]:
            for n2,d2 in chords[1]:
                product = n1.conjugate()*n2
                if abs(product.imag)<1e-10:
                    if abs(d2-product.real*d1)<1e-9:
                        return result_info
                    continue
                y = (d2-product.real*d1)/product.imag
                point = n1*complex(d1,y)
                if abs(point)<=radius+1e-13:
                    candidates.append(point)
    accepted = []
    for gamma in candidates:
        row = evaluate(gamma)
        gamma = complex(*row["gamma"])
        readings = {}
        for meter in meters:
            port = meter["port"]
            observed = result["ports"][port]
            power = (observed["diagonal"]+(gamma*complex(*observed["cross"])).real)/(1+beta*gamma.real)
            lower,upper = meter["range"]
            if not lower-pad<=power<=upper+pad:
                break
            readings[port] = power
        else:
            row["monitor_fractions"] = readings
            if len(meters)==1:
                row["monitor_fraction"] = power
            accepted.append(row)
    if accepted:
        accepted.sort(key=lambda r:r["value"])
        info.update(status="bounded",minimum=accepted[0],maximum=accepted[-1],
                    range=[accepted[0]["value"],accepted[-1]["value"]])
    return result_info


def propagate(*, source, layers, substrate_n, thickness_nm, wavelength_nm,
              angle_deg, polarization, edge_nm, center_nm, waist_nm,
              slope_per_mm=0., panels=2, partner=None, layer_absorption=False, heat_cells=None, run=solve):
    """Fractions of an uncut one-dimensional Gaussian in air, positive x travel."""
    a,b = edge_nm
    n,d,w = substrate_n,thickness_nm,waist_nm
    if (not isinstance(source,str) or not source.strip() or
            not all(type(t) in (int,float) and isfinite(t)
                    for t in (a,b,n,d,w,wavelength_nm,angle_deg,center_nm,slope_per_mm)) or
            not (a<b and n>1 and d>0 and w>0 and wavelength_nm>0 and 0<angle_deg<90)
            or polarization not in ("s","p") or type(panels)!=int or not 1<=panels<=128
            or not min(1+x*1e-6*slope_per_mm for x in (a,b))>0):
        raise ValueError("expected a transparent air/glass strip and positive angle")
    if type(layer_absorption)!=bool or (layer_absorption and not layers):
        raise ValueError("layer absorption requires a coating")
    kx = sin(radians(angle_deg))
    q = sqrt(n*n-kx*kx)
    step = d*kx/q
    if not step>0 or (b-a)/step>2000:
        raise ValueError("unresolved path count")
    y = q if polarization=="s" else n*n/q
    air = cos(radians(angle_deg))
    if polarization=="p":
        air = 1/air
    rear = (y-air)/(y+air)
    hop = phase(2j*pi*d*q/wavelength_nm)
    # Integrate over one round-trip displacement. Split whenever the
    # last front or back encounter changes. Every x belongs to one chain.
    period = 2*step
    length = b-a
    offsets = {0.,min(period,length),length%period,(length-step)%period}
    if heat_cells is not None:
        if not layer_absorption or type(heat_cells)!=int or not 1<=heat_cells<=256:
            raise ValueError("specify layer absorption and 1 to 256 heat cells")
        offsets.update((length*i/heat_cells)%period for i in range(1,heat_cells))
    cuts = sorted(v for v in offsets if v<=length)
    chains,requests = [],[]
    for left,right in zip(cuts,cuts[1:]):
        half = (right-left)/(2*panels)
        for panel in range(panels):
            for root,weight in ((.1834346424956498,.362683783378362),
                                (.525532409916329,.3137066458778873),
                                (.7966664774136267,.2223810344533745),
                                (.9602898564975363,.1012285362903763)):
                for sign in (-1,1):
                    u = left+(2*panel+1+sign*root)*half
                    points = []
                    while u<length:
                        if len(requests)>=4096 or (len(requests)+1)*(1+len(layers))>65536:
                            raise ValueError("reduce strip quadrature or layer count")
                        x = a+u
                        points.append((x,u+step<length))
                        factor = 1+x*1e-6*slope_per_mm
                        local = [dict(r,thickness_nm=r["thickness_nm"]*factor) for r in layers]
                        requests.append(dict(task="film",layers=local,substrate_n=n,
                                             angle_deg=angle_deg,wavelength_nm=wavelength_nm,
                                             polarization=polarization))
                        u += period
                    chains.append((half*weight,points))
    def scattering():
        if layer_absorption:
            if len(requests)*(1+len(layers))>16384:
                raise ValueError("reduce heat grid or layers")
            yield from _absorbing_ports(requests,run)
            return
        for row in run(requests):
            f = row["result"]
            if any(k!=0 for _,k in f["indices"]) or f["T"]<1e-16:
                raise ValueError("use layer_absorption for loss or unresolved transmission")
            r,t = complex(*f["r"]),complex(*f["t"])
            t = t/abs(t)*sqrt(f["T"])
            yield r,t,-r.conjugate()*t/t.conjugate(),()

    other,weight,gamma,radius = center_nm,0.,0j,0.
    if partner is not None:
        other,weight,radius = (partner[k] for k in ("center_nm","weight","radius"))
        real,imag = partner["gamma"]
        if not all(type(v) in (int,float) and isfinite(v) for v in (other,weight,radius,real,imag)):
            raise ValueError("finite partner parameters required")
        gamma = complex(real,imag)
        if not 0<=weight<=1 or not abs(gamma)<=radius<=1:
            raise ValueError("invalid weight or degree of coherence")
    def incident(x):
        return tuple((2/pi)**.25/sqrt(w)*exp(-((x-c)/w)**2) for c in (center_nm,other))
    overlap = exp(-.5*((center_nm-other)/w)**2)
    ports,beta,heat,samples = _paired_response(chains,scattering(),incident,rear,hop,weight,gamma,radius,overlap)
    def fraction(c):
        return (erf(sqrt(2)*(b-c)/w)-erf(sqrt(2)*(a-c)/w))/2
    exact = ((1-weight)*fraction(center_nm)+weight*fraction(other)+
             beta*gamma.real*fraction((center_nm+other)/2))/(1+beta*gamma.real)
    power = {k:v["value"] for k,v in ports.items()}
    intercepted = power.pop("intercepted")
    extra = {} if partner is None else dict(partner=partner,ports=ports,beta=beta)
    if layer_absorption:
        extra["absorption_by_layer"] = heat
        if heat_cells is not None:
            cells = [[0.]*len(layers) for _ in range(heat_cells)]
            moment = [0.]*len(layers)
            forms = [dict(diagonal=0.,cross=[0.,0.]) for _ in cells]
            for sample in samples:
                x = sample["x_nm"]
                cell = min(heat_cells-1,max(0,int((x-a)*heat_cells/length)))
                forms[cell]["diagonal"] += sample["diagonal"]
                for k in (0,1):
                    forms[cell]["cross"][k] += sample["cross"][k]
                for i,p in enumerate(sample["layer_fractions"]):
                    cells[cell][i] += p
                    moment[i] += p*x
            extra["spatial"] = dict(edge_nm=[a,b],cell_layer_fractions=cells,cell_forms=forms,
                                    first_moment_nm=moment,quadrature=samples)
    return dict(source=source,step_nm=step,samples=len(requests),**power,**extra,
                missed=1-exact,quadrature_error=intercepted-exact,
                balance_error=intercepted-sum(power.values()))


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(propagate(**json.load(sys.stdin)),allow_nan=False))
