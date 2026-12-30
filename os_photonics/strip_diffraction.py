"""One or two transverse dimensions, fixed-angle interfaces and diffractive glass hops."""
from cmath import exp as phase
from math import cos, erf, erfc, exp, expm1, isfinite, pi, radians, sin, sqrt

from . import solve


def _transform(n):
    # Unscaled forward DFT. Conjugate for the inverse.
    twiddles = [phase(-2j*pi*i/n) for i in range(n//2)]
    bits = n.bit_length()-1
    order = [int(format(i,"0%db"%bits)[::-1],2) for i in range(n)]
    def fft(x):
        y = [x[i] for i in order]
        half = 1
        while half<n:
            step = n//(2*half)
            for base in range(0,n,2*half):
                for j in range(half):
                    i = base+j
                    v = y[i+half]*twiddles[j*step]
                    y[i],y[i+half] = y[i]+v,y[i]-v
            half *= 2
        return y
    return fft


def _hop(cells,padding,dx,kx,n,d,wavelength):
    size = cells*padding
    fft = _transform(size)
    propagation = []
    for i in range(size):
        signed = i if i<size//2 else i-size
        u = kx+signed*wavelength/(size*dx)
        if abs(u)>=n:
            raise ValueError("grid includes evanescent glass orders")
        propagation.append(phase(2j*pi*d*sqrt(n*n-u*u)/wavelength))
    def advance(field):
        modes = fft(field+[0j]*(size-cells))
        product = [(a*b).conjugate() for a,b in zip(modes,propagation)]
        return [v.conjugate()/size for v in fft(product)[:cells]]
    return advance


def _rect_hop(nx,ny,padding,dx,dy,kx,n,d,wavelength):
    """Apply the full glass dispersion on a zero-padded rectangle, x fast."""
    mx,my = nx*padding,ny*padding
    fx,fy = _transform(mx),_transform(my)
    def transform(rows):
        columns = zip(*(fx(row) for row in rows))
        return list(zip(*(fy(col) for col in columns)))

    def shift(i,m,h):
        return (i if i<m//2 else i-m)*wavelength/(m*h)
    squared = [(kx+shift(i,mx,dx))**2 for i in range(mx)]
    factors = []
    for j in range(my):
        v2 = shift(j,my,dy)**2
        if max(squared)+v2>=n*n:
            raise ValueError("grid includes evanescent glass orders")
        factors.append([phase(2j*pi*d*sqrt(n*n-u2-v2)/wavelength) for u2 in squared])

    def advance(field):
        rows = [field[j*nx:(j+1)*nx]+[0j]*(mx-nx) for j in range(ny)]
        modes = transform(rows+[[0j]*mx]*(my-ny))
        inverse = transform([[(a*b).conjugate() for a,b in zip(row,p)]
                             for row,p in zip(modes,factors)])
        return [v.conjugate()/(mx*my) for row in inverse[:ny] for v in row[:nx]]
    return advance


def _cell(x,dx,w):
    """Normalized Gaussian projected onto a unit-norm constant cell."""
    left,right = (x-dx/2)/w,(x+dx/2)/w
    if left>=0:
        difference = erfc(left)-erfc(right)
    elif right<=0:
        difference = erfc(-right)-erfc(-left)
    else:
        difference = erf(right)-erf(left)
    return (2/pi)**.25*sqrt(pi*w/dx)*difference/2


def diffract(*, source, layers, substrate_n, thickness_nm, wavelength_nm,
             angle_deg, polarization, edge_nm, center_nm, waist_nm,
             slope_per_mm=0., cells=256, padding=2, returns=8, sampling="midpoint", layer_absorption=False,
             y_aperture=None, run=solve):
    """Propagate a coherent Gaussian between equal absorbing aperture masks."""
    a,b = edge_nm
    n,d,w = substrate_n,thickness_nm,waist_nm
    if (not isinstance(source,str) or not source.strip() or
            not all(type(t) in (int,float) and isfinite(t)
                    for t in (a,b,n,d,w,wavelength_nm,angle_deg,center_nm,slope_per_mm)) or
            not (a<b and n>1 and d>0 and w>0 and wavelength_nm>0 and 0<=angle_deg<90)
            or sampling not in ("midpoint","cell")
            or polarization not in ("s","p") or type(cells)!=int or cells<8 or cells&(cells-1)
            or type(padding)!=int or padding not in (2,4,8) or type(returns)!=int
            or not 0<=returns<=64 or cells*padding*(returns+1)>262144
            or cells*(1+len(layers))>65536
            or min(1+x*1e-6*slope_per_mm for x in (a,b))<=0):
        raise ValueError("expected transparent strip, power-of-two cells and bounded grid")
    if type(layer_absorption)!=bool or (layer_absorption and
            (not layers or cells*(1+len(layers))>16384)):
        raise ValueError("layer absorption requires a coating on a bounded grid")
    forms = []
    dx = (b-a)/cells
    kx = sin(radians(angle_deg))
    q = sqrt(n*n-kx*kx)
    if d*kx/q>=dx*cells*(padding-1):
        raise ValueError("central displacement wraps, increase padding")
    y = q if polarization=="s" else n*n/q
    air = cos(radians(angle_deg))
    if polarization=="p":
        air = 1/air
    rear = (y-air)/(y+air)
    if y_aperture is None:
        advance = _hop(cells,padding,dx,kx,n,d,wavelength_nm)
    else:
        if (not isinstance(y_aperture,dict) or
                set(y_aperture)!={"edge_nm","center_nm","waist_nm","cells"}):
            raise ValueError("supply y edge_nm, center_nm, waist_nm and cells")
        lo,hi = y_aperture["edge_nm"]
        cy,wy,ny = (y_aperture[k] for k in ("center_nm","waist_nm","cells"))
        size = cells*ny*padding**2 if type(ny)==int else 0
        if (not all(type(t) in (int,float) and isfinite(t) for t in (lo,hi,cy,wy))
                or not (lo<hi and wy>0) or type(ny)!=int or ny<8 or ny&(ny-1)
                or (layer_absorption and cells*ny*(1+len(layers))>65536)
                or size>65536 or size*(returns+1)>524288):
            raise ValueError("expected bounded rectangular grid with power-of-two y cells")
        dy = (hi-lo)/ny
        advance = _rect_hop(cells,ny,padding,dx,dy,kx,n,d,wavelength_nm)
    g,ports,projected = [],[],[]
    for start in range(0,cells,128):
        batch = []
        for i in range(start,min(start+128,cells)):
            x = a+(i+.5)*dx
            projected.append(_cell(x-center_nm,dx,w))
            value = (2/pi)**.25*sqrt(dx/w)*exp(-((x-center_nm)/w)**2)
            g.append(value if sampling=="midpoint" else projected[-1])
            factor = 1+x*1e-6*slope_per_mm
            local = [dict(r,thickness_nm=r["thickness_nm"]*factor) for r in layers]
            batch.append(dict(task="film",layers=local,substrate_n=n,
                              angle_deg=angle_deg,wavelength_nm=wavelength_nm,
                              polarization=polarization))
        if layer_absorption:
            from .strip_return import _absorbing_ports
            for r,t,s,loss in _absorbing_ports(batch,run):
                ports.append((r,t,s))
                forms.append(loss)
            continue
        for row in run(batch):
            f = row["result"]
            if any(k!=0 for _,k in f["indices"]) or f["T"]<1e-16:
                raise ValueError("use layer_absorption for loss or unresolved transmission")
            r,t = complex(*f["r"]),complex(*f["t"])
            t = t/abs(t)*sqrt(f["T"])
            ports.append((r,t,-r.conjugate()*t/t.conjugate()))

    if y_aperture is not None:
        offsets = [lo+(j+.5)*dy-cy for j in range(ny)]
        py = [_cell(v,dy,wy) for v in offsets]
        gy = py if sampling=="cell" else [(2/pi)**.25*sqrt(dy/wy)*exp(-(v/wy)**2)
                                          for v in offsets]
        projected = [u*v for v in py for u in projected]
        g = [u*v for v in gy for u in g]
        ports *= ny
        forms *= ny

    def power(field):
        return sum(abs(v)**2 for v in field)
    launch = [u*t for u,(_,t,_) in zip(g,ports)]
    forward = launch
    for i in range(returns+1):
        at_back = advance(forward)
        inward = advance([rear*v for v in at_back])
        updated = [u+r*v for u,(_,_,r),v in zip(launch,ports,inward)]
        if i<returns:
            forward = updated
    reflected = [u*r+v*t for u,(r,t,_),v in zip(g,ports,inward)]
    rho = abs(rear)*max(abs(r) for _,_,r in ports)
    if rho>=1:
        raise ValueError("no contraction bound")
    tail = sqrt(power([u-v for u,v in zip(forward,updated)]))/(1-rho)
    R,T = power(reflected),(1-rear**2)*power(at_back)
    lost = power(forward)-power(at_back)+rear**2*power(at_back)-power(inward)
    incident = power(g)
    exact = (erf(sqrt(2)*(b-center_nm)/w)-erf(sqrt(2)*(a-center_nm)/w))/2
    if y_aperture is not None:
        exact *= (erf(sqrt(2)*(hi-cy)/wy)-erf(sqrt(2)*(lo-cy)/wy))/2
    # Orthogonality separates input projection loss from the additional
    # deviation due to midpoint sampling, even for a subcell waist.
    omitted = max(0.,exact-power(projected))
    difference = power([u-v for u,v in zip(g,projected)])
    extra = {} if y_aperture is None else dict(y_aperture=dict(y_aperture))
    absorption = 0.
    if layer_absorption:
        # Power-normalized two-sided excitation at each front cell.
        heat = [[x*abs(u)**2+y*abs(v)**2+2*(z*u.conjugate()*v).real
                 for x,y,z in form] for form,u,v in zip(forms,g,inward)]
        totals = [sum(col) for col in zip(*heat)]
        absorption = sum(totals)
        positions = [a+(j+.5)*dx for j in range(cells)]
        if y_aperture is not None:
            positions *= ny
        moment = [sum(x*p for x,p in zip(positions,col)) for col in zip(*heat)]
        if min(min(row) for row in heat)<-1e-10:
            raise ValueError("unresolved negative heat")
        # The passive map into all absorption channels has norm <= 1.
        delta = abs(rear)*tail
        extra = dict(A=absorption,absorption_by_layer=totals,
                     iteration_error_A_l1=delta*(2*sqrt(sum(abs(p) for row in heat
                                                           for p in row))+delta),
                     spatial=dict(edge_nm=[a,b],cell_layer_fractions=heat,
                                  first_moment_nm=moment))
        if y_aperture is not None:
            ys = [lo+(i//cells+.5)*dy for i in range(len(heat))]
            extra["spatial"].update(
                shape_xy=[cells,ny],y_edge_nm=[lo,hi],
                first_y_moment_nm=[sum(y*p for y,p in zip(ys,col)) for col in zip(*heat)])
    return dict(source=source,R=R,T=T,mask_loss=lost,missed=1-exact,**extra,
                sampling=sampling,sampled_incident=incident,
                projection_loss=omitted,input_l2_error=sqrt(omitted+difference),
                iteration_error_T=tail*(2*sqrt(T)+tail),
                iteration_error_R=tail*(2*sqrt(R)+tail),
                balance_error=incident-R-T-lost-absorption,quadrature_error=incident-exact,
                cells=cells,padding=padding,returns=returns)


def heat_grid(result, *, incident_W, cells):
    """Conservative x overlap from uniform optical cells to a second grid."""
    if (type(incident_W) not in (int,float) or not isfinite(incident_W) or incident_W<=0
            or type(cells)!=int or not 1<=cells<=1024):
        raise ValueError("supply positive incident watts and 1–1024 thermal cells")
    data = result["spatial"]
    if "shape_xy" in data:
        raise ValueError("use heat_rectangle for two spatial dimensions")
    a,b = data["edge_nm"]
    rows = data["cell_layer_fractions"]
    n = len(rows)
    if min(min(r) for r in rows)<0 or abs(sum(map(sum,rows))-result["A"])>1e-10:
        raise ValueError("need nonnegative cell fractions consistent with total absorption")
    if cells*len(rows[0])>65536:
        raise ValueError("reduce heat grid or layers")
    watts = [[0.]*len(rows[0]) for _ in range(cells)]
    # Integer coordinates on n*cells elementary segments avoid edge slivers.
    for i,row in enumerate(rows):
        left,right = i*cells,(i+1)*cells
        for j in range(left//n,(right-1)//n+1):
            length = min(right,(j+1)*n)-max(left,j*n)
            for k,f in enumerate(row):
                watts[j][k] += incident_W*f*(length/cells)
    h = (b-a)*1e-9/cells
    power = [sum(r) for r in watts]
    total = sum(power)
    x0 = a*1e-9
    before = incident_W*sum(data["first_moment_nm"])*1e-9
    after = sum(p*(x0+(i+.5)*h) for i,p in enumerate(power))
    return dict(source=result["source"],origin_m=x0,spacing_m=h,
                cell_layer_W=watts,cell_W=power,total_W=total,
                balance_error_W=total-incident_W*result["A"],
                moment_change_W_m=after-before,
                moment_allowance_W_m=total*(h+(b-a)*1e-9/n)/2)


def heat_rectangle(result, *, incident_W, cells_x, cells_y):
    """Map uniform optical rectangles by area overlap, x fastest on both grids."""
    data = result["spatial"]
    rows = data["cell_layer_fractions"]
    nx,ny = data["shape_xy"]
    mx,my = cells_x,cells_y
    layers = len(result["absorption_by_layer"])
    if (type(incident_W) not in (int,float) or not isfinite(incident_W) or incident_W<=0
            or any(type(m)!=int or not 1<=m<=1024 for m in (mx,my,nx,ny))
            or not layers or max(nx*ny,mx*my)*layers>65536 or len(rows)!=nx*ny
            or any(len(r)!=layers or any(not isfinite(p) or p<0 for p in r) for r in rows)
            or not isfinite(result["A"]) or abs(sum(map(sum,rows))-result["A"])>1e-10
            or any(not isfinite(a) or abs(sum(col)-a)>1e-10
                   for col,a in zip(zip(*rows),result["absorption_by_layer"]))):
        raise ValueError("need positive watts, bounded grids and consistent layer absorption")

    def overlap(i,n,m):
        left,right = i*m,(i+1)*m
        for j in range(left//n,(right-1)//n+1):
            yield j,(min(right,(j+1)*n)-max(left,j*n))/m

    watts = [[0.]*layers for _ in range(mx*my)]
    for i,row in enumerate(rows):
        for y,fy in overlap(i//nx,ny,my):
            for x,fx in overlap(i%nx,nx,mx):
                target = watts[x+mx*y]
                for k,f in enumerate(row):
                    target[k] += incident_W*f*fx*fy
    power = [sum(r) for r in watts]
    total = sum(power)
    origin,spacing,changes,allowances = [],[],[],[]
    for axis,(edges,n,m,key) in enumerate([
            (data["edge_nm"],nx,mx,"first_moment_nm"),
            (data["y_edge_nm"],ny,my,"first_y_moment_nm")]):
        low,high = edges
        h = (high-low)*1e-9/m
        origin.append(low*1e-9)
        spacing.append(h)
        before = incident_W*sum(data[key])*1e-9
        after = sum(p*(origin[-1]+((i%mx if axis==0 else i//mx)+.5)*h)
                    for i,p in enumerate(power))
        changes.append(after-before)
        allowances.append(total*h/2)  # piecewise uniform input, snapped to target centres
    return dict(source=result["source"],origin_m=origin,spacing_m=spacing,
                shape_xy=[mx,my],cell_W=power,cell_layer_W=watts,total_W=total,
                balance_error_W=total-incident_W*result["A"],
                moment_change_W_m=changes,moment_allowance_W_m=allowances)


def _translated(interval,relative):
    """Binary power test on unit Gaussian inputs separated by at most relative waists."""
    a,b = max(0.,interval[0]),min(1.,interval[1])
    if not 0<=a<=b<=1:
        raise ValueError("power bounds inconsistent with a passive receiver")
    squared = relative*relative
    c,s = exp(-.5*squared),sqrt(-expm1(-squared))
    low = max(0.,sqrt(a)*c-sqrt(1-a)*s)**2
    high = 1. if sqrt(b)>=c else (sqrt(b)*c+sqrt(1-b)*s)**2
    return [low,min(1.,high)]


def _shared_share(rows,target,electrons):
    """One unknown physical y translation of every spot, same interpolation knots."""
    count = len(rows[0]["registration"]["samples"])
    bounds = []
    for i in range(count):
        low,high = [0.,0.],[0.,0.]
        for row in rows:
            ray = row["ray"]
            j = int(ray["wavelength_nm"]!=target)
            scale = ray["power_W"]
            minimum = 1.
            if electrons:
                scale *= ray["wavelength_nm"]  # common photon conversion cancels
                if ray.get("qe") is None:
                    minimum = 0.
                else:
                    scale *= ray["qe"]
            sample = row["registration"]["samples"][i]
            # For E=K* K, ||2E-I||<=1. Bound the second derivative of
            # <g,E g> via <g,(2E-I)g>/2 + 1/2, with unit input g.
            h = 2*ray["center_y_radius_nm"]/(count-1)
            w = row["response"]["y_aperture"]["waist_nm"]
            error = sample["iteration_error_T"]+(1+sqrt(3))/8*(h/w)*(h/w)
            if sample["T"]<error:
                # Clipping a negative bound at one knot could raise the
                # interpolant above the guaranteed lower line.
                return dict(status="unresolved")
            low[j] += minimum*scale*(sample["T"]-error)
            high[j] += scale*(sample["T"]+error)
        if sum(low)<=0:
            return dict(status="unresolved")
        bounds.append([low[0]/(low[0]+high[1]),high[0]/(high[0]+low[1])])
    return dict(status="bounded",range=[min(a for a,b in bounds),max(b for a,b in bounds)],
                knot_bounds=bounds)


def receive(*, plate, rays, target_nm, detector_source, common_y_shift=False, run=solve):
    """Full rear collection, incoherent rays, one common grid and plate."""
    if (not isinstance(detector_source,str) or not detector_source.strip() or
            not isinstance(rays,list) or not 1<=len(rays)<=32 or
            not any(r["wavelength_nm"]==target_nm for r in rays)):
        raise ValueError("supply a calibrated detector and sampled target line")
    if type(common_y_shift)!=bool or (common_y_shift and
            (not rays[0].get("registration_panels") or any(
                ray.get(key)!=rays[0].get(key) for ray in rays
                for key in ("registration_panels","center_y_radius_nm")))):
        raise ValueError("a common translation needs identical positive radii and panel counts")
    rows = []
    for ray in rays:
        kw = dict(ray)
        geometry = plate
        if "center_y_nm" in kw or "waist_y_nm" in kw:
            if plate.get("y_aperture") is None:
                raise ValueError("ray y registration requires a common rectangular aperture")
            profile = dict(plate["y_aperture"])
            for key in ("center","waist"):
                if key+"_y_nm" in kw:
                    profile[key+"_nm"] = kw.pop(key+"_y_nm")
            geometry = dict(plate,y_aperture=profile)
        radius = kw.pop("center_y_radius_nm",0.)
        if (type(radius) not in (int,float) or not isfinite(radius) or radius<0 or
                (radius and (geometry.get("y_aperture") is None or geometry.get("sampling")!="cell"))):
            raise ValueError("positive y uncertainty requires a rectangular cell projection")
        panels = kw.pop("registration_panels",0)
        if type(panels)!=int or not 0<=panels<=16 or (panels and not radius):
            raise ValueError("registration panels require positive y radius and at most 16 panels")
        P = kw.pop("power_W")
        qe = kw.pop("qe",None)
        if (not {"wavelength_nm","polarization","center_nm","waist_nm","angle_deg"}==kw.keys()
                or not (type(P) in (float,int) and isfinite(P) and P>0)
                or (qe is not None and not (type(qe) in (float,int) and 0<=qe<=1))):
            raise ValueError("expected positive incident watts and optional primary QE")
        r = diffract(**geometry,**kw,run=run)
        error = r["iteration_error_T"]
        interval = [max(0.,r["T"]-error),r["T"]+error]
        if radius:
            interval = _translated(interval,radius/geometry["y_aperture"]["waist_nm"])
        refinement = {}
        if panels:
            y = geometry["y_aperture"]
            samples = []
            for j in range(panels+1):
                center = y["center_nm"]+radius*(2*j/panels-1)
                moved = dict(geometry,y_aperture=dict(y,center_nm=center))
                sample = r if center==y["center_nm"] else diffract(**moved,**kw,run=run)
                t,e = sample["T"],sample["iteration_error_T"]
                samples.append(dict(center_y_nm=center,T=t,iteration_error_T=e))
            # The rear amplitude and its passive complement are contractions.
            # Linear interpolation in either output has the same norm error.
            step = max(b["center_y_nm"]-a["center_y_nm"] for a,b in zip(samples,samples[1:]))
            if step<=0:
                raise ValueError("registration shifts below coordinate resolution")
            relative = max(step,2*radius/panels)/y["waist_nm"]
            remainder = min(1.,sqrt(3)/8*relative*relative)
            lower = min(s["T"]-s["iteration_error_T"] for s in samples)
            upper = max(s["T"]+s["iteration_error_T"] for s in samples)
            interval = [max(interval[0],1-(sqrt(max(0.,1-lower))+remainder)**2),
                        min(interval[1],(sqrt(upper)+remainder)**2)]
            if interval[0]>interval[1]:
                raise ValueError("inconsistent registration enclosure")
            refinement = dict(registration=dict(samples=samples,amplitude_remainder=remainder))
        watts = [P*t for t in interval]
        rate = [v*kw["wavelength_nm"]*1e-9*eff/(6.62607015e-34*299792458)
                for v,eff in zip(watts,[0.,1.] if qe is None else [qe,qe])]
        rows.append(dict(ray=ray,response=r,transmitted_W=watts,primary_e_s=rate,**refinement))
    def total(key,selected):
        return [sum(row[key][i] for row in rows if selected(row["ray"])) for i in (0,1)]
    def share(key):
        a,b = total(key,lambda r:r["wavelength_nm"]==target_nm)
        c,d = total(key,lambda r:r["wavelength_nm"]!=target_nm)
        if a+c<=0:
            return dict(status="unresolved")
        return dict(status="bounded",range=[a/(a+d),b/(b+c)])
    shared = {}
    if common_y_shift:
        shared["common_y_shift"] = dict(
            optical_share=_shared_share(rows,target_nm,False),
            primary_share=_shared_share(rows,target_nm,True))
    return dict(**shared,detector_source=detector_source,target_nm=target_nm,rows=rows,
                transmitted_W=total("transmitted_W",lambda r:True),
                primary_e_s=total("primary_e_s",lambda r:True),
                uncalibrated_W=total("transmitted_W",lambda r:r.get("qe") is None),
                optical_share=share("transmitted_W"),primary_share=share("primary_e_s"))


if __name__=="__main__":
    import json
    import sys
    case = json.load(sys.stdin)
    from . import session
    with session() as run:
        result = receive(**case,run=run) if "rays" in case else diffract(**case,run=run)
    print(json.dumps(result,allow_nan=False))
