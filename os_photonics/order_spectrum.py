"""Standalone interpolation of trusted spectral and angular diffraction banks."""
from itertools import product
import json
import math
import sys


def _id(o):
    return o["side"],o["m"],o["n"]


def _blend(bank,left,right,w):
    a,b = left["input"],right["input"]
    u,v = a["wavelength_nm"],b["wavelength_nm"]
    t = (w-u)/(v-u)
    return _mix(bank,[left,right],[1-t,t],w,a.get("angle_deg",0))


def _mix(bank,rows,weights,w,angle,azimuth=None):
    a = rows[0]["input"]
    u,v = rows[0]["input"]["wavelength_nm"],rows[-1]["input"]["wavelength_nm"]
    phis = [row["input"].get("azimuth_deg",0) for row in rows]
    alpha = math.radians(phis[0] if azimuth is None else azimuth)
    c,s = math.cos(alpha),math.sin(alpha)
    front,back = a.get("incident_n",1),a.get("substrate_n",1)
    tangent = front*math.sin(math.radians(angle))
    g = bank["geometry"]
    px,py = g["period_nm"],g.get("period_y_nm",g["period_nm"])
    tables = [{_id(o):o for o in row["orders"]} for row in rows]
    lhs = tables[0]
    if any(lhs.keys()!=other.keys() for other in tables[1:]):
        return "order_change",[]
    # Even when the endpoints agree, a high-index incident medium
    # can admit and then lose a transmission order inside the interval.
    tangents = [front*math.sin(math.radians(row["input"].get("angle_deg",0))) for row in rows]
    low,high = min(tangents),max(tangents)
    h = bank["harmonics"][0]
    for m in range(-h,h+1):
        for n in (range(-h,h+1) if bank["solver"]=="crossed" else [0]):
            dx,dy = m/px,n/py
            if low==high and not (m or n):
                continue
            # Squared radius is affine in the projection of G onto
            # the azimuth axis. Test its extrema, including interior ones.
            dots = [dx*math.cos(math.radians(p))+dy*math.sin(math.radians(p))
                    for p in (min(phis),max(phis))]
            if m or n:
                if min(phis)!=max(phis):
                    peak = math.degrees(math.atan2(dy,dx))
                    for p,sign in ((peak,1),(peak+180,-1)):
                        if (p-min(phis))%360<=max(phis)-min(phis):
                            dots.append(sign*math.hypot(dx,dy))
                if bank["solver"]=="crossed" and any((side,m,n) in lhs for side in ("R","T")):
                    shifts = [z*d for z in (u,v) for d in dots]
                    if (low+min(shifts)<=0<=high+max(shifts)
                            and (min(phis)!=max(phis) or dx*s!=dy*c)):
                        return "basis_change",[]
            # At fixed dot the convex quadratic has its minimum on
            # an edge (or a line of zeros reaching one). Maximum at a corner.
            g2 = dx*dx+dy*dy
            radii = []
            for dot in (min(dots),max(dots)):
                points = list(product((low,high),(u,v)))
                points.extend((min(high,max(low,-z*dot)),z) for z in (u,v))
                if g2:
                    points.extend((q,min(v,max(u,-q*dot/g2))) for q in (low,high))
                radii.extend((q+z*dot)**2+z*z*max(0,g2-dot*dot) for q,z in points)
            for side,index in (("R",front),("T",back)):
                if ((side,m,n) not in lhs and min(radii)<=index**2 or
                    (side,m,n) in lhs and max(radii)>=index**2):
                    return "order_change",[]
    orders = []
    for key,o in lhs.items():
        side,m,n = key
        samples = [table[key] for table in tables]
        index = front if side=="R" else back
        x,y = tangent*c+w*m/px,tangent*s+w*n/py
        k = math.hypot(x,y)
        if k>=index:
            return "order_change",[]
        z = math.sqrt(1-(k/index)**2)*(-1 if side=="R" else 1)
        if not n and bank["solver"]=="rcwa":
            cx,cy = 1.,0.
        elif not k or not (m or n):
            cx,cy = c,s
        else:
            sign = -1 if x*c+y*s<0 else 1
            cx,cy = sign*x/k,sign*y/k
        # Reject a discontinuity of the local p,s convention.
        if any(-cy*a["s_axis"][0]+cx*a["s_axis"][1]<=0 for a in samples):
            return "basis_change",[]
        matrix = [[[sum(weight*sample["jones"][i][j][k]
                        for weight,sample in zip(weights,samples)) for k in range(2)]
                   for j in range(2)] for i in range(2)]
        orders.append(dict(side=side,m=m,n=n,direction=[x/index,y/index,z],
                           s_axis=[-cy,cx,0],p_axis=[cx*z,cy*z,-(cx*x+cy*y)/index],
                           jones=matrix))
    return "interpolated",orders


def _change(a,b):
    other = {_id(o):o for o in b}
    if {_id(o) for o in a}!=other.keys():
        return None
    return math.sqrt(sum(abs(complex(*x)-complex(*y))**2 for o in a
                         for r,s in zip(o["jones"],other[_id(o)]["jones"])
                         for x,y in zip(r,s)))


def reduce(bank, *, knots_nm, tolerance, max_step_nm):
    """Reserve all other interior rows for testing piecewise complex interpolation."""
    if bank["schema"]!="os-photonics/order-bank/1" or len(knots_nm)<2:
        raise ValueError("require bank and two or more knots")
    if (not all(type(x) in (float,int) and math.isfinite(x) for x in (tolerance,max_step_nm))
            or tolerance<0 or max_step_nm<=0):
        raise ValueError("invalid error or wavelength resolution")
    nodes = {r["input"]["wavelength_nm"]:r for r in bank["nodes"]}
    if (len(nodes)!=len(bank["nodes"]) or not set(knots_nm)<=nodes.keys()
            or sorted(set(knots_nm))!=knots_nm or min(nodes)!=knots_nm[0] or max(nodes)!=knots_nm[-1]):
        raise ValueError("increasing knots must include both ends of a single spectrum")
    conditions = {(a.get("angle_deg",0),a.get("azimuth_deg",0),a.get("incident_n",1),
                   a.get("substrate_n",1)) for a in (r["input"] for r in nodes.values())}
    if len(conditions)!=1:
        raise ValueError("fixed angles and exterior indices required")
    intervals = []
    for lo,hi in zip(knots_nm,knots_nm[1:]):
        checks = []
        reasons = []
        if hi-lo>max_step_nm:
            reasons.append("step")
        if any(nodes[w]["status"]!="within_tolerance" for w in nodes if lo<=w<=hi):
            reasons.append("harmonics")
        for w in sorted(q for q in nodes if lo<q<hi):
            status,orders = _blend(bank,nodes[lo],nodes[hi],w)
            error = _change(orders,nodes[w]["orders"]) if orders else None
            checks.append(dict(wavelength_nm=w,input=nodes[w]["input"],matrix_error=error,
                               harmonic_change=nodes[w]["matrix_change"]))
            if status!="interpolated":
                reasons.append(status)
            elif error is None or error>tolerance:
                reasons.append("interpolation")
        if not checks:
            reasons.append("untested")
        intervals.append(dict(range_nm=[lo,hi],checks=checks,reasons=sorted(set(reasons))))
    return dict(schema="os-photonics/order-spectrum/1",status="unresolved" if any(
        r["reasons"] for r in intervals) else "tested",source=bank["source"],
        solver=bank["solver"],geometry=bank["geometry"],harmonics=bank["harmonics"],
        harmonic_tolerance=bank["tolerance"],tolerance=tolerance,max_step_nm=max_step_nm,
        intervals=intervals,knots=[nodes[w] for w in knots_nm])


def read(table,wavelength_nm):
    if table["schema"]!="os-photonics/order-spectrum/1" or not 0<wavelength_nm<math.inf:
        raise ValueError("require spectrum and positive wavelength_nm")
    w = wavelength_nm
    for row in table["knots"]:
        if row["input"]["wavelength_nm"]==w:
            valid = row["status"]=="within_tolerance"
            return dict(status="exact" if valid else "unresolved",orders=row["orders"] if valid else [],
                        harmonic_change=row["matrix_change"])
    for a,b,interval in zip(table["knots"],table["knots"][1:],table["intervals"]):
        lo,hi = interval["range_nm"]
        if lo<w<hi:
            if interval["reasons"]:
                return dict(status="unresolved",orders=[],interval=interval)
            status,orders = _blend(table,a,b,w)
            return dict(status=status,orders=orders,interval=interval)
    return dict(status="outside",orders=[])


def receive(table, *, lines, axis, half_angle_deg):
    """Use a fixed-angle spectrum with the installed incoherent order meter."""
    from . import order_meter
    base = table["knots"][0]["input"]
    angle,azimuth = base.get("angle_deg",0),base.get("azimuth_deg",0)
    records,rows = [],[]
    for w in dict.fromkeys(line["wavelength_nm"] for line in lines):
        item = read(table,w)
        records.append(dict(wavelength_nm=w,**item))
        if item["status"]!="outside":
            inp = dict(wavelength_nm=w,angle_deg=angle,azimuth_deg=azimuth)
            ok = item["status"] in ("exact","interpolated")
            rows.append(dict(input=inp,orders=item["orders"],
                             status="within_tolerance" if ok else "unresolved"))
    result = order_meter.read(dict(schema="os-photonics/order-bank/1",nodes=rows),
                              lines=lines,axis=axis,half_angle_deg=half_angle_deg)
    return dict(result,spectrum=records,source=table["source"])


_FIELDS = ("wavelength_nm","angle_deg","azimuth_deg")
_GRID = "os-photonics/order-grid/1"
_VOLUME = "os-photonics/order-volume/1"


def _key(row,fields):
    return tuple(row["input"].get(k,0) for k in fields)


def _interpolate(bank,knots,cell,point):
    ranges = [cell[k] for k in _FIELDS[:len(point)]]
    rows = [knots[key] for key in product(*ranges)]
    t = [(x-a)/(b-a) for x,(a,b) in zip(point,ranges)]
    weights = [math.prod(w) for w in product(*[(1-x,x) for x in t])]
    return _mix(bank,rows,weights,*point)


def reduce_grid(bank, *, knots_nm, angles_deg, tolerance, max_step_nm, max_step_deg,
                azimuths_deg=None, max_step_azimuth_deg=None):
    """Reserve a strict interior check per rectangle or azimuth box."""
    if bank["schema"]!="os-photonics/order-bank/1":
        raise ValueError("require order bank")
    axes = [(knots_nm,max_step_nm),(angles_deg,max_step_deg)]
    if azimuths_deg is not None:
        if bank["solver"]!="crossed" or max_step_azimuth_deg is None:
            raise ValueError("azimuth grid requires crossed solver and maximum step")
        axes.append((azimuths_deg,max_step_azimuth_deg))
    elif max_step_azimuth_deg is not None:
        raise ValueError("missing azimuth knots")
    for axis,step in axes:
        if (len(axis)<2 or sorted(set(axis))!=axis or not 0<step<math.inf
                or not all(type(x) in (int,float) and math.isfinite(x) for x in axis)):
            raise ValueError("require increasing knots and positive step limits")
    if not 0<=tolerance<math.inf:
        raise ValueError("invalid tolerance")
    fields = _FIELDS[:len(axes)]
    nodes = {_key(row,fields):row for row in bank["nodes"]}
    bounds = list(product(*(axis for axis,_ in axes)))
    retained = set(bounds)
    if (len(nodes)!=len(bank["nodes"]) or not retained<=nodes.keys() or
        any(not axis[0]<=x<=axis[-1] for point in nodes for x,(axis,_) in zip(point,axes))):
        raise ValueError("require complete grid enclosing every test")
    media = {(r.get("incident_n",1),r.get("substrate_n",1),
              r.get("azimuth_deg",0) if azimuths_deg is None else None)
             for r in (row["input"] for row in nodes.values())}
    if len(media)!=1:
        raise ValueError("require fixed exterior indices and every varying axis")
    cells = []
    for ranges in product(*(zip(axis,axis[1:]) for axis,_ in axes)):
        checks,reasons = [],set()
        cell = {key:list(pair) for key,pair in zip(fields,ranges)}
        if any(b-a>step for (a,b),(_,step) in zip(ranges,axes)):
            reasons.add("step")
        interior = False
        for point,row in sorted(nodes.items()):
            if not all(a<=x<=b for x,(a,b) in zip(point,ranges)):
                continue
            if row["status"]!="within_tolerance":
                reasons.add("harmonics")
            if point in retained:
                continue
            interior |= all(a<x<b for x,(a,b) in zip(point,ranges))
            status,orders = _interpolate(bank,nodes,cell,point)
            error = _change(orders,row["orders"]) if orders else None
            checks.append(dict(input=row["input"],matrix_error=error,
                               harmonic_change=row["matrix_change"]))
            if status!="interpolated":
                reasons.add(status)
            elif error is None or error>tolerance:
                reasons.add("interpolation")
        if not interior:
            reasons.add("untested")
        cells.append(dict(cell,checks=checks,reasons=sorted(reasons)))
    return dict(schema=_GRID if azimuths_deg is None else _VOLUME,status="unresolved" if any(
        r["reasons"] for r in cells) else "tested",source=bank["source"],
        solver=bank["solver"],geometry=bank["geometry"],harmonics=bank["harmonics"],
        harmonic_tolerance=bank["tolerance"],tolerance=tolerance,max_step_nm=max_step_nm,
        max_step_deg=max_step_deg,cells=cells,knots=[nodes[key] for key in bounds],
        **({"max_step_azimuth_deg":max_step_azimuth_deg} if azimuths_deg is not None else {}))


def read_grid(table,wavelength_nm,angle_deg,azimuth_deg=None):
    point = (wavelength_nm,angle_deg)
    if table["schema"]==_VOLUME:
        if azimuth_deg is None or not math.isfinite(azimuth_deg):
            raise ValueError("require azimuth_deg for multi-azimuth grid")
        point += (azimuth_deg,)
    elif table["schema"]!=_GRID:
        raise ValueError("require order grid")
    elif azimuth_deg is not None and azimuth_deg!=table["knots"][0]["input"].get("azimuth_deg",0):
        return dict(status="outside",orders=[])
    if not (0<wavelength_nm<math.inf and abs(angle_deg)<90):
        raise ValueError("require valid illumination")
    fields = _FIELDS[:len(point)]
    nodes = {_key(r,fields):r for r in table["knots"]}
    if point in nodes:
        row = nodes[point]
        valid = row["status"]=="within_tolerance"
        return dict(status="exact" if valid else "unresolved",orders=row["orders"] if valid else [],
                    harmonic_change=row["matrix_change"])
    matches = [r for r in table["cells"] if all(r[k][0]<=x<=r[k][1] for k,x in zip(fields,point))]
    for cell in matches:
        if not cell["reasons"]:
            status,orders = _interpolate(table,nodes,cell,point)
            return dict(status=status,orders=orders,cell=cell)
    return dict(status="unresolved" if matches else "outside",orders=[],cells=matches)


def receive_grid(table, *, lines, axis, half_angle_deg):
    from . import order_meter
    rows,records = [],[]
    for w,a,az in dict.fromkeys((r["wavelength_nm"],r["angle_deg"],r.get("azimuth_deg",0)) for r in lines):
        item = read_grid(table,w,a,az)
        inp = dict(wavelength_nm=w,angle_deg=a,azimuth_deg=az)
        records.append(dict(input=inp,**item))
        if item["status"]!="outside":
            ok = item["status"] in ("exact","interpolated")
            rows.append(dict(input=inp,orders=item["orders"],
                             status="within_tolerance" if ok else "unresolved"))
    result = order_meter.read(dict(schema="os-photonics/order-bank/1",nodes=rows),
                              lines=lines,axis=axis,half_angle_deg=half_angle_deg)
    return dict(result,grid=records,source=table["source"])


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as f:
        table = json.load(f)
        args = [float(x) for x in sys.argv[2:]]
        reader = read_grid if len(args)>1 else read
        json.dump(reader(table,*args),sys.stdout,allow_nan=False)
