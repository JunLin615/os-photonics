"""Standalone interpolation of trusted fixed-angle diffraction banks."""
import json
import math
import sys


def _id(o):
    return o["side"],o["m"],o["n"]


def _blend(bank,left,right,w):
    a,b = left["input"],right["input"]
    u,v = a["wavelength_nm"],b["wavelength_nm"]
    t = (w-u)/(v-u)
    alpha = math.radians(a["azimuth_deg"] if "azimuth_deg" in a else 0)
    c,s = math.cos(alpha),math.sin(alpha)
    front,back = a.get("incident_n",1),a.get("substrate_n",1)
    tangent = front*math.sin(math.radians(a.get("angle_deg",0)))
    g = bank["geometry"]
    px,py = g["period_nm"],g.get("period_y_nm",g["period_nm"])
    lhs,rhs = ({_id(o):o for o in row["orders"]} for row in (left,right))
    if lhs.keys()!=rhs.keys():
        return "order_change",[]
    # Even when the endpoints agree, a high-index incident medium
    # can admit and then lose a transmission order inside the interval.
    h = bank["harmonics"][0]
    for m in range(-h,h+1):
        for n in (range(-h,h+1) if bank["solver"]=="crossed" else [0]):
            dx,dy = m/px,n/py
            if not (m or n):
                continue
            closest = min(v,max(u,-tangent*(c*dx+s*dy)/(dx*dx+dy*dy)))
            radius = math.hypot(tangent*c+closest*dx,tangent*s+closest*dy)
            if any((side,m,n) not in lhs and radius<=index
                   for side,index in (("R",front),("T",back))):
                return "order_change",[]
    orders = []
    for key,o in lhs.items():
        side,m,n = key
        other = rhs[key]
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
        if any(-cy*a["s_axis"][0]+cx*a["s_axis"][1]<=0 for a in (o,other)):
            return "basis_change",[]
        matrix = [[[(1-t)*p+t*q for p,q in zip(j,l)] for j,l in zip(r1,r2)]
                  for r1,r2 in zip(o["jones"],other["jones"])]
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


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as f:
        json.dump(read(json.load(f),float(sys.argv[2])),sys.stdout,allow_nan=False)
