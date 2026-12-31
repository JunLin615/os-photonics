"""Standalone interpolation of trusted spectral and angular diffraction banks."""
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


def _mix(bank,rows,weights,w,angle):
    a = rows[0]["input"]
    u,v = rows[0]["input"]["wavelength_nm"],rows[-1]["input"]["wavelength_nm"]
    alpha = math.radians(a["azimuth_deg"] if "azimuth_deg" in a else 0)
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
            # Minimum radius on the four edges of the parallelogram.
            # An interior zero requires collinear axes (wavelength > 0),
            # in which case the zero set also intersects an edge.
            dot = c*dx+s*dy
            def norm(q,z):
                return math.hypot(q*c+z*dx,q*s+z*dy)
            radius = min(norm(min(high,max(low,-z*dot)),z) for z in (u,v))
            if m or n:
                for q in (low,high):
                    radius = min(radius,norm(q,min(v,max(u,-q*dot/(dx*dx+dy*dy)))))
                if bank["solver"]=="crossed" and any((side,m,n) in lhs for side in ("R","T")):
                    if low+min(u*dot,v*dot)<=0<=high+max(u*dot,v*dot) and dx*s!=dy*c:
                        return "basis_change",[]
            if any((side,m,n) not in lhs and radius<=index
                   for side,index in (("R",front),("T",back))):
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


def _key(row):
    a = row["input"]
    return a["wavelength_nm"],a["angle_deg"]


def _bilinear(bank,knots,cell,w,a):
    u,v = cell["wavelength_nm"]
    b,c = cell["angle_deg"]
    x,y = (w-u)/(v-u),(a-b)/(c-b)
    rows = [knots[i,j] for i in (u,v) for j in (b,c)]
    return _mix(bank,rows,[(1-x)*(1-y),(1-x)*y,x*(1-y),x*y],w,a)


def reduce_grid(bank, *, knots_nm, angles_deg, tolerance, max_step_nm, max_step_deg):
    """Keep a tensor grid. Test each rectangle against strictly interior rows."""
    if bank["schema"]!="os-photonics/order-bank/1":
        raise ValueError("require order bank")
    for axis,step in ((knots_nm,max_step_nm),(angles_deg,max_step_deg)):
        if (len(axis)<2 or sorted(set(axis))!=axis or not 0<step<math.inf
                or not all(type(x) in (int,float) and math.isfinite(x) for x in axis)):
            raise ValueError("require increasing knots and positive step limits")
    if not 0<=tolerance<math.inf:
        raise ValueError("invalid tolerance")
    nodes = {_key(row):row for row in bank["nodes"]}
    bounds = [(w,a) for w in knots_nm for a in angles_deg]
    if (len(nodes)!=len(bank["nodes"]) or not set(bounds)<=nodes.keys() or
        any(not (knots_nm[0]<=w<=knots_nm[-1] and angles_deg[0]<=a<=angles_deg[-1])
            for w,a in nodes)):
        raise ValueError("require complete grid enclosing every test")
    media = {(r.get("incident_n",1),r.get("substrate_n",1),r.get("azimuth_deg",0))
             for r in (row["input"] for row in nodes.values())}
    if len(media)!=1:
        raise ValueError("fixed exterior indices and azimuth required")
    cells = []
    for u,v in zip(knots_nm,knots_nm[1:]):
        for b,c in zip(angles_deg,angles_deg[1:]):
            checks,reasons = [],set()
            cell = dict(wavelength_nm=[u,v],angle_deg=[b,c],checks=checks)
            if v-u>max_step_nm or c-b>max_step_deg:
                reasons.add("step")
            interior = False
            for (w,a),row in sorted(nodes.items()):
                if not (u<=w<=v and b<=a<=c):
                    continue
                if row["status"]!="within_tolerance":
                    reasons.add("harmonics")
                if (w,a) in bounds:
                    continue
                interior |= u<w<v and b<a<c
                status,orders = _bilinear(bank,nodes,cell,w,a)
                error = _change(orders,row["orders"]) if orders else None
                checks.append(dict(input=row["input"],matrix_error=error,
                                   harmonic_change=row["matrix_change"]))
                if status!="interpolated":
                    reasons.add(status)
                elif error is None or error>tolerance:
                    reasons.add("interpolation")
            if not interior:
                reasons.add("untested")
            cells.append(dict(cell,reasons=sorted(reasons)))
    return dict(schema="os-photonics/order-grid/1",status="unresolved" if any(
        r["reasons"] for r in cells) else "tested",source=bank["source"],
        solver=bank["solver"],geometry=bank["geometry"],harmonics=bank["harmonics"],
        harmonic_tolerance=bank["tolerance"],tolerance=tolerance,max_step_nm=max_step_nm,
        max_step_deg=max_step_deg,cells=cells,knots=[nodes[key] for key in bounds])


def read_grid(table,wavelength_nm,angle_deg):
    w,a = wavelength_nm,angle_deg
    if table["schema"]!="os-photonics/order-grid/1" or not (0<w<math.inf and abs(a)<90):
        raise ValueError("require order grid and valid illumination")
    nodes = {_key(r):r for r in table["knots"]}
    if (w,a) in nodes:
        row = nodes[w,a]
        valid = row["status"]=="within_tolerance"
        return dict(status="exact" if valid else "unresolved",orders=row["orders"] if valid else [],
                    harmonic_change=row["matrix_change"])
    matches = [r for r in table["cells"] if r["wavelength_nm"][0]<=w<=r["wavelength_nm"][1]
               and r["angle_deg"][0]<=a<=r["angle_deg"][1]]
    for cell in matches:
        if not cell["reasons"]:
            status,orders = _bilinear(table,nodes,cell,w,a)
            return dict(status=status,orders=orders,cell=cell)
    return dict(status="unresolved" if matches else "outside",orders=[],cells=matches)


def receive_grid(table, *, lines, axis, half_angle_deg):
    from . import order_meter
    az = table["knots"][0]["input"].get("azimuth_deg",0)
    rows,records = [],[]
    for w,a in dict.fromkeys((r["wavelength_nm"],r["angle_deg"]) for r in lines
                             if r.get("azimuth_deg",0)==az):
        item = read_grid(table,w,a)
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
        reader = read_grid if len(args)==2 else read
        json.dump(reader(table,*args),sys.stdout,allow_nan=False)
