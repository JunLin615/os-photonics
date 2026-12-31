"""Read trusted order-bank/1 exterior spectra with the standard library."""
import cmath
import json
import math
import sys


def _real(value):
    if type(value) not in (int,float) or not math.isfinite(value):
        raise ValueError("require finite real numbers")
    return value


def _field(rows,side,drive,wave,point):
    x,y,d = point
    e,h = [0j]*3,[0j]*3
    for row in rows:
        if row["side"]!=side:
            continue
        a,b = row["K"]
        q = complex(*row["q"])
        phase = cmath.exp(2j*math.pi/wave*(a*x+b*y+q*(d if side=="T" else -d)))
        u,v = [phase*sum(complex(*z)*w for z,w in zip(r,drive)) for r in row["xy_ps"]]
        z = -(a*u+b*v)/q
        for i,(electric,magnetic) in enumerate(zip((u,v,z),(b*z-q*v,q*u-a*z,a*v-b*u))):
            e[i] += electric
            h[i] += magnetic/376.730313
    return e,h


def read(bank, *, wavelength_nm, angle_deg, side, ps_V_m, points_nm,
         tolerance_V_m, tolerance_A_m, azimuth_deg=0):
    """Evaluate outgoing-only fields at [x,y,outward distance] from the chosen face."""
    if (bank["schema"]!="os-photonics/order-bank/1" or bank["solver"]!="crossed"
            or side not in ("R","T") or not points_nm or len(ps_V_m)!=2
            or min(_real(tolerance_V_m),_real(tolerance_A_m))<0):
        raise ValueError("expected crossed table, side R/T, p,s drive, points and tolerances")
    drive = [complex(_real(a),_real(b)) for a,b in ps_V_m]
    key = (_real(wavelength_nm),_real(angle_deg),_real(azimuth_deg))
    def match(node):
        return (node["wavelength_nm"],node.get("angle_deg",0),node.get("azimuth_deg",0))==key
    found = [r for r in bank["nodes"] if match(r["input"])]
    if not found or "exterior_fields" not in found[0]:
        return dict(status="missing",samples=[])
    row, = found
    samples = []
    def pairs(v):
        return [[z.real,z.imag] for z in v]
    for point in points_nm:
        if len(point)!=3 or not all(math.isfinite(_real(x)) for x in point) or point[2]<0:
            raise ValueError("require x,y and nonnegative outward distance in nm")
        (u,v),(e,h) = [_field(r,side,drive,wavelength_nm,point) for r in row["exterior_fields"]]
        de,dh = [math.hypot(*(abs(a-b) for a,b in zip(p,q))) for p,q in ((u,e),(v,h))]
        flux = .5*(e[0]*h[1].conjugate()-e[1]*h[0].conjugate()).real
        samples.append(dict(point_nm=point,E_V_m=pairs(e),H_A_m=pairs(h),flux_z_W_m2=flux,
                            coarse_E_V_m=pairs(u),coarse_H_A_m=pairs(v),
                            change_V_m=de,change_A_m=dh,
                            resolved=de<=tolerance_V_m and dh<=tolerance_A_m))
    ok = row["status"]=="within_tolerance" and all(s["resolved"] for s in samples)
    return dict(status="within_tolerance" if ok else "unresolved",samples=samples,
                side=side,order_status=row["status"],harmonics=bank["harmonics"])


def _blend(table,cell,key):
    from itertools import product
    from .order_spectrum import _FIELDS, _key, _id
    fields = _FIELDS[:3 if "azimuth_deg" in cell else 2]
    spans = [cell[k] for k in fields]
    t = [(x-a)/(b-a) for x,(a,b) in zip(key,spans)]
    weights = [math.prod(row) for row in product(*[(1-x,x) for x in t])]
    lookup = {_key(r,fields):r for r in table["knots"]}
    rows = [lookup[k] for k in product(*spans)]
    w,angle,azimuth = key
    base = rows[0]["input"]
    g = table["geometry"]
    px = g["period_nm"]
    py = g.get("period_y_nm",px)
    tangent = base.get("incident_n",1)*math.sin(math.radians(angle))
    phi = math.radians(azimuth)
    result = []
    for level in (0,1):
        nodes = [{_id(o):o for o in r["exterior_fields"][level]} for r in rows]
        orders = []
        for side,m,n in nodes[0]:
            a = tangent*math.cos(phi)+m*w/px
            b = tangent*math.sin(phi)+n*w/py
            index = base.get("incident_n" if side=="R" else "substrate_n",1)
            q = cmath.sqrt(index**2-a*a-b*b)*(-1 if side=="R" else 1)
            matrices = [node[side,m,n]["xy_ps"] for node in nodes]
            xy = [[[math.fsum(tensor[i][j][k]*weight for tensor,weight in zip(matrices,weights))
                    for k in range(2)] for j in range(2)] for i in range(2)]
            orders.append(dict(side=side,m=m,n=n,K=[a,b],q=[q.real,q.imag],xy_ps=xy))
        result.append(orders)
    return result


def reduce_grid(bank, *, tolerance_xy, **options):
    """Check both truncations' tangential transfer matrices at held illuminations."""
    from .order_spectrum import reduce_grid as reduce_orders, _key, _FIELDS, _id
    if (_real(tolerance_xy)<0 or bank["solver"]!="crossed"
            or any("exterior_fields" not in row for row in bank["nodes"])):
        raise ValueError("require crossed exterior fields and nonnegative tolerance_xy")
    # Check possible interior cutoffs through the finest retained order.
    table = reduce_orders(dict(bank,harmonics=[bank["harmonics"][-1]]),**options)
    table.update(harmonics=bank["harmonics"],tolerance_xy=tolerance_xy)
    lookup = {_key(row,_FIELDS):row for row in bank["nodes"]}
    for cell in table["cells"]:
        if cell["reasons"]:
            continue
        for check in cell["checks"]:
            key = _key(check,_FIELDS)
            held = lookup[key]["exterior_fields"]
            errors = []
            for approx,actual in zip(_blend(table,cell,key),held):
                truth = {_id(o):o["xy_ps"] for o in actual}
                errors.append(max(abs(complex(*o["xy_ps"][i][j])-complex(*truth[_id(o)][i][j]))
                                  for o in approx for i in range(2) for j in range(2)))
            check["xy_errors"] = errors
            if max(errors)>tolerance_xy and "exterior" not in cell["reasons"]:
                cell["reasons"].append("exterior")
                table["status"] = "unresolved"
    return table


def read_grid(table, **request):
    """Compute outgoing E,H with tested interpolated or original boundary coefficients."""
    from .order_spectrum import read_grid as read_orders, _key, _FIELDS
    if "tolerance_xy" not in table:
        raise ValueError("require near-field grid with held exterior checks")
    key = tuple(_real(request.get(k,0)) for k in _FIELDS)
    result = read_orders(table,*key)
    status = result["status"]
    if status=="exact":
        row, = [row for row in table["knots"] if _key(row,_FIELDS)==key]
    elif status=="interpolated":
        row = dict(input=dict(zip(_FIELDS,key)),status="within_tolerance",
                   exterior_fields=_blend(table,result["cell"],key))
    else:
        return dict(status=status,samples=[],evidence=result)
    bank = dict(schema="os-photonics/order-bank/1",solver="crossed",
                harmonics=table["harmonics"],nodes=[row])
    return dict(read(bank,**request),method=status,evidence=result.get("cell"))


def receive(table, *, wavelength_nm, beams, side, pixels, samples_per_axis,
            tolerance_V_m, tolerance_A_m, tolerance_W):
    """Coherent outward flux on parallel finite windows, including evanescent orders."""
    n = samples_per_axis
    if (type(n) is not int or n<1 or _real(tolerance_W)<0 or not pixels or not beams
            or side not in ("R","T")):
        raise ValueError("require beams, side, windows, positive sampling and nonnegative tolerance")
    points,areas = [],[]
    for pixel in pixels:
        if set(pixel)!={"center_nm","size_nm"}:
            raise ValueError("require center_nm and size_nm")
        x,y,d = map(_real,pixel["center_nm"])
        a,b = map(_real,pixel["size_nm"])
        if min(a,b)<=0 or d<0:
            raise ValueError("require positive window and outward distance >= 0")
        areas.append(a*b*1e-18)
        for k in (n,2*n):
            points.extend([[x+a*((i+.5)/k-.5),y+b*((j+.5)/k-.5),d]
                           for j in range(k) for i in range(k)])
    runs = [read_grid(table,wavelength_nm=wavelength_nm,side=side,points_nm=points,
                      tolerance_V_m=tolerance_V_m,tolerance_A_m=tolerance_A_m,**beam)
            for beam in beams]
    checks = [{k:v for k,v in run.items() if k!="samples"} for run in runs]
    if any(not run["samples"] for run in runs):
        return dict(status="unresolved",checks=checks,pixels=None)

    def flux(group,prefix):
        def total(key,index):
            return sum(complex(*s[prefix+key][index]) for s in group)
        value = (total("E_V_m",0)*total("H_A_m",1).conjugate()
                 -total("E_V_m",1)*total("H_A_m",0).conjugate()).real/2
        return value if side=="T" else -value

    samples = zip(*(r["samples"] for r in runs))
    readings = []
    for area in areas:
        low = [next(samples) for _ in range(n*n)]
        high = [next(samples) for _ in range(4*n*n)]
        power,spatial,harmonic = [area*math.fsum(flux(g,prefix) for g in groups)/len(groups)
                                  for groups,prefix in ((high,""),(low,""),(high,"coarse_"))]
        readings.append(dict(signed_W=power,spatial_change_W=abs(power-spatial),
                             harmonic_change_W=abs(power-harmonic),
                             resolved=max(abs(power-spatial),abs(power-harmonic))<=tolerance_W))
    ok = all(r["status"]=="within_tolerance" for r in runs) and all(p["resolved"] for p in readings)
    return dict(status="within_tolerance" if ok else "unresolved",checks=checks,pixels=readings,
                side=side,wavelength_nm=wavelength_nm,source=table["source"])


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as f:
        json.dump(read(json.load(f),**json.load(sys.stdin)),sys.stdout,allow_nan=False)
