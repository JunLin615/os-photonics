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
                            change_V_m=de,change_A_m=dh,
                            resolved=de<=tolerance_V_m and dh<=tolerance_A_m))
    ok = row["status"]=="within_tolerance" and all(s["resolved"] for s in samples)
    return dict(status="within_tolerance" if ok else "unresolved",samples=samples,
                side=side,order_status=row["status"],harmonics=bank["harmonics"])


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as f:
        json.dump(read(json.load(f),**json.load(sys.stdin)),sys.stdout,allow_nan=False)
