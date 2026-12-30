"""Continuous prism gap optimization for a finite set of evanescent rays."""
from math import asinh, cos, isfinite, log, pi, radians, sinh, sqrt


def optimize(stack, *, source, angles_deg, gap_n, bounds_nm, tolerance_nm=0., run=None):
    """Maximize worst finite-layer absorption for fixed s or p illumination."""
    if run is None:
        from . import solve as run
    low,high = bounds_nm
    if not (isinstance(source,str) and source.strip() and
            set(stack)<=set(("wavelength_nm","polarization","incident_n","substrate_n","layers"))
            and 1<=len(angles_deg)<=64 and 1<=len(stack["layers"])<=128
            and all(isfinite(x) and abs(x)<90 for x in angles_deg)
            and isfinite(gap_n) and gap_n>0 and isfinite(high)
            and 0<=low<=high and 0<=tolerance_nm<=(high-low)/2):
        raise ValueError("expected sourced finite stack, angles and feasible gap range")
    def case(angle,d):
        gap = dict(n=gap_n,thickness_nm=d)
        return dict(stack,task="film",angle_deg=angle,layers=[gap,*stack["layers"]])
    rays = []
    data = run([case(angle,0.) for angle in angles_deg])
    for angle,shot in zip(angles_deg,data):
        r = shot["result"]
        field = r["fields"][0]
        q = complex(*field["q"])
        if q.real!=0 or q.imag<=0 or r["A"]<=0:
            raise ValueError("requires an evanescent gap and positive coating absorption")
        n = r["indices"][0][0]
        y = n*cos(radians(angle))
        z = q
        if stack["polarization"]=="p":
            y = n*n/y
            z = gap_n**2/q
        f = (y-z)/(y+z)
        u = complex(*field["forward_left"])
        if not abs(u)>1e-14:
            raise ValueError("unresolved gap field")
        g = complex(*field["backward_left"])/u
        if not 1e-12<abs(g)<1e12:
            raise ValueError("unresolved downstream reflection")
        h = abs(1+f*(g/abs(g)))**2
        rate = 4*pi*q.imag/stack["wavelength_nm"]
        if h<1e-12 or not isfinite(rate) or rate<=0:
            raise ValueError("ill-conditioned feedback")
        peak = r["A"]*(1+(abs(g)-1)**2/(abs(g)*h))
        if not 0<peak<=1+1e-8:
            raise ValueError("unresolved peak")
        rays.append(dict(angle_deg=angle,center_nm=log(abs(g))/rate,
                         peak=peak,rate_per_nm=rate,h=h))
    def feasible(target):
        a,b = low+tolerance_nm,high-tolerance_nm
        for r in rays:
            if target>r["peak"]:
                return None
            half = 2*asinh(sqrt(r["h"]*(r["peak"]/target-1))/2)/r["rate_per_nm"]
            radius = half-tolerance_nm
            if radius<0:
                return None
            a,b = max(a,r["center_nm"]-radius),min(b,r["center_nm"]+radius)
            if a>b:
                return None
        return a,b
    floor,cap = 0.,min(r["peak"] for r in rays)
    for _ in range(48):
        mid = (floor+cap)/2
        if feasible(mid):
            floor = mid
        else:
            cap = mid
    if not floor>1e-13:
        return dict(status="unresolved",source=source)
    a,b = feasible(floor)
    best = (a+b)/2
    gaps = sorted({best-tolerance_nm,best+tolerance_nm})
    shots = run([case(r["angle_deg"],d) for r in rays for d in gaps])
    audit = []
    for i,item in enumerate(shots):
        r,d = rays[i//len(gaps)],gaps[i%len(gaps)]
        x = r["rate_per_nm"]*(d-r["center_nm"])/2
        predicted = r["peak"]/(1+4*sinh(x)**2/r["h"])
        out = item["result"]
        audit.append(dict(angle_deg=r["angle_deg"],gap_nm=d,A=out["A"],
                          discrepancy=out["A"]-predicted,balance_error=out["balance_error"]))
    err = max(max(abs(r["discrepancy"]),abs(r["balance_error"])) for r in audit)
    return dict(source=source,stack=stack,gap_n=gap_n,bounds_nm=bounds_nm,
                tolerance_nm=tolerance_nm,status="sampled" if err<1e-9*floor else "unresolved",
                rays=rays,gap_nm=best,worst_bracket=[floor,cap],checks=audit)
