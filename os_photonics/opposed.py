"""Phase-averaged optical and heat readout of fixed opposed pupils."""
from math import fsum, isfinite, prod, hypot


def sample(device):
    """Return four quadrature responses for the same incoming powers."""
    from . import solve
    from .subcell import quarter_grid
    if device["task"]!="linefocus" or not device.get("opposed_pupil"):
        raise ValueError("expected two fixed pupils")
    def rotated(c,s):
        bins = []
        for entry in device["opposed_pupil"]:
            x,y = entry["amplitude"]
            bins.append(dict(entry,amplitude=[c*x-s*y,s*x+c*y]))
        return dict(device,opposed_pupil=bins)
    queries = [rotated(c,s) for c,s in [(1,0),(0,1),(-1,0),(0,-1)]]
    rows,geometry = [],None
    for outcome in solve(queries):
        r = outcome["result"]
        if r["status"]!="converged":
            raise ValueError("unresolved opposed illumination")
        grid = quarter_grid(r["heat"])["grid"]
        density = grid.pop("generation_W_m3")
        if geometry is not None and geometry!=grid:
            raise ValueError("inconsistent source meshes")
        geometry = grid
        watts = [x*prod(grid["spacing_m"]) for x in density]
        row = [r[k] for k in ("forward_out_W","backward_out_W","collected_W")]
        rows.append(row+watts)
    # All outputs are quadratic in fields. For fixed pupils their only
    # phase-dependent terms are the first sine and cosine harmonics.
    coeff = [[fsum(v)/4,(v[0]-v[2])/2,(v[1]-v[3])/2] for v in zip(*rows)]
    mismatch = fsum(abs((a+c)-(b+d))/4 for a,b,c,d in zip(*rows))
    return dict(device=device,grid=geometry,forward_W=coeff[0],backward_W=coeff[1],
                collected_W=coeff[2],cells_W=coeff[3:],quadrature_mismatch_W=mismatch)


def average(packet, moment, *, source):
    """Moment = [mean cosine, mean sine] of the extra opposing phase."""
    c,s = moment
    if not (isfinite(c) and isfinite(s) and hypot(c,s)<=1+1e-14
            and isinstance(source,str) and source.strip()):
        raise ValueError("expected sourced first moment inside the unit disk")
    device,grid = packet["device"],packet["grid"]
    if (device["task"]!="linefocus" or not device.get("opposed_pupil") or
            len(packet["cells_W"])!=prod(grid["shape"]) or grid["frame"]!="bench" or
            not all(isfinite(x) and x>0 for x in grid["spacing_m"])):
        raise ValueError("invalid phase response")
    def project(row):
        a,b,d = row
        value = fsum((a,b*c,d*s))
        if not isfinite(value) or value<0:
            raise ValueError("unresolved projected power")
        return value
    cells = list(map(project,packet["cells_W"]))
    front,back,detector = [project(packet[k]) for k in ("forward_W","backward_W","collected_W")]
    total = fsum(cells)
    volume = prod(grid["spacing_m"])
    return dict(source=source,moment=moment,illumination_source=device["source"],
                grid=dict(grid,generation_W_m3=[v/volume for v in cells]),
                absorbed_W=total,forward_out_W=front,backward_out_W=back,collected_W=detector,
                balance_error_W=device["power_W"]-front-back-total,
                quadrature_mismatch_W=packet["quadrature_mismatch_W"])


def shutter(packet, motion):
    """Extra path on the opposed pupil. Powers are weighted exposure means."""
    from . import solve
    from math import cos, sin
    if (motion.get("task")!="piston" or
            motion["wavelength_nm"]!=packet["device"]["device"]["wavelength_nm"]):
        raise ValueError("require a matched vacuum wavelength and a piston history")
    result = solve(motion)["result"]
    if result["status"]=="unresolved":
        return result
    nominal = result.get("nominal",result)
    x,y = nominal["coherence"]
    t = motion["theta_rad"]
    moment = [x*cos(t)-y*sin(t),x*sin(t)+y*cos(t)]
    if result["status"]=="outer_only" and "coherence_radius" not in result:
        # Clock extrema bound a scalar quadrature. Rotate by -pi/2 to
        # get Im(exp(i theta) C) as a second scalar, using the same clock.
        from math import pi
        angle = t-pi/2
        if abs(angle)>1e8:
            return dict(status="unresolved",reason="phase_precision")
        other = solve(dict(motion,theta_rad=angle))["result"]
        if other["status"]!="outer_only":
            return dict(status="unresolved",reason="missing_complex_bound")
        dx,dy = [max(abs(2*u-1-v) for u in q["fractions"][0])
                 for q,v in zip((result,other),moment)]
        result["coherence_radius"] = hypot(dx,dy)
    mean = average(packet,moment,source=motion["source"])
    response = dict(status=result["status"],motion=motion,nominal=mean,
                    complex_radius=result.get("coherence_radius",0.))
    if result["status"]=="outer_only":
        # For total heat add signed coefficients before taking the norm.
        def bounds(row):
            a,b,d = row
            r = hypot(b,d)
            center = a+b*moment[0]+d*moment[1]
            pad = r*response["complex_radius"]
            return [max(0.,a-r,center-pad),min(a+r,center+pad)]
        total = [fsum(col) for col in zip(*packet["cells_W"])]
        response["ranges_W"] = {k:bounds(packet[k]) for k in
                                ("forward_W","backward_W","collected_W")}
        response["ranges_W"].update(absorbed_W=bounds(total),
                                    cells_W=[bounds(row) for row in packet["cells_W"]])
    return response


def linear_readout(packet, motion, *, source, forward=0., backward=0., collected=0.,
                   cells=None):
    """Project a signed sum in watts onto one common mirror history."""
    from math import atan2
    from . import solve
    if motion.get("task")!="piston" or (
            motion["wavelength_nm"]!=packet["device"]["device"]["wavelength_nm"]):
        raise ValueError("expected a piston at the optical wavelength")
    n = len(packet["cells_W"])
    if cells is None:
        cells = [0.]*n
    if (not isinstance(source,str) or not source.strip() or len(cells)!=n or
            not all(map(isfinite,[forward,backward,collected,*cells]))):
        raise ValueError("expected finite signed coefficients and output provenance")
    # Form the weighted cross term before optimizing a timing offset.
    a,b,d = [fsum([forward*packet["forward_W"][j],backward*packet["backward_W"][j],
                   collected*packet["collected_W"][j],
                   *(w*r[j] for w,r in zip(cells,packet["cells_W"]))]) for j in range(3)]
    r = hypot(b,d)
    phi = motion["theta_rad"]-atan2(d,b)
    if not isfinite(r) or abs(phi)>1e8:
        raise ValueError("unresolved projection")
    out = solve(dict(motion,theta_rad=phi))["result"]
    if out["status"]=="unresolved":
        return out
    # The piston returns the positive-port fraction (1+cos)/2.
    values = out["fractions"][0]
    if out["status"]=="integrated":
        values = [values,values]
    interval = [a+r*(2*x-1) for x in values]
    if not all(map(isfinite,interval)):
        raise ValueError("unresolved response")
    return dict(source=source,coefficients_W=[a,b,d],range_W=interval,
                status=out["status"],linear_extrema_s=out.get("extrema_s"))
