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
