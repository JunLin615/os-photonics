"""Pair independent phase observations with passive point powers at use time."""
import cmath
import csv
import io
import json
import math
import sys
from . import solve as kernel
from .spectra import read_spectrum


def _number(value):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError("finite number required")
    return value


def _key(row):
    w, a = _number(row["wavelength_nm"]), _number(row["angle_deg"])
    p, out, q = row["polarization"], row["output"], row["quantity"]
    if w <= 0 or abs(a) >= 90 or p not in ("s","p") or out not in ("s","p") or q not in ("R","T"):
        raise ValueError("expected a signed incidence and one polarized R/T channel")
    return w, a, p, out, q


def _context(data):
    if data["kind"] not in ("synthetic", "measured", "fitted", "calculated"):
        raise ValueError("unknown evidence kind")
    keys = ("specimen", "side", "basis", "planes")
    for key in (*keys, "source", "instrument"):
        if not isinstance(data[key], str) or not data[key].strip():
            raise ValueError(f"missing {key}")
    return tuple(data[key] for key in keys)


def records(*, power_csv, power, phase_csv, phase):
    """Parse two UTF-8 CSV texts. All errors are absolute bounds."""
    meta = {k:power[k] for k in ("side", "basis", "planes")}
    spectrum = read_spectrum(power_csv.encode(), passive_bounds=True,
                             **{k:v for k,v in power.items() if k not in meta})
    columns = "wavelength_nm angle_deg polarization output quantity phase_rad error_rad extra_opl_nm".split()
    reader = csv.DictReader(io.StringIO(phase_csv, newline=""), strict=True)
    if sorted(reader.fieldnames or []) != sorted(columns):
        raise ValueError("invalid phase CSV columns")
    rows = []
    for row in reader:
        if None in row or None in row.values():
            raise ValueError("ragged phase record")
        for k in ("wavelength_nm","angle_deg","phase_rad","error_rad","extra_opl_nm"):
            row[k] = float(row[k])
        rows.append(dict(row, line=reader.line_num))
    return register(spectrum=dict(spectrum, **meta), phase=dict(phase, rows=rows))


def register(*, spectrum, phase):
    """Keep unmatched rows. Link only exact observations, without interpolation."""
    if _context(spectrum) != _context(phase):
        raise ValueError("specimen, side, basis and target planes must agree")
    if spectrum.get("passive_bounds") is not True or "comparison" in spectrum:
        raise ValueError("expected passive spectrum without comparison")
    convention = phase["time"]
    if convention not in ("-iwt","+iwt"):
        raise ValueError("declare phase time convention")
    phases = {}
    for i, row in enumerate(phase["rows"]):
        key = _key(row)
        error = _number(row["error_rad"])
        if key in phases or error < 0:
            raise ValueError("ambiguous or negative phase uncertainty")
        raw = _number(row["phase_rad"])
        phi = (raw if convention == "-iwt" else -raw) - math.tau*_number(row["extra_opl_nm"])/key[0]
        phases[key] = dict(phase_row=i, phase_rad=math.remainder(phi, math.tau), error_rad=error)

    rows = spectrum["rows"]
    powers = {}
    if spectrum.get("resolved_outputs", False):
        if "common_scale" in spectrum or not rows:
            raise ValueError("need resolved rows without common scale")
        seen = set()
        for i, row in enumerate(rows):
            cells = {}
            if "R" in row or "T" in row:
                raise ValueError("separate output powers required")
            for q in ("R","T"):
                for out in ("s","p"):
                    field = q+"_"+out
                    if field in row:
                        key = _key(dict(row, output=out, quantity=q))
                        lo, hi = map(_number, row[field])
                        if not 0 <= lo <= hi <= 1:
                            raise ValueError("expected passive intervals")
                        cells[key] = lo, hi
            floor = math.fsum(v[0] for v in cells.values())
            if not cells or floor > 1 or key[:3] in seen:
                raise ValueError("missing, repeated or inconsistent resolved input")
            seen.add(key[:3])
            for k, (lo, hi) in cells.items():
                powers[k] = dict(power_rows=[i], fraction=[lo, min(hi, lo+(1-floor))])
    else:
        # Project using the same mean and passive R+T constraints as the power reader.
        tests = []
        for i, row in enumerate(rows):
            if row["polarization"] == "unpolarized":
                continue
            for q in ("R","T"):
                if q in row:
                    k = _key(dict(row, output=row["polarization"], quantity=q))
                    if k not in powers:
                        tests.append(dict(wavelength_nm=k[0], angle_deg=k[1], polarization=k[2],
                                          band=str(len(tests)), power_W=1))
                    powers.setdefault(k, dict(power_rows=[]))["power_rows"].append(i)
        if tests:
            bounds = kernel(dict(task="beam", spectrum=spectrum, rays=tests,
                                 source="unit projections", summary=True))["result"]["bands"]
            for i, (k, data) in enumerate(powers.items()):
                data["fraction"] = bounds[str(i)]["reflected_W" if k[-1]=="R" else "transmitted_W"]
    channels = []
    for k, data in powers.items():
        channels.append(dict(wavelength_nm=k[0], angle_deg=k[1], polarization=k[2], output=k[3],
                             quantity=k[4], **data, phase=phases.pop(k, None)))
    return dict(spectrum=spectrum, phase=phase, channels=channels,
                unused_phase_rows=[p["phase_row"] for p in phases.values()])


def _fringe(interval, phase, ray):
    # |r + x exp(i phi)|^2 is convex in x, affine in cos(phi-arg r).
    power = _number(ray["power_W"])
    if power <= 0:
        raise ValueError("incident watts must be positive")
    re, im = map(_number, ray["reference_sqrt_W"])
    r = complex(re, im)
    a, b = (math.sqrt(power*f) for f in interval)
    delta = abs(math.remainder(phase["phase_rad"]-cmath.phase(r), math.tau)) if phase else 0.
    width = phase["error_rad"] if phase else math.pi
    near, far = max(0., delta-width), min(math.pi, delta+width)
    def watts(x, theta):
        return (x-abs(r))**2 + 4*x*abs(r)*math.cos(theta/2)**2 if theta < math.pi else (x-abs(r))**2
    x = min(b, max(a, -abs(r)*math.cos(far)))
    return [watts(x, far), max(watts(a, near), watts(b, near))]


def receive(*, table, rays):
    """Independent exposures at a common calibrated signal/reference combiner."""
    index = {_key(row):row for row in table["channels"]}
    if not rays:
        raise ValueError("expected rays")
    samples = []
    missing = dict(no_power=0., no_phase=0., paired=0.)
    for ray in rays:
        key = _key(ray)
        row = index.get(key)
        phase = row and row["phase"]
        state = "no_power" if not row else "no_phase" if phase is None else "paired"
        interval = row["fraction"] if row else [0., 1.]
        value = _fringe(interval, phase, ray)
        missing[state] += ray["power_W"]
        samples.append(dict(status=state, fringe_W=value, fraction=interval, phase=phase))
    return dict(samples=samples, incident_W=missing,
                fringe_W=[math.fsum(v) for v in zip(*(s["fringe_W"] for s in samples))])


def _cross(a,b):
    """Polar sector enclosing conj(a)*b in flux coordinates."""
    lo,hi = (math.sqrt(x*y) for x,y in zip(a["fraction"],b["fraction"]))
    if not a["phase"] or not b["phase"]:
        return lo,hi,0.,math.pi
    centre = b["phase"]["phase_rad"]-a["phase"]["phase_rad"]
    width = min(math.pi, a["phase"]["error_rad"]+b["phase"]["error_rad"])
    return lo,hi,centre,width


def _projection(sector, direction):
    lo,hi,angle,width = sector
    delta = abs(math.remainder(angle+direction, math.tau))
    lower = math.cos(min(math.pi,delta+width))
    upper = math.cos(max(0.,delta-width))
    return min(lo*lower,hi*lower),max(lo*upper,hi*upper)


def _overlap(sectors):
    # Fixed phasors sum to a point. Independent free circles sum to an
    # annulus by the polygon inequality. Relax uncertain sectors outwards.
    fixed = 0j
    free = []
    exact = True
    for lo,hi,angle,width in sectors:
        if hi==0:
            continue
        if width==0 and lo==hi:
            fixed += cmath.rect(lo,angle)
        else:
            free.append((lo,hi))
            exact &= width==math.pi and lo==hi
    outer = math.fsum(hi for lo,hi in free)
    inner = max([0.]+[lo-(outer-hi) for lo,hi in free])
    return max(0.,abs(fixed)-outer,inner-abs(fixed)),abs(fixed)+outer,exact


def joint(*, table, wavelength_nm, angle_deg, incident_sqrt_W):
    """Check contractivity and bound coherent R and T for one resolved observation."""
    if table["spectrum"].get("resolved_outputs") is not True:
        raise ValueError("joint test requires power-resolved s,p output rows")
    if _number(wavelength_nm)<=0 or abs(_number(angle_deg))>=90 or set(incident_sqrt_W)!={"s","p"}:
        raise ValueError("require positive wavelength, signed incidence and s,p waves")
    def wave(pair):
        re,im = map(_number,pair)
        return complex(re,im)
    x,y = [wave(incident_sqrt_W[p]) for p in "sp"]
    power = abs(x)**2+abs(y)**2
    if not math.isfinite(power) or power<=0:
        raise ValueError("require positive finite incident power")
    index = {_key(r):r for r in table["channels"]}
    missing,unknown = [],[]
    rows = []
    for q in ("R","T"):
        for out in "sp":
            row = []
            for p in "sp":
                key = wavelength_nm,angle_deg,p,out,q
                label = q+"_"+out+"_"+p
                if key not in index:
                    missing.append(label)
                a = index.get(key,dict(fraction=[0.,1.],phase=None))
                if a["fraction"][1]>0 and not a["phase"]:
                    unknown.append(label)
                row.append(a)
            rows.append(row)
    norms = [[math.fsum(row[j]["fraction"][k] for row in rows) for k in range(2)]
             for j in range(2)]
    sectors = [_cross(a,b) for a,b in rows]
    lower,upper,exact = _overlap(sectors)
    limit = math.sqrt(max(0.,1-norms[0][0])*max(0.,1-norms[1][0]))
    # Necessary outer bounds on Re(conj(x)*y*overlap) via passive disk.
    direction = cmath.phase(x.conjugate()*y)
    projections = [_projection(s,direction) for s in sectors]
    lower = max(lower,math.fsum(a for a,b in projections),-math.fsum(b for a,b in projections))
    eps = 64*math.ulp(1.)
    status = "unresolved"
    if lower>limit+eps:
        status = "incompatible"
    elif all(lo==hi for lo,hi in norms) and exact:
        if lower<limit-eps or lower==limit==0:
            status = "compatible"
    result = dict(status=status, no_power=missing, no_phase=unknown, incident_W=power,
                  overlap_abs=[lower,upper], passive_limit=limit)
    if status=="incompatible":
        return result

    def bounds(ids):
        rest = set(range(4))-set(ids)
        lo = max(math.fsum(projections[i][0] for i in ids),
                 -limit-math.fsum(projections[i][1] for i in rest))
        hi = min(math.fsum(projections[i][1] for i in ids),
                 limit-math.fsum(projections[i][0] for i in rest))
        def watts(k,v):
            base = math.fsum(abs(z)**2*rows[i][j]["fraction"][k]
                             for i in ids for j,z in enumerate((x,y)))
            return max(0.,min(power,base+2*abs(x)*abs(y)*v))
        return watts(0,lo),watts(1,hi)

    r,t,total = bounds([0,1]),bounds([2,3]),bounds(range(4))
    if max(r[0]+t[0]-total[1],total[0]-r[1]-t[1])>eps*power:
        return dict(result,status="incompatible")
    def interval(a,b):
        return [min(a,b),max(a,b)]
    result.update(reflected_W=interval(max(r[0],total[0]-t[1]),min(r[1],total[1]-t[0])),
                  transmitted_W=interval(max(t[0],total[0]-r[1]),min(t[1],total[1]-r[0])),
                  outgoing_W=interval(max(total[0],r[0]+t[0]),min(total[1],r[1]+t[1])))
    return result


def example():
    base = dict(specimen="plate", side="front", basis="tangential sp", planes="faces", kind="synthetic")
    return dict(power=dict(base, instrument="meter", source="synthetic power",
                           wavelength_unit="um", power_unit="percent"),
                power_csv="wavelength,angle_deg,polarization,R,abs_error_R\n0.6,30,s,25,0\n0.6,30,p,25,0\n",
                phase=dict(base, instrument="interferometer", source="synthetic phase", time="+iwt"),
                phase_csv="wavelength_nm,angle_deg,polarization,output,quantity,phase_rad,error_rad,extra_opl_nm\n"
                          "600,30,s,s,R,1.5707963267948966,0,150\n")


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else records(**json.load(sys.stdin)),
                     allow_nan=False))
