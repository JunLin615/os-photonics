"""Portable complex receive modes for a supported finite array. Reader uses only stdlib."""
from bisect import bisect_left
from copy import deepcopy
from itertools import product
import json
import math
import sys

_KEYS = ("gap_nm", "angle_deg", "azimuth_deg", "wavelength_nm")
_FRAME = dict(kind="supported_modes_v1", basis=["p", "s"], phase="exp(-iwt)",
              origin_nm=[0, 0, 0], units="sqrt(W) at each receive irradiance", incident="+z")


def _numbers(values):
    return all(type(x) in (float, int) and math.isfinite(x) for x in values)


def _point(point):
    if set(point) != set(_KEYS) or not _numbers(point.values()):
        raise ValueError("expected four finite coordinates")
    return tuple(point[k] for k in _KEYS)


def _axes(axes):
    if set(axes) != set(_KEYS):
        raise ValueError("need gap, incidence, azimuth and wavelength axes")
    grid = [axes[k] for k in _KEYS]
    for a in grid:
        if not a or not _numbers(a) or a != sorted(set(a)):
            raise ValueError("axes must be strictly increasing finite lists")
    if grid[0][0] < 0 or max(map(abs, grid[1])) >= 90 or grid[3][0] <= 0:
        raise ValueError("invalid gap, angle or wavelength")
    return grid


def _samples(request, gap, angle, azimuth, wavelengths):
    from .cubepolar import build
    case = dict(request, support=dict(request["support"], gap_nm=gap),
                angle_deg=angle, azimuth_deg=azimuth)
    bank = build(case, wavelengths_nm=wavelengths)
    for rows in zip(*(channel["rows"] for channel in bank["channels"])):
        yield [dict(status="computed", mode=r["mode_row_sqrt_W"])
               if r["status"] == "computed" else
               dict(status=r["status"], reason=r.get("error", r.get("reason")))
               for r in rows]


def _pair(z):
    return [z.real, z.imag]


def _vector(row):
    if len(row) != 2 or any(len(z) != 2 or not _numbers(z) for z in row):
        raise ValueError("expected two finite complex pairs")
    return tuple(complex(*z) for z in row)


def _corners(grid, coords):
    corners = [(0, 1.)]
    for a, x in zip(grid, coords):
        if not a[0] <= x <= a[-1]:
            return []
        i = bisect_left(a, x)
        if a[i] == x:
            terms = [(i, 1.)]
        else:
            w = (x-a[i-1])/(a[i]-a[i-1])
            terms = [(i-1, 1-w), (i, w)]
        corners = [(j*len(a)+k, p*q) for j,p in corners for k,q in terms]
    return corners


def read(table, point):
    """Cartesian multilinear interpolation in the analytic local p,s frame."""
    if table["frame"] != _FRAME:
        raise ValueError("unregistered frame")
    grid = _axes(table["axes"])
    nodes = table["nodes"]
    count = len(table["request"]["support"]["collections"])
    if len(nodes) != math.prod(map(len, grid)):
        raise ValueError("wrong node count")
    corners = _corners(grid, _point(point))
    result = []
    for i in range(count):
        missing = [j for j,w in corners if nodes[j][i]["status"] != "computed"]
        if not corners or missing:
            result.append(dict(status="missing_node" if missing else "outside_domain",
                               missing=missing))
            continue
        modes = [(w, _vector(nodes[j][i]["mode"])) for j,w in corners]
        row = [_pair(sum(w*v[k] for w,v in modes)) for k in range(2)]
        result.append(dict(status="computed", mode=row))
    return dict(point=point, corners=corners, channels=result)


def reduce(request, axes, held, refined_subdivision=None):
    """Solve only the training lattice and separately nominated off-grid checks."""
    grid = _axes(axes)
    if (not request["support"].get("collections") or "gap_nm" in request["support"]
            or "glass_pupil" in request["support"] or {"angle_deg","azimuth_deg"} & request.keys()):
        raise ValueError("use support.collections and supply gap and angles only as axes")
    points = [_point(p) for p in held]
    if len(set(points)) != len(points) or any(len(_corners(grid,p)) < 2 for p in points):
        raise ValueError("reserve distinct in-domain off-grid checks")
    if refined_subdivision is not None and (
            type(refined_subdivision) is not int or refined_subdivision <= request.get("subdivision",1)
            or not points):
        raise ValueError("use a finer integer subdivision and supply holdouts")
    nodes = []
    for g, a, b in product(*grid[:3]):
        nodes.extend(_samples(request, g, a, b, grid[3]))
    table = dict(frame=deepcopy(_FRAME), axes=deepcopy(axes), request=deepcopy(request),
                 nodes=nodes, validation=[])
    for p in points:
        direct, = _samples(request, *p[:3], [p[3]])
        point = dict(zip(_KEYS,p))
        prediction = read(table, point)
        for r, d in zip(prediction["channels"], direct):
            r["direct"] = d
            if r["status"] == d["status"] == "computed":
                delta = [x-y for x,y in zip(_vector(r["mode"]), _vector(d["mode"]))]
                r["operator_error_sqrt_W"] = math.hypot(*map(abs,delta))
        if refined_subdivision is not None:
            table["refined_subdivision"] = refined_subdivision
            fine, = _samples(dict(request,subdivision=refined_subdivision), *p[:3], [p[3]])
            for r,d,f in zip(prediction["channels"], direct, fine):
                r["refined"] = f
                if d["status"] == f["status"] == "computed":
                    delta = [x-y for x,y in zip(_vector(d["mode"]), _vector(f["mode"]))]
                    r["mesh_change_sqrt_W"] = math.hypot(*map(abs,delta))
        table["validation"].append(prediction)
    return table


def receive(table, rays):
    """Coherent angular sum at fixed gap and wavelength. Compare held-only sums."""
    if not rays or len({(r["point"]["gap_nm"], r["point"]["wavelength_nm"]) for r in rays}) != 1:
        raise ValueError("one nonempty monochromatic group per gap")
    checks = {_point(v["point"]):v["channels"] for v in table["validation"]}
    predictions = [read(table,r["point"]) for r in rays]
    fields = [_vector(r["amplitudes_ps"]) for r in rays]
    output = []
    for i, c in enumerate(table["request"]["support"]["collections"]):
        receiver = c["receive"]
        def measure(rows):
            missing = [j for j,r in enumerate(rows) if r["status"] != "computed"]
            if missing:
                return dict(status="incomplete", missing_rays=missing)
            signal = sum(sum(x*y for x,y in zip(_vector(r["mode"]), v))
                         for r,v in zip(rows,fields))
            ref = complex(*receiver["reference_sqrt_W"])
            beat = [2*(signal.conjugate()*ref*complex(math.cos(t),math.sin(t))).real
                    for t in receiver["phase_rad"]]
            return dict(status="computed", signal_sqrt_W=_pair(signal),
                        signal_W=abs(signal)**2, balanced_W=beat)

        pred = measure([p["channels"][i] for p in predictions])
        direct = measure([checks[_point(r["point"])][i]["direct"]
                          if _point(r["point"]) in checks else dict(status="not_held")
                          for r in rays])
        result = dict(prediction=pred, held=direct)
        if pred["status"] == direct["status"] == "computed":
            result.update(signal_delta_W=pred["signal_W"]-direct["signal_W"],
                          balanced_delta_W=[x-y for x,y in zip(pred["balanced_W"],direct["balanced_W"])])
        if "refined_subdivision" in table:
            result["refined"] = measure([checks[_point(r["point"])][i]["refined"]
                                         if _point(r["point"]) in checks else dict(status="not_held")
                                         for r in rays])
        output.append(result)
    return dict(channels=output, samples=predictions)


def expose(table, groups):
    """Mix independent exposures after coherent detection within each group."""
    if not groups or not _numbers(g["weight"] for g in groups) or any(g["weight"] <= 0 for g in groups):
        raise ValueError("use positive finite exposure weights")
    weights = [g["weight"] for g in groups]
    if abs(math.fsum(weights)-1) > 1e-12:
        raise ValueError("exposure weights must sum to one")
    runs = [receive(table,g["rays"])["channels"] for g in groups]
    channels = []
    for rows in zip(*runs):
        totals = {}
        for label in ("prediction","held","refined"):
            values = [r.get(label, {}) for r in rows]
            indices = [j for j,v in enumerate(values) if v.get("status") != "computed"]
            if indices:
                totals[label] = dict(status="incomplete", missing_groups=indices,
                                     missing_weight=math.fsum(weights[j] for j in indices))
                continue
            signal = math.fsum(w*v["signal_W"] for w,v in zip(weights,values))
            frames = [math.fsum(w*x for w,x in zip(weights,frame))
                      for frame in zip(*(v["balanced_W"] for v in values))]
            totals[label] = dict(status="computed", signal_W=signal, balanced_W=frames)
        for key,left,right in (("interpolation","prediction","held"),
                               ("mesh","held","refined"),("combined","prediction","refined")):
            a,b = totals[left],totals[right]
            if a["status"] == b["status"] == "computed":
                totals[key] = dict(signal_delta_W=a["signal_W"]-b["signal_W"],
                                   balanced_delta_W=[x-y for x,y in zip(a["balanced_W"],b["balanced_W"])])
        channels.append(totals)
    return dict(channels=channels, groups=runs, weights=weights)


if __name__ == "__main__":
    job = json.load(sys.stdin)
    operation = {"reduce":reduce, "read":read, "receive":receive, "expose":expose}[job.pop("operation")]
    print(json.dumps(operation(**job), allow_nan=False))
