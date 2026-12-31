"""Independent feasible optical extrema witnesses for processcover system bands."""
from fractions import Fraction as Q
import json
import math
import sys

from . import solve as kernel
from .lot_receiver import _powers


def _clip(vertices, a, b, c):
    """Clip a closed gain, dark polygon to a*g + b*d <= c."""
    result = []
    if vertices:
        x, y = vertices[-1]
        for u, v in vertices:
            s, t = a*x+b*y-c, a*u+b*v-c
            if (s > 0) != (t > 0):
                result.append((x+(u-x)*s/(s-t), y+(v-y)*s/(s-t)))
            if t <= 0:
                result.append((u, v))
            x, y = u, v
    return list(dict.fromkeys(result))


def _calibration(meter, readings):
    l, h = map(Q, meter["gain_counts"])
    a, b = map(Q, meter["dark_counts"])
    polygon = [(l,a),(h,a),(h,b),(l,b)]
    for row, power in [(r,r["power"]) for r in meter["references"]] + readings:
        v, e, p = Q(row["counts"]), Q(row["error_counts"]), Q(power)
        polygon = _clip(_clip(polygon, p, 1, v+e), -p, -1, e-v)
        if not polygon:
            return None
    gain, dark = polygon[0]
    return dict(gain_counts=str(gain), dark_counts=str(dark))


def _table(n):
    if isinstance(n, dict):
        if n.get("model"):
            raise ValueError("use constants or tabulated films")
        return [(w,complex(v,k)) for w,v,k in n["samples"]]
    index = complex(*n) if isinstance(n,list) else complex(n)
    return [(0,index),(sys.float_info.max,index)]


def _point(job, coords, roles):
    f, *delta = coords
    factors = {a["id"]:z for a,z in zip(job.get("error_axes",[]),delta[len(job["layer_radius_nm"]):])}
    devices = {}
    for device in job["stacks"]:
        stack = device["stack"]
        if stack.get("back_layers") or "substrate_thickness_nm" in stack:
            raise ValueError("receiver requires front layers only")
        layers = [(layer["thickness_nm"]*f+(0 if axis is None else delta[axis]), _table(layer["n"]))
                  for axis, layer in zip(device["axes"],stack["layers"])]
        for i, error in enumerate(device.get("index_errors", [])):
            if error is not None:
                shift = factors[error["axis"]]*complex(error.get("delta_n",0),error.get("delta_k",0))
                d, table = layers[i]
                layers[i] = d, [(w,n+shift) for w,n in table]
        devices[device["id"]] = stack, layers
    powers, readings = {}, {m["id"]:[] for m in job.get("instruments",[])}
    for row in job["rows"]:
        if row["role"] not in roles and row["role"] != "target":
            continue
        stack, layers = devices[row["device"]]
        def ray(r):
            rt = _powers(stack, layers, r, r["polarization"])
            if row["quantity"] == "A":
                return 1-rt["R"]-rt["T"]
            if row["quantity"] not in rt:
                raise ValueError("receiver supports R, T or total A")
            return rt[row["quantity"]]
        samples = row["samples"]
        z = factors.get(row.get("response_axis"),0)
        weights = [r["weight"]*r.get("efficiency",1)*(1+z*r.get("relative_response",0)) for r in samples]
        norm = (math.fsum(r["weight"] for r in samples) if row.get("response_mode")=="absolute"
                else math.fsum(weights))
        value = math.fsum(ray(r)*a for r,a in zip(samples,weights))/norm
        if not math.isfinite(value):
            raise ValueError("nonfinite characteristic matrix result")
        powers[row["id"]] = value
        if row["role"] in roles:
            if "instrument" in row:
                readings[row["instrument"]].append((row,value))
            elif abs(value-row["value"]) > row["abs_error"]:
                return None
    meters = {m["id"]:_calibration(m,readings[m["id"]]) for m in job.get("instruments",[])}
    if None in meters.values():
        return None
    return dict(process=coords, fractions=powers, calibration=meters)


def solve(*, job, incident_W, conditioned=False):
    """Enclose minimum and maximum output watts for each target beam."""
    if job.get("task") != "processcover" or type(conditioned) is not bool:
        raise ValueError("supply a processcover job and boolean conditioned")
    result = kernel(job)["result"]
    targets = {r["id"]:i for i,r in enumerate(job["rows"]) if r["role"] == "target"}
    if targets.keys() != incident_W.keys() or any(type(v) not in (int,float) or not math.isfinite(v)
                                                or v <= 0 for v in incident_W.values()):
        raise ValueError("supply positive incident watts for every target")
    key = "conditioned" if conditioned else "initial"
    if key not in result:
        raise ValueError("conditioning requires verification rows")
    boxes = [b for b in result["boxes"] if not conditioned or b["verification"] != "excluded"]
    roles = {"fit","verify"} if conditioned else {"fit"}
    extrema = {name:[None,None] for name in targets}
    checked = feasible = 0
    discrepancy = 0.
    for box in boxes:
        for t in (0, None, 1):
            coords = [sum(span)/2 if t is None else span[t] for span in box["box"]]
            checked += 1
            point = _point(job,coords,roles)
            if point is None:
                continue
            feasible += 1
            for name, i in targets.items():
                value = point["fractions"][name]
                lo, hi = box["ranges"][i]
                discrepancy = max(discrepancy, lo-value, value-hi)
                for j, sign in enumerate((-1,1)):
                    prev = extrema[name][j]
                    if prev is None or sign*value > sign*prev["fractions"][name]:
                        extrema[name][j] = point
    bands = {}
    for name, i in targets.items():
        w = incident_W[name]
        low, high = extrema[name]
        outer = [min(b["ranges"][i][0] for b in boxes)*w,
                 max(b["ranges"][i][1] for b in boxes)*w] if boxes else None
        bands[name] = dict(incident_W=w, outer_W=outer, minimum_sample=low, maximum_sample=high,
                           sampled_W=[p["fractions"][name]*w for p in (low,high)] if feasible else None)
    return dict(source=result["source"], kind=result["kind"], conditioned=conditioned,
                **({"error_axes":result["error_axes"]} if "error_axes" in result else {}),
                process_summary=result[key], budget=result["budget"], bands=bands,
                points_checked=checked, feasible_samples=feasible, max_outside_fraction=discrepancy)


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
