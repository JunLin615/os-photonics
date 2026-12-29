"""Portable single-geometry Jones model. Uses only the Python standard library."""
import json
import math
import sys

SCHEMA = "os-photonics/jones-estimate/1"


def scalar(x):
    return type(x) in (float, int) and math.isfinite(x)


def pair(z):
    if not isinstance(z, list) or len(z) != 2 or not all(map(scalar, z)):
        raise ValueError("expected complex [real, imaginary]")
    return complex(*z)


def compact(result, *, evidence, port=None):
    """Take one output from a checked jonesfit result. Keep raw evidence locally."""
    if result["status"] != "passive_cover":
        raise ValueError("require a passive enclosure without failed checks")
    if "first" in result:
        if port not in ("first", "second"):
            raise ValueError("select one output, no inter-port phase")
        row = result[port]
    else:
        if port is not None:
            raise ValueError("unexpected output selection")
        row = result
    out = {k: row[k] for k in ("kind", "source", "instrument", "specimen", "frame",
                              "wavelength_nm", "center", "frobenius_radius")}
    out.update(schema=SCHEMA, evidence=evidence, family_alpha=result.get("family_alpha"),
               holdout_count=len(row["holdouts"]))
    validate(out)
    return out


def validate(model):
    if model["schema"] != SCHEMA or model["kind"] not in ("synthetic", "measured"):
        raise ValueError("unknown Jones estimate")
    for key in ("source", "instrument", "specimen", "frame", "evidence"):
        if not isinstance(model[key], str) or not model[key].strip():
            raise ValueError("missing geometry or provenance")
    r, alpha, w = model["frobenius_radius"], model["family_alpha"], model["wavelength_nm"]
    if not (scalar(w) and w > 0 and scalar(r) and r >= 0 and
            (alpha is None or scalar(alpha) and 0 < alpha < 1)):
        raise ValueError("invalid wavelength or uncertainty")
    rows = model["center"]
    if len(rows) != 2 or any(len(row) != 2 for row in rows):
        raise ValueError("expected 2 by 2")
    matrix = [[pair(z) for z in row] for row in rows]
    if any(abs(z) > 1+1e-9 for row in matrix for z in row):
        raise ValueError("invalid passive center")
    x, y = zip(*matrix)
    a, b = (sum(abs(z)**2 for z in col) for col in (x,y))
    c = sum(v.conjugate()*w for v,w in zip(x,y))
    if a+b+math.hypot(a-b,2*abs(c)) > 2+1e-9:
        raise ValueError("center fails passivity")
    return matrix


def receive(model, *, wavelength_nm, frame, stokes_W, analyzer=None):
    """Predict power in this frame. Optional unit analyzer in output power basis."""
    matrix = validate(model)
    if len(stokes_W) != 4 or not all(map(scalar, stokes_W)):
        raise ValueError("expected [I,Q,U,V] in W")
    i, q, u, v = stokes_W
    d = math.hypot(q,u,v)
    if i <= 0 or d > i*(1+1e-14) or not scalar(wavelength_nm) or wavelength_nm <= 0:
        raise ValueError("invalid incident state")
    if analyzer is not None:
        weights = [pair(z).conjugate() for z in analyzer]
        if len(weights) != 2 or abs(sum(abs(z)**2 for z in weights)-1) > 1e-12:
            raise ValueError("expected unit analyzer")
        matrix = [[sum(z*a for z,a in zip(weights,col)) for col in zip(*matrix)]]
    if wavelength_nm != model["wavelength_nm"] or frame != model["frame"]:
        return dict(status="uncovered", nominal_W=None, bounds_W=[0,i])
    # Trace(J C J†) with C_xy = (U+iV)/2. Work in fractions first.
    fraction = sum((abs(a)**2*(1+q/i)+abs(b)**2*(1-q/i))/2+
                   (a*b.conjugate()*complex(u/i,v/i)).real for a,b in matrix)
    if not -1e-10 <= fraction <= 1+1e-9:
        raise ValueError("invalid passive response")
    fraction = min(1.,max(0.,fraction))
    amplitude = math.sqrt(fraction)
    delta = model["frobenius_radius"]*math.sqrt((1+d/i)/2)
    lo = max(0.,amplitude-delta)**2
    hi = min(1.,amplitude+delta)**2
    return dict(status="covered", nominal_W=i*max(0.,fraction),
                bounds_W=[i*max(0.,lo-1e-12),i*min(1.,hi+1e-12)],
                family_alpha=model["family_alpha"], evidence=model["evidence"])


if __name__ == "__main__":
    request = json.load(sys.stdin)
    print(json.dumps(receive(request["model"], **request["probe"]), allow_nan=False))
