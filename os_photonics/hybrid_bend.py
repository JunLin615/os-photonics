"""Open rectangular S-bends via midpoint sections along a cubic centre line."""
import json
import math
import sys

from .hybrid_facet import solve as facet, np, _positive


def sections(*, guide, offset_nm, length_nm, slices, scale_nm, terms, material=None):
    """Return hybrid_facet parameters reusable with hybrid_band."""
    if (not isinstance(offset_nm,list) or len(offset_nm)!=2
            or not all(type(v) in (float,int) and math.isfinite(v) for v in offset_nm)
            or not _positive(length_nm) or type(slices) is not int or slices < 1
            or not isinstance(guide,dict) or "center_nm" in guide):
        raise ValueError("supply centered guide, [dx,dy], positive projected length and slice count")
    if material is None:
        material = {}
    if not isinstance(material,dict) or set(material)-{"k_core","k_clad","shape","nodes","padding"}:
        raise ValueError("use internal layer loss and sampling options only")

    def at(t):
        return dict(guide,center_nm=[(t*t*(3-2*t)-.5)*d for d in offset_nm])

    layers = [dict(material,guide=at((j+.5)/slices),length_nm=length_nm/slices) for j in range(slices)]
    return dict(left=at(0),right=at(1),layers=layers,scale_nm=scale_nm,terms=terms,polarization="both")


def normal_sections(*, guide, knots, axis, slices, scale_nm, terms, material=None):
    """Planar cubic Hermite path with constant normal width, straight end leads."""
    from bisect import bisect_right
    if (axis not in ("x","y") or not isinstance(knots,list) or len(knots)<2
            or any(not isinstance(row,list) or len(row)!=3 or
                   any(type(x) not in (float,int) or not math.isfinite(x) for x in row)
                   for row in knots)):
        raise ValueError("supply x or y and rows [z_nm,position_nm,slope]")
    z, x, slopes = zip(*knots)
    if z[0]!=0 or slopes[0]!=0 or slopes[-1]!=0 or any(a>=b for a,b in zip(z,z[1:])):
        raise ValueError("start at z=0, increase strictly and use parallel leads")
    if guide.get("angle_rad") or guide.get("ellipse"):
        raise ValueError("normal sections require axis-aligned rectangular cores")
    params = sections(guide=guide,offset_nm=[0,0],length_nm=z[-1],slices=slices,
                      scale_nm=scale_nm,terms=terms,material=material)
    index = int(axis=="y")
    half = guide["core_nm"][index]/2
    spans = []
    for j in range(len(z)-1):
        h = z[j+1]-z[j]
        m = (x[j+1]-x[j])/h
        b = (3*m-2*slopes[j]-slopes[j+1])/h
        a = (slopes[j]+slopes[j+1]-2*m)/(h*h)
        # Bound |curvature| by |second derivative| on this cubic.
        if half*max(abs(2*b),abs(2*b+6*a*h)) >= 1:
            raise ValueError("normal offset may fold, reduce width or curvature")
        spans.append((a,b))

    def point(t):
        j = min(len(spans)-1,bisect_right(z,t)-1)
        u = t-z[j]
        a,b = spans[j]
        return x[j]+u*(slopes[j]+u*(b+u*a)), slopes[j]+u*(2*b+3*a*u)

    def edge(target, distance):
        lo,hi = 0.,z[-1]
        for _ in range(60):
            t = (lo+hi)/2
            pos,slope = point(t)
            shift = distance/math.hypot(1,slope)
            if t-shift*slope < target:
                lo = t
            else:
                hi = t
        return pos+shift

    params["left"]["center_nm"][index] = x[0]
    params["right"]["center_nm"][index] = x[-1]
    for j,layer in enumerate(params["layers"]):
        mid = (j+.5)*layer["length_nm"]
        low,high = edge(mid,-half),edge(mid,half)
        local = layer["guide"]
        local["center_nm"][index] = (high+low)/2
        local["core_nm"] = list(guide["core_nm"])
        local["core_nm"][index] = high-low
    return params


def solve(*, wavelength_nm, slices, twist_rad=0, **geometry):
    """Separate axial partition changes from transverse projection changes."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if type(twist_rad) not in (float,int) or not math.isfinite(twist_rad) or (twist_rad and "knots" in geometry):
        raise ValueError("use a finite twist with fixed projected widths")
    runs = []
    for count in (slices,2*slices):
        builder = normal_sections if "knots" in geometry else sections
        parameters = builder(**geometry,slices=count)
        if twist_rad:
            angle = parameters["left"].get("angle_rad",0)
            parameters["right"]["angle_rad"] = angle+twist_rad
            for i,layer in enumerate(parameters["layers"]):
                t = (i+.5)/count
                layer["guide"]["angle_rad"] = angle+twist_rad*t*t*(3-2*t)
        runs.append(facet(wavelength_nm=wavelength_nm,**parameters))
    low, high = runs
    result = dict(coarse=low,refined=high,refined_parameters=parameters,
                  status=high["status"],max_S_change=None)
    if high["fine"]["S"] is not None:
        a,b = (np.array(run["fine"]["S"]) for run in runs)
        result["max_S_change"] = float(np.linalg.norm(a-b,axis=-1).max())
    return result


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
