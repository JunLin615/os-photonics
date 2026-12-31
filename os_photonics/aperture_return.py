"""Coherent finite-screen returns by alternating forward and backward sweeps."""
import json
import sys

from .aperture_path import solve as propagate, _basis, _dot, _screen
from .finite_aperture import _number, _pair


def _mix(plane, alpha, other=None, beta=0):
    result = dict(plane)
    for name in ("ex","ey"):
        data = []
        for j,row in enumerate(plane[name]):
            data.append([])
            for i,pair in enumerate(row):
                value = alpha*complex(*pair)
                if other is not None:
                    value += beta*complex(*other[name][j][i])
                data[-1].append([value.real, value.imag])
        result[name] = data
    return result


def _scatter(front, back, direct, reverse):
    if isinstance(direct, list):
        a = _screen(front, dict(jones=direct))
        # Validate the reverse map even for a dark second input.
        b = _screen(back if back is not None else _mix(front,0), dict(jones=reverse))
        return _mix(a,1,b,1)
    return _mix(front,direct,back,reverse)


def _reverse(plane, frame):
    # Preserve physical samples while exchanging the emitting half-space.
    dy = (len(plane["ex"])-1)*plane["dy_nm"]
    origin = [o+dy*v for o,v in zip(frame["origin_nm"],frame["v"])]
    flipped = dict(frame, origin_nm=origin, v=[-v for v in frame["v"]])
    ey = [[[-re,-im] for re,im in row] for row in reversed(plane["ey"])]
    return dict(plane=dict(plane, ex=plane["ex"][::-1], ey=ey), frame=flipped)


def solve(*, source, plane, frame, screens, max_sweeps, tolerance_V_m):
    """Drive the front side only. All sheet coefficients use the original chart."""
    if ("ex" not in plane or type(max_sweeps) is not int or max_sweeps < 1 or
            not _number(tolerance_V_m) or tolerance_V_m < 0 or
            not isinstance(screens,list) or not screens):
        raise ValueError("supply a vector drive, screens, positive sweeps and absolute field tolerance")
    geometries, coeff = [], []
    for screen in screens:
        keys = {"frame","shape","dx_nm","dy_nm"}
        if not keys <= set(screen):
            raise ValueError("expected screen geometry")
        optional = set(screen)-keys-{"subcells"}
        if optional == {"r","t"} and all(_pair(screen[k]) for k in optional):
            r,t = complex(*screen["r"]),complex(*screen["t"])
            coeff.append((t,r,r,t))
        elif optional == {"jones"}:
            blocks = screen["jones"]
            names = ("t_front","r_back","r_front","t_back")
            if (not isinstance(blocks,dict) or set(blocks) != set(names)
                    or not all(isinstance(blocks[k],list) for k in names)):
                raise ValueError("supply t_front, r_back, r_front, t_back Jones grids")
            coeff.append(tuple(blocks[k] for k in names))
        else:
            raise ValueError("expected complex r,t or four Jones grids")
        geometries.append({k:v for k,v in screen.items() if k not in optional})

    def hop(emitter, target):
        result = propagate(source=source, **emitter, steps=[target])["steps"][0]
        # Require the entire target footprint to be on the radiating side.
        start = emitter["frame"]
        normal = _basis(start)[2]
        shift = [x-y for x,y in zip(target["frame"]["origin_nm"],start["origin_nm"])]
        rows,cols = target["shape"]
        gap = _dot(normal,shift)
        for axis,n in (("u",cols),("v",rows)):
            pitch = target["dx_nm" if axis == "u" else "dy_nm"]
            gap += min(a*pitch*_dot(normal,target["frame"][axis]) for a in (-.5,n-.5))
        if gap <= 0:
            raise ValueError("screen crosses emitting plane")
        return result["plane"]

    first = hop(dict(plane=plane,frame=frame), geometries[0])
    back = [None]*len(screens)
    history = []
    for _ in range(max_sweeps):
        incoming = [first]
        for i,(t,r,_,_) in enumerate(coeff):
            forward = dict(plane=_scatter(incoming[i],back[i],t,r), frame=screens[i]["frame"])
            if i+1 < len(screens):
                incoming.append(hop(forward,geometries[i+1]))
        residual = 0.
        for i in reversed(range(len(screens))):
            _,_,r,t = coeff[i]
            reflected = _reverse(_scatter(incoming[i],back[i],r,t),screens[i]["frame"])
            if i:
                update = hop(reflected,geometries[i-1])
                delta = _mix(update,1,back[i-1],-1)
                residual = max(residual, max(abs(complex(*p)) for name in ("ex","ey")
                                             for row in delta[name] for p in row))
                back[i-1] = update
        history.append(residual)
        if residual <= tolerance_V_m:
            break
    result = dict(source=source, status="converged" if residual <= tolerance_V_m else "unresolved",
                  residual_V_m=history, tolerance_V_m=tolerance_V_m,
                  reflected=reflected, transmitted=forward)
    json.dumps(result,allow_nan=False)
    return result


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
