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
    if callable(direct):
        a = direct(front)
        return a if back is None else _mix(a,1,reverse(back),1)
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


def _coating(spec, plane, shape):
    from cmath import exp
    from math import cos, radians, tau
    from . import solve as kernel

    if (not isinstance(spec,dict) or set(spec) != {"angle_deg","layers","source"}
            or not isinstance(spec["source"],str) or not spec["source"].strip()
            or not _number(spec["angle_deg"]) or abs(spec["angle_deg"]) >= 90):
        raise ValueError("coating needs source, layers and propagating signed angle_deg")
    n, wave = plane.get("n",1), plane["wavelength_nm"]
    requests = [dict(task="filmports", wavelength_nm=wave, incident_n=n, substrate_n=n,
                     polarization=p, angle_deg=spec["angle_deg"], layers=spec["layers"],
                     incident=[[1,0],[0,0]]) for p in ("p","s")]
    responses = [row["result"] for row in kernel(requests)]
    depth = responses[0]["reference_planes_nm"][1]
    factor = exp(-1j*tau*n*cos(radians(spec["angle_deg"]))*depth/wave)

    def grid(i,j):
        x,y = [complex(*row["S"][i][j])*factor for row in responses]
        matrix = [[[x.real,x.imag],[0,0]],[[0,0],[y.real,y.imag]]]
        return [[matrix]*shape[1] for _ in range(shape[0])]

    blocks = (grid(1,0),grid(1,1),grid(0,0),grid(0,1))
    return blocks, dict(coating=spec, p=responses[0], s=responses[1],
                        to_midplane=[factor.real,factor.imag])


def _sheets(plane, screens):
    geometries, coeff = [], []
    films = []
    for index,screen in enumerate(screens):
        keys = {"frame","shape","dx_nm","dy_nm"}
        if not keys <= set(screen):
            raise ValueError("expected screen geometry")
        optional = set(screen)-keys-{"subcells"}
        if optional == {"r","t"} and all(_pair(screen[k]) for k in optional):
            r,t = complex(*screen["r"]),complex(*screen["t"])
            coeff.append((t,r,r,t))
        elif optional == {"coupling"}:
            from ._nonlocal_sheet import prepare
            coeff.append(prepare(screen,plane))
            films.append(dict(index=index,coupling=screen["coupling"]))
        elif optional == {"angular_coating"}:
            from ._angular_sheet import prepare
            blocks, record = prepare(screen,plane)
            coeff.append(blocks)
            films.append(dict(record,index=index))
        elif optional == {"coating"}:
            shape = screen["shape"]
            if not isinstance(shape,list) or len(shape)!=2 or any(type(k) is not int or k <= 0 for k in shape):
                raise ValueError("coating requires positive screen dimensions")
            blocks, record = _coating(screen["coating"],plane,shape)
            coeff.append(blocks)
            films.append(dict(record,index=index))
        elif optional == {"jones"}:
            blocks = screen["jones"]
            names = ("t_front","r_back","r_front","t_back")
            if (not isinstance(blocks,dict) or set(blocks) != set(names)
                    or not all(isinstance(blocks[k],list) for k in names)):
                raise ValueError("supply t_front, r_back, r_front, t_back Jones grids")
            coeff.append(tuple(blocks[k] for k in names))
        else:
            raise ValueError("expected complex r,t, coating, angular_coating, coupling or four Jones grids")
        geometries.append({k:v for k,v in screen.items() if k not in optional})

    return geometries, coeff, films


def _check_gap(start,target):
    normal = _basis(start)[2]
    shift = [x-y for x,y in zip(target["frame"]["origin_nm"],start["origin_nm"])]
    rows,cols = target["shape"]
    gap = _dot(normal,shift)
    for axis,n in (("u",cols),("v",rows)):
        pitch = target["dx_nm" if axis == "u" else "dy_nm"]
        gap += min(a*pitch*_dot(normal,target["frame"][axis]) for a in (-.5,n-.5))
    if gap <= 0:
        raise ValueError("screen crosses emitting plane")


def solve(*, source, plane, frame, screens, max_sweeps, tolerance_V_m, receivers=None,
          radiation=None):
    """Drive the front side only. All sheet coefficients use the original chart."""
    if ("ex" not in plane or type(max_sweeps) is not int or max_sweeps < 1 or
            not _number(tolerance_V_m) or tolerance_V_m < 0 or
            not isinstance(screens,list) or not screens):
        raise ValueError("supply a vector drive, screens, positive sweeps and absolute field tolerance")
    geometries, coeff, films = _sheets(plane, screens)

    def hop(emitter, target):
        _check_gap(emitter["frame"],target)
        return propagate(source=source, **emitter, steps=[target])["steps"][0]["plane"]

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
    if radiation is not None:
        from ._radiation import ledger
        # Use a common pair of incident fields per sheet. The last backward
        # sweep updates incidence after the forward sweep, so recompute
        # internal forward emission. The outside fields are unchanged.
        plus,minus = [],[]
        for f,b,(t,r,u,v) in zip(incoming,back,coeff):
            plus.append(_scatter(f,b,t,r))
            minus.append(_scatter(f,b,u,v))
        result["radiation"] = ledger(radiation,plane,incoming,back,plus,minus)
    if films:
        result["films"] = films
    if receivers is not None:
        if not isinstance(receivers,dict) or not receivers or not set(receivers) <= {"reflected","transmitted"}:
            raise ValueError("specify reflected and/or transmitted receiver steps")
        result["receivers"] = {}
        for side,steps in receivers.items():
            if not isinstance(steps,list) or not steps or "detector" not in steps[-1]:
                raise ValueError("each receiver path needs a final detector")
            result["receivers"][side] = propagate(source=source, **result[side], steps=steps)
    json.dumps(result,allow_nan=False)
    return result


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
