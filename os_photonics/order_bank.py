"""Tabulate exact illumination nodes for independent instrument use."""
import json
import math
import sys

from . import rcwa, session
from .order_meter import condition


def _strip(device, settings):
    p, s = [rcwa.solve(**device, **settings, polarization=pol) for pol in "ps"]
    def orders(level):
        rows = []
        for a, b in zip(p[level]["orders"], s[level]["orders"]):
            length = math.hypot(a["kx_over_k0"], a["kz_over_k0"])
            x, z = a["kx_over_k0"]/length, a["kz_over_k0"]/length
            rows.append(dict(m=a["m"], n=0, side=a["side"], direction=[x,0,z],
                             s_axis=[0,1,0], p_axis=[z,0,-x],
                             jones=[[a["amplitude"],[0,0]],[[0,0],b["amplitude"]]]))
        return rows
    flux = {pol:r["fine"]["layer_absorption"] for pol,r in (("p",p),("s",s))}
    return orders("coarse"), orders("fine"), max(p["max_change"],s["max_change"]), flux


def _change(a, b):
    def matrices(rows):
        return {(o["side"],o["m"],o["n"]):o["jones"] for o in rows}
    left, right = matrices(a), matrices(b)
    if left.keys() != right.keys():
        raise ValueError("order sets disagree, increase lower cutoff")
    return math.sqrt(sum(abs(complex(*u)-complex(*v))**2 for k in left
                         for x,y in zip(left[k],right[k]) for u,v in zip(x,y)))


def solve(*, source, solver, geometry, nodes, harmonics, tolerance, include_layer_absorption=False,
          exterior_fields=False):
    if type(exterior_fields) is not bool or (exterior_fields and solver!="crossed"):
        raise ValueError("exterior fields require crossed Fourier cells")
    if type(include_layer_absorption) is not bool or (include_layer_absorption and solver!="rcwa"):
        raise ValueError("layer absorption requires strip RCWA")
    if solver=="rcwa" and rcwa.np is None:
        return dict(status="missing_dependency", package="numpy")
    if solver not in ("rcwa","crossed") or not isinstance(source,str) or not source.strip():
        raise ValueError("require source and rcwa or crossed")
    if not nodes or not geometry["layers"] or set(geometry)-{"layers","period_nm","period_y_nm"}:
        raise ValueError("require nodes and layered geometry")
    if len(harmonics)!=2 or any(type(h)!=int for h in harmonics) or harmonics[0]>=harmonics[1]:
        raise ValueError("two increasing harmonic cutoffs required")
    rcwa._real(tolerance)
    settings = dict(source=source, harmonics=harmonics, tolerance=tolerance)
    rows, seen = [], set()
    from contextlib import nullcontext
    with session() if solver=="crossed" else nullcontext() as run:
        for node in nodes:
            key = condition(**{k:v for k,v in node.items() if k not in ("materials","incident_n","substrate_n")})
            if key in seen:
                raise ValueError("duplicate illumination")
            seen.add(key)
            wave, angle, azimuth = key
            materials = node["materials"]
            def material(name):
                if not isinstance(name,str) or name not in materials:
                    raise ValueError("missing material at node")
                return materials[name]
            device = dict(geometry, wavelength_nm=wave, angle_deg=angle,
                          incident_n=node.get("incident_n",1), substrate_n=node.get("substrate_n",1))
            layers = geometry["layers"]
            if solver=="crossed":
                device.update(azimuth_deg=azimuth, layers=[dict(layer, indices=[
                    [material(n) for n in line] for line in layer["indices"]]) for layer in layers])
                a,b = [run(dict(device, task="crossed", harmonics=h, exterior_fields=exterior_fields))["result"] for h in harmonics]
                coarse, fine = a["orders"], b["orders"]
                residual = max(0., -b["minimum_loss"])
            else:
                if azimuth or "period_y_nm" in geometry:
                    raise ValueError("strip incidence requires xz plane and x period only")
                device["layers"] = [dict(layer,segments=[[w,material(n)] for w,n in layer["segments"]])
                                    for layer in layers]
                coarse, fine, residual, flux = _strip(device, settings)
            change = _change(coarse,fine)
            rows.append(dict(input=node, coarse=coarse, orders=fine, matrix_change=change,
                             solver_diagnostic=residual,
                             status="within_tolerance" if max(change,residual)<=tolerance else "unresolved"))
            if exterior_fields:
                rows[-1]["exterior_fields"] = [r["exterior_fields"] for r in (a,b)]
            if include_layer_absorption:
                rows[-1]["layer_absorption"] = flux
    status = "within_tolerance" if all(r["status"]=="within_tolerance" for r in rows) else "unresolved"
    return dict(status=status, schema="os-photonics/order-bank/1", solver=solver, geometry=geometry,
                nodes=rows, **settings)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
