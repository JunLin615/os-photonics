"""Standalone reader for os-photonics/orders/1. No optical solver imports."""
import json
import math


def read_orders(table, wavelength_nm, angle_deg, jones, side, axis_deg, half_angle_deg):
    """Use local [p,s] complex fields. Cone axis points out on the given side."""
    if table["schema"] != "os-photonics/orders/1":
        raise ValueError("unknown model")
    d = table["device"]
    if side not in ("T", "R") or not (-90 <= axis_deg <= 90 and 0 <= half_angle_deg <= 90):
        raise ValueError("invalid collection cone")
    if angle_deg != d.get("angle_deg", 0):
        return dict(status="outside")
    p, s = (complex(*v) for v in jones)
    if not math.isclose(abs(p)**2+abs(s)**2, 1, rel_tol=1e-12):
        raise ValueError("normalize input Jones vector")
    w = wavelength_nm
    nodes = table["nodes"]
    for i, a in enumerate(nodes):
        if w == a["wavelength_nm"]:
            if max(a["fourier"], a["axial"]) > table["amplitude_atol"]:
                return dict(status="unresolved")
            b, t, status = a, 0., "node"
            break
        if i and nodes[i-1]["wavelength_nm"] < w < a["wavelength_nm"]:
            record = table["intervals"][i-1]
            if record["status"] != "sampled":
                return dict(status=record["status"])
            a, b = nodes[i-1], a
            t = (w-a["wavelength_nm"])/(b["wavelength_nm"]-a["wavelength_nm"])
            status = "interpolated"
            break
    else:
        return dict(status="outside")
    n0 = d.get("incident_n", 1)
    sx = n0*math.sin(math.radians(angle_deg))
    orders, collected, total = [], 0., 0.
    if len(a["orders"]) != len(b["orders"]):
        raise ValueError("inconsistent channel count")
    for l, r in zip(a["orders"], b["orders"]):
        m, channel = l["m"], l["side"]
        if (m, channel) != (r["m"], r["side"]):
            raise ValueError("inconsistent order identity")
        index = n0 if channel == "R" else d.get("substrate_n", 1)
        x = (sx+m*w/d["period_nm"])/index
        z = math.sqrt(1-x*x)
        direction = [x, 0, -z if channel == "R" else z]
        field = [v*((1-t)*complex(*l[key])+t*complex(*r[key]))
                 for v, key in zip((p, s), ("p", "s"))]
        power = sum(abs(v)**2 for v in field)
        accepted = channel == side and abs(math.degrees(math.asin(x))-axis_deg) <= half_angle_deg+1e-12
        if accepted:
            collected += power
        total += power
        orders.append(dict(side=channel, m=m, direction=direction, power=power,
                           field=[[v.real, v.imag] for v in field], accepted=accepted))
    loss = sum(abs(v)**2*((1-t)*a["loss"][key]+t*b["loss"][key])
               for v, key in zip((p, s), ("p", "s")))
    return dict(status=status, orders=orders, collected=collected, interpolated_loss=loss,
                interpolation_deficit=1-total-loss)


if __name__ == "__main__":
    import sys
    with open(sys.argv[1], encoding="utf8") as f:
        print(json.dumps(read_orders(json.load(f), **json.load(sys.stdin)), allow_nan=False))
