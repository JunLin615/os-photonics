"""Read os-photonics/vector-orders/1 with only the standard library."""
import json
import math


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def read(table, wavelength_nm, angle_deg, azimuth_deg, jones, axis, half_angle_deg):
    if table["schema"] != "os-photonics/vector-orders/1":
        raise ValueError("unknown model")
    v = [complex(*z) for z in jones]
    if len(v) != 2 or not math.isclose(sum(abs(z)**2 for z in v), 1, rel_tol=1e-12):
        raise ValueError("normalize p,s")
    if len(axis) != 3 or not math.isclose(dot(axis, axis), 1, rel_tol=1e-12) or not 0 <= half_angle_deg <= 90:
        raise ValueError("invalid unit collection axis or cone")
    d = table["device"]
    if angle_deg != d.get("angle_deg", 0) or azimuth_deg != d.get("azimuth_deg", 0):
        return dict(status="outside")
    w, nodes = wavelength_nm, table["nodes"]
    for i, b in enumerate(nodes):
        if b["wavelength_nm"] == w:
            if b["fourier"] > table["amplitude_atol"]:
                return dict(status="unresolved")
            a, t, status = b, 0, "node"
            break
        if i and nodes[i-1]["wavelength_nm"] < w < b["wavelength_nm"]:
            gate = table["intervals"][i-1]["status"]
            if gate != "sampled":
                return dict(status=gate)
            a = nodes[i-1]
            t = (w-a["wavelength_nm"])/(b["wavelength_nm"]-a["wavelength_nm"])
            status = "interpolated"
            break
    else:
        return dict(status="outside")

    def apply(left, right):
        if len(left) != len(right):
            raise ValueError("inconsistent dimensions")
        return [dot(v, [(1-t)*complex(*x)+t*complex(*y) for x, y in zip(l, r)])
                for l, r in zip(left, right)]

    n = d.get("incident_n", 1)
    sx, sy, _ = a["incident"]["direction"]
    total = collected = projection = 0.
    orders = []
    if len(a["orders"]) != len(b["orders"]):
        raise ValueError("inconsistent channels")
    for l, r in zip(a["orders"], b["orders"]):
        side, m = l["side"], l["m"]
        if (side, m) != (r["side"], r["m"]):
            raise ValueError("order mismatch")
        port = n if side == "R" else d.get("substrate_n", 1)
        x, y = (n*sx+m*w/d["period_nm"])/port, n*sy/port
        z = math.sqrt(1-x*x-y*y)
        direction = [x, y, -z if side == "R" else z]
        field = apply(l["field"], r["field"])
        longitudinal = dot(direction, field)
        projection += abs(longitudinal)**2
        field = [u-longitudinal*k for u, k in zip(field, direction)]
        power = sum(abs(u)**2 for u in field)
        accepted = dot(direction, axis) >= math.cos(math.radians(half_angle_deg))-1e-14
        total += power
        if accepted:
            collected += power
        orders.append(dict(side=side, m=m, direction=direction, power=power, accepted=accepted,
                           field=[[u.real, u.imag] for u in field]))
    loss = [dot([u.conjugate() for u in v], apply(l, r)).real
            for l, r in zip(a["layer_loss"], b["layer_loss"])]
    return dict(status=status, orders=orders, collected=collected, layer_loss=loss,
                projection_deficit=projection, interpolation_deficit=1-total-sum(loss))


if __name__ == "__main__":
    import sys
    with open(sys.argv[1], encoding="utf8") as f:
        print(json.dumps(read(json.load(f), **json.load(sys.stdin)), allow_nan=False))
