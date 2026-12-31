"""Export resolved RCWA nodes to OS Optics without a phase or heat assumption."""
import math

from .order_meter import condition


def convert(bank, *, side):
    """Return one native DiffractionGratingInteraction for a trusted, rectangular bank."""
    if side not in ("R", "T") or bank.get("schema") != "os-photonics/order-bank/1":
        raise ValueError("choose R or T for an order-bank/1 record")
    if bank["solver"] != "rcwa" or not bank["nodes"]:
        raise ValueError("only 1D strip RCWA nodes have a TE/TM grating representation")
    period = bank["geometry"]["period_nm"]
    points = {}
    for row in bank["nodes"]:
        data = row["input"]
        wave, angle, phi = condition(data["wavelength_nm"], data["angle_deg"], data.get("azimuth_deg", 0))
        if phi or row["status"] != "within_tolerance" or (wave, angle) in points:
            raise ValueError("require unique, resolved, in-plane nodes")
        if data.get("incident_n", 1) != 1 or (side == "T" and data.get("substrate_n", 1) != 1):
            raise ValueError("use index one on both traced ports")
        scale = period/wave
        start = math.sin(math.radians(angle))
        if scale > 33:
            raise ValueError("too many propagating orders")
        extent = math.ceil(2*scale)
        expected = {m for m in range(-extent, extent+1) if abs(start+m/scale) < 1}
        orders = {}
        for order in row["orders"]:
            if order["side"] != side:
                continue
            m = order["m"]
            if type(m) is not int or m not in expected or m in orders or order["n"] != 0:
                raise ValueError("invalid grating order")
            x = start+m/scale
            if abs(x) >= 1-1e-12:
                raise ValueError("near grazing, OS Optics can drop this order")
            direction = [x, 0, math.copysign(math.sqrt(1-x*x), 1 if side == "T" else -1)]
            if not math.dist(direction, order["direction"]) < 1e-10:
                raise ValueError("direction disagrees with grating equation")
            (pp, ps), (sp, ss) = order["jones"]
            if complex(*ps) or complex(*sp):
                raise ValueError("cross-polarization cannot be represented")
            orders[m] = abs(complex(*ss))**2, abs(complex(*pp))**2
        if orders.keys() != expected:
            raise ValueError("missing propagating orders")
        if any(not sum(values) <= 1+1e-12 for values in zip(*orders.values())):
            raise ValueError("invalid order power")
        points[wave, angle] = orders
    waves = sorted({w for w, _ in points})
    angles = sorted({a for _, a in points})
    if any(y-x <= 2e-6 for x, y in zip(angles, angles[1:])):
        raise ValueError("overlapping native angle matching windows")
    if len(points) != len(waves)*len(angles):
        raise ValueError("incomplete angle-wavelength grid")
    modes = sorted({m for orders in points.values() for m in orders})
    if len(modes) > 65 or len(points)*len(modes)*2 > 8192:
        raise ValueError("split the grid for OS Optics")

    def efficiency(k):
        # Only nonpropagating slots lack an entry, and the engine skips them.
        return [points[w, a].get(m, (0., 0.))[k] for m in modes for w in waves for a in angles]

    response = dict(normalization="absolute", polarization_basis="te_tm", interpolation="points_only",
                    data_kind="independently_computed", wavelength_nm=waves, aoi_deg=angles,
                    orders=modes, efficiency_te=efficiency(0), efficiency_tm=efficiency(1))
    return dict(kind="diffraction_grating", mode="reflection" if side == "R" else "transmission",
                period_nm=period, grating_vector_local=[1, 0, 0], orders=modes, response=response)


def budgets(bank, *, balance_atol):
    """Separate native R/T traces with a shared, independently integrated layer loss."""
    if not math.isfinite(balance_atol) or balance_atol<0:
        raise ValueError("supply a nonnegative power fraction tolerance")
    traces = {side:convert(bank,side=side) for side in ("R","T")}
    reflected, transmitted = (traces[s]["response"] for s in ("R","T"))
    nodes = {(r["input"]["wavelength_nm"],r["input"]["angle_deg"]):r for r in bank["nodes"]}
    count = len(nodes)
    if any((len(t["response"]["orders"])+1)*count*2>8192 for t in traces.values()):
        raise ValueError("split the grid to include absorption")
    rows = []
    for wave in reflected["wavelength_nm"]:
        for angle in reflected["aoi_deg"]:
            node = nodes[wave,angle]
            row = dict(wavelength_nm=wave,angle_deg=angle)
            for pol,axis in (("s","te"),("p","tm")):
                layers = node.get("layer_absorption",{}).get(pol,[])
                if len(layers)!=len(bank["geometry"]["layers"]) or any(
                        not math.isfinite(v) or v < -balance_atol for v in layers):
                    raise ValueError("missing or invalid RCWA layer absorption, rebuild bank")
                loss = math.fsum(layers)
                r,t = [math.fsum(g["efficiency_"+axis][len(rows)::count])
                       for g in (reflected,transmitted)]
                residual = 1-r-t-loss
                if abs(residual)>balance_atol or loss < -balance_atol:
                    raise ValueError("order powers disagree with layer flux")
                # Native absorptions must be nonnegative. Keep signed evidence.
                for response in (reflected,transmitted):
                    response.setdefault("absorption_"+axis,[]).append(max(0.,loss))
                row[pol] = dict(R=r,T=t,A=loss,balance_error=residual)
            rows.append(row)
    return dict(source=bank["source"],balance_atol=balance_atol,nodes=rows,**traces)
