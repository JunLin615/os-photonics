"""Registered passive return paths for orthogonal guided power waves."""
from .port_receiver import _frequency, _number, _vector


def _registration(channels, planes):
    if (not isinstance(channels, list) or not channels
            or not all(isinstance(c, str) and c.strip() for c in channels)
            or len(set(channels)) != len(channels) or not isinstance(planes, list)
            or len(planes) != len(channels) or not all(map(_number, planes))):
        raise ValueError("supply unique channels and registered planes in nm")
    return dict(channels=channels, reference_planes_nm=planes, power_unit="W")


def _matrix(rows, m, n):
    import numpy as np
    if not isinstance(rows, list) or len(rows) != m or not m or not n:
        raise ValueError("wrong return matrix shape")
    a = np.array([_vector(row, n) for row in rows])
    if np.linalg.norm(a, 2) > 1+1e-7:
        raise ValueError("require passive overlaps and network")
    return a


def _row(a, f, registration, **evidence):
    import numpy as np
    pairs = np.stack((a.real, a.imag), axis=-1).tolist()
    _matrix(pairs, len(a), len(a))
    return dict(frequency_Hz=f, status="solved", S=pairs, passive=True, **registration, **evidence)


def _report(samples, uncovered):
    return dict(samples=samples, uncovered=uncovered, phase="exp(-iwt)",
                power_unit="W", basis="orthogonal_power_waves")


def optics(*, networks, channels, reference_planes_nm, tolerance_nm):
    """Compose explicit launch and collection overlaps with native OS Optics v1 exports."""
    from os_optics.contracts.network import LinearOpticalNetworkV1
    from os_optics.network import contract_hash_of
    from os_optics.network.conventions import conventions
    reg = _registration(channels, reference_planes_nm)
    if not networks or not _number(tolerance_nm) or tolerance_nm < 0:
        raise ValueError("need networks and a nonnegative wavelength tolerance")
    seen, samples, gaps = set(), [], []
    for link in networks:
        f = link["frequency_Hz"]
        key = _frequency(f)
        if key in seen:
            raise ValueError("duplicate frequency")
        seen.add(key)
        doc = link["document"]
        net = LinearOpticalNetworkV1.model_validate(doc)
        if (contract_hash_of(doc) != net.contract_hash or net.conventions != conventions()
                or net.wavelength_nm <= 0):
            raise ValueError("invalid native document or conventions")
        t = net.transfer_matrix
        if (link["columns"] != list(t.columns) or link["rows"] != list(t.rows)
                or tuple(x.mode_id for x in net.input_modes) != t.columns
                or tuple(x.mode_id for x in net.output_modes) != t.rows):
            raise ValueError("register native input and output modes in order")
        n, m, p = len(channels), len(t.columns), len(t.rows)
        launch = _matrix(link["launch"], m, n)
        collect = _matrix(link["collect"], n, p)
        transfer = _matrix(doc["transfer_matrix"]["entries"], p, m)
        delta = net.wavelength_nm - float(299792458000000000/key)
        evidence = dict(contract_hash=net.contract_hash, delta_nm=delta,
                        warnings=doc["validity"].get("warnings", []))
        if abs(delta) > tolerance_nm:
            gaps.append(dict(frequency_Hz=f, status="wavelength_mismatch", **evidence))
        else:
            samples.append(_row(collect @ transfer @ launch, f, reg, **evidence))
    return _report(samples, gaps)


def thermal(*, knots, temperature_K, channels, reference_planes_nm):
    """Piecewise Cartesian interpolation of registered return matrices. No extrapolation."""
    reg = _registration(channels, reference_planes_nm)
    n = len(channels)
    if not _number(temperature_K) or temperature_K <= 0 or not knots:
        raise ValueError("need temperature and load knots")
    axis, tables, union = [], [], {}
    for knot in knots:
        t, load = knot["temperature_K"], knot["load"]
        if not _number(t) or t <= 0 or (axis and t <= axis[-1]):
            raise ValueError("require increasing positive temperatures")
        if (load["basis"], load["phase"], load["power_unit"]) != ("orthogonal_power_waves", "exp(-iwt)", "W"):
            raise ValueError("incompatible load basis")
        axis.append(t)
        table = {}
        for row in load["samples"] + load["uncovered"]:
            key = _frequency(row["frequency_Hz"])
            if key in table:
                raise ValueError("duplicate frequency")
            union[key] = row["frequency_Hz"]
            table[key] = None
            if row["status"] == "solved":
                if row["passive"] is not True or any(row[k] != v for k, v in reg.items()):
                    raise ValueError("need passive loads registered at common planes")
                table[key] = _matrix(row["S"], n, n)
        tables.append(table)
    samples, gaps = [], []
    for key, f in union.items():
        if not axis[0] <= temperature_K <= axis[-1]:
            gaps.append(dict(frequency_Hz=f, status="outside_load_temperature"))
            continue
        hi = next(i for i, t in enumerate(axis) if t >= temperature_K)
        lo = hi if axis[hi] == temperature_K else hi-1
        a, b = tables[lo].get(key), tables[hi].get(key)
        if a is None or b is None:
            gaps.append(dict(frequency_Hz=f, status="missing_load_knot"))
            continue
        w = 0 if lo == hi else (temperature_K-axis[lo])/(axis[hi]-axis[lo])
        samples.append(_row((1-w)*a+w*b, f, reg, bracket_K=[axis[lo], axis[hi]], weight=w))
    return dict(_report(samples, gaps), temperature_K=temperature_K, domain_K=[axis[0],axis[-1]])


def trace(*, network, channels, reference_planes_nm, tolerance_nm, outgoing):
    """Resolve a single device output into native inputs, observations and guided return."""
    import numpy as np
    report = optics(networks=[network], channels=channels, reference_planes_nm=reference_planes_nm,
                    tolerance_nm=tolerance_nm)
    if report["uncovered"]:
        return report["uncovered"][0]
    n, m, p = len(channels), len(network["columns"]), len(network["rows"])
    b = np.array(_vector(outgoing, n))
    u = _matrix(network["launch"], m, n) @ b
    v = _matrix(network["document"]["transfer_matrix"]["entries"], p, m) @ u
    r = _matrix(network["collect"], n, p) @ v

    def records(names, a):
        return [dict(mode=k, amplitude=[float(z.real), float(z.imag)], power_W=float(abs(z)**2))
                for k, z in zip(names, a)]

    def power(a):
        return float(np.vdot(a, a).real)

    return dict(status="computed", frequency_Hz=network["frequency_Hz"],
                inputs=records(network["columns"], u), observations=records(network["rows"], v),
                returned=records(channels, r), unlaunched_W=power(b)-power(u),
                network_deficit_W=power(u)-power(v), uncollected_W=power(v)-power(r),
                contract_hash=report["samples"][0]["contract_hash"])


def validate(*, knots, temperature_K, held, refined, report, max_condition, **drive):
    """Follow a held load through the same feedback problem at three resolutions."""
    import numpy as np
    from .port_receiver import feedback
    if drive["power_unit"] != "W":
        raise ValueError("validation uses watts")
    reg = _registration(drive["channels"], drive["reference_planes_nm"])
    args = dict(temperature_K=temperature_K, channels=reg["channels"],
                reference_planes_nm=reg["reference_planes_nm"])
    if any(k["temperature_K"] == temperature_K for k in knots):
        raise ValueError("reserve a separate temperature")
    models = {"table": thermal(knots=knots, **args)}
    for label, model in (("held", held), ("refined", refined)):
        models[label] = thermal(knots=[dict(temperature_K=temperature_K, load=model)], **args)
    runs = {k:feedback(report=report, load=v, load_source=k, max_condition=max_condition,
                       **drive) for k,v in models.items()}
    entries = {k:{_frequency(r["frequency_Hz"]):r for r in v["samples"]}
               for k,v in models.items()}
    n = len(reg["channels"])
    lines = []
    for i, src in enumerate(drive["lines"]):
        f = _frequency(src["frequency_Hz"])
        checks = {k:v["checks"][i] for k,v in runs.items()}
        line = dict(frequency_Hz=str(f), status="incomplete",
                    states={k:v["status"] for k,v in checks.items()})
        lines.append(line)
        if any(v["status"] != "computed" for v in checks.values()):
            continue
        line.update(status="computed")
        for label, left, right in (("interpolation","table","held"),
                                   ("refinement","held","refined"), ("total","table","refined")):
            a, b = checks[left], checks[right]
            u, v = (np.array(_vector(z["outgoing"], n)) for z in (a,b))
            x, y = (_matrix(entries[k][f]["S"], n, n) for k in (left,right))
            line[label] = dict(operator_norm=float(np.linalg.norm(x-y, 2)),
                               outgoing_error_sqrt_W=float(np.linalg.norm(u-v)),
                               channel_delta_W=(abs(u)**2-abs(v)**2).tolist(),
                               net_load_delta_W=a["net_load_power"]-b["net_load_power"],
                               net_device_delta_W=a["net_device_power"]-b["net_device_power"])
    return dict(status="computed" if all(x["status"]=="computed" for x in lines) else "incomplete",
                temperature_K=temperature_K, lines=lines, runs=runs)
