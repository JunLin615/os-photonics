"""Fixed-geometry polarization response of a finite coherent receiver."""
from copy import deepcopy
from math import cos, sin, hypot, isfinite, sqrt, fsum


def _pair(z):
    return [z.real, z.imag]


def _dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def _electric(basis, x, y):
    return [_pair(x*u + y*v) for u, v in zip(*basis)]


def _power(H, x, y):
    return H[0]*abs(x)**2 + H[1]*abs(y)**2 + 2*(x.conjugate()*complex(*H[2])*y).real


def _response(packet, x, y):
    mode = sum(complex(*z)*a for z, a in zip(packet["mode_row_sqrt_W"], (x, y)))
    return (_power(packet["collected_W"], x, y), _power(packet["selected_W"], x, y), mode)


def _minimum(H):
    a, b, z = H
    return (a+b-hypot(a-b, 2*abs(complex(*z))))/2


def _difference(A, B):
    return [A[0]-B[0], A[1]-B[1], _pair(complex(*A[2])-complex(*B[2]))]


def _audit(packet):
    if packet["kind"] != "cubepolar" or len(packet["mode_row_sqrt_W"]) != 2:
        raise ValueError("expected cubepolar response")
    a, b = (complex(*z) for z in packet["mode_row_sqrt_W"])
    mode = [abs(a)**2, abs(b)**2, _pair(a.conjugate()*b)]
    C, S = packet["collected_W"], packet["selected_W"]
    floors = [_minimum(_difference(C, S)), _minimum(_difference(S, mode))]
    if not all(isfinite(v) for v in [*floors, *C[:2]]) or min(floors) < -1e-10*max(C[:2]):
        raise ValueError("inconsistent aperture, analyzer and mode powers")
    return floors


def build(request, input_x=None, source=None, wavelengths_nm=None, incidence_deg=None, focus_lines=None):
    """Generate a JSON-compatible response and one independent holdout."""
    from . import solve
    case = deepcopy(request)
    if focus_lines is not None:
        if any(v is not None for v in (input_x,source,wavelengths_nm,incidence_deg)):
            raise ValueError("focus_lines supplies wavelengths, glass pupils and receiver settings")
        return _chromatic_table(case, deepcopy(focus_lines))
    if wavelengths_nm is not None:
        if input_x is not None or source is not None:
            raise ValueError("use the patch source and p,s basis")
        if "glass_pupil" in case.get("support", {}):
            if incidence_deg is not None:
                raise ValueError("focused pupil does not accept incidence angles")
            return _focus_table(case, wavelengths_nm)
        if incidence_deg is None:
            return _channels(case, wavelengths_nm)
        if "angle_deg" in case or "azimuth_deg" in case:
            raise ValueError("omit fixed angles for incidence_deg")
        samples = {}
        for angle, azimuth in incidence_deg:
            if (not all(type(x) in (float,int) and isfinite(x) for x in (angle,azimuth))
                    or abs(angle) >= 90 or (angle,azimuth) in samples):
                raise ValueError("expected distinct physical incidence pairs")
            samples[angle,azimuth] = _channels(dict(case, angle_deg=angle, azimuth_deg=azimuth),
                                               wavelengths_nm)
        if not samples:
            raise ValueError("empty incidence list")
        spectra = list(samples.values())
        if spectra[0]["kind"] == "supported_patch_bank":
            return _bank([_angular(list(group)) for group in zip(*(s["channels"] for s in spectra))])
        return _angular(spectra)
    if incidence_deg is not None:
        raise ValueError("incidence_deg requires wavelengths_nm")
    if case.get("task") == "array_patch":
        receivers = case.pop("receivers", None)
        if (not isinstance(receivers, list) or len(receivers) != 1 or input_x is not None
                or source is not None or "jones" in case or "operation" in case
                or "support" in case or "iterative" in case):
            raise ValueError("provide one patch receiver and use the patch source and p,s basis")
        detector = receivers[0]
        keys = {"axis", "x_axis", "distance_m", "size_m", "reference_W", "analyzer",
                "reference_phase_rad", "wavefront", "nodes", "rtol"}
        if not isinstance(detector, dict) or set(detector) - keys:
            raise ValueError("use receiver geometry and a fixed reference without device or irradiance")
        models = solve(dict(case, operation="build"))["result"]
        if models["status"] != "built":
            return dict(status=models["status"], reason=models["reason"], patch=request)
        device = models["finite_model"]
        if device is None:
            raise ValueError("polarization export needs an occupied patch")
        del device["polarization"]
        probe = dict(detector, task="cubereceiver", device=device,
                     irradiance_W_m2=case["irradiance_W_m2"])
        packet = build(probe, models["incident"]["p_axis"], case["source"])
        packet.update(patch=deepcopy(request), basis_order=["p", "s"],
                      phase="exp(-iwt)", reference_origin_nm=[0, 0, 0])
        return packet
    if input_x is None:
        raise ValueError("provide a transverse input_x for cubereceiver")
    dev = case["device"]
    k = dev.get("direction", [0, 0, 1])
    if case.get("task") != "cubereceiver" or "polarization" in dev or case.get("mode_goal"):
        raise ValueError("provide a cubereceiver without preset polarization or mode_goal")
    if not isinstance(source, str) or not source.strip():
        raise ValueError("source provenance required")
    if (len(input_x) != 3 or len(k) != 3 or not all(map(isfinite, input_x))
            or abs(_dot(input_x, input_x)-1) > 1e-12 or abs(_dot(input_x, k)) > 1e-12):
        raise ValueError("expected transverse real unit input_x")
    y = [k[i-2]*input_x[i-1]-k[i-1]*input_x[i-2] for i in range(3)]
    basis = [list(input_x), y]
    probes = _probes()
    results = [item["result"] for item in solve([
        dict(case, device=dict(dev, polarization=_electric(basis, x, y0))) for x, y0 in probes])]
    return _reduce(case, source, basis, results)


def _probes():
    h = sqrt(.5)
    return [(1, 0), (0, 1), (h, h), (h, h*1j), (.6, -.48-.64j)]


def _matrix(values):
    a, b, p, q = values
    mean = (a+b)/2
    return [a, b, [p-mean, mean-q]]


def _reduce(case, source, basis, results):
    probes = _probes()
    if any(r["status"] != "computed" for r in results):
        return dict(status="unresolved", request=case, source=source, probes=results)

    def matrix(key):
        return _matrix(r[key] for r in results[:4])

    packet = dict(kind="cubepolar", request=case, source=source, input_basis=basis,
                  collected_W=matrix("collected_W"), selected_W=matrix("selected_W"),
                  mode_row_sqrt_W=[r["mode_sqrt_W"] for r in results[:2]],
                  probe_diagnostics=[r["diagnostics"] for r in results])
    packet["minimum_slack_W"] = _audit(packet)
    C, S, m = _response(packet, *probes[-1])
    actual = results[-1]
    errors = [C-actual["collected_W"], S-actual["selected_W"], abs(m-complex(*actual["mode_sqrt_W"]))]
    scale = max(packet["collected_W"][:2])
    packet["holdout"] = dict(jones=list(map(_pair, probes[-1])), collected_error_W=errors[0],
                             selected_error_W=errors[1], mode_error_sqrt_W=errors[2])
    packet["status"] = ("computed" if max(abs(errors[0]), abs(errors[1])) <=
                        1e-9*scale and errors[2] <= 1e-9*sqrt(scale) else "unresolved")
    return packet


def replay(packet, ensemble):
    """Average an explicit sequence of (probability, complex x, complex y)."""
    if packet.get("status") != "computed":
        raise ValueError("unresolved response")
    _audit(packet)
    case = packet["request"]
    R = case.get("reference_W", 0.)
    theta = case.get("reference_phase_rad", 0.)
    if not isfinite(R) or R < 0 or not isfinite(theta):
        raise ValueError("invalid reference")
    mass = C = S = P = 0.
    M = 0j
    for p, x, y in ensemble:
        x, y = complex(x), complex(y)
        n = abs(x)**2+abs(y)**2
        if not isfinite(p) or p < 0 or not isfinite(n) or abs(n-1) > 1e-12:
            raise ValueError("require nonnegative weights and unit Jones vectors")
        c, s, m = _response(packet, x, y)
        mass += p
        C += p*c
        S += p*s
        P += p*abs(m)**2
        M += p*m
    if abs(mass-1) > 1e-12:
        raise ValueError("ensemble probabilities must sum to one")
    beat = 2*sqrt(R)*(M*complex(cos(theta), -sin(theta))).real
    return dict(collected_W=C, selected_W=S, mode_W=P, mean_mode_sqrt_W=_pair(M),
                beat_W=beat, plus_W=(S+R+beat)/2, minus_W=(S+R-beat)/2)


def coherency_bounds(packet, xx, xy):
    """Sharp extrema for unit Jones draws with Jxx=xx and Jxy=E[x conj(y)]."""
    if packet.get("status") != "computed":
        raise ValueError("unresolved response")
    _audit(packet)
    xy = complex(xy)
    if (not 0 <= xx <= 1 or not isfinite(abs(xy))
            or abs(xy) > sqrt(xx*(1-xx))*(1+1e-14)):
        raise ValueError("expected positive semidefinite unit-trace coherency")
    a, b = (complex(*z) for z in packet["mode_row_sqrt_W"])
    n = hypot(abs(a), abs(b))
    a, b = (a/n, b/n) if n else (1+0j, 0j)
    # U has first row proportional to the detected mode.
    # Rotate J to U J U*, retaining the complex cross term.
    sample = xy.conjugate()/sqrt(xx) if xx else 0j
    columns = [(sqrt(xx), sample), (0., sqrt(max(0., 1-xx-abs(sample)**2)))]
    rotated = [(a*x+b*y, -b.conjugate()*x+a.conjugate()*y) for x,y in columns]
    left = sqrt(sum(abs(l)**2 for l,r in rotated))
    right = sqrt(sum(abs(r)**2 for l,r in rotated))
    cross = sum(l*r.conjugate() for l,r in rotated)
    cap = left*right
    rho = min(1., abs(cross)/cap) if cap else 0.
    direction = cross.conjugate()/abs(cross) if cross else 1.
    theta = packet["request"].get("reference_phase_rad", 0.)
    phase = complex(cos(theta), sin(theta))
    states = []
    for sign in (-1, 1):
        l = left*phase
        r = sign*right*phase*direction
        states.append(((1+sign*rho)/2, a.conjugate()*l-b*r, b.conjugate()*l+a*r))
    xx_error = sum(p*abs(x)**2 for p,x,y in states)-xx
    xy_error = sum(p*x*y.conjugate() for p,x,y in states)-xy
    mismatch = max(abs(xx_error), abs(xy_error))
    if mismatch > 1e-12:
        return dict(status="unresolved", witness_error=mismatch)
    result = replay(packet, states)
    limit = 2*sqrt(packet["request"].get("reference_W", 0.))*sqrt(result["mode_W"])
    return dict(status="computed", witness_error=mismatch, beat_W=[-limit, limit],
                selected_W=result["selected_W"], collected_W=result["collected_W"],
                mode_W=result["mode_W"],
                upper_states=[[p, _pair(x), _pair(y)] for p,x,y in states])


def _stokes_form(H):
    a, b, (re, im) = H
    return (a+b)/2, [(a-b)/2, re, im]


def _support(row, normal, low, high):
    # Maximize row dot s in the unit ball, low <= normal dot s <= high.
    length = hypot(*row)
    if normal is None:
        return [v/length for v in row] if length else [0.]*3
    axial = _dot(normal, row)
    t = min(high, max(low, axial/length if length else 0.))
    lateral = [v-axial*w for v,w in zip(row, normal)]
    # Remove residual along the constraint axis after cancellation.
    correction = _dot(lateral, normal)
    lateral = [v-correction*w for v,w in zip(lateral, normal)]
    radius = sqrt(max(0., 1-t*t))
    size = hypot(*lateral)
    return [t*w + (radius*(v/size) if size > 1e-14*length else 0.)
            for v,w in zip(lateral, normal)]


def aperture_bounds(packet, collected_range_W, source):
    """Constrain a fixed-irradiance Stokes ball by a total aperture reading."""
    if packet.get("status") != "computed" or not isinstance(source, str) or not source.strip():
        raise ValueError("computed response and reading provenance required")
    _audit(packet)
    lo, hi = collected_range_W
    if not all(map(isfinite, (lo, hi))) or not 0 <= lo <= hi:
        raise ValueError("expected an ordered nonnegative interval in W")
    center, c = _stokes_form(packet["collected_W"])
    length = hypot(*c)
    result = dict(source=source, collected_range_W=[lo, hi],
                  attainable_W=[center-length, center+length])
    if hi < center-length or lo > center+length:
        return dict(result, status="inconsistent")
    normal = [v/length for v in c] if length else None
    low, high = (-1., 1.)
    if normal:
        low, high = [min(1., max(-1., (v-center)/length)) for v in (lo, hi)]

    def extrema(H):
        offset, row = _stokes_form(H)
        values, witnesses = [], []
        for sign in (-1, 1):
            s = _support([sign*v for v in row], normal, low, high)
            reading = center+_dot(c, s)
            values.append(offset+_dot(row, s))
            witnesses.append(dict(quv=s, collected_W=reading))
        return dict(range_W=values, witnesses=witnesses)

    a, b = (complex(*z) for z in packet["mode_row_sqrt_W"])
    mode = [abs(a)**2, abs(b)**2, _pair(a.conjugate()*b)]
    return dict(result, status="computed", selected=extrema(packet["selected_W"]),
                mode=extrema(mode))


def _wavelength(w):
    return type(w) in (float, int) and isfinite(w) and w > 0


def _ledger(results):
    """Reduce the whole scattering and layer absorption separately from the pupil."""
    rows = [item["result"]["finite"] for item in results]
    outputs = [[f["work_W"], f["scattering_W"], *f["layer_W"]] for f in rows]
    forms = [_matrix(v) for v in zip(*outputs[:4])]
    errors = [_power(H, *_probes()[-1]) - value for H,value in zip(forms, outputs[-1])]
    scale = max(forms[0][:2])
    floor = min(map(_minimum, forms))
    ok = max(map(abs, errors)) <= 1e-9*scale and floor >= -1e-10*scale
    return dict(status="computed" if ok else "unresolved", work_W=forms[0],
                scattering_W=forms[1], layer_W=forms[2:], minimum_W=floor,
                holdout_error_W=errors, probe_balance_W=[f["balance_error_W"] for f in rows])


def _sum_ledger(samples):
    """Combine (weight, work, scattering, layer powers) without renormalization."""
    work = fsum(w*a for w,a,b,layers in samples)
    scattering = fsum(w*b for w,a,b,layers in samples)
    count = len(samples[0][3])
    if not all(len(layers)==count for w,a,b,layers in samples):
        raise ValueError("inconsistent layer counts")
    layers = [fsum(w*values[i] for w,a,b,values in samples) for i in range(count)]
    absorbed = fsum(layers)
    return dict(status="computed" if min(work,scattering,*layers)>=0 else "unresolved",
                work_W=work, scattering_W=scattering, layer_W=layers, absorption_W=absorbed,
                balance_error_W=work-scattering-absorbed)


def _combined_status(rows):
    states = {r["status"] for r in rows}
    return next(iter(states)) if len(states)==1 else "partial"


def _angular(spectra):
    return dict(kind="supported_patch_beam", status=_combined_status(spectra), spectra=spectra)


def _bank(channels):
    return dict(kind="supported_patch_bank", status=_combined_status(channels), channels=channels)


def _solve_probes(case, w):
    from . import solve
    return solve([dict(case, wavelength_nm=w, operation="finite",
                       jones=[_pair(x), _pair(y)]) for x,y in _probes()])


def _channels(case, wavelengths):
    support = case.get("support", {})
    if "collections" not in support:
        return _spectrum(case, wavelengths)
    settings = dict(support)
    detectors = settings.pop("collections")
    if ("collection" in settings or not isinstance(detectors, list)
            or not 1 <= len(detectors) <= 16 or not all(isinstance(d,dict) for d in detectors)):
        raise ValueError("provide one to sixteen collections without collection")
    channels = [dict(case, support=dict(settings, collection=d)) for d in detectors]
    # Share the field solve across all objectives at one wavelength.
    # If a pupil falls outside the dispersive exit medium's NA, preserve
    # the other channels by retrying that wavelength independently.
    tables = [[] for _ in channels]
    _validate_wavelengths(wavelengths)
    for w in wavelengths:
        try:
            shared = _solve_probes(case,w)
        except ValueError:
            shared = None
        for i,channel in enumerate(channels):
            single = None
            if shared is not None:
                single = []
                for item in shared:
                    result = dict(item["result"])
                    finite = dict(result.get("finite", {}))
                    if "collections" in finite:
                        finite["collection"] = finite.pop("collections")[i]
                    single.append(dict(result=dict(result,finite=finite)))
            tables[i].extend(_spectrum(channel,[w],single)["rows"])
    return _bank([_table(channel, rows) for channel,rows in zip(channels,tables)])


def _validate_wavelengths(wavelengths):
    if (not wavelengths or not all(map(_wavelength, wavelengths))
            or len(set(wavelengths)) != len(wavelengths)):
        raise ValueError("expected distinct positive wavelengths")


def _spectrum(case, wavelengths, shared=None):
    collection = case.get("support", {}).get("collection", {})
    if (case.get("task") != "array_patch" or not collection.get("receive")
            or "stokes" in collection or {"wavelength_nm", "jones", "operation"} & case.keys()):
        raise ValueError("provide support.collection.receive without fixed wavelength, drive or operation")
    _validate_wavelengths(wavelengths)
    rows = []
    for w in wavelengths:
        try:
            results = shared if shared is not None else _solve_probes(case,w)
            probes = []
            for item in results:
                r = item["result"]
                f = r.get("finite", {})
                c = f.get("collection", {})
                port = c.get("receive", {})
                status = next((v.get("status", "missing_collection") for v in (r,c,port)
                               if v.get("status") != "computed"), "computed")
                report = dict(status=status, diagnostics=[v.get("diagnostics") for v in (f,c,port)],
                              reason=r.get("reason"), warnings=r["warnings"])
                if status == "computed":
                    scale = case["irradiance_W_m2"]*1e-18
                    report.update(collected_W=scale*c["collected_nm2"],
                                  selected_W=scale*c["selected_nm2"],
                                  mode_sqrt_W=port["signal_sqrt_W"])
                probes.append(report)
            basis = [r["incident"][key] for key in ("p_axis", "s_axis")]
            row = _reduce(dict(wavelength_nm=w), case["source"], basis, probes)
            if row["status"] == "computed":
                row["ledger"] = _ledger(results)
            row.update(kind="subvoxel_polarization", indices_at_wavelength=r.get("indices_at_wavelength", {}),
                       warnings=r["warnings"], interface_z_nm=r["interface_z_nm"])
        except ValueError as exc:
            row = dict(status="error", error=str(exc))
        rows.append(dict(row, wavelength_nm=w))
    return _table(case, rows)


def _table(case, rows):
    valid = [r["wavelength_nm"] for r in rows if r["status"] == "computed"]
    return dict(kind="supported_patch_spectrum", patch=case, rows=rows,
                status="computed" if len(valid)==len(rows) else "partial" if valid else "unavailable",
                valid_wavelengths_nm=valid, basis_order=["p", "s"], phase="exp(-iwt)",
                reference_origin_nm=[0,0,0], interpolation=False)


def read_spectrum(packet, wavelength_nm, angle_deg, azimuth_deg, ensemble):
    """Exact fixed-incidence lookup. Only the coupled mode enters these ports."""
    if packet.get("kind") != "supported_patch_spectrum" or not _wavelength(wavelength_nm):
        raise ValueError("expected supported patch spectrum and positive wavelength")
    case = packet["patch"]
    meta = dict(wavelength_nm=wavelength_nm, angle_deg=angle_deg, azimuth_deg=azimuth_deg)
    if angle_deg != case.get("angle_deg", 0) or azimuth_deg != case.get("azimuth_deg", 0):
        return dict(meta, status="outside_domain")
    matches = [r for r in packet["rows"] if r["wavelength_nm"] == wavelength_nm]
    if not matches:
        return dict(meta, status="outside_domain")
    row, = matches
    if row["status"] != "computed":
        return dict(meta, status=row["status"], diagnostics=row)
    if (wavelength_nm not in packet["valid_wavelengths_nm"]
            or row["request"] != dict(wavelength_nm=wavelength_nm)):
        raise ValueError("inconsistent wavelength domain")
    states = [(p, complex(*x), complex(*y)) for p,x,y in ensemble]
    if row["kind"] != "subvoxel_polarization":
        raise ValueError("unexpected supported response")
    result = replay(dict(row, kind="cubepolar"), states)
    request = case["support"]["collection"]["receive"]
    reference = complex(*request["reference_sqrt_W"])
    frames = []
    for t in request["phase_rad"]:
        ref = reference*complex(cos(t), sin(t))
        plus = minus = beat = 0.
        for p,x,y in states:
            m = _response(row, x, y)[2]
            plus += p*abs(m+ref)**2/2
            minus += p*abs(m-ref)**2/2
            beat += p*2*(m*ref.conjugate()).real
        frames.append(dict(phase_rad=t, plus_W=plus, minus_W=minus, balanced_W=beat))
    ledger = row.get("ledger", {})
    if ledger.get("status") == "computed":
        meta["ledger"] = _sum_ledger([
            (p, _power(ledger["work_W"],x,y), _power(ledger["scattering_W"],x,y),
             [_power(H,x,y) for H in ledger["layer_W"]]) for p,x,y in states])
    else:
        meta["ledger"] = dict(status=ledger.get("status","unavailable"))
    return dict(meta, status="computed", collected_W=result["collected_W"],
                selected_W=result["selected_W"], signal_W=result["mode_W"],
                mean_signal_sqrt_W=result["mean_mode_sqrt_W"], frames=frames)


def read_beam(packet, rays):
    """Dwell-weighted exposures at fixed irradiance and reference settings."""
    if packet["kind"] != "supported_patch_beam":
        raise ValueError("expected supported patch beam")
    table = {}
    common = None
    for spectrum in packet["spectra"]:
        case = dict(spectrum["patch"])
        key = case.pop("angle_deg"), case.pop("azimuth_deg")
        if key in table or (common is not None and common != case):
            raise ValueError("inconsistent device or duplicate direction")
        table[key] = spectrum
        common = case
    if not table:
        raise ValueError("empty angular table")
    rows = []
    for ray in rays:
        weight = ray["weight"]
        if type(weight) not in (float,int) or not isfinite(weight) or weight < 0:
            raise ValueError("require nonnegative dwell fractions")
        query = dict(ray)
        del query["weight"]
        key = query["angle_deg"], query["azimuth_deg"]
        if not all(type(x) in (float,int) and isfinite(x) for x in key):
            raise ValueError("require finite incidence")
        if key in table:
            rows.append(dict(read_spectrum(table[key], **query), weight=weight))
        else:
            if not _wavelength(query["wavelength_nm"]):
                raise ValueError("require positive wavelength")
            rows.append(dict(weight=weight, status="outside_domain", angle_deg=key[0],
                             azimuth_deg=key[1], wavelength_nm=query["wavelength_nm"]))
    if abs(fsum(row["weight"] for row in rows)-1) > 1e-12:
        raise ValueError("dwell fractions must sum to one")
    ok = [r for r in rows if r["status"] == "computed" and r["weight"] > 0]
    covered = fsum(r["weight"] for r in ok)
    missed = fsum(r["weight"] for r in rows if r["status"] != "computed")
    result = dict(rows=rows, covered_weight=covered, missing_weight=missed,
                  status="unavailable" if not ok else "partial" if missed else "computed")
    if ok:
        totals = {k: fsum(r["weight"]*r[k] for r in ok)
                  for k in ("collected_W", "selected_W", "signal_W")}
        totals["frames"] = [
            dict(phase_rad=f["phase_rad"], **{
                k: fsum(r["weight"]*r["frames"][i][k] for r in ok)
                for k in ("plus_W", "minus_W", "balanced_W")})
            for i,f in enumerate(ok[0]["frames"])]
        if all(r["ledger"]["status"] == "computed" for r in ok):
            totals["ledger"] = _sum_ledger([
                (r["weight"], r["ledger"]["work_W"], r["ledger"]["scattering_W"],
                 r["ledger"]["layer_W"]) for r in ok])
        else:
            totals["ledger"] = dict(status="unavailable")
        result["covered_contribution"] = totals
    return result


def read_bank(packet, **query):
    """Replay an identical input on each independent receiver, in request order."""
    if packet.get("kind") != "supported_patch_bank" or not packet["channels"]:
        raise ValueError("expected a populated supported patch bank")
    rows = []
    for channel in packet["channels"]:
        if channel["kind"] == "supported_patch_beam":
            rows.append(read_beam(channel, **query))
        else:
            rows.append(read_spectrum(channel, **query))
    return dict(status=_combined_status(rows), channels=rows)


_FLUX = ("reflected_W", "transmitted_W", "empty_reflected_W", "empty_transmitted_W",
         "reflected_cross_W", "transmitted_cross_W", "absorbed_W", "balance_error_W")


def _focus_port(results, index):
    probes, empty = [], []
    for item in results:
        f = item["result"]["finite"]
        c, t = f["collections"][index], f["beam"]["receivers"][index]
        port = c["receive"]
        status = next((v["status"] for v in (c, port, t) if v["status"] != "computed"), "computed")
        scale = f["illumination"]["reference_W_m2"]*1e-18
        probes.append(dict(status=status, collected_W=scale*c["collected_nm2"],
                           selected_W=scale*c["selected_nm2"], mode_sqrt_W=port["signal_sqrt_W"],
                           diagnostics=[c["diagnostics"], port["diagnostics"], t["amplitude_change_sqrt_W"]]))
        empty.append(t["empty_sqrt_W"])
    packet = _reduce({}, "scattered", [[1,0,0],[0,-1,0]], probes)
    if packet["status"] == "computed":
        error = abs(sum(complex(*z)*a for z,a in zip(empty, _probes()[-1]))-complex(*empty[-1]))
        packet.update(empty_row_sqrt_W=empty[:2], empty_holdout_error_sqrt_W=error)
        if error > 1e-9*sqrt(f["illumination"]["power_W"]):
            packet["status"] = "unresolved"
    return packet


def _focus_sites(rows):
    sites = []
    for group in zip(*(r["finite"]["sites"] for r in rows)):
        base = dict(group[0])
        del base["absorption_W"]
        form = _matrix(s["absorption_W"] for s in group[:4])
        error = _power(form,*_probes()[-1])-group[-1]["absorption_W"]
        sites.append(dict(base, absorption_W=form, holdout_error_W=error))
    scale = max(r["finite"]["absorption_W"] for r in rows)
    error = fsum(abs(s["holdout_error_W"]) for s in sites)
    floor = min(_minimum(s["absorption_W"]) for s in sites)
    return dict(status="computed" if error<=1e-9*scale and floor>=-1e-10*scale else "unresolved",
                sites=sites, pitch_nm=rows[0]["pitch_nm"], holdout_l1_W=error, minimum_W=floor)


def _focus_device(packet, samples, flux):
    case = packet["patch"]
    meta = dict(task="focused_absorption", source=case["source"], periods=case["periods"],
                covered_weight=flux["covered_weight"], missing_weight=flux["missing_weight"])
    if flux["status"]=="unavailable":
        return dict(meta,status="unavailable")
    # Dispersion can remove an index-matched site from one solve. Merge by
    # original patch lattice coordinate, never by serialized list position.
    sites = {}
    wavelengths = {}
    pitch = None
    for s in samples:
        if not s["weight"] or s["status"]!="computed":
            continue
        local = s.get("local")
        if not local or local["status"]!="computed":
            return dict(meta,status="unresolved" if local else "unavailable")
        if pitch is not None and pitch != local["pitch_nm"]:
            raise ValueError("inconsistent patch pitches")
        pitch = local["pitch_nm"]
        wavelengths[s["wavelength_nm"]] = None
        for site in local["sites"]:
            info = dict(site)
            value = info.pop("absorption_W")
            key = tuple(site["ijk"])
            previous, terms = sites.setdefault(key,(info,{}))
            if previous != info:
                raise ValueError("inconsistent patch site")
            terms.setdefault(s["wavelength_nm"],[]).append(s["weight"]*value)
    ledger = flux["covered_contribution"]["ledger"]
    combined = []
    for info,terms in sites.values():
        powers = [fsum(terms.get(w,[])) for w in wavelengths]
        combined.append(dict(info,absorption_W=fsum(powers),spectral_W=powers))
    delta = fsum(s["absorption_W"] for s in combined)-ledger["absorption_W"]
    ok = (ledger["status"]=="computed" and abs(delta)<=1e-10*ledger["absorption_W"]
          and all(min(s["spectral_W"])>=0 for s in combined))
    return dict(meta,status=flux["status"] if ok else "unresolved", pitch_nm=pitch, sites=combined,
                ledger=ledger, wavelengths_nm=list(wavelengths), mapping_error_W=delta)


def _focus_moments(rows):
    model = rows[0]["finite_model"]
    sites,errors = [],[]
    for x,y,test in zip(*(rows[i]["substrate_moments"] for i in (0,1,-1))):
        u,v = x["moment_nm3"],y["moment_nm3"]
        sites.append(dict(center_nm=x["center_nm"],basis_nm3=[u,v]))
        a,b = _probes()[-1]
        errors.extend(abs(a*complex(*r)+b*complex(*s)-complex(*t))
                      for r,s,t in zip(u,v,test["moment_nm3"]))
    return dict(sites=sites,host_n=model["background_n"],glass_n=model["substrate_n"],
                **({"support_layers":model["support_layers"]} if "support_layers" in model else {}),
                pupil=model["glass_pupil"],max_holdout_error_nm3=max(errors))


def _stack_far(layers, host, k, m, q, w, v, tm):
    """Propagate outgoing unit waves separately from either exterior."""
    from cmath import sqrt, exp
    def propagate(admittance, destination, order):
        field, current, attenuation = 1, admittance, 1
        for layer in order:
            n = layer["n"]/host
            nz = layer.get("n_z",layer["n"])/host if tm else n
            z = sqrt((nz-q)*(nz+q))*n/nz
            h = k*layer["thickness_nm"]
            f = n*n if tm else 1
            a = exp(1j*z*h-z.imag*h)
            b = exp(-1j*z.real*h)
            attenuation *= exp(-z.imag*h).real
            c, d = (a+b)/2, (b-a)/(2*z) if z else -1j*h
            field, current = c*field+d*f*current, c*current+d*z*z/f*field
        denominator = destination*field+current
        return (destination*field-current)/denominator, 2*destination*attenuation/denominator
    y = v/(m*m) if tm else v
    front, _ = propagate(y,w,reversed(layers))
    back, trans = propagate(w,y,layers)
    return front, -back if tm else back, trans*m if tm else trans


def focus_far(packet, wavelength_nm, jones, directions, power_W=None):
    """Transported x',y' amplitudes in sqrt(W/sr) at the interface phase origin."""
    from cmath import exp
    from math import pi, radians
    if packet.get("kind")!="focused_patch" or not _wavelength(wavelength_nm) or not directions:
        raise ValueError("expected focused packet, wavelength and directions")
    x,y = (complex(*z) for z in jones)
    _check_states([(1.,x,y)])
    line, = [r for r in packet["rows"] if r["wavelength_nm"]==wavelength_nm] or [dict(status="outside_domain")]
    if line["status"]!="computed":
        return dict(status=line["status"])
    if not line.get("radiation"):
        return dict(status="moments_unavailable")
    data = line["radiation"]
    pupil = data["pupil"]
    power = pupil["power_W"] if power_W is None else power_W
    if type(power) not in (float,int) or not 0<=power<float("inf"):
        raise ValueError("expected nonnegative pupil watts")
    host,glass = data["host_n"],data["glass_n"]
    m,k = glass/host,2*pi*host/wavelength_nm
    normalization = k*k*sqrt(power)*glass/wavelength_nm
    empty_scale = -1j*sqrt(power/line["probes"][0]["illumination"]["solid_angle_sr"])
    ox,oy = pupil.get("origin_xy_nm",[0,0])
    dipoles = []
    for site in data["sites"]:
        vector = [x*complex(*r)+y*complex(*s) for r,s in zip(*site["basis_nm3"])]
        dipoles.append((site["center_nm"],vector))

    def sample(side,na,azimuth_deg):
        upper = side=="upper"
        if (side not in ("upper","substrate") or not 0<=na<(host if upper else glass)
                or not isfinite(azimuth_deg)):
            raise ValueError("expected propagating upper or substrate direction below grazing")
        phi = radians(azimuth_deg%360)
        a,b,q = cos(phi),sin(phi),na/host
        w = sqrt((1-q)*(1+q)) if q<=1 else 1j*sqrt((q-1)*(q+1))
        v = sqrt((m-q)*(m+q))
        ts,tp = 2*v/(v+w),2*m*v/(v+m*m*w)
        rs,rp = ts-1,1-tp/m
        front_s,front_p = -rs,rp
        if "support_layers" in data:
            args = data["support_layers"],host,k,m,q,w,v
            front_s,rs,ts = _stack_far(*args,False)
            front_p,rp,tp = _stack_far(*args,True)
        S,P = 0j,0j
        for (cx,cy,cz),(px,py,pz) in dipoles:
            phase = -k*q*(a*cx+b*cy)
            down = exp(1j*(phase+k*w*cz))
            s,p = a*py-b*px,w*(a*px+b*py)
            if upper:
                up = exp(1j*(phase-k*w*cz))
                S += (up+front_s*down)*s
                P += up*(p-q*pz)-front_p*down*(p+q*pz)
            else:
                S += sqrt(m)*ts*down*s
                P += sqrt(m)*tp*down*(p+q*pz)
        scattered = [normalization*(a*P-b*S),normalization*(b*P+a*S)]
        empty = [0j,0j]
        if pupil.get("inner_na",0)<=na<=pupil["na"]:
            phase = empty_scale*exp(-1j*k*q*(a*ox+b*oy))
            phase *= exp(1j*pupil.get("vortex",0)*phi)
            if "profile_na" in pupil:
                profile = pupil["profile_na"]
                def mu(n):
                    return sqrt((glass-n)*(glass+n))/glass
                for left,right in zip(profile,profile[1:]):
                    if left[0]<=na<=right[0]:
                        t=(mu(left[0])-mu(na))/(mu(left[0])-mu(right[0]))
                        phase *= ((1-t)*complex(*left[1:])+t*complex(*right[1:]))/line["probes"][0]["illumination"]["profile_rms"]
                        break
            s,p = a*y-b*x,a*x+b*y
            if upper:
                phase *= w/(sqrt(m)*v)
                s,p = ts*s,tp*p
            else:
                s,p = rs*s,rp*p
            empty = [phase*(a*p-b*s),phase*(b*p+a*s)]
        total = [e+s for e,s in zip(empty,scattered)]
        return dict(side=side,na=na,azimuth_deg=azimuth_deg,
                    empty=list(map(_pair,empty)),scattered=list(map(_pair,scattered)),
                    total=list(map(_pair,total)),total_W_sr=fsum(abs(t)**2 for t in total),
                    interference_W_sr=fsum(2*(e.conjugate()*s).real for e,s in zip(empty,scattered)))
    return dict(status="computed",power_W=power,wavelength_nm=wavelength_nm,
                max_holdout_error_nm3=data["max_holdout_error_nm3"],
                rows=[sample(**d) for d in directions])


def focus_guided(packet, wavelength_nm, jones, sectors, panels=64, power_W=None):
    """Mode-resolved outgoing sector powers in a transparent stack with matched claddings."""
    from cmath import exp
    from math import pi, radians
    if (packet.get("kind")!="focused_patch" or not _wavelength(wavelength_nm)
            or type(panels) is not int or panels<2 or not sectors):
        raise ValueError("expected focused packet, wavelength, sectors and panels >= 2")
    x,y = (complex(*z) for z in jones)
    _check_states([(1.,x,y)])
    line, = [r for r in packet["rows"] if r["wavelength_nm"]==wavelength_nm] or [dict(status="outside_domain")]
    if line["status"]!="computed":
        return dict(status=line["status"])
    data = line.get("radiation")
    if not data:
        return dict(status="moments_unavailable")
    modes = line["probes"][0]["flux"].get("modes")
    if not modes:
        return dict(status="modes_unavailable")
    power = data["pupil"]["power_W"] if power_W is None else power_W
    if not 0<=power<float("inf"):
        raise ValueError("expected nonnegative pupil watts")
    k = 2*pi*data["host_n"]/wavelength_nm
    sites = [(site["center_nm"],[x*complex(*u)+y*complex(*v) for u,v in zip(*site["basis_nm3"])])
             for site in data["sites"]]

    def project(mode,phi):
        a,b = cos(phi),sin(phi)
        u,q = mode["u"],mode["q"]
        total = 0j
        for (cx,cy,cz),(px,py,pz) in sites:
            p = a*py-b*px if mode["polarization"]=="TE" else 1j*u*(a*px+b*py)+q*pz
            total += exp(-k*(u*cz+1j*q*(a*cx+b*cy)))*p
        return power*k**6*mode["residue"]*abs(total)**2/(2*pi)

    rows = []
    for start,end in sectors:
        if not (isfinite(start) and 0<end-start<=360):
            raise ValueError("supply increasing sectors of at most 360 degrees")
        a,d = radians(start%360),radians(end-start)
        terms = []
        for mode in modes:
            def integral(n):
                values = [project(mode,a+d*j/(2*n)) for j in range(2*n+1)]
                return d*(values[0]+values[-1]+4*fsum(values[1::2])+2*fsum(values[2:-1:2]))/(6*n)
            coarse,fine = integral(panels),integral(2*panels)
            terms.append(dict(polarization=mode["polarization"],order=mode["order"],
                              effective_n=mode["effective_n"],power_W=fine,change_W=fine-coarse))
        rows.append(dict(sector_deg=[start,end],modes=terms,power_W=fsum(t["power_W"] for t in terms),
                         change_l1_W=fsum(abs(t["change_W"]) for t in terms)))
    return dict(status="computed",panels=2*panels,rows=rows,power_W=power,wavelength_nm=wavelength_nm)


def focus_near(packet, wavelength_nm, jones):
    """Read normalized complex electric fields at registered probes."""
    if packet.get("kind")!="focused_patch" or not _wavelength(wavelength_nm):
        raise ValueError("expected focused packet and wavelength")
    x,y=(complex(*z) for z in jones)
    _check_states([(1.,x,y)])
    line,=[r for r in packet["rows"] if r["wavelength_nm"]==wavelength_nm] or [dict(status="outside_domain")]
    if line["status"]!="computed":
        return dict(status=line["status"])
    near=line.get("near")
    if not near:
        return dict(status="probes_unavailable")
    if any(r["status"]!="computed" for r in near):
        return dict(status="probe_unresolved")
    result=[]
    for a,b in zip(near[0]["rows"],near[1]["rows"]):
        row=dict(point_nm=a["point_nm"],nearest_nm=a["nearest_nm"])
        keys = (("ordinary","supercritical","evanescent","transmitted")
                if a["point_nm"][2]<0 else ("direct","reflected"))
        if "incident" in a:
            keys = ("incident","returning",*keys)
        if "support_layer" in a:
            row["support_layer"] = a["support_layer"]
            if "total_h" in a:
                keys = (*keys,"total_h","empty_h","scattered_h")
        for key in ("empty","total",*keys):
            row[key]=[_pair(x*complex(*u)+y*complex(*v)) for u,v in zip(a[key],b[key])]
        if "total_h" in row:
            e = [complex(*z) for z in row["total"]]
            h = [complex(*z).conjugate() for z in row["total_h"]]
            row["poynting_W_m2"] = [near[0]["reference_W_m2"]*(e[i]*h[j]-e[j]*h[i]).real
                                     for i,j in ((1,2),(2,0),(0,1))]
        result.append(row)
    return dict(status="computed",reference_W_m2=near[0]["reference_W_m2"],rows=result)



def curved_focus(source, faces_nm, indices, pixel_nm, reference_nm, support,
                 wavelengths_nm, materials=None):
    """Rasterize finite conformal layers in air and build a focused packet.

    Each face is a rectangular z[y][x] map in the array_patch frame.
    Coordinates increase from the front toward the incident pupil.
    indices holds one absolute index, name or [n,k] per interval.
    """
    from math import floor
    if (not indices or len(faces_nm)!=len(indices)+1 or not faces_nm[0] or not faces_nm[0][0]
            or not 0<pixel_nm<float("inf") or not 0<reference_nm<float("inf")
            or {"n","gap_nm","support_layers"} & support.keys() or "glass_pupil" not in support):
        raise ValueError("supply finite faces, physical indices, pitch and a separate air pupil")
    ny,nx = len(faces_nm[0]),len(faces_nm[0][0])
    if nx>128 or ny>128 or any(len(face)!=ny or any(len(row)!=nx for row in face) for face in faces_nm):
        raise ValueError("use matching face grids up to 128 by 128")
    faces = []
    error = 0
    for face in faces_nm:
        if any(not 0<=v<=reference_nm for row in face for v in row):
            raise ValueError("keep surfaces between z=0 and the pupil reference")
        snapped = [[floor(v/pixel_nm+.5) for v in row] for row in face]
        if faces and any(a>=b for r,s in zip(faces[-1],snapped) for a,b in zip(r,s)):
            raise ValueError("crossing or unresolved layer, refine pitch")
        error = max(error,max(abs(v-k*pixel_nm) for r,s in zip(face,snapped) for v,k in zip(r,s)))
        faces.append(snapped)
    depth = max(map(max,faces[-1]))
    gap = reference_nm-depth*pixel_nm
    if gap<0 or depth>12:
        raise ValueError("snapped plate exceeds pupil reference or 12 axial slices")
    layers = []
    for z in range(depth):
        image = [[1]*nx for _ in range(ny)]
        for y in range(ny):
            for x in range(nx):
                for n,a,b in zip(indices,faces,faces[1:]):
                    if a[y][x]<=z<b[y][x]:
                        image[y][x] = n
        layers.append(dict(indices=image))
    case = dict(task="array_patch",source=source,periods=[1,1],layers=layers,pixel_nm=pixel_nm,
                materials={} if materials is None else materials,export_models=True,
                support=dict(support,n=1,gap_nm=gap))
    packet = build(case,wavelengths_nm=wavelengths_nm)
    packet["surface"] = dict(faces_nm=faces_nm,indices=indices,reference_nm=reference_nm,
                             face_steps=faces,max_snap_nm=error)
    return packet


def curved_power(packet, exposures):
    """Regroup voxel heat by physical material interval instead of z slice."""
    result = read_focus(packet,exposures)
    device = result["device"]
    if device["status"]!="computed":
        return result
    surface = packet["surface"]
    faces = surface["face_steps"]
    grouped = [[] for _ in surface["indices"]]
    for site in device["sites"]:
        x,y,z = site["ijk"]
        i, = [i for i,(a,b) in enumerate(zip(faces,faces[1:])) if a[y][x]<=z<b[y][x]]
        grouped[i].append(site["absorption_W"])
    result["material_W"] = [fsum(parts) for parts in grouped]
    return result


def focus_layer_heat(packet, wavelength_nm, jones, loss, widths_nm, source):
    """First-order nonmagnetic support loss in disjoint probe-centered boxes.

    loss holds [Im(epsilon_xy), Im(epsilon_z)] per layer, relative to vacuum.
    The front origin and x',y',z' axes are those of focus_near. Use midpoint
    quadrature, unit conversion to heat and the original saved pupil watts.
    """
    from math import pi, prod

    near = focus_near(packet, wavelength_nm, jones)
    if near["status"]!="computed":
        return near
    line, = [r for r in packet["rows"] if r["wavelength_nm"]==wavelength_nm]
    layers = line.get("support_layers",[])
    if (not isinstance(source,str) or not source.strip() or not layers or len(loss)!=len(layers)
            or any(len(pair)!=2 or any(not isfinite(v) or v<0 for v in pair) for pair in loss)):
        raise ValueError("supply sourced passive transverse and axial permittivity loss per layer")
    probes = [r for r in near["rows"] if "support_layer" in r]
    if not probes or len(probes)!=len(widths_nm):
        raise ValueError("supply one box width vector per interior probe")
    host = line.get("host_n",packet["patch"].get("background_n",1))
    if isinstance(host,str):
        host = line["indices_at_wavelength"][host]
    if isinstance(host,list):
        host = host[0]
    scale = near["reference_W_m2"]*2*pi/(wavelength_nm*1e-9*host)
    cells = []
    for row,width in zip(probes,widths_nm):
        if len(width)!=3 or any(not isfinite(w) or w<=0 for w in width):
            raise ValueError("expected three positive box dimensions in nm")
        point = row["point_nm"]
        i = row["support_layer"]
        start = fsum(l["thickness_nm"] for l in layers[:i])
        if -point[2]-width[2]/2<start or -point[2]+width[2]/2>start+layers[i]["thickness_nm"]:
            raise ValueError("box crosses layer boundary")
        for other in cells:
            if all(2*abs(a-b)<c+d for a,b,c,d in zip(point,other["point_nm"],width,other["width_nm"])):
                raise ValueError("overlapping heat boxes")
        x,y,z = (abs(complex(*e))**2 for e in row["total"])
        a,b = loss[i]
        density = scale*(a*(x+y)+b*z)
        watts = density*prod(width)*1e-27
        if not isfinite(density+watts):
            raise ValueError("nonfinite support heat")
        cells.append(dict(point_nm=point,width_nm=width,support_layer=i,density_W_m3=density,
                          power_W=watts,poynting_W_m2=row.get("poynting_W_m2")))
    return dict(status="computed",model="first_order_midpoint",source=source,loss=loss,
                frame="subvoxel",wavelength_nm=wavelength_nm,jones=jones,cells=cells,
                points_m=[[v*1e-9 for v in c["point_nm"]] for c in cells],
                power_W=[c["power_W"] for c in cells],total_W=fsum(c["power_W"] for c in cells))


def _focus_line(case, w, objectives):
    from . import solve

    def run(ports):
        return solve([dict(case, wavelength_nm=w, operation="finite", support=dict(
            case["support"], polarization=[_pair(x),_pair(y)], **({"collections":ports} if ports else {})))
                      for x,y in _probes()])

    try:
        results = run(objectives)
        shared = True
    except ValueError:
        # Out-of-domain objectives cannot erase a valid sample or other receivers.
        results = run([])
        shared = False
    rows = [item["result"] for item in results]
    diagnostics = []
    for r in rows:
        f = r.get("finite", r.get("finite_diagnostics", {}))
        beam = f.get("beam", {})
        diagnostics.append(dict(status=r["status"], reason=r.get("reason"),
                                source_status=f.get("status"), diagnostics=f.get("diagnostics"),
                                illumination=f.get("illumination"),
                                flux={k:v for k,v in beam.items() if k != "receivers"}))
    if any(r["status"] != "computed" for r in rows):
        return dict(status="unresolved", probes=diagnostics)
    keys = (*_FLUX, "guided_W") if "guided_W" in rows[0]["finite"]["beam"] else _FLUX
    forms = {key:_matrix(r["finite"]["beam"][key] for r in rows[:4]) for key in keys}
    errors = {key:_power(H,*_probes()[-1])-rows[-1]["finite"]["beam"][key] for key,H in forms.items()}
    channels = []
    for i,objective in enumerate(objectives):
        try:
            single = results if shared else run([objective])
            if any(s["result"]["status"] != "computed" for s in single):
                channels.append(dict(status="unresolved"))
            else:
                channels.append(_focus_port(single, i if shared else 0))
        except ValueError as exc:
            channels.append(dict(status="error", error=str(exc)))
    ledger = _ledger(results)
    power = case["support"]["glass_pupil"]["power_W"]
    ok = max(map(abs, errors.values())) <= 1e-9*power and ledger["status"] == "computed"
    return dict(status="computed" if ok else "unresolved", channels=channels, ledger=ledger,
                probes=diagnostics, local=_focus_sites(rows), flux=forms, holdout_error_W=errors,
                interface_z_nm=rows[0]["interface_z_nm"], warnings=rows[0]["warnings"],
                thermal_sites=rows[0].get("thermal_sites"),
                **({"support_layers":rows[0]["support_layers"]} if "support_layers" in rows[0] else {}),
                **({"near":[r["finite"]["near"] for r in rows]} if "near" in rows[0]["finite"] else {}),
                radiation=_focus_moments(rows) if case.get("export_models") else None,
                indices_at_wavelength=rows[0].get("indices_at_wavelength", {}))


def _chromatic_table(case, lines):
    """Keep one registration per channel and per exact wavelength."""
    if (not isinstance(lines,list) or not lines or
            {"glass_pupil","collection","collections"} & case.get("support",{}).keys()):
        raise ValueError("move the glass pupil and objectives into focus_lines")
    wavelengths = [line["wavelength_nm"] for line in lines]
    _validate_wavelengths(wavelengths)
    slots = None
    rows = []
    for line in lines:
        if set(line)!={"wavelength_nm","glass_pupil","objectives"}:
            raise ValueError("provide wavelength_nm, glass_pupil and objectives per line")
        pupil,objectives = line["glass_pupil"],line["objectives"]
        if not _wavelength(pupil["power_W"]) or not isinstance(objectives,list) or len(objectives)>16:
            raise ValueError("require positive power and up to sixteen objective slots")
        if slots is None:
            slots = len(objectives)
        if slots!=len(objectives):
            raise ValueError("preserve objective order and use null for missing receivers")
        present = [c for c in objectives if c is not None]
        support = dict(case["support"],glass_pupil=pupil,collections=present)
        row = _focus_table(dict(case,support=support),[line["wavelength_nm"]])["rows"][0]
        if row["status"]=="computed":
            ports = iter(row["channels"])
            row["channels"] = [next(ports) if c is not None else dict(status="missing_receiver")
                               for c in objectives]
        rows.append(dict(row,objectives=objectives,power_W=pupil["power_W"]))
    table = _focus_summary(case,rows,[None]*slots)
    return dict(table,focus_lines=lines)


def _focus_table(case, wavelengths):
    _validate_wavelengths(wavelengths)
    support = dict(case["support"])
    if ("collection" in support and "collections" in support or "polarization" in support
            or case.get("task") != "array_patch"
            or {"operation","angle_deg","azimuth_deg","jones","wavelength_nm","irradiance_W_m2"} & case.keys()):
        raise ValueError("provide focused array_patch without fixed drive, wavelength or operation")
    objectives = support.pop("collections", [])
    if "collection" in support:
        objectives = [support.pop("collection")]
    if (not isinstance(objectives,list) or len(objectives)>16 or
            any(not isinstance(c,dict) or not c.get("receive") or "stokes" in c for c in objectives)):
        raise ValueError("use up to sixteen coherent receivers without fixed Stokes")
    rows = []
    for w in wavelengths:
        try:
            line = _focus_line(dict(case,support=support),w,objectives)
        except ValueError as exc:
            line = dict(status="error", error=str(exc))
        rows.append(dict(line,wavelength_nm=w))
    return _focus_summary(case,rows,objectives)


def _focus_summary(case,rows,objectives):
    valid = [r for r in rows if r["status"] == "computed"]
    domains = [[r["wavelength_nm"] for r in valid if r["channels"][i]["status"] == "computed"]
               for i in range(len(objectives))]
    complete = len(valid)==len(rows) and all(len(d)==len(rows) for d in domains)
    return dict(kind="focused_patch", patch=case, rows=rows, objectives=objectives,
                basis_order=["x","-y"], phase="exp(-iwt)", reference=("glass_pupil.origin_xy_nm at rear face, upper at front face"
                           if "support_layers" in case["support"] else "glass_pupil.origin_xy_nm at interface"),
                interpolation=False, valid_wavelengths_nm=[r["wavelength_nm"] for r in valid],
                channel_wavelengths_nm=domains,
                status="computed" if complete else "partial" if valid else "unavailable")


def _focus_receive(port, request, states, scale):
    if port["status"] != "computed":
        return dict(status=port["status"], diagnostics=port)
    scattered = replay(port, states)
    amplitudes = []
    factor = sqrt(scale)
    for p,x,y in states:
        a = sum(complex(*z)*v for z,v in zip(port["empty_row_sqrt_W"],(x,y)))
        b = _response(port,x,y)[2]
        amplitudes.append((p,a*factor,b*factor))
    empty = fsum(p*abs(a)**2 for p,a,b in amplitudes)
    cross = fsum(p*2*(a.conjugate()*b).real for p,a,b in amplitudes)
    signal = fsum(p*abs(a+b)**2 for p,a,b in amplitudes)
    frames = []
    for t in request["phase_rad"]:
        ref = complex(*request["reference_sqrt_W"])*complex(cos(t),sin(t))
        frames.append(dict(phase_rad=t,
                           plus_W=fsum(p*abs(a+b+ref)**2/2 for p,a,b in amplitudes),
                           minus_W=fsum(p*abs(a+b-ref)**2/2 for p,a,b in amplitudes),
                           balanced_W=fsum(p*2*((a+b)*ref.conjugate()).real for p,a,b in amplitudes)))
    return dict(status="computed", scattered_W=scale*scattered["mode_W"], signal_W=signal,
                empty_W=empty, interference_W=cross, change_W=cross+scale*scattered["mode_W"],
                mean_signal_sqrt_W=_pair(sum(p*(a+b) for p,a,b in amplitudes)), frames=frames,
                scattered_collected_W=scale*scattered["collected_W"],
                scattered_selected_W=scale*scattered["selected_W"])


def _focus_sum(samples, channel=None):
    keys = _FLUX if channel is None else (
        "signal_W","scattered_W","empty_W","interference_W","change_W",
        "scattered_collected_W","scattered_selected_W")
    rows = [(s["weight"],s if channel is None or "channels" not in s else s["channels"][channel])
            for s in samples]
    powers = [s["weight"]*s["power_W"] for s in samples]
    ok = [(w,r) for w,r in rows if w and r["status"]=="computed"]
    missed = fsum(w for w,r in rows if r["status"]!="computed")
    result = dict(status="unavailable" if not ok else "partial" if missed else "computed",
                  covered_weight=fsum(w for w,r in ok), missing_weight=missed,
                  covered_input_W=fsum(p for p,(_,r) in zip(powers,rows) if r["status"]=="computed"),
                  missing_input_W=fsum(p for p,(_,r) in zip(powers,rows) if r["status"]!="computed"))
    if ok:
        totals = {k:fsum(w*r[k] for w,r in ok) for k in keys}
        if channel is None and any("guided_W" in r for _,r in ok):
            totals["guided_W"] = fsum(w*r.get("guided_W",0) for w,r in ok)
        if "frames" in ok[0][1]:
            groups = {}
            for w,r in ok:
                steps = tuple(f["phase_rad"] for f in r["frames"])
                groups.setdefault(steps,[]).append((w,r))
            schedules = []
            for steps,group in groups.items():
                frames = [dict(phase_rad=t, **{
                    k:fsum(w*r["frames"][i][k] for w,r in group)
                    for k in ("plus_W","minus_W","balanced_W")}) for i,t in enumerate(steps)]
                schedules.append(dict(weight=fsum(w for w,_ in group),frames=frames))
            if len(schedules)==1:
                totals["frames"] = schedules[0]["frames"]
            else:
                totals["frame_groups"] = schedules
        else:
            totals["ledger"] = _sum_ledger([(w,r["ledger"]["work_W"],r["ledger"]["scattering_W"],
                                             r["ledger"]["layer_W"]) for w,r in ok])
        result["covered_contribution"] = totals
    return result


def read_focus(packet, exposures):
    """Incoherent dwell mixtures of focused Jones ensembles at specified pupil powers."""
    if packet.get("kind") != "focused_patch":
        raise ValueError("expected focused patch")
    table = {r["wavelength_nm"]:r for r in packet["rows"]}
    if len(table)!=len(packet["rows"]):
        raise ValueError("duplicate wavelength")
    samples = []
    default_power = packet["patch"]["support"].get("glass_pupil",{}).get("power_W")
    for exposure in exposures:
        w, weight = exposure["wavelength_nm"], exposure["weight"]
        row = table.get(w,dict(status="outside_domain"))
        power = row.get("power_W",default_power)
        incident = exposure.get("power_W",power)
        if type(incident) not in (float,int) or not isfinite(incident) or incident<0:
            raise ValueError("provide nonnegative pupil power, including for unlisted chromatic lines")
        if (not _wavelength(w) or type(weight) not in (float,int) or not isfinite(weight)
                or weight<0 or set(exposure)-{"power_W","phase_program"}!={"wavelength_nm","weight","ensemble"}):
            raise ValueError("expected wavelength, nonnegative dwell fraction and ensemble")
        states = [(p,complex(*x),complex(*y)) for p,x,y in exposure["ensemble"]]
        _check_states(states)
        sample = dict(wavelength_nm=w,weight=weight,power_W=incident,status=row["status"])
        steps = [None]*len(packet["objectives"])
        if "phase_program" in exposure:
            program = exposure["phase_program"]
            if (not isinstance(program,dict) or set(program)!={"source","steps_rad"}
                    or not isinstance(program["source"],str) or not program["source"].strip()
                    or not isinstance(program["steps_rad"],list) or len(program["steps_rad"])!=len(steps)):
                raise ValueError("provide sourced phase programs per channel")
            steps = program["steps_rad"]
            for seq in steps:
                if seq is not None and (not isinstance(seq,list) or not 1<=len(seq)<=48
                                        or any(type(t) not in (float,int) or not isfinite(t) for t in seq)):
                    raise ValueError("use null or 1..48 finite reference phases per channel")
            sample["phase_program"] = program
        if row["status"]=="computed":
            if not _wavelength(power) or not isfinite(incident/power):
                raise ValueError("invalid pupil power scale")
            scale = incident/power
            if w not in packet["valid_wavelengths_nm"] or len(row["channels"])!=len(packet["objectives"]):
                raise ValueError("inconsistent focused domain")
            keys = (*_FLUX, "guided_W") if "guided_W" in row["flux"] else _FLUX
            sample.update({k:scale*fsum(p*_power(row["flux"][k],x,y) for p,x,y in states) for k in keys})
            ledger = row["ledger"]
            sample["ledger"] = _sum_ledger([(p*scale,_power(ledger["work_W"],x,y),_power(ledger["scattering_W"],x,y),
                                             [_power(H,x,y) for H in ledger["layer_W"]]) for p,x,y in states])
            if "local" in row:
                local = row["local"]
                sample["local"] = dict(status=local["status"], pitch_nm=local["pitch_nm"], sites=[
                    dict({k:v for k,v in site.items() if k!="holdout_error_W"},
                         absorption_W=scale*fsum(p*_power(site["absorption_W"],x,y) for p,x,y in states))
                    for site in local["sites"]])
            sample["channels"] = []
            for port,c,seq in zip(row["channels"],row.get("objectives",packet["objectives"]),steps):
                receiver = c["receive"] if c else None
                if receiver and seq is not None:
                    receiver = dict(receiver,phase_rad=seq)
                sample["channels"].append(_focus_receive(port,receiver,states,scale))
        samples.append(sample)
    if abs(fsum(s["weight"] for s in samples)-1)>1e-12:
        raise ValueError("dwell fractions must sum to one")
    flux = _focus_sum(samples)
    channels = [_focus_sum(samples,i) for i in range(len(packet["objectives"]))]
    return dict(status=_combined_status([flux,*channels]),flux=flux,channels=channels,rows=samples,
                device=_focus_device(packet,samples,flux))


def return_focus(packet, exposures, optical, grid, temperature_K, source, reference_K, valid_K,
                 slopes_per_K, rotate=False, displacement_m=None, support_response=None):
    """Map a prescribed bench temperature field back to occupied patch sites."""
    result = _map_focus(read_focus(packet,exposures)["device"],optical,grid,slopes_per_K,rotate)
    if result["status"]=="optical_unresolved" and "device" in result:
        return result
    if result["status"]!="mapped":
        return dict(status=result["status"],mapping=result,temperature_K=temperature_K,source=source)
    sampled = _sample_focus(packet,result,grid,temperature_K,source,reference_K,valid_K,slopes_per_K)
    if displacement_m is not None and sampled["status"]=="mapped":
        if len(displacement_m)!=len(temperature_K) or any(len(v)!=3 or not all(map(isfinite,v))
                                                         for v in displacement_m):
            raise ValueError("provide a bench displacement vector in metres per thermal cell")
        sites = []
        for ijk,row in zip(result["source_ijk"],result["transfer"]):
            mass = fsum(w for _,w in row)
            delta = [1e9*fsum(w*_dot(displacement_m[i],axis) for i,w in row)/mass
                     for axis in optical["axes_bench"]]
            sites.append(dict(ijk=ijk,delta_nm=delta))
        sampled["request"]["displacement_field"]=dict(source=source,sites=sites)
        sampled["displacement_m"]=displacement_m
    if support_response is not None and sampled["status"]=="mapped":
        _return_support(packet,sampled,support_response)
    return sampled


def _return_support(packet,sampled,response,means=None):
    """Thermal registration by supplied normalized cell weights for each plane layer."""
    cold = packet["patch"]["support"].get("support_layers")
    if not cold or len(cold)!=len(response):
        raise ValueError("provide one support response per finite layer")
    temperatures = sampled["temperature_K"]
    field = sampled["temperature_field"]
    low,high = field["valid_K"]
    layers = []
    for law in response:
        weights = law["cells"]
        if (not weights or any(type(i) is not int or not 0<=i<len(temperatures)
                               or not isfinite(w) or w<=0 for i,w in weights)
                or abs(fsum(w for _,w in weights)-1)>1e-12):
            raise ValueError("provide [flat cell index, positive weight] pairs summing to one")
        mean = fsum(temperatures[i]*w for i,w in weights)/fsum(w for _,w in weights)
        if means is not None:
            mean = means[len(layers)]
        dt = mean-field["reference_K"]
        if ("strain" in law)==("expansion_per_K" in law):
            raise ValueError("provide [in-plane, axial] imposed strains or free expansion per K")
        x,z = law["strain"] if "strain" in law else [law["expansion_per_K"]*dt]*2
        dn,p11,p12 = law["dn_per_K"]*dt,law["p11"],law["p12"]
        if not all(map(isfinite,[x,z,dn,p11,p12])):
            raise ValueError("nonfinite support response")
        layers.append(dict(temperature_K=mean,strain_xy=x,strain_z=z,dn=dn,p11=p11,p12=p12))
    support = dict(source=field["source"],reference_K=field["reference_K"],valid_K=field["valid_K"],
                   response=response,layers=layers)
    sampled["support_field"] = support
    if any(not low<=row["temperature_K"]<=high for row in layers):
        sampled.pop("request")
        sampled["status"] = "outside_domain"
    else:
        sampled["request"]["support_field"] = support


def _map_focus(device,optical,grid,slopes_per_K,rotate):
    from . import solve
    if set(optical) - {"origin_m","axes_bench","local_conversion","balance_rtol","source"}:
        raise ValueError("supply thermal registration without a second device")
    if device["status"]!="computed":
        return dict(status="optical_unresolved",device=device)
    if (len(slopes_per_K)!=len(device["ledger"]["layer_W"])
            or any(len(pair)!=2 or not all(map(isfinite,pair)) for pair in slopes_per_K)):
        raise ValueError("provide [dn/dK, dk/dK] for each layer")
    return solve(dict(task="volumegrid",optical=dict(optical,device=device),grid=grid,
                        weights=True,rotate=rotate))["result"]


def _sample_focus(packet,result,grid,temperature_K,source,reference_K,valid_K,slopes_per_K):
    from math import prod
    low,high = valid_K
    if (not isinstance(source,str) or not source.strip() or not 0<low<=reference_K<=high
            or not isfinite(high) or len(temperature_K)!=prod(grid["shape"])
            or any(not isfinite(t) or t<=0 for t in temperature_K)):
        raise ValueError("provide provenance, a reference in range and kelvin per thermal cell")
    out = dict(mapping=result, temperature_K=temperature_K, source=source)
    sites = []
    for ijk,row in zip(result["source_ijk"],result["transfer"]):
        mass = fsum(v for i,v in row)
        mean = fsum(v*temperature_K[i] for i,v in row)/mass
        spread = sqrt(fsum(v*(temperature_K[i]-mean)**2 for i,v in row)/mass)
        sites.append(dict(ijk=ijk,temperature_K=mean,std_K=spread))
    pdt = fsum(w*(s["temperature_K"]-reference_K) for w,s in zip(result["source_power_W"],sites))
    qdt = prod(grid["spacing_m"])*fsum(q*(t-reference_K) for q,t in zip(
        result["grid"]["generation_W_m3"],temperature_K))
    field = dict(source=source,reference_K=reference_K,valid_K=valid_K,slopes_per_K=slopes_per_K,sites=sites)
    out.update(temperature_field=field,pairing_error_W_K=pdt-qdt)
    if any(not low<=s["temperature_K"]<=high for s in sites):
        return dict(out,status="outside_domain")
    # Replacing the previous temperature field avoids compounding index shifts.
    return dict(out,status="mapped",request=dict(packet["patch"],temperature_field=field),
                focus_lines=packet.get("focus_lines"))


def steady_focus(packet, exposures, optical, grid, source, reference_K, valid_K, slopes_per_K,
                 max_steps, tolerance_K, power_tolerance_W, rotate=False, relaxation=1., *, thermal_solve=None, support_response=None, mechanics=None):
    """Iterate focused absorption and registered steady conduction from a cold packet."""
    if ("temperature_field" in packet["patch"] or "support_field" in packet["patch"]
            or type(max_steps) is not int or max_steps<1
            or not 0<tolerance_K<float("inf") or not 0<=power_tolerance_W<float("inf")
            or not 0<relaxation<=1):
        raise ValueError("provide cold model, positive step limit and temperature tolerance, "
                         "nonnegative power tolerance and relaxation in (0,1]")
    reference = packet
    if mechanics is not None:
        from .focus_solid import thermal as deform
        if ("displacement_field" in packet["patch"] or set(mechanics)!={"solid","tolerance_m"}
                or "support_layers" in packet["patch"]["support"]):
            raise ValueError("use an undeformed finite volume and a solid with registration tolerance")
        from math import prod
        state = [reference_K]*prod(grid["shape"])
    if thermal_solve is None:
        from os_physics import solve as thermal_solve
    if set(grid)!={"origin_m","spacing_m","shape","frame","faces","k_W_mK"}:
        raise ValueError("provide registered grid, conductivity and boundary faces")
    history = []
    previous = {}
    wavelengths = [r["wavelength_nm"] for r in packet["rows"]]
    spec = (dict(focus_lines=packet["focus_lines"]) if "focus_lines" in packet else
            dict(wavelengths_nm=wavelengths))
    if support_response is not None and any("strain" in law for law in support_response):
        # Fixed strain acts even when the first thermal residual vanishes.
        from math import prod
        initial = dict(temperature_K=[reference_K]*prod(grid["shape"]),request=dict(packet["patch"]),
                       temperature_field=dict(source=source,reference_K=reference_K,valid_K=valid_K))
        _return_support(packet,initial,support_response)
        packet = build(initial["request"],**spec)
    for step in range(max_steps):
        projection = None
        if mechanics is not None:
            projection = deform(reference,optical,grid,state,reference_K,source=source,**mechanics)
            if projection["status"]!="mapped":
                return dict(history=history,mechanics=projection,status=projection["status"])
            request = dict(packet["patch"],displacement_field=projection["displacement_field"])
            packet = build(request,**spec)
            packet["solid_projection"] = projection
        if "surface" in reference:
            packet["surface"] = reference["surface"]
        reading = curved_power(packet,exposures) if "surface" in packet else read_focus(packet,exposures)
        mapped = _map_focus(reading["device"],optical,grid,slopes_per_K,rotate)
        out = dict(history=history,packet=packet,reading=reading,mapping=mapped)
        if projection is not None:
            out.update(mechanical_temperature_K=state)
        if mapped["status"]!="mapped":
            return dict(out,status=mapped["status"])
        receiver = dict(mapped["grid"],faces=grid["faces"],k_W_mK=grid["k_W_mK"])
        thermal = thermal_solve(dict(kind="thermal",grid=receiver))
        if any(thermal["grid"][k]!=grid[k] for k in ("frame","origin_m","spacing_m","shape")):
            raise ValueError("thermal solver changed the grid")
        difference = mapped["total_W"]-fsum(thermal["environment_W"])
        if not isfinite(difference):
            raise ValueError("nonfinite thermal balance")
        returned = _sample_focus(packet,mapped,grid,thermal["temperature_K"],source,
                                 reference_K,valid_K,slopes_per_K)
        out.update(thermal=thermal,imbalance_W=difference,temperature_field=returned["temperature_field"])
        if abs(difference)>power_tolerance_W:
            return dict(out,status="thermal_balance_unresolved")
        if returned["status"]!="mapped":
            return dict(out,status=returned["status"])
        if support_response is not None:
            _return_support(packet,returned,support_response)
            out["support_field"] = returned["support_field"]
            if returned["status"]!="mapped":
                return dict(out,status=returned["status"])
        sites = returned["temperature_field"]["sites"]
        values = {tuple(s["ijk"]):s["temperature_K"] for s in sites}
        for i,row in enumerate(returned.get("support_field",{}).get("layers",[])):
            values[("support",i)] = row["temperature_K"]
        if not previous:
            previous = dict.fromkeys(values,reference_K)
        if previous.keys()!=values.keys():
            raise ValueError("thermal support changed")
        residual = max(abs(values[key]-t) for key,t in previous.items())
        if mechanics is not None:
            residual = max(residual,max(abs(t-u) for t,u in zip(thermal["temperature_K"],state)))
        history.append(dict(step=step,residual_K=residual,imbalance_W=difference,
                            absorbed_W=reading["device"]["ledger"]["absorption_W"],
                            heat_W=mapped["total_W"],max_std_K=max(s["std_K"] for s in sites),
                            pairing_error_W_K=returned["pairing_error_W_K"],
                            channel_status=[c["status"] for c in reading["channels"]]))
        if residual<=tolerance_K or step+1==max_steps:
            return dict(out,status="converged" if residual<=tolerance_K else "unresolved")
        updated = []
        for key,t in previous.items():
            previous[key] = t+relaxation*(values[key]-t)
            if key[0]!="support":
                updated.append(dict(ijk=list(key),temperature_K=previous[key]))
        field = dict(returned["temperature_field"],sites=updated)
        if support_response is not None:
            means = [previous[("support",i)] for i in range(len(support_response))]
            _return_support(packet,returned,support_response,means)
        if mechanics is None:
            packet = build(dict(returned["request"],temperature_field=field),**spec)
        else:
            state = [u+relaxation*(t-u) for t,u in zip(thermal["temperature_K"],state)]
            packet = dict(reference,patch=dict(reference["patch"],temperature_field=field))


def check_focus(packet, exposures, holdout):
    """Check independent, calibrated +/- power intervals for a full acquisition plan."""
    source,kind = holdout["source"],holdout["kind"]
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not isinstance(exposures,dict) or not exposures
            or any(not isinstance(k,str) or not k.strip() for k in exposures)):
        raise ValueError("provide named exposures and independent synthetic or measured evidence")
    # Expected slots derive from the predicted acquisition, never the
    # available measurements. Duplicated steps retain distinct indices.
    checks = {}
    for name,exposure in exposures.items():
        if "weight" in exposure:
            raise ValueError("each named exposure is an independent single dwell")
        reading = read_focus(packet,[dict(exposure,weight=1)])["rows"][0]
        for i in range(len(packet["objectives"])):
            channel = reading["channels"][i] if "channels" in reading else reading
            context = dict(exposure=name,wavelength_nm=reading["wavelength_nm"],channel=i,
                           power_W=reading["power_W"],prediction_status=channel["status"])
            if channel["status"]!="computed":
                checks[name,i,None] = dict(context,status="unavailable")
                continue
            for j,frame in enumerate(channel["frames"]):
                checks[name,i,j] = dict(context,step=j,phase_rad=frame["phase_rad"],
                                         predicted=frame,status="missing")
    if not checks:
        raise ValueError("at least one receiver required")
    unmatched = []
    seen = set()
    for row in holdout["rows"]:
        name,i,j = row["exposure"],row["channel"],row["step"]
        if (name not in exposures or type(i) is not int or not 0<=i<len(packet["objectives"])
                or type(j) is not int or j<0 or (name,i,j) in seen or not isfinite(row["phase_rad"])
                or row["wavelength_nm"]!=exposures[name]["wavelength_nm"]):
            raise ValueError("invalid, duplicated or mismatched holdout condition")
        seen.add((name,i,j))
        bounds = {}
        for arm in ("plus_W","minus_W"):
            low,high = row[arm]
            if not 0<=low<float("inf") or (high is not None and not low<=high<float("inf")):
                raise ValueError("use nonnegative ordered watt intervals with null for an open upper bound")
            bounds[arm] = low,high
        if (name,i,None) in checks:
            unmatched.append(row)
            continue
        check = checks.get((name,i,j))
        if not check or check["phase_rad"]!=row["phase_rad"]:
            raise ValueError("holdout step or phase differs from the declared receiver")
        check["observation"] = row
        differences = {}
        for arm,(low,high) in bounds.items():
            value = check["predicted"][arm]
            differences[arm] = value-low if value<low else value-high if high is not None and value>high else 0.
        check["outside_by_W"] = differences
        check["status"] = ("inconsistent" if any(differences.values()) else
                           "censored" if any(hi is None for lo,hi in bounds.values()) else "consistent")
    statuses = {c["status"] for c in checks.values()}
    status = ("inconsistent" if "inconsistent" in statuses else
              "consistent" if statuses=={"consistent"} else "unresolved")
    return dict(status=status,source=source,kind=kind,exposures=exposures,
                checks=list(checks.values()),unmatched=unmatched)


def _check_states(states):
    for p,x,y in states:
        norm = abs(x)**2+abs(y)**2
        if not isfinite(p) or p<0 or not isfinite(norm) or abs(norm-1)>1e-12:
            raise ValueError("require nonnegative weights and unit Jones vectors")
    if abs(fsum(p for p,x,y in states)-1)>1e-12:
        raise ValueError("ensemble probabilities must sum to one")


def _read(packet, query):
    if packet.get("kind") == "focused_patch":
        if set(query)=={"wavelength_nm","jones"}:
            return focus_near(packet,**query)
        if "sectors" in query:
            return focus_guided(packet, **query)
        if "widths_nm" in query:
            return focus_layer_heat(packet, **query)
        if "directions" in query:
            return focus_far(packet, **query)
        if "holdout" in query:
            return check_focus(packet, **query)
        if "surface" in packet:
            return curved_power(packet, **query)
        return read_focus(packet, **query)
    if packet.get("kind") == "supported_patch_bank":
        return read_bank(packet, **query)
    if packet.get("kind") == "supported_patch_beam":
        return read_beam(packet, **query)
    if packet.get("kind") == "supported_patch_spectrum":
        return read_spectrum(packet, **query)
    if set(query) == {"ensemble"}:
        states = [(p, complex(*x), complex(*y)) for p,x,y in query["ensemble"]]
        return replay(packet, states)
    if set(query) == {"xx", "xy"}:
        return coherency_bounds(packet, query["xx"], complex(*query["xy"]))
    if set(query) == {"collected_range_W", "source"}:
        return aperture_bounds(packet, query["collected_range_W"], query["source"])
    raise ValueError("expected ensemble, coherency or a sourced aperture interval")


def main():
    """Build from installed kernels or independently read an exported packet."""
    import argparse
    import json
    import sys

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", nargs="?", help="JSON model file for offline replay")
    args = parser.parse_args()
    try:
        query = json.load(sys.stdin)
        if args.packet:
            with open(args.packet, encoding="utf-8") as handle:
                packet = json.load(handle)
            if isinstance(query, list):
                result = [_read(packet, item) for item in query]
            else:
                result = _read(packet, query)
        else:
            if not __package__:
                raise ValueError("build with python -m os_photonics.cubepolar")
            if set(query)=={"steady_focus"}:
                result = steady_focus(**query["steady_focus"])
            elif set(query)=={"curved_focus"}:
                result = curved_focus(**query["curved_focus"])
            elif set(query)=={"return_focus"}:
                result = return_focus(**query["return_focus"])
            else:
                result = build(**query)
        print(json.dumps(result, allow_nan=False))
    except (ValueError, KeyError, TypeError, ArithmeticError, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
