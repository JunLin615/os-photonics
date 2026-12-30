"""Replay joint passive exclusions with calibrated per-trial port errors."""


def solve(*, request, calibration, radii, modes, margin, slope_per_Hz=None, local_pairs=False,
          hidden_channels=None, hidden_norms=None, hidden_links=None):
    """Take import_portfit output and hard error bounds in canonical units."""
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(status="missing_dependency", package="numpy")
    from .passive_ports import _array, _pairs
    from .port_exclusion import exclude

    scan = isinstance(request, list)
    records = request if scan else [request]
    if not records or scan != (slope_per_Hz is not None) or type(local_pairs) is not bool:
        raise ValueError("supply a slope only with a nonempty list of port records")
    channels = records[0]["channels"]
    planes = records[0]["reference_planes_nm"]
    n = len(channels)
    train, held, wavelengths = [], [], {}
    for record in records:
        if (not record["trials"] or not record["holdout"] or not n or len(set(channels)) != n
                or record["phase"] != "exp(-iwt)" or record["wave_unit"] != "sqrt(W/m)"
                or record["task"] != "portfit" or len(planes) != n or not np.isfinite(planes).all()
                or not 0 < record["wavelength_nm"] < np.inf or record["channels"] != channels
                or record["reference_planes_nm"] != planes):
            raise ValueError("need canonical records at the same ordered channels and planes")
        train.extend(record["trials"])
        held.extend(record["holdout"])
        for trial in record["trials"]+record["holdout"]:
            wavelengths[trial["id"]] = record["wavelength_nm"]
    trials = train+held
    names = [t["id"] for t in trials]
    if (len(set(names)) != len(names) or not isinstance(calibration, str) or not calibration.strip()
            or set(radii) != set(names) or any(set(m) != set(names) for m in modes)):
        raise ValueError("provide calibration for each distinct trial ID")
    x, y = [_array([t[k] for t in trials]) for k in ("incident", "outgoing")]
    if x.shape[0] != n or y.shape != x.shape:
        raise ValueError("inconsistent wave channels")
    shifts = [tuple(_array([m[name][key] for name in names])
                    for key in ("incident", "outgoing")) for m in modes]
    limits = np.asarray([radii[name] for name in names], float)
    if limits.shape != (len(names), 2):
        raise ValueError("need one input/output radius pair per trial")

    caps = None
    if hidden_channels is not None or hidden_norms is not None:
        if (not isinstance(hidden_channels, list) or not hidden_channels
                or len(set(hidden_channels)) != len(hidden_channels)
                or not set(hidden_channels) <= set(channels)
                or not isinstance(hidden_norms, dict) or set(hidden_norms) != set(names)
                or any(type(v) not in (int, float) for v in hidden_norms.values())):
            raise ValueError("need hidden input channel names and one amplitude bound per ID")
        rows = [channels.index(name) for name in hidden_channels]
        if np.any(x[rows]) or any(np.any(dx[rows]) for dx, _ in shifts):
            raise ValueError("hidden input and incident calibration rows must be zero placeholders")
        caps = np.asarray([hidden_norms[name] for name in names], float)

    links = []
    if hidden_links is not None:
        if caps is None or not isinstance(hidden_links, list):
            raise ValueError("hidden links require hidden input caps")
        for link in hidden_links:
            parent, child = link["parent"], link["child"]
            real, imag = link["transfer"]
            error = link["radius"]
            if (parent not in names or child not in names
                    or any(type(v) not in (int, float) for v in (real, imag, error))):
                raise ValueError("need trial IDs, complex transfer and amplitude radius")
            links.append((names.index(parent), names.index(child), complex(real, imag), error))

    def check(indices):
        a, b = limits[indices].T
        options = {}
        if scan:
            options = dict(frequency_Hz=[299792458e9/wavelengths[names[i]] for i in indices],
                           slope_per_Hz=slope_per_Hz)
        if caps is not None:
            options["hidden_input"] = caps[indices]
            local = {index: k for k, index in enumerate(indices)}
            options["hidden_links"] = [(local[i], local[j], c, r) for i, j, c, r in links
                                       if i in local and j in local]
        r = exclude(incident=x[:, indices], outgoing=y[:, indices], input_radius=a,
                    output_radius=b, modes=[(u[:, indices], v[:, indices]) for u, v in shifts],
                    margin=margin, local_pairs=local_pairs, **options)
        w = r["witness"]
        if w:
            for key in ("drive", "analyzer"):
                w[key] = _pairs(w[key])
        return dict(r, ids=[names[i] for i in indices])

    fit = list(range(len(train)))
    joint = check(list(range(len(names))))
    report = dict(status=joint["status"], calibration=calibration, margin=margin,
                  provenance=records[0].get("provenance"), training=check(fit), joint=joint,
                  single=[check(fit+[i]) for i in range(len(train), len(names))])
    if scan:
        report["records"] = [dict(source=r.get("source"), wavelength_nm=r["wavelength_nm"],
                                  ids=[t["id"] for t in r["trials"]+r["holdout"]]) for r in records]
        report.update(slope_per_Hz=slope_per_Hz, wavelength_nm=wavelengths, channels=channels,
                      reference_planes_nm=planes, provenance=[r.get("provenance") for r in records])
    if caps is not None:
        report.update(hidden_channels=hidden_channels, hidden_norms=hidden_norms)
    if hidden_links is not None:
        report["hidden_links"] = hidden_links
    if local_pairs:
        report["local_pairs"] = True
    return report


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
