"""Replay joint passive exclusions with calibrated per-trial port errors."""


def solve(*, request, calibration, radii, modes, margin):
    """Take import_portfit output and hard error bounds in canonical units."""
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(status="missing_dependency", package="numpy")
    from .passive_ports import _array, _pairs
    from .port_exclusion import exclude

    train, held = request["trials"], request["holdout"]
    trials = train+held
    names = [t["id"] for t in trials]
    n = len(request["channels"])
    if (not train or not held or not n or len(set(names)) != len(names)
            or request["phase"] != "exp(-iwt)" or request["wave_unit"] != "sqrt(W/m)"
            or request["task"] != "portfit" or len(request["reference_planes_nm"]) != n
            or not 0 < request["wavelength_nm"] < np.inf
            or not isinstance(calibration, str) or not calibration.strip()
            or set(radii) != set(names) or any(set(m) != set(names) for m in modes)):
        raise ValueError("provide canonical records and calibration for each trial ID")
    x, y = [_array([t[k] for t in trials]) for k in ("incident", "outgoing")]
    if x.shape[0] != n or y.shape != x.shape:
        raise ValueError("inconsistent wave channels")
    shifts = [tuple(_array([m[name][key] for name in names])
                    for key in ("incident", "outgoing")) for m in modes]
    limits = np.asarray([radii[name] for name in names], float)
    if limits.shape != (len(names), 2):
        raise ValueError("need one input/output radius pair per trial")

    def check(indices):
        a, b = limits[indices].T
        r = exclude(incident=x[:, indices], outgoing=y[:, indices], input_radius=a,
                    output_radius=b, modes=[(u[:, indices], v[:, indices]) for u, v in shifts],
                    margin=margin)
        w = r["witness"]
        if w:
            for key in ("drive", "analyzer"):
                w[key] = _pairs(w[key])
        return dict(r, ids=[names[i] for i in indices])

    fit = list(range(len(train)))
    joint = check(list(range(len(names))))
    return dict(status=joint["status"], calibration=calibration, margin=margin,
                provenance=request.get("provenance"), training=check(fit), joint=joint,
                single=[check(fit+[i]) for i in range(len(train), len(names))])


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
