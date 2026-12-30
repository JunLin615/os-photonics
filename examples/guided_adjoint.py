"""Discrete adjoint against pinned Physics and independent continuum targets."""
from os_photonics import session
from os_photonics.guided_adjoint import guided_adjoint
from os_photonics.patch_influence import patch_influence
from os_photonics.patch_observable import patch_observable
from patch_fringe import forward
from patch_observable import guided_model, guided_sensor
from patch_influence import observation, WIDTHS


def influence(n):
    model, _, left, right = guided_model(None, n)
    weights = [(i == right)-(i == left) for i in model["observe"]]
    inputs = {k: model[k] for k in ("structure", "triangles", "observe", "bath_nodes", "conductivity_W_mK")}
    sensor = guided_adjoint(**inputs, source="synthetic guided adjoint", opd_weights=weights)
    if n == 2:
        columns = guided_sensor(model, left, right)
        h = max(abs(a-b) for a, b in zip(sensor["heat_per_W"], columns["heat_per_W"]))
        f = max(abs(a[2]-b[2]) for a, b in zip(sensor["force_per_N"], columns["force_per_N"]))
        print("column errors m/W, m/N", h, f)
        assert h <= 1e-20 and f <= 1e-11
    sensor["absolute_error"] = dict(heat_per_W=[.25*abs(v) for v in sensor["heat_per_W"]],
                                    force_per_N=[[.25*abs(v) for v in row] for row in sensor["force_per_N"]])
    return sensor


def uniform():
    from math import isclose
    from patch_observable import rectangle
    model, L, _, _ = guided_model(None)
    args = {k: model[k] for k in ("structure", "triangles", "observe", "bath_nodes", "conductivity_W_mK")}
    material = args["structure"]["materials"][0]
    nu = material["nu"] = .25
    weights = dict.fromkeys(args["observe"], 0.)
    for face in args["triangles"]:
        for i in face:
            weights[i] += 1/(3*len(args["triangles"]))
    probe = dict(args, source="uniform control", opd_weights=list(weights.values()))
    sensor = guided_adjoint(**probe)
    full = rectangle(0, L, L)
    p, q = 1., 2.e7
    r = patch_observable(footprint=full, retained=full, source="constant",
                         flux_W_m2=[q]*4, traction_Pa=[[0, 0, p]]*4, sensitivity=sensor)["full"]
    # The mean is exact by testing with 1-z/L. Lateral strain is fixed.
    M = material["E_Pa"]*(1-nu)/((1+nu)*(1-2*nu))
    assert isclose(r["force_xyz"][2], 2*p*L/M, rel_tol=1e-12)
    assert isclose(r["heat"], -material["alpha_per_K"]*(1+nu)/(1-nu)*q*L**2/100, rel_tol=1e-12)
    loose = dict(args["structure"], fixed=args["structure"]["fixed"][1:])
    for wrong in (dict(bath_nodes=[]), dict(structure=loose), dict(opd_weights=[1])):
        try:
            guided_adjoint(**dict(probe, **wrong))
        except ValueError:
            continue
        raise AssertionError("invalid guided constraints accepted")


def study(run):
    rows = [observation(w) for w in (*WIDTHS, .125, .25, .375, .5, .75, .875)]
    for n in (2, 4, 8):
        sensor = influence(n)
        result = patch_influence(sensitivity=sensor, observations=rows)
        assert result["status"] == ("compatible" if n == 8 else "incompatible")
        print(n, result["status"], result.get("separator"), flush=True)
        direct = forward(run, n)
        errors = []
        for i, row in enumerate(rows):
            a, b = row["interval"]
            r = result["nominal"][i]
            if i < 2:
                reference = direct(WIDTHS[i], 1)
                for name, value in (("joint", r["value"]), ("force", r["force_xyz"][2]), ("heat", r["heat"])):
                    assert abs(reference[name]-value) <= 1e-20
            e = [abs(r["value"]/t-1) for t in (a, b)]
            assert max(e) <= .05 or (min(e) > .05 and not a <= r["value"] <= b)
            errors.append(max(e))
        passes = sum(v <= .05 for v in errors)
        assert passes == {2: 0, 4: 6, 8: 8}[n]
        print(n, errors, passes, flush=True)


if __name__ == "__main__":
    uniform()
    with session() as run:
        study(run)
