"""Spectral/angular calibration of a linear polarimetric current receiver."""
from copy import deepcopy

import numpy as np

from . import solve


def _array(data, shape):
    a = np.asarray(data, dtype=float)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"expected finite array {shape}")
    return a


def _ray(ray):
    w, a = _array([ray["wavelength_nm"], ray["angle_deg"]], (2,))
    if w <= 0 or abs(a) >= 90:
        raise ValueError("invalid wavelength or front angle")
    z = _array(ray["sp_sqrt_W"], (2, 2))
    return w, a, z[:, 0] + 1j*z[:, 1]


def propagate(stack, rays, *, port):
    """Front illumination, integrated strip power. Return analyzed-arm inputs."""
    if port not in ("reflection", "transmission"):
        raise ValueError("select reflection or transmission")
    if set(stack) - {"incident_n", "substrate_n", "layers"}:
        raise ValueError("expected film stack only")
    samples = [_ray(r) for r in rays]
    if not samples:
        return []
    cases = [dict(stack, task="filmports", wavelength_nm=w, angle_deg=a, polarization=p)
             for w, a, _ in samples for p in "sp"]
    coefficients = [complex(*item["result"]["S"][int(port == "transmission")][0])
                    for item in solve(cases)]
    output = []
    for i, (w, a, z) in enumerate(samples):
        field = z * coefficients[2*i:2*i+2]
        output.append(dict(wavelength_nm=w, angle_deg=a,
                           sp_sqrt_W=[[x.real, x.imag] for x in field]))
    return output


def _axes(model):
    w, a = (_array(model[k], (len(model[k]),)) for k in ("wavelengths_nm", "angles_deg"))
    if (any(not len(x) or np.any(np.diff(x) <= 0) for x in (w, a))
            or min(w) <= 0 or max(abs(a)) >= 90):
        raise ValueError("need increasing positive wavelengths and angles within (-90,90)")
    return w, a


def _weights(grid, x):
    if x < grid[0] or x > grid[-1]:
        return None
    i = np.searchsorted(grid, x)
    if grid[i] == x:
        return [(i, 1.)]
    f = (x-grid[i-1])/(grid[i]-grid[i-1])
    return [(i-1, 1-f), (i, f)]


def _row(axes, rays):
    w, a = axes
    row = np.zeros((len(w), len(a), 4))
    missing = []
    for k, ray in enumerate(rays):
        wl, angle, (s, p) = _ray(ray)
        u, v = _weights(w, wl), _weights(a, angle)
        if u is None or v is None:
            missing.append(k)
            continue
        cross = s.conjugate()*p
        q = np.array([abs(s)**2, abs(p)**2, 2*cross.real, -2*cross.imag])
        for i, x in u:
            for j, y in v:
                row[i, j] += x*y*q
    return np.r_[row.ravel(), 1.], missing


def read(model, rays):
    """Incoherent sum, one dark term, full shared fit covariance."""
    axes = _axes(model)
    row, missing = _row(axes, rays)
    if missing:
        return dict(status="uncovered", missing_indices=missing, current_A=None)
    if model["status"] not in ("physical", "boundary"):
        return dict(status=model["status"], current_A=None)
    h = _array(model["response_A_W"], (len(axes[0]), len(axes[1]), 4))
    beta = _array([*h.ravel(), model["dark_A"]], row.shape)
    root = _array(model["covariance_root"], (len(row), len(row)))
    current = float(row@beta)
    sigma = float(np.linalg.norm(row@root))
    _array([current, sigma], (2,))
    return dict(status="covered", current_A=current, calibration_sigma_A=sigma)


def calibrate(*, wavelengths_nm, angles_deg, port, source, observations, rank_rtol=1e-12):
    """Fit detector standards only. Evaluate separate held-out exposures."""
    if (port not in ("reflection", "transmission") or not isinstance(source, str)
            or not source.strip() or not 0 < rank_rtol < 1):
        raise ValueError("invalid port, source or rank tolerance")
    axes = _axes(dict(wavelengths_nm=wavelengths_nm, angles_deg=angles_deg))
    w, a = axes
    model = dict(wavelengths_nm=w.tolist(), angles_deg=a.tolist(), source=source,
                 port=port, rank_rtol=rank_rtol, observations=deepcopy(list(observations)))
    ids, fit, targets, rows = set(), [], [], []
    groups = ("fit", "standard", "material", "product")
    evidence = {g: {"synthetic": 0, "measured": 0} for g in groups}
    for obs in model["observations"]:
        name, split, kind = obs["id"], obs["split"], obs["kind"]
        if (not isinstance(name, str) or not name.strip() or name.strip() in ids
                or split not in groups or kind not in evidence[split]):
            raise ValueError("invalid id, split or evidence kind")
        ids.add(name.strip())
        y, sigma = _array([obs["current_A"], obs["sigma_A"]], (2,))
        if sigma <= 0:
            raise ValueError("expected positive current uncertainty")
        x, missing = _row(axes, obs["rays"])
        if split == "fit":
            if missing:
                raise ValueError("calibration outside domain")
            fit.append(x/sigma)
            targets.append(y/sigma)
        rows.append((x, y, sigma, missing))
        evidence[split][kind] += 1
    if not fit:
        raise ValueError("need calibration exposures")
    model["evidence_counts"] = evidence
    model["independent_measurements"] = {}
    for group in groups[1:]:
        covered = sum(obs["kind"] == "measured" and obs["split"] == group and not row[-1]
                      for obs, row in zip(model["observations"], rows))
        model["independent_measurements"][group] = (
            "missing" if not evidence[group]["measured"] else
            "outside_domain" if not covered else
            "partial" if covered < evidence[group]["measured"] else "in_domain")
    # Scale columns independently so dark current and weak beams can coexist.
    scale = np.linalg.norm(fit, axis=0)
    design = fit/np.where(scale > 0, scale, 1.)
    u, d, vh = np.linalg.svd(design, full_matrices=False)
    rank = int(np.count_nonzero(d > rank_rtol*d[0]))
    model.update(rank=rank, parameters=len(scale), scaled_singular_values=d.tolist())
    if rank < len(scale):
        return dict(model, status="rank_deficient", residuals=None)
    root = (vh.T/d)/scale[:, None]
    beta = root@(u.T@targets)
    if not np.isfinite(root).all() or not np.isfinite(beta).all():
        raise ValueError("unresolved calibration scale")
    h = beta[:-1].reshape(len(w), len(a), 4)
    s, p, r, im = h.T
    low = (s+p)*.5 - np.hypot((s-p)*.5, np.hypot(r, im))
    minimum = float(low.min())
    tol = 64*np.finfo(float).eps*np.max(np.abs(h), axis=-1).T
    status = ("nonphysical" if (low < -tol).any() else
              "boundary" if (low <= tol).any() else "physical")
    model.update(status=status, response_A_W=h.tolist(), dark_A=float(beta[-1]),
                 covariance_root=root.tolist(), min_eigenvalue_A_W=minimum)
    residuals = []
    for obs, (x, y, sigma, missing) in zip(model["observations"], rows):
        result = dict(id=obs["id"], split=obs["split"], missing_indices=missing)
        if not missing:
            delta = float(x@beta-y)
            result.update(residual_A=delta, z_observation=delta/sigma,
                          calibration_sigma_A=float(np.linalg.norm(x@root)))
        residuals.append(result)
    return dict(model, residuals=residuals)


def compare(model, stacks, exposures, *, reference):
    """Compare named designs and manufacturing variants under shared calibration."""
    axes = _axes(model)
    if reference not in stacks or any(not isinstance(k, str) or not k.strip() for k in stacks):
        raise ValueError("provide named stacks including reference")
    used = {o["id"].strip() for o in model["observations"]}
    results = []
    for exposure in exposures:
        name = exposure["id"]
        if not isinstance(name, str) or not name.strip() or name.strip() in used:
            raise ValueError("need independent exposure ids")
        used.add(name.strip())
        rays = list(exposure["rays"])
        product = exposure.get("product")
        if product is not None:
            if (product["kind"] not in ("synthetic", "measured")
                    or not isinstance(product["source"], str) or not product["source"].strip()):
                raise ValueError("label product evidence")
            observed, sigma = _array([product["current_A"], product["sigma_A"]], (2,))
            if sigma <= 0:
                raise ValueError("need positive product uncertainty")
        _, missing = _row(axes, rays)
        item = dict(id=name, rays=rays, product=product, missing_indices=missing,
                    status="uncovered" if missing else model["status"], predictions={})
        results.append(item)
        if missing or model["status"] not in ("physical", "boundary"):
            continue
        rows = {}
        for key, stack in stacks.items():
            output = propagate(stack, rays, port=model["port"])
            rows[key], _ = _row(axes, output)
            item["predictions"][key] = read(model, output)
        item["status"] = "covered"
        baseline = item["predictions"][reference]["current_A"]
        for key, prediction in item["predictions"].items():
            # Subtract before propagating covariance to cancel the common dark term.
            change = rows[key] - rows[reference]
            prediction.update(delta_A=prediction["current_A"]-baseline,
                              delta_sigma_A=float(np.linalg.norm(change@model["covariance_root"])))
            if product is not None:
                residual = prediction["current_A"]-observed
                prediction.update(product_residual_A=residual,
                                  product_z=residual/np.hypot(sigma, prediction["calibration_sigma_A"]))
    return dict(reference=reference, source=model["source"], port=model["port"],
                stacks=stacks, exposures=results)
