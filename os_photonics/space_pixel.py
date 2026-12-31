"""Finite-area laboratory camera with thermal piston feedback and noisy calibration."""
import json
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr

from . import space_beat as beat
from .space_guide import _real
from .space_paths import _grid
from .space_relay import _circle
from .space_shutter import _Nodes


def _upper(edges, sigma, count, tail):
    """Invert P(at least count successes) for independent Gaussian trials."""
    if not count:
        return np.inf

    def residual(theta):
        mass = np.ones(1)
        for p in ndtr((edges-theta)/sigma):
            mass = np.convolve(mass, [1-p, p])
        return mass[count:].sum()-tail

    return brentq(residual, edges.min()-40*sigma.max(), edges.max()+40*sigma.max(),
                  xtol=1e-300)


def calibrate(*, samples, slope_C_K, confidence, read_K):
    """Marginal two-sided confidence intervals from independent binary trials."""
    shape = np.shape(read_K)
    read = _real(read_K, shape)
    slope = _real(slope_C_K, shape)
    confidence = float(_real(confidence, ()))
    if not samples or np.any(read <= 0) or not 0 < confidence < 1:
        raise ValueError("need samples, positive read temperature and confidence in (0,1)")
    edges, sigmas = [], []
    count = np.zeros(shape, int)
    for row in samples:
        q, t, s = [_real(row[k], shape) for k in ("charge_C", "temperature_K", "sigma_C")]
        flags = np.asarray(row["tripped"])
        if (flags.shape != shape or flags.dtype.kind != "b"
                or np.any((q < 0) | (t <= 0) | (s <= 0))):
            raise ValueError("invalid charge, temperature, Gaussian noise or binary flags")
        edges.append(q+slope*(read-t))
        sigmas.append(s)
        count += flags
    edges, sigmas = np.asarray(edges), np.asarray(sigmas)
    lo, hi = np.empty(shape), np.empty(shape)
    for i in np.ndindex(shape):
        e = edges[(slice(None),)+i]
        s = sigmas[(slice(None),)+i]
        hi[i] = _upper(e, s, count[i], (1-confidence)/2)
        lo[i] = -_upper(-e, s, len(samples)-count[i], (1-confidence)/2)
    return dict(lower_closed_C=np.where(np.isfinite(lo), lo, None).tolist(),
                upper_closed_C=np.where(np.isfinite(hi), hi, None).tolist(),
                inconsistent=(lo > hi).tolist(), confidence=confidence, trips=count.tolist(),
                trials=len(samples))


def _quadrature(shape, pitch, width, radius, order):
    """Gauss rule per chord, split at all changes of rectangle/disk boundary."""
    z, w = np.polynomial.legendre.leggauss(order)
    nodes, weights, owners = [], [], []
    for i, (x, y) in enumerate(_grid(*shape, pitch).reshape(-1, 2)):
        a, b = x-width[0]/2, x+width[0]/2
        c, d = y-width[1]/2, y+width[1]/2
        cuts = set()
        if radius is not None:
            a, b = max(a, -radius), min(b, radius)
            for h in (c, d):
                if abs(h) < radius:
                    u = np.sqrt(radius**2-h*h)
                    cuts.update(v for v in (-u, u) if a < v < b)
        if b <= a:
            continue
        edges = sorted({a, b, *cuts})
        for left, right in zip(edges, edges[1:]):
            if radius is None or np.hypot(max(abs(left), abs(right)), max(abs(c), abs(d))) <= radius:
                xs = (left+right+(right-left)*z)/2
                wx = (right-left)*w/2
            else:
                # Remove the square-root singularity at vertical tangencies.
                l, r = np.arcsin([left/radius, right/radius])
                angle = (l+r+(r-l)*z)/2
                xs = radius*np.sin(angle)
                wx = radius*np.cos(angle)*(r-l)*w/2
            for u, dx in zip(xs, wx):
                bottom, top = c, d
                if radius is not None:
                    h = np.sqrt(max(0., radius**2-u*u))
                    bottom, top = max(c, -h), min(d, h)
                if top <= bottom:
                    continue
                for v, dy in zip((bottom+top+(top-bottom)*z)/2, (top-bottom)*w/2):
                    nodes.append([u, v])
                    weights.append(dx*dy/pitch**2)
                    owners.append(i)
    if not nodes:
        # A dark array still has a clock, electronics and a thermal history.
        nodes, weights, owners = [[0., 0.]], [0.], [0]
    return (np.asarray(nodes)[:, None], np.asarray(weights)[:, None],
            np.asarray(owners)[:, None])


def solve(*, arms, observation, pitch_nm, trajectory, subdivisions, electronics,
          thermal, calibration, pixel):
    """Return a self-consistent image or the last unresolved optical/thermal trial."""
    from os_optics.contracts import ProjectSnapshot

    if not arms or not arms[0]["pulses"]:
        raise ValueError("need illuminated arms")
    model = ProjectSnapshot.model_validate(arms[0]["project"])
    obs, = [o for o in model.observations if o.observation_id == observation]
    shape = np.shape(arms[0]["pulses"][0]["field_sqrt_J"])[:2]
    order, limit = pixel["order"], pixel["max_iterations"]
    tol = float(_real(pixel["tolerance_nm"], ()))
    pitch = float(_real(pitch_nm, ()))
    width = _real(pixel["width_nm"], (2,))
    times = _real(thermal["times_s"], (len(thermal["times_s"]),))
    initial = _real(thermal["initial_K"], shape)
    ref = float(_real(thermal["ambient_K"], ()))
    coefficient = _real(pixel["piston_nm_K"], shape)
    if (any(type(x) is not int or x < 1 for x in (order, limit)) or tol < 0
            or np.any((width <= 0) | (width > pitch)) or len(times) < 2
            or times[0] != 0 or np.any(np.diff(times) <= 0)
            or times[-1] != trajectory["times_s"][-1]):
        raise ValueError("need valid quadrature, iteration, dimensions and thermal clock")
    xy, weight, owners = _quadrature(shape, pitch*1e-6, width*1e-6,
                                     _circle(obs.aperture), order)
    area = np.bincount(owners.ravel(), weight.ravel(), minlength=initial.size).reshape(shape)
    piston = np.broadcast_to(coefficient*(initial-ref), (len(times),)+shape)
    feedback = []
    for _ in range(limit):
        sag = piston.reshape(len(times), -1)[:, owners]*1e-6
        rim = np.hypot(np.linalg.norm(xy, axis=-1).max(), np.max(abs(sag)))
        out = beat._solve(arms=arms, observation=observation, pitch_nm=pitch_nm,
                          trajectory=trajectory, subdivisions=subdivisions, thermal=thermal,
                          electronics=electronics, calibration=calibration, calibrator=calibrate,
                          nodes=_Nodes(xy, weight, times, sag, rim), owners=owners)
        out.update(feedback=feedback, piston_nm=piston.tolist(),
                   area_nm2=(area*pitch**2).tolist(), node_xy_mm=xy[:, 0].tolist(),
                   node_pixel=owners.ravel().tolist(), node_fraction=weight.ravel().tolist())
        if out["status"] != "solved":
            return out
        history = np.array([initial]+[s["temperature_K"] for s in out["thermal_steps"]])
        updated = coefficient*(history-ref)
        error = float(np.max(abs(updated-piston)))
        feedback.append(dict(max_change_nm=error, detector_J=out["detector_J"]))
        if error <= tol:
            return out
        piston = updated
    out.pop("readout")
    return dict(out, status="unresolved_feedback")


def example():
    """Synthetic rotating detector, noisy threshold trials and two phase-locked arms."""
    job = beat.example()
    job["subdivisions"] = 2
    shape = (3, 5)
    job["pixel"] = dict(order=3, width_nm=[360., 340.], max_iterations=6,
                        tolerance_nm=1e-5, piston_nm_K=np.full(shape, 2.).tolist())
    rng = np.random.default_rng(61)
    trials = []
    for q in np.linspace(12., 36., 13):
        trials.append(dict(temperature_K=np.full(shape, 300.).tolist(),
                           charge_C=np.full(shape, q*1e-15).tolist(),
                           sigma_C=np.full(shape, 2e-15).tolist(),
                           tripped=(q+rng.normal(0., 2., shape) >= 24.).tolist()))
    job["calibration"].update(samples=trials, confidence=.95)
    return job


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
