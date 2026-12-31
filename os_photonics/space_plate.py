"""Thermally bowed scientific image sensor with incoherent relay and binary scans."""
import json
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.special import ndtri, ndtr
from scipy.stats import beta

from . import space_beat as beat
from . import space_pixel as pixel_model
from .space_guide import _real
from .space_paths import _grid
from .space_relay import _circle
from .space_shutter import _Nodes


def calibrate(*, samples, confidence, read_K):
    """Joint confidence set per pixel for a common thermal threshold and mode noises."""
    shape = np.shape(read_K)
    read = _real(read_K, shape)
    confidence = float(_real(confidence, ()))
    if not samples or np.any(read <= 0) or not 0 < confidence < 1:
        raise ValueError("need scans, positive temperatures and confidence in (0,1)")
    tail = (1-confidence)/(2*len(samples))
    modes = list(dict.fromkeys(s["mode"] for s in samples))
    if not all(isinstance(m, str) and m for m in modes):
        raise ValueError("need named settings")
    # Unknowns in fC for conditioning. Include zero sigma in the closure only.
    n = 2+len(modes)
    rows = []
    for s in samples:
        k = np.asarray(s["trips"])
        trials = s["trials"]
        q, t = [_real(s[key], shape) for key in ("charge_C", "temperature_K")]
        if (type(trials) is not int or trials <= 0 or k.shape != shape or k.dtype.kind not in "iu"
                or np.any((k < 0) | (k > trials) | (t <= 0) | (q < 0))):
            raise ValueError("invalid grouped counts, temperatures or charges")
        k = k.astype(float)
        low = np.where(k == 0, -np.inf, ndtri(beta.ppf(tail, k, trials-k+1)))
        high = np.where(k == trials, np.inf, -ndtri(beta.ppf(tail, trials-k, k+1)))
        rows.append((q*1e15, t-read, modes.index(s["mode"])+2, low, high))
    bounds = np.full((n, 2)+shape, None, object)
    bad = np.zeros(shape, bool)
    for i in np.ndindex(shape):
        a, b = [], []
        for q, dt, m, low, high in rows:
            for sign, z in [(1., low[i]), (-1., high[i])]:
                if np.isinf(z):
                    continue
                v = np.zeros(n)
                v[0], v[1], v[m] = 1., dt[i], z
                a.append(sign*v)
                b.append(sign*q[i])
        for j in range(n):
            if bad[i]:
                break
            for side, sign in enumerate((1., -1.)):
                c = np.zeros(n)
                c[j] = sign
                r = linprog(c, a, b, bounds=[(None, None)]*2+[(0., None)]*(n-2),
                            method="highs")
                if r.status == 2 or (r.success and side and j >= 2 and r.x[j] <= 0):
                    bad[i] = True
                    bounds[(slice(None), slice(None))+i] = None
                    break
                if r.success:
                    bounds[(j, side)+i] = float(r.x[j]*1e-15)
                elif r.status != 3:
                    raise ArithmeticError(r.message)
    return dict(confidence=confidence, lower_closed_C=bounds[0, 0].tolist(),
                upper_closed_C=bounds[0, 1].tolist(), inconsistent=bad.tolist(),
                slope_C_K=bounds[1].tolist(),
                sigma_C={m: bounds[2+j].tolist() for j, m in enumerate(modes)})


def bend(*, excess_K, pitch_nm, modes_xy, curvature_per_nm_K, xy_nm):
    """Solve -Laplacian(w) = thermal curvature using a rectangular sine basis."""
    nt, ny, nx = np.shape(excess_K)
    t = _real(excess_K, (nt, ny, nx))
    pitch = float(_real(pitch_nm, ()))
    k = float(_real(curvature_per_nm_K, ()))
    xy = _real(xy_nm, (len(xy_nm), 2))
    if (pitch <= 0 or min(nt, ny, nx) <= 0 or len(modes_xy) != 2
            or any(type(m) is not int or m < 1 for m in modes_xy)):
        raise ValueError("need positive dimensions and modal counts")
    lengths = np.array([nx, ny])*pitch
    if np.any(abs(xy) > lengths/2):
        raise ValueError("outside plate")
    freq = np.stack(np.meshgrid(*[np.arange(1, m+1) for m in modes_xy]), -1)
    freq = np.pi*freq.reshape(-1, 2)/lengths
    # Integrate constant temperature exactly within each whole sensor cell.
    center = _grid(ny, nx, pitch).reshape(-1, 2)+lengths/2
    avg = (np.sin(center[:, None]*freq)*np.sinc(pitch*freq/(2*np.pi))).prod(-1)
    coeff = (4*k/(nx*ny))*(t.reshape(nt, -1)@avg)/(freq**2).sum(-1)
    phase = (xy[:, None]+lengths/2)*freq
    basis = np.sin(phase)
    value = coeff@basis.prod(-1).T
    grad = np.einsum("tm,imd->tid", coeff, np.cos(phase)*freq*basis[..., ::-1])
    return dict(sag_nm=value.tolist(), gradient=grad.tolist(), coefficients_nm=coeff.tolist())


class _Relay:
    """Passive one-to-one delayed intensity relay between pixel ports."""

    def __init__(self, reflection, efficiency, destination, delay_s, max_returns):
        self.r, self.eta, self.delay = _real([reflection, efficiency, delay_s], (3,))
        self.dst = np.asarray(destination)
        self.limit = max_returns
        if (not 0 <= self.r <= 1 or not 0 <= self.eta <= 1 or self.delay <= 0
                or type(self.limit) is not int or self.limit < 0):
            raise ValueError("invalid passive relay or delay")

    def __call__(self, terms, owners, opens, closes, tau, end):
        if (self.dst.shape != (tau.size,) or self.dst.dtype.kind not in "iu"
                or not np.array_equal(np.sort(self.dst), np.arange(tau.size))):
            raise ValueError("destination must permute flat pixel indices")
        gain = self.r*self.eta
        legs = []
        self.echo_J = []
        self.flight_J = self.escape_J = 0.
        start = min(a.min() for a, _, _, _ in terms)
        for j in range(self.limit+1):
            lag = j*self.delay
            if j and (not gain or start+lag >= end):
                break
            # Power terms maintain their original carrier time. Shift gate and
            # integration windows back by the same delay for each echo.
            gates = [a.ravel()[owners] for a in (opens, closes, tau)]
            legs.append((lag, owners, gates, gain**j))
            owners = self.dst[owners]
        else:
            if gain and start+(self.limit+1)*self.delay < end:
                raise ValueError("increase max_returns to cover sensor clock")

        def integrate(lo, hi):
            totals = [np.zeros_like(tau), np.zeros_like(tau)]
            for lag, dst, (op, cl, rc), scale in legs:
                if start+lag >= hi:
                    break
                pair = beat._energy(terms, lo-lag, hi-lag, op-lag, cl-lag, rc)
                for total, a in zip(totals, pair):
                    total += scale*np.bincount(dst.ravel(), a.ravel(),
                                               minlength=tau.size).reshape(tau.shape)
            return totals

        for j, (lag, _, (op, cl, rc), scale) in enumerate(legs):
            def amount(a):
                return float(scale*beat._energy(terms, a-lag, end-lag,
                                                op-lag, cl-lag, rc)[0].sum())
            visit = amount(0.)
            if j:
                self.echo_J.append(visit)
            self.escape_J += self.r*(1-self.eta)*visit
            self.flight_J += gain*amount(max(0., end-self.delay))
        return self.r, integrate


def solve(*, arms, observation, pitch_nm, trajectory, subdivisions, electronics,
          thermal, calibration, pixel, plate, relay):
    """Recalculate all arrivals and echoes on a thermally curved image sensor."""
    from os_optics.contracts import ProjectSnapshot

    if not arms or not arms[0]["pulses"]:
        raise ValueError("need illuminated arms")
    model = ProjectSnapshot.model_validate(arms[0]["project"])
    obs, = [o for o in model.observations if o.observation_id == observation]
    shape = np.shape(arms[0]["pulses"][0]["field_sqrt_J"])[:2]
    ny, nx = shape
    pitch = float(_real(pitch_nm, ()))
    order, limit = pixel["order"], pixel["max_iterations"]
    tol, angle_tol = _real([pixel["tolerance_nm"], pixel["tolerance_gradient"]], (2,))
    width = _real(pixel["width_nm"], (2,))
    gx, gy = _real(plate["sheet_W_K"], (2,))
    times = _real(thermal["times_s"], (len(thermal["times_s"]),))
    initial = _real(thermal["initial_K"], shape)
    ref = float(_real(thermal["ambient_K"], ()))
    if (any(type(x) is not int or x < 1 for x in (order, limit))
            or min(gx, gy, tol, angle_tol) < 0 or np.any((width <= 0) | (width > pitch))
            or len(times) < 2 or times[0] != 0 or np.any(np.diff(times) <= 0)
            or times[-1] != trajectory["times_s"][-1] or "piston_nm_K" in pixel):
        raise ValueError("need valid plate, quadrature, clock and iteration without pistons")
    xy, weight, owners = pixel_model._quadrature(shape, pitch*1e-6, width*1e-6,
                                                 _circle(obs.aperture), order)
    links = list(thermal["links"])
    for i in range(initial.size):
        if (i+1) % nx:
            links.append([i, i+1, gx])
        if i+nx < initial.size:
            links.append([i, i+nx, gy])
    route = _Relay(**relay)

    def surface(t):
        return bend(excess_K=t-ref, pitch_nm=pitch, modes_xy=plate["modes_xy"],
                    curvature_per_nm_K=plate["curvature_per_nm_K"], xy_nm=xy[:, 0]*1e6)

    geom = surface(np.broadcast_to(initial, (len(times),)+shape))
    feedback = []
    for _ in range(limit):
        sag = np.asarray(geom["sag_nm"])[..., None]*1e-6
        gradient = np.asarray(geom["gradient"])[:, :, None, :]
        rim = np.hypot(np.linalg.norm(xy, axis=-1).max(), np.max(abs(sag)))
        out = beat._solve(arms=arms, observation=observation, pitch_nm=pitch,
                          trajectory=trajectory, subdivisions=subdivisions,
                          thermal=dict(thermal, links=links), electronics=electronics,
                          calibration=calibration, calibrator=calibrate, relay=route,
                          nodes=_Nodes(xy, weight, times, sag, rim, gradient), owners=owners)
        out.update(feedback=feedback, surface=geom, node_xy_mm=xy[:, 0].tolist(),
                   node_pixel=owners.ravel().tolist(), node_fraction=weight.ravel().tolist())
        if out["status"] != "solved":
            return out
        updated = surface(np.array([initial]+[s["temperature_K"] for s in out["thermal_steps"]]))
        dz, dg = [float(np.max(abs(np.subtract(updated[k], geom[k]))))
                  for k in ("sag_nm", "gradient")]
        feedback.append(dict(max_change_nm=dz, max_gradient_change=dg, detector_J=out["detector_J"]))
        if dz <= tol and dg <= angle_tol:
            return out
        geom = updated
    out.pop("readout")
    return dict(out, status="unresolved_feedback")


def example():
    """Synthetic two-arm camera with an inverting, phase-randomizing return relay."""
    job = pixel_model.example()
    job["pixel"].pop("piston_nm_K")
    job["pixel"].update(order=2, tolerance_gradient=1e-7)
    job["thermal"].update(links=[])
    job["plate"] = dict(sheet_W_K=[2e-9, 3e-9], modes_xy=[5, 3], curvature_per_nm_K=2e-5)
    job["relay"] = dict(reflection=.15, efficiency=.6, destination=list(range(14, -1, -1)),
                        delay_s=.45e-6, max_returns=4)
    rng = np.random.default_rng(62)
    shape = (3, 5)
    samples = []
    for mode, sigma in [("slow", 2.), ("fast", 4.)]:
        for t in (300., 310.):
            for q in (19., 23., 27., 31.):
                p = ndtr((q-24.-.2*(t-300.))/sigma)
                samples.append(dict(mode=mode, trials=400,
                                    trips=rng.binomial(400, p, shape).tolist(),
                                    temperature_K=np.full(shape, t).tolist(),
                                    charge_C=np.full(shape, q*1e-15).tolist()))
    job["calibration"] = dict(confidence=.95, samples=samples)
    return job


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
