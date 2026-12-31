"""Coherent multi-arm imaging on a rigid rotating array with a pixel heat network."""
import cmath
import json
import math
import sys

import numpy as np

from .space_guide import _complex, _real, _pairs
from .space_paths import C
from .space_shutter import _propagate, _response


def _integral(a, b, w, rate=0.):
    """Integral exp(-i*w*t + rate*(t-b)) on [a,b], rate nonnegative."""
    if b <= a:
        return 0j
    if rate == 0:
        return (b-a)*np.sinc(w*(b-a)/(2*math.pi))*cmath.exp(-.5j*w*(a+b))
    z = rate-1j*w
    return -cmath.exp(-1j*w*b)*np.expm1(-z*(b-a))/z


def _gate(a, b, w, start, end, tau):
    """Integral of a harmonic weighted by the integrated RC impulse response."""
    if w == 0:
        return (b-a)*_response(a, b, start, end, tau)
    if not tau:
        return _integral(max(a, start), min(b, end), w)
    z = min(b, start)
    before = (_integral(a, z, w, 1/tau)*math.exp((z-start)/tau)
              * -math.expm1((start-end)/tau))
    x, y = max(a, start), min(b, end)
    return before+_integral(x, y, w)-math.exp((y-end)/tau)*_integral(x, y, w, 1/tau)


def _terms(arms, records, shape):
    """Diagonal and cross products on overlaps of retarded boxes, per pixel."""
    packets = []
    for arm, record in zip(arms, records):
        for row in record["slices"]:
            a, _, b = np.moveaxis(row["arrival_s"], -1, 0)
            u = _complex(row["field_sqrt_J"], shape+(2,))/np.sqrt(b-a)[..., None]
            yield a, b, np.sum(abs(u)**2, axis=-1), 0.
            for c, d, v, wave, group in packets:
                if group != arm["group"]:
                    continue
                lo, hi = np.maximum(a, c), np.minimum(b, d)
                if np.any(lo < hi):
                    # Difference of two optical carriers without subtracting ~500 THz.
                    w = 2*math.pi*C*1e6*(wave-arm["wavelength_nm"])/(wave*arm["wavelength_nm"])
                    yield lo, hi, 2*np.sum(u*v.conj(), axis=-1), w
            packets.append((a, b, u, arm["wavelength_nm"], arm["group"]))


def _energy(terms, start, stop, opens, closes, tau):
    energy, gated = np.zeros_like(tau), np.zeros_like(tau)
    for a, b, weight, w in terms:
        lo, hi = np.maximum(a, start), np.minimum(b, stop)
        for i in zip(*np.where((hi > lo) & (weight != 0))):
            energy[i] += (weight[i]*_integral(lo[i], hi[i], w)).real
            gated[i] += (weight[i]*_gate(lo[i], hi[i], w, opens[i], closes[i], tau[i])).real
    return energy, gated


def calibrate(*, samples, slope_C_K, read_K):
    """Intersect exact no-trip/trip inequalities and translate to read temperature."""
    shape = np.shape(read_K)
    temperature = _real(read_K, shape)
    slope = _real(slope_C_K, shape)
    if not samples or np.any(temperature <= 0):
        raise ValueError("need calibration observations and positive read temperature")
    low, high = np.full(shape, -np.inf), np.full(shape, np.inf)
    for row in samples:
        t, q = (_real(row[key], shape) for key in ("temperature_K", "charge_C"))
        flags = np.asarray(row["tripped"])
        if flags.shape != shape or flags.dtype.kind != "b" or np.any((t <= 0) | (q < 0)):
            raise ValueError("need valid calibration temperatures, charges and boolean labels")
        edge = q+slope*(temperature-t)
        low = np.where(flags, low, np.maximum(edge, low))
        high = np.where(flags, np.minimum(edge, high), high)
    return dict(lower_open_C=np.where(np.isfinite(low), low, None).tolist(),
                upper_closed_C=np.where(np.isfinite(high), high, None).tolist(),
                inconsistent=(low >= high).tolist())


def _network(thermal, shape):
    size = math.prod(shape)
    bath = _real(thermal["bath_W_K"], shape)
    if np.any(bath < 0):
        raise ValueError("negative bath conductance")
    matrix = np.diag(bath.ravel())
    for i, j, g in thermal["links"]:
        if any(type(k) is not int or not 0 <= k < size for k in (i, j)) or i == j:
            raise ValueError("need distinct flat pixel indices")
        g = float(_real(g, ()))
        if g < 0:
            raise ValueError("negative link conductance")
        matrix[i, i] += g
        matrix[j, j] += g
        matrix[i, j] -= g
        matrix[j, i] -= g
    return matrix, bath


def solve(*, arms, observation, pitch_nm, trajectory, subdivisions, electronics,
          thermal, calibration):
    """Trace native input ports, then integrate the common detector and heat balance."""
    return _solve(arms=arms, observation=observation, pitch_nm=pitch_nm, trajectory=trajectory,
                  subdivisions=subdivisions, electronics=electronics, thermal=thermal,
                  calibration=calibration)


def _solve(*, arms, observation, pitch_nm, trajectory, subdivisions, electronics,
           thermal, calibration, nodes=None, owners=None, calibrator=calibrate, relay=None):
    from os_optics.contracts import ProjectSnapshot

    if not arms or not all(arm["pulses"] for arm in arms):
        raise ValueError("need illuminated arms")
    shape = np.shape(arms[0]["pulses"][0]["field_sqrt_J"])[:2]
    records = []
    sensor = None
    for arm in arms:
        model = ProjectSnapshot.model_validate(arm["project"])
        obs, = [o for o in model.observations if o.observation_id == observation]
        if (sensor is not None and sensor != obs) or obs.medium != "air":
            raise ValueError("need identical native observations in air")
        sensor = obs
        if (np.shape(arm["pulses"][0]["field_sqrt_J"])[:2] != shape
                or not isinstance(arm["group"], str) or not arm["group"]):
            raise ValueError("need common image grid and explicit coherence groups")
        records.append(_propagate(
            project=model, source=arm["source"], observation=observation,
            branch=arm["branch"], wavelength_nm=arm["wavelength_nm"], pitch_nm=pitch_nm,
            pulses=arm["pulses"], trajectory=dict(trajectory, mask_mm=arm["mask_mm"]),
            subdivisions=subdivisions, nodes=nodes))
    status = next((r["status"] for r in records if r["status"] != "solved"), "solved")
    out = dict(status=status, arms=records)
    if all("source_J" in r for r in records):
        out.update(source_J=sum(r["source_J"] for r in records),
                   uncovered_source_J=sum(r["uncovered_source_J"] for r in records))
    if status != "solved":
        return out

    gain, slope, tau, dark, opens, closes = [_real(electronics[key], shape) for key in
        ("A_W", "dA_W_K", "tau_s", "dark_A", "open_s", "close_s")]
    temp, capacity, alpha, derivative = [_real(thermal[key], shape) for key in
        ("initial_K", "capacity_J_K", "absorption", "d_absorption_K")]
    times = _real(thermal["times_s"], (len(thermal["times_s"]),))
    ref = float(_real(thermal["ambient_K"], ()))
    if (len(times) < 2 or times[0] != 0 or times[-1] != trajectory["times_s"][-1]
            or np.any(np.diff(times) <= 0) or ref <= 0
            or np.any((tau < 0) | (dark < 0) | (capacity <= 0) | (temp <= 0)
                      | (opens < 0) | (closes <= opens) | (closes > times[-1]))):
        raise ValueError("invalid thermal parameters, coverage or gate")
    matrix, bath = _network(thermal, shape)
    terms = list(_terms(arms, records, shape if nodes is None else owners.shape))

    def integrate(start, stop):
        if nodes is None:
            return _energy(terms, start, stop, opens, closes, tau)
        gate = [a.ravel()[owners] for a in (opens, closes, tau)]
        return tuple(np.bincount(owners.ravel(), a.ravel(), minlength=temp.size).reshape(shape)
                     for a in _energy(terms, start, stop, *gate))

    rows = [s for r in records for s in r["slices"]]
    available = sum(s["final_leg_J"]-s["rejected_J"] for s in rows)
    isolated = sum(s["detector_J"] for s in rows)
    energy, _ = integrate(0., times[-1])
    total = float(energy.sum())
    out.update(isolated_J=isolated, detector_J=total, interference_J=total-isolated,
               detector_deficit_J=available-total)
    tol = 1e-10*out["source_J"]
    if total > available+tol:
        return dict(out, status="unresolved_gain")

    reflection = 0.
    if relay is not None:
        reflection, integrate = relay(terms, owners, opens, closes, tau, times[-1])
        energy, _ = integrate(0., times[-1])
        out.update(all_visits_J=float(energy.sum()), in_flight_J=relay.flight_J,
                   relay_escape_J=relay.escape_J, echo_J=relay.echo_J)
        if relay.flight_J < -tol:
            return dict(out, status="unresolved_gain")

    photo = np.zeros(shape)
    history = out["thermal_steps"] = []
    for start, stop in zip(times, times[1:]):
        dt = stop-start
        fraction = alpha+derivative*(temp-ref)
        response = gain+slope*(temp-ref)
        if np.any((fraction < 0) | (fraction+reflection > 1) | (response < 0)):
            return dict(out, status="outside_calibration", start_s=start)
        pulse, gated = integrate(start, stop)
        if np.any((pulse < -tol) | (gated < -tol) | (gated > pulse+tol)):
            return dict(out, status="unresolved_integral", start_s=start)
        heat = fraction*pulse
        charge = response*fraction*gated
        photo += charge
        rhs = (capacity*(temp-ref)+heat).ravel()
        excess = np.linalg.solve(np.diag(capacity.ravel())+dt*matrix, rhs).reshape(shape)
        stored = capacity*(excess-(temp-ref))
        temp = ref+excess
        leak = bath*excess*dt
        history.append(dict(start_s=start, stop_s=stop, pixel_J=pulse.tolist(),
                            heat_J=heat.tolist(), bath_J=leak.tolist(),
                            stored_J=stored.tolist(), temperature_K=temp.tolist(),
                            residual_J=float((heat-leak-stored).sum()), photo_C=charge.tolist()))
        if relay is not None:
            history[-1].update(reflected_J=(reflection*pulse).tolist(),
                               transmitted_J=((1-fraction-reflection)*pulse).tolist(),
                               lateral_net_in_J=(leak-dt*(matrix@excess.ravel()).reshape(shape)).tolist())
    if relay is not None:
        out["optical_residual_J"] = float(total-relay.flight_J-relay.escape_J-sum(
            np.sum(h["heat_J"])+np.sum(h["transmitted_J"]) for h in history))
    bounds = calibrator(read_K=temp, **calibration)
    background = dark*(closes-opens)
    charge = photo+background
    open_lower = "lower_open_C" in bounds
    lower = np.asarray(bounds["lower_open_C" if open_lower else "lower_closed_C"], float)
    upper = np.asarray(bounds["upper_closed_C"], float)
    above = np.full(shape, None, object)
    above[(charge <= lower) if open_lower else (charge < lower)] = False
    above[charge >= upper] = True
    above[np.asarray(bounds["inconsistent"])] = None
    out["readout"] = dict(pixel_J=energy.tolist(), photo_C=photo.tolist(),
                          dark_C=background.tolist(), total_C=charge.tolist(),
                          threshold=bounds, above_threshold=above.tolist())
    return out


def example():
    """Synthetic interference image from two phase-locked laboratory inputs."""
    from os_optics import builders as b
    from os_optics.contracts import ProjectSnapshot

    detector = b.observation_plane("D", position=(.06, 0, 0), normal=(1, 0, 0), radius_mm=.00061)
    shape = (3, 5)

    def grid(x):
        return np.full(shape, x).tolist()

    arms = []
    for i, angle in enumerate([-.14, .14]):
        d = np.array([np.cos(angle), np.sin(angle), 0.])
        wave = 600.+i*1.5e-6
        name = "A"+str(i)
        laser = b.laser(name, wavelength_nm=wave, direction=tuple(d),
                        position=tuple(np.array([.06, 0., 0.])-.06*d))
        scene = ProjectSnapshot(components=(laser,), observations=(detector,))
        u = np.zeros(shape+(2,), complex)
        u[..., 1] = np.sqrt(1e-12/math.prod(shape))*np.exp(.3j*i)
        pulse = dict(time_s=i*1.e-7, duration_s=1.e-6, field_sqrt_J=_pairs(u))
        arms.append(dict(project=scene.model_dump(mode="json", by_alias=True),
                         source=name, branch=[], group="pair", mask_mm={},
                         wavelength_nm=wave, pulses=[pulse]))
    trajectory = dict(times_s=[0., 1.5e-6], offset_mm=[[0.]*3, [0., .00005, 0.]],
                      axis=[0., 0., 1.], angles_rad=[0., .08])
    electronics = dict(A_W=grid(.5), dA_W_K=grid(-.008), dark_A=grid(1e-10),
                       tau_s=grid(8e-8), open_s=grid(.2e-6), close_s=grid(1.2e-6))
    links = [[i, j, 2e-9] for i in range(15) for j in (i+1, i+5)
             if j < 15 and (j == i+5 or j % 5)]
    thermal = dict(initial_K=grid(300.), capacity_J_K=grid(1e-14), ambient_K=300.,
                   bath_W_K=grid(8e-9), links=links, times_s=np.linspace(0, 1.5e-6, 13).tolist(),
                   absorption=grid(.7), d_absorption_K=grid(.003))
    samples = [dict(charge_C=grid(q), tripped=grid(flag), temperature_K=grid(300.))
               for q, flag in [(37.5e-15, False), (41e-15, True)]]
    calibration = dict(samples=samples, slope_C_K=grid(2e-16))
    return dict(arms=arms, pitch_nm=400, observation="D", trajectory=trajectory,
                subdivisions=4, electronics=electronics, thermal=thermal, calibration=calibration)


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
