"""Slow thermal response of a train of identical scalar optical pulses."""
from copy import deepcopy
import math

from . import solve


def pulse_drift(request):
    """Predict heating per interval using a half-step temperature predictor.

    The reference thermal network is linear, with constant conductances.
    Pulse optical constants are flat over the grid at each temperature.
    """
    from os_physics import solve as thermal
    from os_physics.photonics import with_pulse

    case = deepcopy(request)
    network = case["thermal"]
    times, counts = network["times_s"], case["counts"]
    indices, temps = case["layer_nodes"], network["initial_K"]
    nodes = len(temps)
    pulse = case["pulse"]
    base = pulse["stack"]["layers"]
    lo, hi = case["valid_K"]
    ref = case["reference_K"]
    if (pulse["task"] != "pulse" or not 0 < lo <= ref <= hi < math.inf
            or len(times) != len(counts)+1 or not counts
            or len(indices) != len(base) or not base
            or any(type(i) is not int or not 0 <= i < len(temps) for i in indices)
            or len(temps) != len(network["power_W"])):
        raise ValueError("inconsistent pulse, layer mapping or temperature range")
    if (network["kind"] != "thermal" or network["integrator"] != "exponential" or
            set(network)-{"kind", "integrator", "power_W", "times_s", "initial_K",
                          "capacity_J_K", "links", "convection"} or
            any(len(row) != 3 for row in network.get("links", []))):
        raise ValueError("expected a linear exponential thermal network")
    if any(key in pulse['stack'] for key in ('back_layers','substrate_thickness_nm','coherence')):
        raise ValueError('pulse feedback requires a semi-infinite substrate')
    if set(case["probe"]) != {"wavelength_nm", "angle_deg", "polarization"}:
        raise ValueError("provide a non-heating film probe on the same stack")

    def update(values):
        if len(values) != nodes or not all(lo <= t <= hi for t in values):
            raise ValueError("temperature outside declared domain")
        layers = []
        for layer, node in zip(base, indices):
            n, k = layer["n"]
            dt = values[node]-ref
            index = [n+dt*layer["dn_dK"], k+dt*layer["dk_dK"]]
            d = layer["thickness_nm"]*(1+dt*layer.get("alpha_per_K", 0))
            layers.append(dict(n=index, thickness_nm=d))
        return dict(pulse["stack"], layers=layers)

    def probe(values):
        film = update(values)
        film.update(case["probe"])
        result = solve(dict(film, task="film"))["result"]
        return {k: result[k] for k in ("R", "T", "A", "r", "t")}

    trace = [dict(time_s=times[0], temperature_K=temps, probe=probe(temps))]
    intervals = []
    for i, count in enumerate(counts):
        dt = times[i+1]-times[i]
        if not 0 < dt < math.inf:
            raise ValueError("expected increasing times")

        def drive(values):
            optical = solve(dict(pulse, stack=update(values)))
            return with_pulse(dict(network, times_s=[0, dt], initial_K=temps),
                              optical, width_m=case["width_m"], counts=[count],
                              source=case["source"], layer_nodes=indices,
                              tolerance_J_m=case["tolerance_J_m"])

        # Hold the *rate* fixed over half the interval. No rounding of
        # pulse counts and no additional energy enters the final ledger.
        start = drive(temps)
        half = thermal(dict(start, times_s=[0, dt/2]))["history_K"][-1]
        corrected = drive(half)
        result = thermal(corrected)
        audit = result["intervals"][0]
        ledger = corrected["metadata"]["pulse"]
        expected = dt*math.fsum(network["power_W"])+math.fsum(ledger["interval_layer_J"][0])
        tolerance = case["tolerance_J"]
        if not (0 <= tolerance < math.inf and abs(audit["imbalance_J"]) <= tolerance
                and abs(audit["input_J"]-expected) <= tolerance):
            raise ValueError("thermal interval energy mismatch")
        intervals.append(dict(start_power_W=start["extra_power_W"][0],
                              midpoint_K=half, optical_power_W=corrected["extra_power_W"][0],
                              pulse=ledger, thermal=audit))
        temps = result["history_K"][-1]
        trace.append(dict(time_s=times[i+1], temperature_K=temps, probe=probe(temps)))
    return dict(input=case, trace=trace, intervals=intervals)
