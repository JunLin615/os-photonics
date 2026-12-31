"""Sampled within-frame exposures with retarded mask heat and detector pixels."""
import json
import sys

import numpy as np

from . import space_motion, space_network, space_sweep
from .space_guide import _real, _complex, _pairs
from .space_paths import C
from .space_transit import _Unresolved


def _allocate(matrices, n):
    """Disjoint receive rows can share a launch without sharing delay."""
    # Row r of tap k has output y_kr. For any row weights adding to one,
    # |sum_k y_kr|^2 <= sum_k |y_kr|^2/w_kr. Require the launch to cover
    # that quadratic form for *every* drive, even coherent mode mixtures.
    norms = np.array([np.linalg.norm(a, axis=1) for a in matrices.values()])
    total = norms.sum(axis=0)
    weights = np.divide(norms, total, where=total > 0, out=np.zeros_like(norms))
    metrics = []
    for a, w in zip(matrices.values(), weights):
        scaled = np.divide(a, w[:, None], where=w[:, None] > 0, out=np.zeros_like(a))
        metrics.append(a.conj().T@scaled)
    used = sum(metrics)
    bound = float(np.linalg.eigvalsh(used)[-1])
    if bound > (1+1e-10)**2:
        raise _Unresolved("unresolved_allocation", dict(squared_gain_bound=bound))
    # Charge any uncollected light as a bench gap at the last represented time.
    metrics[-1] += np.eye(n)-used
    line = []
    for (delay, a), w, q in zip(matrices.items(), weights, metrics):
        if np.any(q) or np.any(a):
            line.append((delay, np.vstack((np.zeros((n, n)), a)), (q, w.astype(complex))))
    return line


def _compile(*, start, audit, count, mask_zones=None, pixel_delays=False, **channel):
    if type(pixel_delays) is not bool:
        raise ValueError("pixel_delays must be boolean")
    if mask_zones is None and not pixel_delays:
        return space_sweep._channel(start=start, audit=audit, **channel)
    masks = {} if mask_zones is None else mask_zones
    if not isinstance(masks, dict):
        raise ValueError("map native mask surface IDs to zone indices")
    j = len(audit)
    n, ny, nx = np.shape(channel["launch"])[:3]
    m = len(channel["collect"])
    width = 2*nx*ny
    sinks = []
    for face, zone in sorted(masks.items()):
        space_network._index(zone, count)
        sinks.extend((j, face, zone, k) for k in range(width))
    result = space_sweep._channel(start=start, audit=audit, pixel_delays=pixel_delays,
                                  mask_zones=masks, exposure=True, **channel)
    clipped = result["heat"]
    audit[-1]["mask_taps"] = clipped
    by_delay = {}

    def matrix(t):
        if t <= 0 or not np.isfinite(t):
            raise _Unresolved("unresolved_clock", {})
        if t not in by_delay:
            by_delay[t] = np.zeros((m+len(sinks), n), complex)
        return by_delay[t]

    for tap in result["taps"]:
        matrix(tap["delay_s"])[:m] += _complex(tap["matrix"], (n+m, n))[n:]
    for i, face in enumerate(sorted(masks)):
        if face in clipped:
            tap = clipped[face]
            offset = m+i*width
            matrix(tap["delay_s"])[offset:offset+width] = _complex(tap["matrix"], (width, n))
    taps = _allocate(dict(sorted(by_delay.items())), n)
    return dict(branches=result["branches"], taps=taps, allocation=taps, sinks=sinks)


def solve(*, frames, stop_at=None, resume=None, **job):
    """Apply every drive interval to a newly sampled native bench, then march."""
    intervals, owners, ends = [], [], [0]
    start = 0.
    for i, frame in enumerate(frames):
        base = dict(frame)
        end = float(_real(base.pop("end_s"), ()))
        if "emissions" in base:
            shots = base.pop("emissions")
            if "source" in base or not shots:
                raise ValueError("give one source or nonempty emissions per frame")
        else:
            shots = [dict(start_s=start, source=base.pop("source"))]
        times = _real([shot["start_s"] for shot in shots], (len(shots),))
        if times[0] != start or np.any(np.diff(times) <= 0) or times[-1] >= end:
            raise ValueError("emissions must partition their frame from its start")
        for k, shot in enumerate(shots):
            if set(shot) != {"start_s", "source"}:
                raise ValueError("need start_s and source per emission")
            owners.append([i, k])
            until = float(times[k+1]) if k+1 < len(shots) else end
            intervals.append(dict(base, end_s=until, source=shot["source"]))
        ends.append(len(intervals))
        start = end
    if stop_at is not None:
        if type(stop_at) is not int or not 0 < stop_at <= len(frames):
            raise ValueError("invalid stop frame")
        stop_at = ends[stop_at]
    out = space_motion.solve(frames=intervals, stop_at=stop_at, resume=resume, exposure=True, **job)
    out["intervals"] = owners
    return out


def example():
    """Synthetic beam dump ahead of a tilted three-pixel line sensor."""
    from os_optics import builders as b
    from os_optics.contracts import ProjectSnapshot

    source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
    dump = b.beam_dump("X", position=(.012, 0, 0), axis=(1, 0, 0), radius_mm=.00016)
    sensor = b.observation_plane("D", position=(.060, 0, 0), normal=(1, .1, 0))
    project = ProjectSnapshot(components=(source, dump), observations=(sensor,))
    launch = np.zeros((1, 1, 3, 2))
    launch[..., 0] = 1/np.sqrt(3)
    collect = np.zeros((3, 1, 3, 2))
    collect[:, 0, :, 0] = np.eye(3)
    channel = dict(project=project.model_dump(mode="json", by_alias=True), source="A",
                   observation="D", launch=_pairs(launch), collect=_pairs(collect),
                   pitch_nm=600, mask_zones={"X/dump": 0}, pixel_delays=True,
                   discovery=dict(max_hits=1, max_reflections=0))
    pixels = ["L", "M", "R"]
    path = dict(channel=channel, emit=["a"], receive=pixels, motion={"X": 0})
    ident = _pairs(np.eye(4))
    relay = dict(zone=0, inputs=["in"]+pixels, outputs=["a", "l", "m", "r"],
                 absorb=[], temperature_K=[290, 350], matrix=[ident, ident])
    carrier = dict(paths=[path], sources=["in"], read=["l", "m", "r"], dump=[],
                   wavelength_nm=600, interfaces=[relay])
    dt = .05/C
    full = [[[1., 0.]]]
    dark = [[[0., 0.]]]
    frames = [dict(end_s=3*dt, offset_mm=[[0]*3], emissions=[
                  dict(start_s=0., source=full), dict(start_s=dt, source=dark),
                  dict(start_s=2*dt, source=full)]),
              dict(end_s=5*dt, offset_mm=[[0]*3], source=dark)]
    return dict(carriers=[carrier], frames=frames, links=[], max_products=1000,
                zones=[dict(initial_K=300, bath_K=300, capacity_J_K=1e-13, conductance_W_K=0)],
                motion_mm_K=[[[0], [.0006], [0]]],
                windows=[dict(gate_s=[0, 5*dt], analyzers=[_pairs(row)]) for row in np.eye(3)])


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
