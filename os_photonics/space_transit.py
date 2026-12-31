"""Time of flight and complex fields on prescribed moving planar optical paths."""
from copy import deepcopy
from hashlib import sha256
import json
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.spatial.transform import Rotation

from . import space_paths as paths
from .space_guide import _complex, _pairs, _real


def _signature(job):
    return sha256(json.dumps(job, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _rigid_pose(pose, pivot, point, rotation):
    from os_optics.contracts.geometry import Pose3D

    base = Pose3D.model_validate(pose).to_pose()
    xyz = point+rotation.apply(base.translation-pivot)
    rot = rotation*Rotation.from_matrix(base.rotation)
    pose.update(position_mm=xyz.tolist(), quaternion_wxyz=np.roll(rot.as_quat(), 1).tolist())


class _Motion:
    """Piecewise uniform world translation and shortest rotation about a pivot."""
    def __init__(self, spec, times):
        self.pivot = _real(spec["pivot_mm"], (3,))
        self.offsets = _real(spec["offset_mm"], (len(times), 3))
        self.angles = Rotation.from_rotvec(_real(spec["rotation_rad"], (len(times), 3)))
        self.times = times

    def segment(self, k):
        dt = self.times[k+1]-self.times[k]
        r = self.angles[k]
        spin = (self.angles[k+1]*r.inv()).as_rotvec()
        if np.linalg.norm(spin) >= np.pi-1e-12:
            raise ValueError("subdivide ambiguous half turns")
        velocity = (self.offsets[k+1]-self.offsets[k])/dt

        def pose(t):
            u = (t-self.times[k])/dt
            return (self.pivot+self.offsets[k]*(1-u)+self.offsets[k+1]*u,
                    Rotation.from_rotvec(u*spin)*r)

        return pose, velocity, spin/dt

    def place(self, project, name, k, t):
        point, r = self.segment(k)[0](t)
        for group, key in (("components", "instance_id"), ("observations", "observation_id")):
            for item in project[group]:
                if item[key] == name:
                    _rigid_pose(item["pose"], self.pivot, point, r)
                    return


class _Unresolved(Exception):
    pass


def _hit(motion, k, start, t0, point, velocity, center, normal, departing=False):
    """Bracket a unique zero of signed distance. Refuse possible hidden crossings."""
    end = motion.times[k+1]
    pose, v, omega = motion.segment(k)
    relative = velocity-v
    height = (center-motion.pivot)@normal

    def separation(t):
        p, r = pose(t)
        return point+(t-t0)*velocity-p, r.apply(normal)

    def gap(u):
        arm, n = separation(start+u*(end-start))
        return arm@n-height

    arm, n = separation(start)
    slope = relative@n+arm@np.cross(omega, n)
    # |h''| <= 2 |v_rel| |omega| + |arm| |omega|^2. The norm
    # of the affine arm is convex so an endpoint realizes its maximum.
    speed, spin = np.linalg.norm(relative), np.linalg.norm(omega)
    radius = max(np.linalg.norm(arm), np.linalg.norm(separation(end)[0]))
    variation = (end-start)*spin*(2*speed+radius*spin)
    margin = abs(slope)-variation
    if margin <= 64*np.finfo(float).eps*(np.linalg.norm(velocity)+np.linalg.norm(v)+radius*spin):
        raise _Unresolved("unresolved_crossing", dict(frame=k, slope_margin_mm_s=margin))
    if departing:  # Monotone on this interval, starting at the previous hit.
        return None
    a, b = gap(0.), gap(1.)
    if a == 0:
        if start == t0:
            raise _Unresolved("unresolved_spacing", dict(frame=k))
        return start, margin
    if b and np.signbit(a) == np.signbit(b):
        return None
    u = brentq(gap, 0., 1., xtol=1e-15)
    t = start+u*(end-start)
    if t <= t0:
        raise _Unresolved("unresolved_clock", dict(frame=k))
    return t, margin


def _pack(t, state):
    point, d, medium, field, frame, _, path = state
    return dict(time_s=t, point_mm=point.tolist(), direction=d.tolist(), medium=medium,
                field_sqrt_W=_pairs(field), axes=frame.tolist(), path=path)


def _unpack(row, shape):
    return (_real(row["point_mm"], (3,)), _real(row["direction"], (3,)), row["medium"],
            _complex(row["field_sqrt_W"], shape), _real(row["axes"], (3, 2)), {}, row["path"])


def solve(*, project, source, observation, wavelength_nm, pitch_nm, branches, pulses,
          times_s, bodies, vector=False, stop_at=None, resume=None):
    """Propagate isolated envelope samples. stop_at is a positive keyframe index."""
    from os_optics.config import NumericalConfig
    from os_optics.contracts import ProjectSnapshot
    from os_optics.optics.materials.group import group_dispersion
    from os_optics.optics.materials.library import BUILTIN_MATERIALS

    job = dict(project=project, source=source, observation=observation, wavelength_nm=wavelength_nm,
               pitch_nm=pitch_nm, branches=branches, pulses=pulses, times_s=times_s, bodies=bodies,
               vector=vector, version=1)
    signature = _signature(job)
    times = _real(times_s, (len(times_s),))
    if len(times) < 2 or times[0] != 0 or np.any(np.diff(times) <= 0):
        raise ValueError("need increasing keyframe times from zero")
    last = len(times)-1 if stop_at is None else stop_at
    if type(last) is not int or not 0 < last < len(times):
        raise ValueError("invalid stop_at")
    if not pulses or not branches or len(set(map(json.dumps, branches))) != len(branches):
        raise ValueError("need pulses and distinct prescribed branches")
    emissions = _real([p["time_s"] for p in pulses], (len(pulses),))
    if emissions[0] < 0 or np.any(np.diff(emissions) <= 0) or emissions[-1] >= times[-1]:
        raise ValueError("need ordered in-range pulse times")
    scene = ProjectSnapshot.model_validate(project)
    project = scene.model_dump(mode="json", by_alias=True)
    objects = {c.instance_id: c for c in scene.components}
    obs = next(o for o in scene.observations if o.observation_id == observation)
    if obs.device_id is not None or observation in objects:
        raise ValueError("use a standalone observation with distinct ID")
    objects[observation] = obs
    mats = {m.material_id: m for m in (*BUILTIN_MATERIALS, *scene.materials)}
    fixed = _Motion(dict(pivot_mm=[0]*3, offset_mm=[[0]*3]*len(times),
                         rotation_rad=[[0]*3]*len(times)), times)
    motions = {}
    for body in bodies:
        motion = _Motion(body, times)
        for name in body["members"]:
            if name in motions or name not in objects:
                raise ValueError("unknown or repeated body member")
            motions[name] = motion
    planes = {observation: (obs.pose.to_pose().translation, obs.pose.to_pose().rotation[:, 2])}
    for branch in branches:
        for name, face, choice in branch:
            item = objects[name]
            f = next(f for f in item.surfaces if f.surface_id == face)
            if choice not in ("R", "T") or f.geometry != "plane" or f.holes:
                raise ValueError("need prescribed specular planar R/T branches")
            p = item.pose.to_pose()
            planes[name, face] = p.translation+p.rotation@f.origin_mm, p.rotation@f.normal

    first = 0
    arrivals, pending = [], []
    todo = [dict(pulse=i, branch=j) for i in range(len(pulses)) for j in range(len(branches))]
    if resume is not None:
        state = deepcopy(resume)
        check = state.pop("digest")
        if (_signature(state) != check or signature != state["job"] or
                not 0 < state["frame"] < last):
            raise ValueError("invalid checkpoint or changed transit")
        first, arrivals, todo = state["frame"], state["arrivals"], state["pending"]

    def propagate(packet):
        i, j = packet["pulse"], packet["branch"]
        t = emissions[i]
        if t >= times[last]:
            pending.append(packet)
            return
        branch = branches[j]
        field = pulses[i]["field_sqrt_W"]
        base = dict(source=source, wavelength_nm=wavelength_nm, pitch_nm=pitch_nm,
                    field_sqrt_W=field, vector=vector)
        k = max(first, int(np.searchsorted(times, t, side="right"))-1)
        if "state" in packet:
            t = packet["state"]["time_s"]
            current = _unpack(packet["state"], np.shape(field)[:-1])
        else:
            moved = deepcopy(project)
            motions.get(source, fixed).place(moved, source, k, t)
            current = paths._trace(project=moved, observation=None, branch=[], **base)
        while True:
            point, d, medium, _, _, _, rows = current
            terminal = len(rows) == len(branch)
            step = None if terminal else branch[len(rows)]
            name = observation if terminal else step[0]
            target = planes[observation if terminal else tuple(step[:2])]
            motion = motions.get(name, fixed)
            g = group_dispersion(mats[medium], wavelength_nm, NumericalConfig())
            if g is None or not g.n_group or g.n_group < 0:
                raise ValueError("need positive group speed")
            velocity = d*(paths.C/g.n_group)
            while k < last:
                hit = _hit(motion, k, max(t, times[k]), t, point, velocity, *target)
                if hit is not None:
                    break
                k += 1
            if k == last:
                pending.append(dict(pulse=i, branch=j, state=_pack(t, current)))
                return
            at, margin = hit
            moved = deepcopy(project)
            motion.place(moved, name, k, at)
            out = paths._trace(project=moved, observation=observation if terminal else None,
                               branch=[] if terminal else [step], previous=current, **base)
            row = (out["path"] if terminal else out[-1])[-1]
            mismatch = t+row["delay_s"]-at
            row.update(time_s=at, frame_index=k, clock_error_s=mismatch, slope_margin_mm_s=margin)
            if abs(mismatch) > 128*np.finfo(float).eps*times[k+1]:
                raise _Unresolved("unresolved_clock", dict(frame=k, clock_error_s=mismatch))
            if terminal:
                arrivals.append(dict(out, pulse=i, branch=j, arrival_s=at,
                                     origin_reference_s=emissions[i]+out["delay_s"]))
                return
            current, t = out, at
            if t == times[k+1]:
                k += 1

    for index, packet in enumerate(todo):
        try:
            propagate(packet)
        except _Unresolved as err:
            return dict(status=err.args[0], **err.args[1], pulse=packet["pulse"],
                        branch=packet["branch"], arrivals=arrivals, pending=pending+todo[index:])
    arrivals.sort(key=lambda a: (a["arrival_s"], a["pulse"], a["branch"]))
    result = dict(through_s=times[last], arrivals=arrivals, pending=pending)
    for j in range(len(branches)):
        same = [a for a in arrivals if a["branch"] == j]
        if ([a["pulse"] for a in same] != list(range(len(same))) or
                any(a["arrival_s"] == b["arrival_s"] for a, b in zip(same, same[1:]))):
            return dict(result, status="unresolved_overtaking", branch=j)
    if last < len(times)-1:
        check = dict(frame=last, job=signature, pending=pending, arrivals=arrivals)
        return dict(result, status="paused", checkpoint=dict(check, digest=_signature(check)))
    return dict(result, status="in_flight" if pending else "solved")


def example():
    """Synthetic time-resolved plate interferometer on a moving instrument bench."""
    from os_optics import builders as b
    from os_optics.contracts import ProjectSnapshot
    from os_optics.contracts.materials import PowerSeriesMaterial

    source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
    glass = b.window("P", material="G", position=(.03, 0, 0), thickness_mm=.012,
                     clear_radius_mm=.1)
    law = PowerSeriesMaterial(material_id="G", valid_wavelength_nm=(400, 800),
                              coefficients=(2.25,), exponents=(0,), absorption_coefficient_per_mm=0.)
    sensor = b.observation_plane("D", position=(.06, 0, 0), normal=(1, 0, 0))
    scene = ProjectSnapshot(components=(source, glass), observations=(sensor,), materials=(law,))
    times = [x/paths.C for x in (0, .032, .078, .15)]
    branches = [[["P", "front", "T"]]+[["P", "back", "R"], ["P", "front", "R"]]*i+
                [["P", "back", "T"]] for i in range(2)]
    body = dict(members=["D"], pivot_mm=[.06, 0, 0], offset_mm=[[t*3e6, 0, 0] for t in times],
                rotation_rad=[[t*1e9, 0, 0] for t in times])
    pulses = [dict(time_s=x/paths.C, field_sqrt_W=_pairs(np.array([[[1., 0.]]])))
              for x in (0, .04)]
    return dict(project=scene.model_dump(mode="json", by_alias=True), source="A", observation="D",
                wavelength_nm=600, pitch_nm=400, branches=branches, pulses=pulses, times_s=times,
                bodies=[body])


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
