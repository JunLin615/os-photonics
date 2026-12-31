"""Coherent return from a finite optical bench to self-heating film ports."""
from copy import deepcopy
import json
import sys

import numpy as np

from . import film_array, space_field
from .space_guide import _complex, _pairs


def solve(*, film, bench, ports, tolerance_sqrt_W, max_passes, relaxation=1.):
    """Connect each listed film face to two distinct bench modes, in s,p order."""
    if (type(max_passes) is not int or max_passes < 1 or not 0 < relaxation <= 1
            or not 0 < tolerance_sqrt_W < np.inf or not ports or "drive" in bench):
        raise ValueError("need positive controls, ports and bench without drive")
    film = deepcopy(film)
    patches = film["patches"]
    n = sum(len(w.get("modes", [])) for w in bench["windows"])
    if "comb" in bench:
        from .space_comb import validate
        wavelengths = validate(bench)
    else:
        wavelengths = [bench["wavelength_nm"]]*n
    used, faces, links = set(), set(), []
    for row in ports:
        name, index, side = row["patch"], row["state"], row["side"]
        i, j = row["modes"]
        if (side not in ("front", "rear") or type(index) is not int or index < 0
                or (name, index, side) in faces or i == j
                or any(type(m) is not int or not 0 <= m < n or m in used for m in (i,j))):
            raise ValueError("need distinct film faces and distinct bench modes")
        state = patches[name]["states"][index]
        if not state["wavelength_nm"] == wavelengths[i] == wavelengths[j]:
            raise ValueError("film and bench must share a wavelength")
        coupling = _complex(row["coupling"], (2,))
        if np.max(abs(coupling)) > 1+1e-12:
            raise ValueError("active coupling")
        faces.add((name, index, side))
        used.update([i, j])
        links.append((name, index, slice(0,2) if side == "front" else slice(2,4),
                      [i,j], coupling))

    schedule = film.pop("transient", None)
    initial = None if schedule is None else schedule.get("initial_K")
    if schedule is not None and (not schedule["frames"] or
                                  set(schedule)-{"frames", "initial_K", "capacity_J_m3K"}):
        raise ValueError("need a film_array transient schedule")
    frames = [dict(steps=1, step_s=0, power_scale={k:1 for k in patches})] if schedule is None else schedule["frames"]
    elapsed, history = 0., []
    for frame in frames:
        scale = frame["power_scale"]
        if (set(frame) != {"steps", "step_s", "power_scale"} or type(frame["steps"]) is not int
                or frame["steps"] < 1 or scale.keys() != patches.keys()
                or any(not 0 <= v < np.inf for v in scale.values())):
            raise ValueError("need positive step count and nonnegative patch powers")
        for _ in range(frame["steps"]):
            job = deepcopy(film)
            if schedule is not None:
                job["transient"] = dict(capacity_J_m3K=schedule["capacity_J_m3K"],
                    frames=[dict(frame, steps=1, power_scale={k:1 for k in patches})])
                if initial is not None:
                    job["transient"]["initial_K"] = initial
            source = {(name,k): _complex(state["incident"], (4,))*np.sqrt(scale[name])
                      for name,p in patches.items() for k,state in enumerate(p["states"])}
            incident = {key:v.copy() for key,v in source.items()}
            errors = []
            elapsed += frame["step_s"]
            for _ in range(max_passes):
                for (name,k), v in incident.items():
                    job["patches"][name]["states"][k]["incident"] = _pairs(v)
                hot = film_array.solve(**job)
                if hot["status"] != "converged":
                    return dict(status="unresolved_film", history=history, film=hot, time_s=elapsed)
                drive = np.zeros(n, complex)
                for name,k,face,modes,c in links:
                    field = hot["patches"][name]["fields"][k]["outgoing"]
                    drive[modes] = c*_complex(field, (4,))[face]
                if "comb" in bench:
                    from .space_comb import receive
                    optical = receive(bench, drive, history, elapsed)
                elif "relay" in bench:
                    from .space_relay import receive
                    optical = receive(bench, drive, history, elapsed)
                else:
                    optical = space_field.solve(**bench, drive=_pairs(drive))
                if optical["status"] != "solved":
                    return dict(status="unresolved_bench", history=history, bench=optical,
                                film=hot, time_s=elapsed)
                received = _complex(optical["received"], (n,))
                delta = {key:v-incident[key] for key,v in source.items()}
                for name,k,face,modes,c in links:
                    delta[name,k][face] += c*received[modes]
                errors.append(float(np.linalg.norm(list(delta.values()))))
                if errors[-1] <= tolerance_sqrt_W:
                    break
                for key,v in delta.items():
                    incident[key] += relaxation*v
            history.append(dict(film=hot, bench=optical, time_s=elapsed, residuals_sqrt_W=errors))
            if errors[-1] > tolerance_sqrt_W:
                return dict(status="unresolved_feedback", history=history)
            initial = {k:p["target_K"] for k,p in hot["patches"].items()}
    return dict(status="converged", history=history)


def example():
    """Two hot patches, a shared splitter and a downstream receiving mode."""
    film = film_array.example()["exposures"]["coupon"]
    film["process"] = dict(batch=dict(scale=1.))
    basis = _pairs(np.eye(2).reshape(2,1,1,2))
    windows = [dict(pitch_nm=800, axes=np.eye(3).tolist(), modes=basis,
                    center_nm=[x,0,0]) for x in (-1000,1000)]
    windows.append(dict(pitch_nm=800, axes=np.diag([1,-1,-1]).tolist(), modes=basis,
                        center_nm=[0,0,20000]))
    op = np.kron([[1j,1],[1,1j]], np.eye(2))/np.sqrt(2)
    plate = dict(pitch_nm=800, axes=np.eye(3).tolist(), center_nm=[0,0,10000],
                 shape=[2,2], scattering=_pairs(op))
    bench = dict(wavelength_nm=600, windows=windows, screens=[plate], iteration={})
    ports = [dict(patch=name, state=0, side="rear", modes=[2*k,2*k+1], coupling=[[1,0],[1,0]])
             for k,name in enumerate(film["patches"])]
    return dict(film=film, bench=bench, ports=ports, tolerance_sqrt_W=1e-11, max_passes=20)


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
