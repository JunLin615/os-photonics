"""Nonuniform implicit time steps for thermally loaded photodetectors."""
import json
import math
import sqlite3
from contextlib import closing
from pathlib import Path

from . import tetra_network, tetra_mesh, tetra_device
from .tetra_clock_reader import _digest, _row


def _bytes(data):
    return json.dumps(data, allow_nan=False, separators=(",", ":")).encode()


def _put(db, step, kind, index, value):
    data = _bytes(value)
    db.execute("INSERT INTO records VALUES (?,?,?,?,?)",
               (step, kind, index, data, _digest(step, kind, index, data)))


def _advance(job, old, start, end, scale):
    import numpy as np
    args = job["network"]
    mesh = args["mesh"]
    dt = end-start
    previous = np.asarray(old["node_K"])
    initial = previous[np.asarray(mesh["tetrahedra"])].mean(axis=1).tolist()
    transient = dict(dt_s=dt, previous_K=previous, capacity_J_K=job["capacity_J_K"])
    memory = (dt, np.asarray(old["carrier_C"]), old["voltage_V"], job["capacitance_F"])
    lines = [dict(line, incident_sqrt_W={key:[x*scale for x in pair]
                                         for key,pair in line["incident_sqrt_W"].items()})
             for line in args["lines"]]
    r = tetra_network._solve(**dict(args, initial_K=initial, lines=lines),
                             transient=transient, memory=memory)
    d, t = r["detector"], r["thermal"]
    summary = dict(start_s=start, end_s=end, amplitude_scale=scale,
                   source_J=dt*math.fsum(x for a in r["lines"] for x in a["ports"]["source_net_W"]),
                   escaped_J=dt*math.fsum(a["wave"]["escaped_W"] for a in r["lines"]),
                   unmapped_J=dt*r["external_unmapped_W"],
                   background_J=dt*math.fsum(args.get("background_W") or []),
                   bath_J=dt*(t["fixed_out_W"]+math.fsum(t["convection_out_W"].values())),
                   thermal_change_J=t["storage_J"], peak_K=max(t["node_K"]),
                   system_residual_J=r["system_residual_J"], history=r["history"],
                   voltage_V=d["voltage_V"], current_A=d["current_A"],
                   detector_residual_J=d["residual_W"]*dt)
    for name in ("carrier_change_J","capacitor_change_J","implicit_loss_J"):
        summary[name] = d[name]
    for name in ("bias","load","recombination","prompt","conversion"):
        power = d[name+"_W"]
        summary[name+"_J"] = dt*(math.fsum(power) if isinstance(power,list) else power)
    return r, summary, dict(node_K=t["node_K"], carrier_C=d["carrier_C"], voltage_V=d["voltage_V"])


def _save(db, step, r, summary, state):
    with db:
        _put(db, step, "summary", 0, summary)
        _put(db, step, "state", 0, state)
        for i, temp in enumerate(state["node_K"]):
            _put(db, step, "nodes", i, temp)
        for i, heat in enumerate(r["heat_W"]):
            lines = [dict(wavelength_nm=a["wavelength_nm"], epsilon_r=a["epsilon_r"][i],
                          **{k:a["wave"][k][i] for k in
                             ("field_V_m","magnetic_A_m","absorbed_W")}) for a in r["lines"]]
            _put(db, step, "cells", i, dict(cell=i, lines=lines, heat_W=heat,
                 cell_K=r["thermal"]["cell_K"][i], optical_K=r["optical_temperature_K"][i],
                 **{k:r["detector"][k][i] for k in ("carrier_C","generated_A","collected_A",
                                                      "recombination_W","conversion_W","prompt_W")}))


def solve(*, network, times_s, amplitude_scale, capacity_J_K, capacitance_F,
          filename=None, resume=False, stop_at=None):
    """Implicit lumped P1 heat, local charge and parallel RC. One writer per archive."""
    n = len(times_s)-1
    if (n < 1 or len(amplitude_scale) != n or
            any(type(x) not in (float,int) or not math.isfinite(x)
                for x in [*times_s,*amplitude_scale]) or min(amplitude_scale)<0 or
            any(b<=a or not math.isfinite(b-a) for a,b in zip(times_s,times_s[1:])) or
            not tetra_device._positive(capacitance_F) or
            not tetra_device._positive(network["initial_K"]) or not network.get("detector")):
        raise ValueError("require increasing clock, nonnegative amplitudes, F, uniform K and detector")
    stop = n if stop_at is None else stop_at
    if type(stop) is not int or not 1 <= stop <= n or resume and filename is None:
        raise ValueError("invalid stopping step or resume path")
    mesh = tetra_mesh.validate(network["mesh"])
    job = dict(format="tetra-clock-1", network=dict(network,mesh=mesh), times_s=times_s,
               amplitude_scale=amplitude_scale, capacity_J_K=capacity_J_K, capacitance_F=capacitance_F)
    state = dict(node_K=[network["initial_K"]]*len(mesh["vertices_nm"]),
                 carrier_C=[0.]*len(mesh["regions"]), voltage_V=0.)
    done = 0
    summary = None
    uri = ":memory:"
    if filename is not None:
        path = Path(filename).resolve()
        if not resume:
            path.touch(exist_ok=False)
        uri = path.as_uri()+"?mode=rw"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        if resume:
            if _bytes(_row(db,0,"job",0)) != _bytes(job):
                raise ValueError("different transient inputs")
            done = db.execute("SELECT max(step) FROM records").fetchone()[0]
            if done > stop:
                raise ValueError("cannot rewind")
            if done:
                state = _row(db,done,"state",0)
                summary = _row(db,done,"summary",0)
        elif filename is not None:
            with db:
                db.execute("CREATE TABLE records(step INTEGER,kind TEXT,i INTEGER,data BLOB,"
                           "digest BLOB,PRIMARY KEY(step,kind,i)) WITHOUT ROWID")
                _put(db,0,"job",0,job)
        for i in range(done,stop):
            result, trial, new = _advance(job,state,times_s[i],times_s[i+1],amplitude_scale[i])
            if result["status"] != "converged":
                return dict(status="unresolved", completed=i, trial=trial, state=state)
            if filename is not None:
                _save(db,i+1,result,trial,new)
            summary, state = trial, new
    return dict(status="completed" if stop==n else "paused", completed=stop,
                summary=summary, state=state)


def simulate(*, network, times_s, amplitude_scale, capacity_J_K, capacitance_F):
    """File-free workflow entry."""
    return solve(**locals())


def example():
    network = tetra_network.example()
    return dict(network=network, times_s=[0, .3e-9, 2e-9, 3e-9, 7e-9],
                amplitude_scale=[1,.7,0,0], capacity_J_K=[1.e-16]*48, capacitance_F=2e-15)


if __name__ == "__main__":
    import sys
    print(json.dumps(example() if sys.argv[1:]==["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
