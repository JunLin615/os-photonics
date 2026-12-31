"""Nonuniform implicit time steps for thermally loaded photodetectors."""
import json
import math
import sqlite3
from contextlib import closing
from pathlib import Path

from . import tetra_transport, tetra_network, tetra_mesh, tetra_device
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
    factors = scale if isinstance(scale,(list,tuple)) else [scale]*len(args["lines"])
    transport_step = None
    if "transport" in job:
        transport_step = tetra_transport.prepare(mesh=mesh, dt_s=dt,
            recombination_s=args["detector"]["recombination_s"], **job["transport"])
    lines = [dict(line, incident_sqrt_W={key:[x*factor for x in pair]
                                         for key,pair in line["incident_sqrt_W"].items()})
             for line,factor in zip(args["lines"],factors)]
    r = tetra_network._solve(**dict(args, initial_K=initial, lines=lines),
                             transient=transient, memory=memory, transport_step=transport_step)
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
    if transport_step:
        summary.update({k:d[k] for k in ("contacts_A","charge_residual_C","max_cell_residual_C")})
    if "branches" in d:
        summary["branches"] = d["branches"]
    summary["line_source_J"] = [dt*math.fsum(a["ports"]["source_net_W"]) for a in r["lines"]]
    for name in ("carrier_change_J","capacitor_change_J","implicit_loss_J"):
        summary[name] = d[name]
    for name in ("bias","load","recombination","prompt","conversion"):
        power = d[name+"_W"]
        summary[name+"_J"] = dt*(math.fsum(power) if isinstance(power,list) else power)
    return r, summary, dict(node_K=t["node_K"], carrier_C=d["carrier_C"], voltage_V=d["voltage_V"])


def _save(db, step, r, summary, state, job):
    block = job.get("edge_block")
    with db:
        if block:
            from .tetra_store import _indices
            ids = _indices(job["network"]["mesh"]["tetrahedra"], r["lines"][0]["wave"]["edges"])
            summary.update(edge_count=len(r["lines"][0]["wave"]["edges"]), edge_block=block)
        _put(db, step, "summary", 0, summary)
        _put(db, step, "state", 0, state)
        if block:
            for line,a in enumerate(r["lines"]):
                wave = a["wave"]
                for first in range(0,len(wave["edges"]),block):
                    window = slice(first,first+block)
                    _put(db, step, f"edges/{line}", first//block,
                         dict(first=first, wavelength_nm=a["wavelength_nm"],
                              edges=wave["edges"][window], edge_V=wave["edge_V"][window]))
        for i, temp in enumerate(state["node_K"]):
            _put(db, step, "nodes", i, temp)
        for i, heat in enumerate(r["heat_W"]):
            lines = [dict(wavelength_nm=a["wavelength_nm"], epsilon_r=a["epsilon_r"][i],
                          **{k:a["wave"][k][i] for k in
                             ("field_V_m","magnetic_A_m","absorbed_W")}) for a in r["lines"]]
            _put(db, step, "cells", i, dict(cell=i, lines=lines, heat_W=heat,
                 **(dict(edge_ids=ids[i]) if block else {}),
                 cell_K=r["thermal"]["cell_K"][i], optical_K=r["optical_temperature_K"][i],
                 **{k:r["detector"][k][i] for k in ("carrier_C","generated_A","collected_A",
                                                      "recombination_W","conversion_W","prompt_W",
                                                      "diffusion_out_A","drift_out_A","recombined_A")
                     if k in r["detector"]}))


def solve(*, network, times_s, amplitude_scale, capacity_J_K, capacitance_F,
          transport=None, edge_block=None, filename=None, resume=False, stop_at=None):
    """Implicit lumped P1 heat, local or diffusing charge and parallel RC. One writer per archive."""
    n = len(times_s)-1
    for scale in amplitude_scale:
        row = scale if isinstance(scale,(list,tuple)) else [scale]*len(network["lines"])
        if len(row)!=len(network["lines"]) or any(tetra_mesh._number(x)<0 for x in row):
            raise ValueError("require nonnegative scale per interval or per line")
    if edge_block is not None and (type(edge_block) is not int or edge_block < 1 or filename is None):
        raise ValueError("positive edge_block requires a file")
    split = isinstance(capacitance_F,dict)
    if split != isinstance((network.get("detector") or {}).get("resistance_ohm"),dict):
        raise ValueError("use both per-contact R and C or both shared")
    if (n < 1 or len(amplitude_scale) != n or
            any(type(x) not in (float,int) or not math.isfinite(x)
                for x in times_s) or
            any(b<=a or not math.isfinite(b-a) for a,b in zip(times_s,times_s[1:])) or
            not all(map(tetra_device._positive,capacitance_F.values() if split else [capacitance_F])) or
            not tetra_device._positive(network["initial_K"]) or not network.get("detector")):
        raise ValueError("require increasing clock, nonnegative amplitudes, F, uniform K and detector")
    stop = n if stop_at is None else stop_at
    if type(stop) is not int or not 1 <= stop <= n or resume and filename is None:
        raise ValueError("invalid stopping step or resume path")
    mesh = tetra_mesh.validate(network["mesh"])
    job = dict(format="tetra-clock-1", network=dict(network,mesh=mesh), times_s=times_s,
               amplitude_scale=amplitude_scale, capacity_J_K=capacity_J_K, capacitance_F=capacitance_F)
    if transport is not None:
        if (not isinstance(transport,dict) or set(transport)-{"drift"}!={"diffusivity_m2_s","contacts_m_s"}
                or network["detector"]["collection_s"] is not None):
            raise ValueError("transport requires diffusivity, contacts and null collection_s")
        job.update(transport=transport)
    if edge_block is not None:
        job.update(edge_block=edge_block)
    if transport is not None or edge_block is not None or any(isinstance(x,(list,tuple)) for x in amplitude_scale):
        job["format"] = "tetra-clock-2"
    if split or (transport and "drift" in transport):
        job["format"] = "tetra-clock-3"
    state = dict(node_K=[network["initial_K"]]*len(mesh["vertices_nm"]),
                 carrier_C=[0.]*len(mesh["regions"]), voltage_V=dict.fromkeys(capacitance_F,0.) if split else 0.)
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
                _save(db,i+1,result,trial,new,job)
            summary, state = trial, new
    return dict(status="completed" if stop==n else "paused", completed=stop,
                summary=summary, state=state)


def simulate(*, network, times_s, amplitude_scale, capacity_J_K, capacitance_F, transport=None):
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
