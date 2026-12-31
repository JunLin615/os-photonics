"""Installed transient, insulated thermal limit, restart, and standalone reader."""
from math import fsum, isclose
import json
from pathlib import Path
import sqlite3
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

from os_photonics import tetra_clock as clock, tetra_clock_reader as reader, tetra_heat

job = clock.example()
args = job["network"]
mesh = args["mesh"]
# Uniform heat rate per unit capacity on a fully insulated, irregular mesh.
capacity = [i*1e-16 for i in range(1,49)]
limit = tetra_heat.solve(mesh=mesh, conductivity_W_mK=[1]*48,
                         absorbed_W=[x*2e8 for x in capacity],
                         previous_K=[300.]*len(mesh["vertices_nm"]),
                         capacity_J_K=capacity, dt_s=1.e-8,
                         boundaries=dict.fromkeys(mesh["boundaries"],{}))
assert max(abs(t-302) for t in limit["node_K"]) < 1e-11
assert isclose(limit["storage_J"],2*fsum(capacity),rel_tol=1e-13)

with TemporaryDirectory() as directory:
    path = Path(directory)/"clock.db"
    first = clock.solve(**job,filename=path,stop_at=2)
    assert first["status"]=="paused"
    try:
        clock.solve(**dict(job,capacitance_F=1e-14),filename=path,resume=True)
    except ValueError as e:
        assert "different" in str(e)
    else:
        raise AssertionError("changed load")
    final = clock.solve(**job,filename=path,resume=True)
    cli = [sys.executable,"-BI","-m","os_photonics.tetra_clock"]
    assert final == json.loads(check_output(cli,input=json.dumps(job).encode()))
    assert final["status"]=="completed"
    voltage = q = 0.
    det = args["detector"]
    for step in range(1,5):
        data = reader.read(path,step=step,cells=range(48))
        s = data["summary"]
        dt = s["end_s"]-s["start_s"]
        charge = fsum(c["carrier_C"] for c in data["cells"])
        generation = fsum(c["generated_A"] for c in data["cells"])
        assert isclose(q+generation*dt, charge+dt*(s["current_A"]+charge/det["recombination_s"]),
                       rel_tol=1.e-13)
        assert isclose(s["current_A"]*dt,(s["voltage_V"]-voltage)*job["capacitance_F"]
                       + dt*s["voltage_V"]/det["resistance_ohm"],rel_tol=1.e-13)
        if step>2:
            assert generation==0 and s["recombination_J"]>0 and 0<charge<q
        assert abs(s["system_residual_J"])<1e-27 and abs(s["detector_residual_J"])<1e-28
        assert s["implicit_loss_J"]>0
        print(step,s["peak_K"],s["current_A"],s["system_residual_J"],s["implicit_loss_J"])
        q,voltage = charge,s["voltage_V"]
    window = dict(step=2,cells=[12,4],nodes=[1])
    selected = json.loads(check_output([sys.executable,"-IS",reader.__file__,str(path)],
                                      input=json.dumps(window).encode()))
    assert selected==reader.read(path,**window)
    assert selected["nodes"]==[first["state"]["node_K"][1]]
    assert selected["cells"][0]["carrier_C"]==first["state"]["carrier_C"][12]
    with sqlite3.connect(path) as db:
        db.execute("UPDATE records SET digest=NULL WHERE kind='cells' AND i=12")
    assert reader.read(path,step=2,cells=[4])
    try:
        reader.read(path,**window)
    except ValueError as e:
        assert "damaged" in str(e)
    else:
        raise AssertionError("corrupt cell")
    stalled = clock.solve(**dict(job,network=dict(args,max_iterations=1)))
    assert stalled["status"]=="unresolved" and stalled["completed"]==0
