"""Two-reservoir control, closed storage and line-addressed hot fields."""
from math import fsum, isclose
import json
from pathlib import Path
import sqlite3
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

from os_photonics import tetra_transport, tetra_clock as clock, tetra_clock_reader as reader

# Shared face 0.5 um², heights 1 and 2 um. D = 1 and 2 um²/ns.
mesh = dict(vertices_nm=[[0,0,0],[1000,0,0],[0,1000,0],[0,0,1000],[0,0,-2000]],
            tetrahedra=[[0,1,2,3],[0,1,2,4]], regions=["a","b"],
            boundaries=dict(tap=[[0,1,3]], wall=[[1,2,3],[0,2,3],[0,1,4],[0,2,4],[1,2,4]]))
args = dict(mesh=mesh, previous_C=[1e-15,0], generated_A=[0,0], dt_s=1e-9,
            diffusivity_m2_s=[.001,.002], contacts_m_s={}, recombination_s=None)
# Face coefficient 1 um³/ns, forward/reverse rates 6 and 3 per ns.
r = tetra_transport.step(**args)
assert isclose(r["carrier_C"][1],.6e-15,rel_tol=1e-13)
assert isclose(fsum(r["carrier_C"]),1e-15,rel_tol=1e-13)
assert isclose(r["diffusion_out_A"][0],6e-7,rel_tol=1e-13)
r = tetra_transport.step(**dict(args,diffusivity_m2_s=[0,.002],contacts_m_s=dict(tap=1000)))
assert isclose(r["contacts_A"]["tap"],.75e-6,rel_tol=1e-13) and r["carrier_C"][1]==0

job = clock.example()
network = job["network"]
network["thermal"]["zmin"] = {}
network["detector"].update(collection_s=None,recombination_s=None)
job.update(transport=dict(diffusivity_m2_s=[2e-6]*48,contacts_m_s={}),
           amplitude_scale=[[1,0],[0,.7],0,0])
with TemporaryDirectory() as directory:
    path = Path(directory)/"closed"
    result = clock.solve(**job,filename=path)
    assert result["status"]=="completed"
    generated = 0.
    for step in range(1,5):
        data = reader.read(path,step=step,cells=range(48))
        s = data["summary"]
        generated += (s["end_s"]-s["start_s"])*fsum(c["generated_A"] for c in data["cells"])
        assert isclose(generated,fsum(c["carrier_C"] for c in data["cells"]),rel_tol=1e-12)
        assert s["bath_J"]==s["current_A"]==0
        assert abs(s["source_J"]-s["escaped_J"]-s["thermal_change_J"]-s["carrier_change_J"])<1e-27
        print("closed",step,generated,s["system_residual_J"])
    job["transport"]["contacts_m_s"] = dict(zmax=40,zmin=5)
    network["detector"]["recombination_s"] = 3e-9
    path = Path(directory)/"contact"
    file = dict(filename=path,edge_block=11)
    assert clock.solve(**job,**file,stop_at=2)["status"]=="paused"
    final = clock.solve(**job,**file,resume=True)
    direct = clock.solve(**job,filename=Path(directory)/"whole",edge_block=11)
    assert final==direct and final["status"]=="completed"
    for step in range(1,5):
        s = reader.read(path,step=step)["summary"]
        assert isclose(fsum(s["contacts_A"].values()),s["current_A"],rel_tol=1e-13)
        assert min(s["contacts_A"].values())>0 and abs(s["system_residual_J"])<1e-27
        assert abs(s["charge_residual_C"])<1e-29 and s["max_cell_residual_C"]<1e-29
        print("contact",step,s["contacts_A"],s["system_residual_J"])
    query = dict(step=2, edge_blocks=[[0,0],[1,0],[1,(s["edge_count"]-1)//11]])
    data = json.loads(check_output([sys.executable,"-IS",reader.__file__,str(path)],
                                   input=json.dumps(query).encode()))
    dark,lit,last = data["edge_blocks"]
    assert data["summary"]["line_source_J"][0]==0
    assert all(v==[0,0] for v in dark["edge_V"]) and any(v!=[0,0] for v in lit["edge_V"])
    assert last["first"]+len(last["edges"])==s["edge_count"]
    # Recover E at one centroid from only the six indicated Whitney coefficients.
    import numpy as np
    cell = reader.read(path,step=2,cells=[5])["cells"][0]
    grid = network["mesh"]
    vertices = sorted(grid["tetrahedra"][5])
    xyz = np.array(grid["vertices_nm"])[vertices]*1e-9
    gradients = np.linalg.inv(np.column_stack((np.ones(4),xyz)))[1:].T
    field = np.zeros(3,complex)
    for edge in cell["edge_ids"]:
        page = reader.read(path,step=2,edge_blocks=[[1,edge//11]])["edge_blocks"][0]
        i,j = map(vertices.index,page["edges"][edge%11])
        field += complex(*page["edge_V"][edge%11])*(gradients[j]-gradients[i])/4
    reference = [complex(*pair) for pair in cell["lines"][1]["field_V_m"]]
    np.testing.assert_allclose(field,reference,rtol=1e-12,atol=1e-10)
    with sqlite3.connect(path) as db:
        db.execute("UPDATE records SET digest=NULL WHERE kind='edges/1' AND i=0")
    try:
        reader.read(path,**query)
    except ValueError as e:
        assert "damaged" in str(e)
    else:
        raise AssertionError("damaged edge")
