"""Installed synthetic tensor sweep, selective integrity and detached physics audit."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile

from os_photonics import tetra_store, tetra_reader, tetra_mesh, tetra_heat

mesh = tetra_mesh.box(axes_nm=[[0,110,180],[0,90],[0,75]],regions=[[["glass"]],[["end"]]])
tensor = [[[2,.1],[.2,.04],[0,0]],[[.2,.04],[3,.2],[0,0]],[[0,0],[0,0],[1,.05]]]
j = [[[1e9,2e9],[0,0],[1e8,0]]]*12
a = dict(wavelength_nm=532,epsilon_r=dict(glass=tensor,end=[1,.3]),absorber_regions=["end"],
         mu_r=[tensor]*12,current_A_m2=j,boundaries=dict.fromkeys(mesh["boundaries"],1))
b = dict(wavelength_nm=640,epsilon_r=[[1,.2]]*12,boundaries=a["boundaries"],
         incident_V_m={"xmin":[[[0,0],[1e5,0],[0,0]]]*2})


def reject(f,*args,**kwargs):
    try:
        f(*args,**kwargs)
    except ValueError:
        return
    raise AssertionError("unexpected success")


with tempfile.TemporaryDirectory() as folder:
    root = Path(folder)
    path = root/"fields.zip"
    (root/"input.json").write_text(json.dumps(mesh))
    cli = [sys.executable,"-BI","-m","os_photonics.tetra_store"]
    summary = json.loads(subprocess.check_output(
        cli+["write",path,"input.json","--source","synthetic","--page-size","3"],
        cwd=root,input="\n".join(map(json.dumps,[a,b])),text=True))
    detached = [sys.executable,"-IS",tetra_reader.__file__,path]
    assert json.loads(subprocess.check_output(detached,cwd=root)) == summary
    for i in range(2):
        replay = json.loads(subprocess.check_output(cli+["replay",path,str(i)],cwd=root))
        assert replay["matches"] and replay["same_engine"], replay
        audit = json.loads(subprocess.check_output(detached+["--audit",str(i),"0","12"],cwd=root))
        print(i,audit)
        assert audit["absorbed_W"] > 0 and audit["max_edge_error_V"] < 1e-14
        assert max(audit["max_loss_error_W"],audit["max_source_error_W"]) < 1e-20
    with tetra_reader.Reader(path) as r:
        assert r.mesh() == mesh
        w = r.window(0,4,9)
        assert w["regions"] == ["glass"]*2+["end"]*3
        assert w["physical_W"][2:] == [0]*3 and min(w["absorber_W"][2:]) > 0
        centre = [sum(axis)/4 for axis in zip(*w["xyz_nm"][0])]
        hits = r.probe(0,[centre,[110,25,44],[-1,0,0]],tolerance=1e-12)
        point, = hits[0]["traces"]
        assert point["cell"] == 4
        assert max(abs(complex(*x)-complex(*y)) for x,y in zip(
            point["field_V_m"],w["field_V_m"][0])) < 1e-9
        assert {t["region"] for t in hits[1]["traces"]} == {"glass","end"}
        assert not hits[2]["traces"]
        reject(r.window,-1,0,1)
        reject(r.window,1,2,13)
        powers = [2*x+y for x,y in zip(w["physical_W"],r.read("1/physical_W",4,9))]
    heat = tetra_store.heat(path,weights=[2,1])
    assert heat["absorbed_W"][4:9] == powers
    baths = {k:{} for k in mesh["boundaries"]}
    baths["xmin"] = dict(temperature_K=300)
    result = tetra_heat.solve(**heat,conductivity_W_mK=[1]*6+[2]*6,boundaries=baths)
    assert max(result["node_K"]) > 300 and abs(result["residual_W"]) < 1e-20
    reject(tetra_store.heat,path,weights=[1])
    reject(tetra_store.write,root/"duplicate.zip",mesh=mesh,lines=[a,a],source="synthetic")
    try:
        tetra_store.write(path,mesh=mesh,lines=[a],source="synthetic")
    except FileExistsError:
        pass
    else:
        raise AssertionError("overwrote existing data")
    other = root/"changed.zip"
    with ZipFile(other,"x") as out, ZipFile(path) as src:
        for name in src.namelist():
            out.writestr(name,b"[]" if name=="0/field_V_m/0.json" else src.read(name))
    with tetra_reader.Reader(other) as r:
        assert r.window(0,4,9) == w
        reject(r.window,0,0,1)
    assert tetra_store.replay(other,1)["matches"]
    reject(tetra_store.replay,other,0)
