"""Read tiled vector and scalar fields with isolated standard Python."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from os_photonics import aperture_path, aperture_tiles
from os_photonics.utilities import guide

reader = Path(__file__).resolve().parents[1]/"examples"/"read_tiles.py"


def read(filename, error=None):
    run = subprocess.run([sys.executable,"-I","-S",str(reader),str(filename),
                          "--first","1","2","--shape","3","3"],capture_output=True,text=True)
    if error:
        assert run.returncode and error in run.stderr and not run.stdout, run
        return
    assert run.returncode==0,run.stderr
    return json.loads(run.stdout)


def mutate(filename,change):
    target = filename.with_name(change+".zip")
    with ZipFile(filename) as src,ZipFile(target,"x") as dst:
        manifest = json.loads(src.read("manifest.json"))
        for member in src.namelist():
            if member=="manifest.json":
                continue
            raw = src.read(member)
            if member==change or (change=="boundary" and member.startswith("paths/")):
                raw = b"{}"
            if member=="4.json" and change in ("shift","hole","overlap"):
                e = manifest["entries"][3]
                data = json.loads(raw)
                if change=="hole":
                    e["ok"] = False
                elif change=="shift":
                    data["result"]["frame"]["origin_nm"][1] += 1
                else:
                    data = json.loads(src.read("3.json"))
                    e.update(manifest["entries"][2],line=4)
                raw = json.dumps(data).encode()
                e["sha256"] = hashlib.sha256(raw).hexdigest()
            dst.writestr(member,raw)
        dst.writestr("manifest.json",json.dumps(manifest))
    return target


path = guide("aperture_path")["example"]
step = path["steps"][-1]
step.update(shape=[4,5],dx_nm=70.1,dy_nm=54.3)
step["frame"]["v"] = [0,.8,.6]
with TemporaryDirectory() as folder:
    for shared in (False,True):
        name = Path(folder)/f"tiles{shared}.zip"
        aperture_tiles.write(name,path=path,tile_shape=[3,2],reuse=shared,share_paths=shared)
        output = read(name)
        ref = aperture_path.solve(**path)["steps"][-1]
        assert len(output["tiles"])==4
        assert output["frame"]["origin_nm"]==[140.2,.8*54.3,2000+.6*54.3]
        for tag,grid in [("ex",ref["plane"]["ex"]),("hy_A_m",ref["H_A_m"]["y"]),
                         ("ez_V_m",ref["ez_V_m"]),("flux_z_W_m2",ref["flux_z_W_m2"])]:
            assert output["fields"][tag]==[row[2:5] for row in grid[1:4]]
    assert read(mutate(name,"2.json"))==output
    for change,error in (("3.json","digest"),("boundary","digest"),("shift","registration"),
                         ("hole","incomplete"),("overlap","overlapping")):
        read(mutate(name,change),error)
    path["plane"] = dict(dx_nm=200,dy_nm=200,wavelength_nm=500,field=[[[1,0]]])
    del step["detector"]
    name = Path(folder)/"scalar.zip"
    aperture_tiles.write(name,path=path,tile_shape=[3,2])
    scalar = aperture_path.solve(**path)["steps"][-1]["plane"]["field"]
    assert read(name)["fields"]==dict(field=[row[2:5] for row in scalar[1:4]])

    pieces = [Path(folder)/f"piece{i}.zip" for i in range(2)]
    for i,piece in enumerate(pieces):
        aperture_tiles.write(piece,path=path,tile_shape=[3,2],tile_rows=[i,i+1],share_paths=bool(i))
    command = [sys.executable,"-I","-S",str(reader),*map(str,pieces),"--first","1","2","--shape","3","3"]
    combined = json.loads(subprocess.check_output(command))
    assert combined["fields"]==read(name)["fields"]
    assert [t["archive_index"] for t in combined["tiles"]]==[0,0,1,1]
    duplicate = subprocess.run(command[:4]+[str(pieces[0])]+command[4:],capture_output=True)
    assert duplicate.returncode and b"overlapping tiles" in duplicate.stderr
    read(pieces[0],"incomplete")
