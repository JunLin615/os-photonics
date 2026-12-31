"""Three tilted gaps with intermediate Jones and scalar stops, then subpixels."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
from os_photonics import aperture_tiles as tiles, archive
from os_photonics.utilities import guide

path = guide("aperture_path")["example"]
last = path["steps"][-1]
last.update(shape=[2,3],mask=[[[.6,.1]]*5]*2)
middle = deepcopy(last)
middle.pop("detector")
middle.pop("mask")
middle.update(shape=[2,5],jones=[[[[[0,0],[0,1]],[[1,0],[0,0]]]]*3]*3)
middle["frame"]["origin_nm"]=[-50,-80,1500]
path["steps"].insert(1,middle)
last["detector"]["save_subpixels"]=True
def check():
    args = dict(path=path,tile_shape=[1,2])
    full = list(tiles.stream(**args))
    assert full==list(tiles.stream(**args,strip_columns=2))
    assert full[-1]==tiles.solve(path=path,first=[1,2],shape=[1,1],strip_columns=1)
    with TemporaryDirectory() as folder:
        file = Path(folder)/"strips.zip"
        m = tiles.write(file,**args,strip_columns=2,share_paths=True)
        assert all(e["ok"] for e in m["entries"])
        assert all(e["ok"] for e in archive.replay(file,atol=0,rtol=0))
        assert archive.read(file,"0,0")["result"]==full[0]
check()
p = path["plane"]
p["field"]=p.pop("ex")
p.pop("ey")
p.pop("field_unit_v_m")
middle.pop("jones")
last.pop("detector")
check()
