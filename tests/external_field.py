"""Source, Jones map and downstream mask from independent one-pass files."""
from copy import deepcopy
import json
from tempfile import TemporaryFile
from os_photonics import aperture_tiles
from os_photonics.utilities import guide

path = guide("aperture_path")["example"]
path["plane"].update(ex=[[[i,j] for i in range(5)] for j in range(2)],ey=[[[1,0]]*5]*2)
path["steps"][0]["jones"] = [[[[[0,0],[0,1]],[[1,0],[0,0]]]]*5]*2
path["steps"][1].update(mask=[[[.6,.1]]*3]*3,shape=[2,3])
def chunks(data):
    grid = next(iter(data.values()))
    for j in range(len(grid)):
        for i in range(0,len(grid[0]),2):
            yield json.dumps(dict(first=[j,i],**{k:v[j][i:i+2] for k,v in data.items()}))+"\n"

for scalar in (False,True):
    if scalar:
        path["plane"]["field"] = path["plane"].pop("ex")
        path["plane"].pop("ey")
        path["plane"].pop("field_unit_v_m")
        del path["steps"][0]["jones"],path["steps"][1]["detector"]
    small = deepcopy(path)
    fields = {k:small["plane"].pop(k) for k in ("ex","ey","field") if k in small["plane"]}
    def feeds():
        return {i:chunks({key:step[key]}) for i,step in enumerate(path["steps"])
                for key in ("mask","jones") if key in step}
    for step in small["steps"]:
        for key in ("mask","jones"):
            step.pop(key,None)
    args = dict(path=small,tile_shape=[1,2],strip_columns=2,source_shape=[2,5])
    with TemporaryFile("w+t") as source:
        source.writelines(chunks(fields))
        source.seek(0)
        assert list(aperture_tiles.external(**args,illumination=source,screens=feeds()))==list(
            aperture_tiles.stream(path=path,tile_shape=[1,2]))
    lines = list(chunks(fields))
    for bad in (lines[:-1],lines[::-1],lines+lines):
        try:
            next(aperture_tiles.external(**args,illumination=bad,screens=feeds()))
        except ValueError as exc:
            assert "strip" in str(exc)
        else:
            raise AssertionError("bad file accepted")
