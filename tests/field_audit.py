"""Reproduce a small public vector archive on an independent installation."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
from unittest.mock import patch

from os_photonics import field_archive
from os_photonics.utilities import guide


def generate(filename):
    path = guide("aperture_path")["example"]
    source = json.dumps(dict(first=[0,0],**{k:path["plane"].pop(k)[0] for k in ("ex","ey")}))+"\n"
    field_archive.write(filename,path=path,source_shape=[1,1],tile_shape=[1,1],strip_columns=2,
                        illumination=[source])


def audit(filename):
    item, = field_archive.replay(filename,tolerances={})
    print("Field audit",item)
    assert item["channels"]["plane.ex"]["count"]==2 and item["channels"]["H_A_m"]["count"]==6
    return item


if __name__=="__main__":
    if len(sys.argv)>1:
        generate(sys.argv[1])
        sys.exit()
    with TemporaryDirectory() as folder:
        name = Path(folder)/"vector.zip"
        generate(name)
        assert audit(name)["matches"]
        original = field_archive._results
        def changed(*args):
            for tile in original(*args):
                tile["plane"]["ex"][0][0][1] += 1e-10
                if moved:
                    tile["frame"]["origin_nm"][0] += 1e-10
                yield tile
        with patch.object(field_archive,"_results",changed):
            moved = False
            assert not audit(name)["within_tolerance"]
            rules = {"plane.ex":[2e-10,0]}
            item, = field_archive.replay(name,tolerances=rules)
            assert item["within_tolerance"] and not item["matches"]
            assert item["channels"]["plane.ex"]["path"]==["plane","ex",0,0,1]
            moved = True
            item, = field_archive.replay(name,tolerances=rules)
            assert not item["within_tolerance"] and item["first_mismatch"][0]=="frame"
        cli = subprocess.check_output([sys.executable,"-I","-m","os_photonics.field_archive",name])
        assert json.loads(cli)["within_tolerance"]
