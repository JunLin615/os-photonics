"""Read a process table without Node, site packages or the generating project."""
from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics import process_lots, process_table
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
def band(key, wave, limits):
    return dict(id=key,device="part",quantity="T",limits_W=limits,samples=[
        dict(wavelength_nm=wave,angle_deg=a,polarization=p,power_W=.00025)
        for a in (0,15) for p in ("s","p")])
rows = [band("leak",600,[0,.00066]),band("signal",300,[.00097,.001])]
study["systems"] = [dict(id="filter",source="synthetic filter",resolution_nm=.25,
    export_table=True, layer_radius_nm=[1],stacks=[dict(id="part",unit="part",
    stack=study["job"]["stacks"][0]["stack"],axes=[0])],rows=rows)]
table = process_lots.solve(**study)["systems"][0]["table"]
with TemporaryDirectory() as root:
    path = Path(root)/"reader.py"
    path.write_bytes(Path(process_table.__file__).read_bytes())
    rows[0]["samples"][3]["power_W"] = .00015
    payload = json.dumps(dict(table=table,rows=rows))
    out = json.loads(subprocess.check_output([sys.executable,"-IS",str(path)],input=payload,text=True))
print(out)
study["systems"][0]["export_table"] = False
direct = process_lots.solve(**study)["systems"][0]
assert direct["decision"]==out["acceptance"]=="pass"
for a,b in zip(direct["channels"],out["channels"]):
    assert all(abs(x-y)<1e-14 for x,y in zip(a["predicted_W"],b["predicted_W"]))
rows[0]["samples"][0]["angle_deg"] = 17
gap = process_table.read(table=table,rows=rows)
assert gap["acceptance"]=="unresolved" and gap["channels"][0]["unmatched_indices"]==[0]
assert gap["channels"][0]["uncovered_W"]==.00025
bad = deepcopy(table)
bad["data"]["models"][0]["ranges"].pop()
try:
    process_table.read(table=bad,rows=rows)
except ValueError:
    pass
else:
    raise AssertionError("changed table accepted")
