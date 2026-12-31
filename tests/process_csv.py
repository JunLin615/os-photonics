"""Timed detector CSV through blind fresh-design acceptance and replay."""
from copy import deepcopy
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from os_photonics import process_lots, archive
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
for lot in study["lots"]:
    del lot["readings"]
study["job"]["layer_radius_nm"] = [0]
study["shared_instruments"] = [dict(id="M",source="synthetic",gain_counts=[900,1100],
                                    dark_counts=[0,100],drift_counts_s=[-10,10])]
text = """acquisition,instrument,time_s,lot,row,power,counts,error_counts
zero,M,0,,,0,20,0
open,M,0,,,1,1020,0
a,M,0,A,witness,,380,1
b,M,10,B,witness,,410,1
c,M,20,C,witness,,440,1
"""
study["raw_csv"] = dict(source="synthetic timed detector",text=text)
stack = dict(substrate_n=1,layers=[dict(material_id="H",thickness_nm=150,bounds_nm=[140,160])])
def band(name, wave, limits):
    return dict(id=name,device="filter",quantity="T",limits_W=limits,samples=[
        dict(wavelength_nm=wave,angle_deg=0,polarization=pol,power_W=.0005) for pol in ("s","p")])
study["systems"] = [dict(id="new",source="synthetic new design",resolution_nm=.25,
    layer_radius_nm=[1],stacks=[dict(id="filter",unit="product",stack=stack,axes=[0])],
    rows=[band("leak",400,[0,.00065]),band("signal",600,[.00099,.001])])]
frozen = deepcopy(study)
out = process_lots.solve(**study)
assert study==frozen and out["raw_csv"]["sha256"]==sha256(text.encode()).hexdigest()
assert out["acceptance"]=={"new":"pass"} and out["retained"]==["2"]
print(out["systems"][0]["channels"])
with TemporaryDirectory() as root:
    path = Path(root)/"counts.zip"
    archive.write(path,[dict(id="counts",request=dict(utility="process_lots",arguments=study))],
                  source="synthetic timed readings")
    row, = archive.replay(path,atol=0,rtol=0)
    assert row["ok"] and row["matches"]
    print(row["compared_numbers"])
study["raw_csv"]["text"] = text.replace("440","450")
bad = process_lots.solve(**study)
assert bad["status"]=="excluded" and bad["acceptance"]=={"new":"unresolved"}
assert bad["systems"]==out["systems"]
for invalid in (text+"d,M,20,C,witness,,450,1",text.replace("c,M","a,M"),
                text.replace("B,witness","B,typo"),text.replace("C,witness,,","C,witness,1,")):
    study["raw_csv"]["text"] = invalid
    try:
        process_lots.solve(**study)
    except ValueError:
        pass
    else:
        raise AssertionError(invalid)
