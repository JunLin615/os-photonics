"""Transfer witness material hypotheses to new tick-rounded system designs."""
from copy import deepcopy
from os_photonics import process_lots, film_seed, archive
from os_photonics.utilities import guide
from tempfile import TemporaryDirectory
from pathlib import Path

study = guide("process_lots")["example"]
seed = guide("film_seed")["example"]
seed.update(stack=dict(substrate_n=1),materials=dict(H=dict(n=2,bounds_nm=[40,200])),
            recipes=[dict(id=str(q),wavelength_nm=600,angle_deg=0,quarters=[["H",q]]) for q in (1,2)])
products = film_seed.solve(**seed)["design"]["result"]["products"]

def band(name,wavelength,limits):
    return dict(id=name,device="part",quantity="T",limits_W=limits,samples=[
        dict(wavelength_nm=wavelength,angle_deg=a,polarization=p,power_W=.00025)
        for a in (0,5) for p in ("s","p")])

study["systems"] = [dict(id=p["id"],source="synthetic new part",resolution_nm=.25,
    layer_radius_nm=[1],stacks=[dict(id="part",unit="part",stack=p["stack"],axes=[0])],
    rows=[band("leak",600,[0,.00066]),band("signal",300,[.00097,.001])])
    for p in products if p["condition"]=="nominal"]
frozen = deepcopy(study)
out = process_lots.solve(**study)
assert study==frozen
first,second = out["systems"]
print(first,second)
assert first["decision"]=="pass" and second["decision"]=="fail"
assert first["channels"][0]["predicted_W"][0]<=.00064
assert first["channels"][1]["predicted_W"][1]>=.001-1e-15
with TemporaryDirectory() as root:
    path = Path(root)/"transfer.zip"
    archive.write(path,[dict(id="transfer",request=dict(utility="process_lots",arguments=study))],
                  source="synthetic new products")
    row, = archive.replay(path,atol=0,rtol=0)
    assert row["matches"] and row["ok"]
    print(row["compared_numbers"])
study["lots"][-1]["readings"]["witness"]["value"] = .18
changed = process_lots.solve(**study)
assert changed["status"]=="excluded" and changed["systems"]==out["systems"]
study["systems"][0]["rows"][0]["uncovered_W"] = .00005
assert process_lots.solve(**study)["systems"][0]["decision"]=="unresolved"
study["lots"][0]["readings"]["witness"]["value"] = .9
empty = process_lots.solve(**study)
assert empty["status"]=="no_training_model"
assert empty["systems"][0]["decision"]=="unresolved"
assert empty["systems"][0]["channels"][0]["predicted_W"] is None
