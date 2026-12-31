"""Independent synthetic standards, measured-format bins and blind count design."""
from copy import deepcopy
from hashlib import sha256
from math import pi,sin
from os_photonics import process_lots
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
study["job"]["layer_radius_nm"] = [0]
for lot in study["lots"]:
    del lot["readings"]
row = study["job"]["rows"][0]
row.update(profile="red",samples=[dict(weight=1,polarization="s",angle_deg=0)])
study["job"]["rows"].append(dict(row,id="blue",profile="blue",role="prospective"))
study["shared_instruments"] = [dict(id="M",source="synthetic",gain_counts=[900,1100],
    dark_counts=[0,100],drift_counts_s=[1,1],valid_s=[0,20])]
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
profiles = """profile,wavelength_nm,weight,relative_response
red,600,1,
red,900,3,
blue,400,1,
blue,420,2,
"""
standards = """acquisition,instrument,time_s,standard,counts,error_counts
dark,M,0,black,20,0
ref,M,1,gray,521,0
"""
cert = "standard,min_fraction,max_fraction\r\nblack,0,0\r\ngray,.499,.501\r\n"
raw = study["raw_csv"] = dict(source="fit",text=header+"a,M,0,A,witness,,250,150\nb,M,1,B,witness,,251,150\n",
    holdout=dict(source="held",text=header+"c,M,2,C,witness,,335,3\n"),
    certificates=dict(source="test certificates",kind="synthetic",text=cert),
    standards=dict(source="cal",text=standards),
    profiles=dict(source="test scans",kind="synthetic",text=profiles))
option = dict(id="short",instrument="M",time_s=10,row="blue",lot="C",cost=2,error_counts=2)
study.update(count_options=[option,dict(option,id="long",cost=3),dict(option,id="late",time_s=21,cost=1),
                            dict(option,id="noisy",error_counts=90,cost=1)],count_budget=3,forecast_steps=19)
frozen = deepcopy(study)
out = process_lots.solve(**study)
assert study==frozen
assert out["raw_csv"]["certificates"]["sha256"]==sha256(cert.encode()).hexdigest()
assert out["raw_csv"]["profiles"]["rows"]=={"witness":"red","blue":"blue"}
assert out["retained"]==["1.6","2"]
plan = out["count_plan"]
print(out["status"],plan["selected"],plan["options"][0])
def airy(n,wave):
    v = ((n-1/n)*sin(2*pi*75*n/wave)/2)**2
    return v/(1+v)
for model in out["models"]:
    n = float(model["id"])
    red = (airy(n,600)+3*airy(n,900))/4
    a,b = model["holdouts"][0]["blind_fractions"]["witness"]
    assert a<=red<=b and b-a<1e-6
    blue = (airy(n,400)+2*airy(n,420))/3
    a,b = model["option_counts"][0]["counts"]
    assert 0<=30+blue*500/.501-a<.001 and 0<=b-30-blue*500/.499<.001
    assert model["option_counts"][2]["reason"]=="outside_valid_s"
assert out["status"]=="feasible"
assert plan["selected"]==["short"] and plan["remaining"]==[]
assert [r["separated"] for r in plan["options"]]==[1,1,0,0]
raw["holdout"]["text"] = raw["holdout"]["text"].replace("335","900")
bad = process_lots.solve(**study)
assert bad["status"]=="excluded" and bad["count_plan"]==plan
study["count_budget"] = 1
assert process_lots.solve(**study)["count_plan"]["remaining"]==[["1.6","2"]]
for key,text in [("profiles",profiles.replace("900","600")),("profiles",profiles.replace("420,2","420,-2")),
                 ("certificates",cert.replace(".501",".4")),("standards",standards.replace("ref,","c,"))]:
    raw[key]["text"] = text
    try:
        process_lots.solve(**study)
    except ValueError:
        pass
    else:
        raise AssertionError(key)
    raw[key]["text"] = frozen["raw_csv"][key]["text"]

# Freeze before the holdout or additional reading exists.
study = deepcopy(frozen)
raw = study["raw_csv"]
held = raw.pop("holdout")
study["systems"] = [dict(id="fresh",source="synthetic",resolution_nm=.25,
    layer_radius_nm=[0],stacks=study["job"]["stacks"],export_table=True,
    rows=[dict(id="signal",device="coating",quantity="T",limits_W=[0,.001],
               samples=[dict(wavelength_nm=600,angle_deg=0,polarization="s",power_W=.001)])])]
blind = process_lots.solve(**study,plan_only=True)
assert blind["count_plan"]==plan and blind["status"]=="awaiting_holdout"
assert blind["acceptance"]=={"fresh":"unresolved"}
assert blind["systems"][0]["table"]["data"]["transfer"]=="awaiting_holdout"
assert all(m["shared_joint"] is None for m in blind["models"])
study["protocol_sha256"] = blind["protocol_sha256"]
raw["holdout"] = held
follow = """acquisition,option,instrument,time_s,lot,row,counts,error_counts
extra,short,M,10,C,blue,274,2
"""
raw["followup"] = dict(source="new test",kind="synthetic",text=follow)
completed = process_lots.solve(**study)
assert completed["acceptance"]=={"fresh":"pass"} and completed["count_plan"]==plan
assert completed["raw_csv"]["followup"]["acquired"]=={"short":"extra"}
# Each held reading can fit separately but requires a different material.
raw["followup"]["text"] = follow.replace("274","212")
conflict = process_lots.solve(**study)
assert conflict["status"]=="excluded" and conflict["acceptance"]=={"fresh":"unresolved"}
assert conflict["count_plan"]==plan and conflict["retained"]==["1.6","2"]
print(blind["status"],completed["status"],conflict["status"])

for bad in (follow.replace("274,2","274,3"),follow.replace("extra","c"),
            follow.replace("short","long"),follow.replace("10,C","11,C"),None):
    if bad:
        raw["followup"]["text"] = bad
    else:
        del raw["followup"]
    try:
        process_lots.solve(**study)
    except ValueError:
        pass
    else:
        raise AssertionError(bad)
raw["followup"] = dict(source="new test",kind="synthetic",text=follow)
study["count_budget"] += 1
try:
    process_lots.solve(**study)
except ValueError as exc:
    assert "protocol changed" in str(exc)
else:
    raise AssertionError("changed plan")

# An independently ambiguous scan is common across all lots and measurements.
study = deepcopy(frozen)
raw = study["raw_csv"]
red = raw.pop("profiles")
alternate = dict(red,source="alternate scan",text="""profile,wavelength_nm,weight,relative_response
red,600,1,
blue,383,1,
""")
raw["profile_set"] = dict(normal=red,alternate=alternate)
multi = process_lots.solve(**study)
assert multi["retained"]==["1.6","2"] and multi["status"]=="feasible"
assert multi["count_plan"]["selected"]==[]
assert multi["count_plan"]["remaining"]==[["1.6","2"]]
n2 = multi["models"][1]
assert n2["profiles"]["alternate"]["shared_joint"]["status"]=="excluded"
assert n2["profiles"]["normal"]["shared_joint"]["status"]=="feasible"
post = process_lots.posterior(multi)
assert post["conditioning"]["retained"]["2"]["profiles"]=={"normal":"feasible"}
a,b = n2["option_counts"][0]["counts"]
print("two profiles",a,b)
assert a<30+1000*airy(2,383)<b and b>274
# Training now forces normal. The alternate would explain 382 only by
# silently changing the instrument response between training and validation.
raw["text"] = raw["text"].replace("250,150","333,3").replace("251,150","334,3")
raw["holdout"]["text"] = raw["holdout"]["text"].replace("335","382")
inconsistent = process_lots.solve(**study)
assert inconsistent["models"][1]["retained_profiles"]==["normal"]
assert inconsistent["status"]=="excluded" and inconsistent["retained"]==["2"]
