"""A sparse synthetic pupil scan with nonseparable wavelength and angle."""
import json
from math import pi,sin,cos,radians,sqrt
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from os_photonics import archive, process_files, process_table
from os_photonics.process_protocol import profiles
from os_photonics.utilities import guide


def airy(wave,angle):
    a = radians(angle)
    q = sqrt(2**2-sin(a)**2)
    v = ((q/cos(a)-cos(a)/q)*sin(2*pi*75*q/wave)/2)**2
    return v/(1+v)


a,b,c,d = [airy(w,x) for w in (430,900) for x in (0,65)]
R = (2*a+b+5*d)/8
marginal = (3*2*a+3*6*b+5*2*c+5*6*d)/64
assert abs(R-marginal)>.01
scan = """profile,wavelength_nm,angle_deg,weight,relative_response
pupil,430,0,2,
pupil,430,65,1,
pupil,900,65,5,
"""
study = guide("process_lots")["example"]
job = study["job"]
job["layer_radius_nm"] = [0]
for lot in study["lots"]:
    del lot["readings"]
for row in job["rows"]:
    row.update(profile="pupil",samples=[dict(weight=1,polarization="s")])
job["rows"][1]["limits"] = [.385,.387]
study["shared_instruments"] = [dict(id="M",source="synthetic",gain_counts=[1000,1000],
    dark_counts=[0,0],drift_counts_s=[0,0],valid_s=[0,20])]
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
file = dict(kind="synthetic",source="synthetic scan",text={"csv_file":"scan.csv"})
study["raw_csv"] = dict(source="synthetic",profiles=file,
    text=header+"ref,M,0,,,1,1000,0\na,M,0,A,witness,,614,1\nb,M,1,B,witness,,614,1\n")
study["systems"] = [dict(id="fresh",source="synthetic",resolution_nm=.25,
    layer_radius_nm=[0],stacks=job["stacks"],export_table=True,profiles=file,
    rows=[dict(id="signal",device="coating",quantity="T",limits_W=[.000385,.000387],
               profile="pupil",samples=[dict(polarization="s",power_W=.001)])])]
with TemporaryDirectory() as work:
    folder = Path(work)
    path = folder/"job.json"
    path.write_text(json.dumps(study))
    csv = folder/"scan.csv"
    csv.write_text(scan,encoding="utf-8-sig")
    first = folder/"plan.zip"
    second = folder/"held.zip"
    # 3 lots, 2 models, 2 rows, 3 bins, 1 layer plus boundary.
    # Fresh system uses 1 row for both aggregate and single-ray tables.
    expected = dict(lots=72*1023,systems=24*1023,total=96*1023)
    cli = [sys.executable,"-BI","-m","os_photonics.process_files"]
    assert json.loads(subprocess.check_output(cli+["estimate",path],env={"PATH":""}))==expected
    big = folder/"large.json"
    study["raw_csv"] = dict(source="synthetic",text="unused",profile_set=dict(a=file,b=file))
    big.write_text(json.dumps(study))
    assert process_files.estimate(big)["total"]==168*1023
    work = expected["total"]
    entries = process_files.write(first,[("large",big),("one",path),("two",path)],
                                  source="synthetic",max_work=work,batch_work=2*work-1)["entries"]
    assert "max_work" in entries[0]["error"] and entries[1]["ok"]
    assert "batch_work" in entries[2]["error"]
    csv.unlink()
    path.write_text(json.dumps(dict(holdout=dict(source="synthetic",text=header+"c,M,2,C,witness,,614,1\n"))))
    assert process_files.estimate(path,name="one",previous=first)==expected
    subprocess.check_call(cli+["write",second,"--study","one",path,"--source","synthetic",
                               "--previous",first,"--batch-work",str(work),"--max-work",str(work)])
    out = archive.read(second,"one")["result"]
    assert out["retained"]==["2"] and out["acceptance"]=={"fresh":"pass"}
    assert out["systems"][0]["profiles"]["sha256"]==out["raw_csv"]["profiles"]["sha256"]
    held = out["models"][1]["holdouts"][0]["blind_fractions"]
    for row,x in [("witness",R),("system",1-R)]:
        lo,hi = held[row]
        assert lo<=x<=hi and hi-lo<1e-6
    request = json.loads(subprocess.check_output(cli+["receiver",second,"one","fresh","--conditioning","joint"]))
    assert request["table"]["data"]["conditioning"]["profiles_sha256"]==out["raw_csv"]["profiles"]["sha256"]
    assert len(request["rows"][0]["samples"])==3
    raw = subprocess.check_output([sys.executable,"-IS",process_table.__file__],input=json.dumps(request).encode())
    result = json.loads(raw)
    lo,hi = result["channels"][0]["predicted_W"]
    assert lo<=(1-R)*.001<=hi and hi-lo<1e-9 and result["acceptance"]=="pass"
    print(R,marginal,lo,hi)

for text in [scan.replace("430,65","430,0"),scan.replace("65","90"),scan.replace("65","nan"),scan]:
    if text==scan:
        job["rows"][0]["samples"][0]["angle_deg"] = 0
    try:
        profiles(job,dict(file,text=text))
    except ValueError:
        continue
    raise AssertionError(text)
