"""Three-instrument transfer to asymmetric wings, #7 comment 8224793731."""
import argparse
from copy import deepcopy
import csv
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from os_photonics.pupil_records import audit
from pupil_visibility import analyzer,calibration
from pupil_joint import outside,draw,filters,inputs,line,matrix,offsets,simulate


def spectrum(n):
    x,w = np.polynomial.legendre.leggauss(n)
    heights = [1.7,1.2,.8,2.3]
    for i in range(3):
        for y,r in zip((x+1)/2,w/2):
            a,b = (1-y)*heights[i],y*heights[i+1]
            q = ((-a if i==0 else a)+(-b if i==2 else b))/(a+b)
            yield 532+offsets[i]+16*y,(a+b)*r/4,q,i,y


def oracle(n,m,shift=0):
    x,w = np.polynomial.legendre.leggauss(m)
    value = 0.
    for wl,mass,q,_,_ in spectrum(n):
        wl += shift
        for i,a in zip(x,w):
            for j,b in zip(x,w):
                u,v = .735+.001*i,.001*j
                h = u*u+v*v
                p = (1+q*(u*u-v*v)/h)/2
                value += mass*a*b/4*(p*matrix(wl,1,h,"p")+(1-p)*matrix(wl,1,h,"s"))
    return .95*(value-.04)


def generate(rng,fraction,angle,detector=None):
    alignment,reference = calibration(angle)
    frames = simulate(-1)[0]
    frames[-1]["split"] = "holdout"
    frames.append(dict(frames[5],id="new",analyzer_quv=[0,1,0]))
    for k,row in enumerate(frames):
        curve = filters[k if k<7 else 5]
        select = analyzer(angle+(45 if k==7 else 0))
        t,c = fraction*690/532*.08,fraction*690/532*.7
        samples = spectrum(16) if detector is None else detector(row)
        for wl,m,q,i,y in samples:
            eff = curve[i]*(1-y)+curve[i+1]*y
            p = (1-fraction)*wl*m/532
            t += p*(eff if k<4 else eff*select(q))
            c += p*(1-eff if k<4 else eff*(1-select(q)))
        row.update(draw(rng,row["id"],t,c))
        row["outside_nm"] = {band:[[.99*w*x,1.01*w*x] for x in (a,b)]
                             for band,(w,a,b) in outside.items()}
        if k==6:
            share = t/(t+c)
    rows = []
    for k,response in enumerate(([.0005,.8,0],[.0005,0,.7],[.0005,.3,.5])):
        ratio = (1-fraction)*response[0]+fraction*response[2]
        rows.append(dict(draw(rng,"g"+str(k),ratio,1),split="fit" if k<2 else "holdout",
                         signal=[[.98*x,1.02*x] for x in response],reference=[[.99,1.01]]*3))
    common = dict(source="synthetic transfer",kind="synthetic",simultaneous=True,unsaturated=True)
    spec = dict(common,frames=frames,photon_anchor_nm=532,offsets_nm=offsets,mixture_axes=[[1,0,0],[-1,0,0]],
                independent_poisson=True,fixed_shape=True)
    guard = dict(common,frames=rows,bands=["core","blue","red"],fixed_distribution=True,independent_poisson=True)
    pilot = deepcopy(inputs["observation"])
    pilot.update(common,panels=1)
    for row in pilot["frames"]:
        for key in ("count","reference_count"):
            row[key] = int(rng.poisson(row[key]))
        for key in ("signal_dark","reference_dark"):
            row[key]["count"] = int(rng.poisson(row[key]["count"]))
    request = dict(inputs,observation=pilot,spectrometer=spec,guard=guard,guard_risk=.01,same_distribution=True,
                   bands_nm=dict(blue=[479,481],red=[689,691]),band_panels=8,calibration_grid=[4,2],
                   visibility=[.975,.985],alignment=alignment)
    return request,reference,share,ratio


def save(folder,case):
    folder.mkdir()
    plan,cal,raw = [folder/name for name in ("plan.json","calibration.json","frames.csv")]
    common = dict(kind="synthetic",basis="lab xy normalized QUV, analyzer instrument xy")
    schedule = dict(common,source="synthetic transfer",illumination="asymmetric polarized core and red line",
                    clock="clock1",common_clock=True,common_geometry=True,shared_ratio=True,stable_dark=True,linear_poisson=True,
                    independent_poisson=True,same_distribution=True,alpha=.05,guard_risk=.01,pairs={})
    metadata = dict(common,source="synthetic",budget_source="fixed transfer inputs",acquisitions=["bench-A"],
                    instruments={},alignment=case["alignment"],visibility=case["visibility"],
                    optics={k:case[k] for k in ("design","assessment","bands_nm","band_panels","segments","calibration_grid")})
    roles = [("spectrometer","spectrometer"),("guard","guard"),("pilot","observation")]
    if "drift" in case:
        metadata["drift"] = case["drift"]
    if "marker" in case:
        roles.append(("marker","marker"))
        metadata.update(transfer_source="synthetic hard offset",
                        marker_minus_center_nm=case["marker_minus_center_nm"])
        schedule.update(marker_risk=case["marker"]["risk"],stationary_line=True,
                        independent_marker=case["independent_marker"])
    with raw.open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow("id,acquisition,instrument,setting,clock,blocked,T,C,start_T_ns,start_C_ns,duration_T_ns,duration_C_ns,sat_T,sat_C".split(","))
        for role,source in roles:
            instrument = case[source]
            config = {k:v for k,v in instrument.items() if k in ("offsets_nm","photon_anchor_nm","mixture_axes","bands","unit_ratio")}
            if role=="marker":
                config.update({key:instrument[key] for key in ("source","marker_nm","profile","mixture") if key in instrument})
            if "source_interval_nm" in instrument:
                config["source_interval_nm"] = instrument["source_interval_nm"]
            config.update(name=role,clip_T=20000000,clip_C=20000000,settings={})
            metadata["instruments"][role] = config
            pairs = schedule["pairs"][role] = []
            trigger = 0
            for frame in instrument["frames"]:
                key = frame["id"]
                if role=="pilot":
                    setting = dict(pattern=frame["pattern"])
                    t,c = frame["count"],frame["reference_count"]
                    dark = dict(id="off"+key,T=frame["signal_dark"]["count"],C=frame["reference_dark"]["count"],duration_ratio=100)
                else:
                    setting = {k:v for k,v in frame.items() if k not in ("id","dark","T","C","split")}
                    t,c,dark = frame["T"],frame["C"],frame["dark"]
                config["settings"][key] = setting
                pairs.append(dict(id=key,dark_id=dark["id"],setting=key,split=frame.get("split","fit"),
                                  duration_ns=1000000,dark_multiple=dark["duration_ratio"]))
                for blocked in (False,True):
                    duration = 1000000*(dark["duration_ratio"] if blocked else 1)
                    writer.writerow([dark["id"] if blocked else key,key,role,key,"clock1",str(blocked).lower(),
                                     dark["T"] if blocked else t,dark["C"] if blocked else c,
                                     trigger,trigger,duration,duration,"false","false"])
                    trigger += duration
    cal.write_text(json.dumps(metadata,indent=2)+"\n")
    schedule["calibration_sha256"] = sha256(cal.read_bytes()).hexdigest()
    plan.write_text(json.dumps(schedule,indent=2)+"\n")
    return plan,cal,raw


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--export",type=Path)
    args = parser.parse_args()
    rng = np.random.default_rng(7491)
    core,red = oracle(16,5),line(690,8)
    assert abs(core-oracle(8,3))<1e-10 and abs(red-line(690,4))<1e-10
    successes = 0
    with TemporaryDirectory() as tmp:
        base = args.export or Path(tmp)
        base.mkdir(exist_ok=True)
        for fraction,angle in ((.004,32),(.014,-36)):
            request,reference,share,ratio = generate(rng,fraction,angle)
            truth = (1-fraction)*core+fraction*red
            plan,cal,raw = save(base/str(angle),request)
            bad = Path(tmp)/"bad.csv"
            bad.write_text(raw.read_text().replace("pilot,negative,clock1,true","pilot,negative,other,true"))
            fault = audit(plan,cal,bad)
            assert fault["result"] is None and fault["issues"][0]["code"]=="clock"
            report = audit(plan,cal,raw)
            assert report["request"]==request
            result = report["result"]
            audit_result = result["spectrum"]
            print(angle,truth,result.get("residual_W"),result["status"],audit_result["status"],
                  reference,share,ratio,audit_result.get("holdout"),flush=True)
            lo,hi = result["residual_W"]
            a,b = audit_result["alignment"]["holdout"][0]["share_hull"]
            assert lo<=truth<=hi and a<=reference<=b
            ok = result["status"]==("below" if truth<0 else "above")
            for row,key,x,width in zip(audit_result["holdout"],("ratio","share"),(ratio,share),(.003,.05)):
                a,b = row[key]
                assert a<=x<=b
                ok &= b-a<=width
            successes += ok
    print("All targets",successes,"/ 2")
