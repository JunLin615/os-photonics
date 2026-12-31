"""Acquire once, remove training files and export to a standalone system reader."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics import archive, process_table, process_files
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
for lot in study["lots"]:
    del lot["readings"]
study["job"]["layer_radius_nm"] = [0]
study["shared_instruments"] = [dict(id="M",source="synthetic",gain_counts=[1000,1000],
    dark_counts=[20,20],drift_counts_s=[0,0],valid_s=[0,20])]
study["systems"] = [dict(id="fresh",source="synthetic",resolution_nm=.25,
    layer_radius_nm=[0],stacks=study["job"]["stacks"],export_table=True,
    rows=[dict(id="signal",device="coating",quantity="T",limits_W=[0,.001],
               samples=[dict(wavelength_nm=600,angle_deg=0,polarization="s",power_W=.001)])])]
study["raw_csv"] = dict(source="synthetic",text={"csv_file":"fit.csv"})
header = b"acquisition,instrument,time_s,lot,row,power,counts,error_counts\r\n"
fit = header+b"ref,M,0,,,1,1020,0\r\na,M,0,A,witness,,250,200\r\nb,M,1,B,witness,,250,200\r\n"
cli = [sys.executable,"-BI","-m","os_photonics.process_files"]
with TemporaryDirectory() as work:
    folder = Path(work)
    csv = folder/"fit.csv"
    csv.write_bytes(fit)
    job = folder/"job.json"
    job.write_text(json.dumps(study))
    plan = folder/"plan.zip"
    bad = folder/"bad.json"
    bad.write_text('{"raw_csv":{"text":{"csv_file":"../fit.csv"}}}')
    rss = ["--peak-rss"] if sys.platform in ("linux","darwin") else []
    if sys.platform=="linux":
        rss += ["--tree-rss-ms","5"]
    r = subprocess.run(cli+rss+["write",str(plan),"--study","bad",str(bad),"--study","device",str(job),
                            "--source","synthetic"],capture_output=True,text=True)
    print(r.stdout)
    assert r.returncode==1
    if rss:
        usage = json.loads(r.stderr.splitlines()[-1])
        print(usage)
        if sys.platform=="linux":
            assert usage["tree"]["samples"]>=1
        assert usage["self_peak_rss_bytes"]>0 and usage["largest_child_peak_rss_bytes"]>0
        pre = subprocess.run(cli+rss+["estimate",str(job)],capture_output=True,text=True,check=True)
        assert json.loads(pre.stdout)==process_files.estimate(job)
        assert json.loads(pre.stderr)["largest_child_peak_rss_bytes"]==0
        from resource import getrusage,RUSAGE_SELF
        scale = 1024 if sys.platform=="linux" else 1
        lo = getrusage(RUSAGE_SELF).ru_maxrss*scale
        used = process_files.peak_rss()["self_peak_rss_bytes"]
        assert 0<lo<=used<=getrusage(RUSAGE_SELF).ru_maxrss*scale
    error,ok = map(json.loads,r.stdout.splitlines())
    assert not error["ok"] and ok["status"]=="awaiting_holdout"
    size = job.stat().st_size+len(fit)
    saved = process_files.write(folder/"limited.zip",[("short",job)],source="test",max_bytes=size-1)
    assert "max_bytes" in saved["entries"][0]["error"]
    assert archive.read(plan,"device")["input"]["arguments"]["raw_csv"]["text"].encode()==fit
    csv.unlink()
    job.unlink()
    (folder/"held.csv").write_bytes(header+b"c,M,2,C,witness,,250,200\r\n")
    supplement = folder/"later.json"
    supplement.write_text(json.dumps(dict(holdout=dict(source="test",text={"csv_file":"held.csv"}))))
    result = folder/"later.zip"
    entry = subprocess.check_output(cli+["write",str(result),"--study","device",str(supplement),
        "--source","synthetic","--previous",str(plan)],text=True)
    print(entry)
    assert json.loads(entry)["status"]=="feasible"
    assert all(row["ok"] for row in archive.replay(result,atol=0,rtol=0))
    for file,status in [(plan,"unresolved"),(result,"pass")]:
        payload = subprocess.check_output(cli+["receiver",str(file),"device","fresh"])
        out = subprocess.check_output([sys.executable,"-IS",process_table.__file__],input=payload)
        assert json.loads(out)["acceptance"]==status

if sys.platform=="linux":
    # Keep a child and its child resident until the sample is taken.
    code = """import sys,subprocess
with subprocess.Popen([sys.executable,'-c','x=bytearray(16000000);print(1,flush=True);input()'],stdin=subprocess.PIPE) as p:
    input()
    p.communicate(b'1\\n')
"""
    with subprocess.Popen([sys.executable,"-c",code],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
        assert proc.stdout.readline()==b"1\n"
        finish = process_files.sample_tree(5)
        import time
        time.sleep(.05)
        report = finish()
        print(report)
        proc.communicate(b"1\n")
        assert proc.returncode==0
    assert report["samples"]>=2 and report["processes_at_peak"]>=3
    assert report["sampled_peak_rss_bytes"]>16000000
