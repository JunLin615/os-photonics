"""Independent polarized identity, passive unknowns and installed JSON."""
import json
import subprocess
import sys

from os_photonics import mueller_scan

scan = dict(kind="synthetic",permission="public",source="identity",angle_deg=30,
            text="nm M12 M21 M33 M44 M34 M43\n500 0 0 1 1 0 0\n")
lobe = dict(wavelength_nm=500,angle_deg=30,weight=1,radius=0,M11=.4)
beam = dict(id="x",incident_W=.002,responsivity_A_W=[.25,.25],weight_tv=0,wing=0,
            stokes_quv=[1,0,0],analyzer_quv=[1,0,0],lobes=[lobe])
args = dict(scans=[scan],bins=[beam],limits_A=[.00019,.00021],receiver_source="test",
            calibration_source="ideal")
job = dict(steps=[dict(id="x",call="mueller_scan.solve",arguments=args)],outputs={"$result":["x"]})
out = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.workflow"],
                                         input=json.dumps(job).encode()))["results"]
assert out==mueller_scan.solve(**args)
assert out["status"]=="pass" and max(abs(v-.0002) for v in out["current_A"])<1e-14
for change,state in [(dict(M11=None),"missing_absolute"),(dict(radius=None),"unknown_error"),
                     (dict(wavelength_nm=501),"missing"),(dict(angle_deg=31),"missing")]:
    result = mueller_scan.solve(**dict(args,bins=[dict(beam,lobes=[dict(lobe,**change)])]))
    assert result["rows"]["x"]["samples"][0]["status"]==state
    assert result["current_A"]==[0.,.0005] and result["status"]=="unresolved"
for invalid in [dict(scans=[scan,scan]),dict(scans=[dict(scan,permission="")]),
                dict(bins=[dict(beam,wing=1.1)])]:
    try:
        mueller_scan.solve(**dict(args,**invalid))
    except ValueError:
        continue
    raise AssertionError(invalid)
print(out["current_A"])
