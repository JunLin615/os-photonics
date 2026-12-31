"""Register complex optical Touchstone samples for coupled film decisions."""
from pathlib import Path
import runpy
from os_photonics import process_table as pt, process_feedback, touchstone

case = runpy.run_path(str(Path(__file__).with_name("process_mesh.py")))
P = case["P"].copy()
P[1,4] = 0
bundle = case["bundle"]
names = [side+"."+p for side in ("Xf","Xr","Yf","Yr","E0","E1") for p in "sp"]
planes = [0]*8+[1,1,2,2]
def table(scale):
    reverse = [row[::-1] for row in case["encode"](P*scale)[::-1]]
    source = dict(channels=names[::-1],reference_planes_nm=planes[::-1],source="synthetic",
                  reference_ohm="50",power_unit="W",
                  samples=[dict(frequency_Hz="499654096666666.67",S=reverse)])
    file = touchstone.export_snp(dict(status="imported",tables=[source]),phase="exp(+iwt)")
    return touchstone.read_snp(**file)

def path(scale=.95,error=.001):
    return dict(case["path"](0),cavity=dict(table=table(scale),channels=names,
                reference_planes_nm=planes,source="synthetic s,p registration",output=0,error_norm=error))

def trace(p):
    return pt.trace(bundle=bundle,paths=[p])["cells"][0]

cell = trace(path())
print(cell)
for scale in (.949,.951):
    ref = trace(path(scale,0))
    a,b = cell["outputs"][0]["range_W"]
    assert a<ref["outputs"][0]["power_W"]<b
    for name,load in cell["loads"].items():
        lo,hi = load["layer_ranges_W"][0]
        assert lo<ref["loads"][name]["layer_W"][0]<hi
assert abs(trace(path(1,0))["outputs"][0]["power_W"]-case["cells"][0]["outputs"][0]["power_W"])<1e-16
rows = [dict(id="E0",limits_W=[0,.001],paths=[path()])]
hot = process_feedback.solve(**dict(case["case"]["request"],paths=[path()],rows=rows))
assert hot["status"]=="enclosed"
for bad in [dict(reference_planes_nm=planes[::-1]),dict(error_norm=.1),
            dict(table=dict(table(.95),power_unit="W/m"))]:
    p = path()
    p["cavity"].update(bad)
    try:
        trace(p)
    except ValueError:
        continue
    raise AssertionError("unregistered or unbounded interconnect")
rows[0]["paths"][0]["cavity"]["table"]["samples"][0]["wavelength_nm"] = 601
out = pt.replay(bundle=bundle,rows=rows)
assert out["cells"][0]["channels"][0]["uncovered_W"]==.001
tracked = path(error=0)
record = tracked["cavity"]["table"]["samples"][0]
bounds = [[.001]+[0]*11]+[[0]*12]*11
record.update(status="matched",alignment=dict(phase_only_error=bounds))
assert trace(tracked)==cell
