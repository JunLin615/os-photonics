"""Two sampled rays driven by the same random optical path."""
from math import sin, radians, sqrt
from pathlib import Path
import runpy
from os_photonics import process_film, process_feedback, process_table

case = runpy.run_path(str(Path(__file__).with_name("process_attenuation.py")))
width = .03
def moment(s):
    return sin(2*s*width)/(2*s*width)
stack = case["stack"]
stack.update(coherence=moment(1))
sample = dict(wavelength_nm=550,angle_deg=15)
def q(ray):
    return sqrt(stack["substrate_n"]**2-sin(radians(ray["angle_deg"]))**2)/ray["wavelength_nm"]
scale = q(sample)/q(case["sample"])
profiles = dict(part=dict(source="synthetic fixed cold q/lambda",
                           samples=[dict(scale=s,coherence=moment(s)) for s in (1,scale)]))
def law(w):
    return [dict(weight=1,one_way_rad=dict(part=0),axes_rad=[dict(part=w)],bins=[4])]
film, = case["films"]
args = dict(study=case["study"],system_id="fresh",films=[dict(film,samples=[case["sample"],sample])],
            enclose=True,phase_law=law(width),phase_profiles=profiles)
bundle = process_film.bind(**args)
path = dict(case["launch"],steps=[dict(channel="part.front.T",ray=dict(sample,polarization="jones"))])
paths = [case["path"],path]
request = dict(case["request"],bundle=bundle,paths=paths,rows=[dict(id="joint",paths=paths,limits_W=[0,.002])])
hot = process_feedback.solve(**request)
assert hot["status"]=="enclosed"
print("K",hot["cells"][0]["history"][-1]["image_K"][2],
      "W",hot["receiver"]["cells"][0]["channels"][0]["predicted_W"])
for state in bundle["data"]["phase_states"]:
    x,y = state["sample_phases"]["part"]
    assert abs(x[0]*scale-y[0])<1e-15
    assert x[1]<y[1]
profiles["part"]["samples"][1]["coherence"] = moment(1)
try:
    process_film.bind(**args)
except ValueError as exc:
    assert "moment" in str(exc)
else:
    raise AssertionError("inconsistent second ray moment")
stack["coherence"] = moment(scale)
single = process_film.bind(**dict(args,films=[dict(film,samples=[sample])],phase_profiles=None,
                                  phase_law=law(width*scale)))
for key in ("outputs","loads"):
    trace = process_table.trace(bundle=bundle,paths=[path])
    control = process_table.trace(bundle=single,paths=[path])
    assert trace["cells"][0][key]==control["cells"][0][key]
