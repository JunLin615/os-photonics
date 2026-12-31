"""Continuous phase mixtures against dense independent repeated Airy propagation."""
from math import pi, sin
from pathlib import Path
import runpy
from os_photonics import process_feedback, process_film, process_table

case = runpy.run_path(str(Path(__file__).with_name("process_phase_states.py")))
width = .04
mu = .4*sin(2*width)/(2*width)
case["stack"]["coherence"] = mu
law = [dict(weight=w,one_way_rad=dict(part=x),axes_rad=[dict(part=width)],bins=[8])
       for w,x in ((7,0),(3,pi/2))]
args = dict(case["args"],phase_states=None,phase_law=law)
bundle = process_film.bind(**args)
rows = case["rows"]
report = process_table.replay(bundle=bundle,rows=rows)
hot = process_feedback.solve(**dict(case["request"],bundle=bundle))
assert hot["acceptance"]=="pass"
for cell,warm in zip(report["cells"],hot["cells"]):
    z = cell["point"][1]
    ref = case["expected"]
    samples = [(i+.5)/1000*2*width-width for i in range(1000)]
    exact = .001*sum(.7*ref(z,x)**2+.3*ref(z,x+pi/2)**2 for x in samples)/1000
    lo,hi = cell["channels"][0]["predicted_W"]
    print("W",exact,lo,hi,"K",warm["history"][-1]["image_K"][2])
    assert 0<lo<exact<hi<.001
    assert lo<.001*(.7*ref(z,-width)**2+.3*ref(z,pi/2+width)**2)<hi
for bad in [dict(max_samples=287),dict(phase_states=case["phases"]),
            dict(phase_law=law[:1]),dict(phase_law=[dict(law[0],bins=[0])])]:
    try:
        process_film.bind(**dict(args,**bad))
    except ValueError:
        continue
    raise AssertionError("unchecked law, moment or budget")
# Two independent common drivers with opposite signs on the second plate.
joint = [dict(weight=1,one_way_rad=dict(a=0,b=0),bins=[2,3],
              axes_rad=[dict(a=.1,b=-.1),dict(a=.2,b=-.2)])]
m = sin(.2)/.2*sin(.4)/.4
states = process_film._quadrature(joint,dict(a=m,b=m),6)
assert len(states)==6 and all(s["one_way_rad"]["a"]==-s["one_way_rad"]["b"] for s in states)
