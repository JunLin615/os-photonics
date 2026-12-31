"""Separate angular support effects from grid and path deletion changes."""
import numpy as np
from os_photonics import wedge, wedge_system
from os_photonics.utilities import guide

job = guide("wedge")["example"]
rear = dict(source="synthetic",edges_nm=[-17000,9000,42000],
            thickness_nm=[[65],[135]],q_range=[.20,.22])
front = dict(source="synthetic",edges_nm=[-43000,-3000,31000],
             thickness_nm=[[103],[42]],q_range=[.20,.22])
job.update(beams=job["beams"][:1],samples=128,returns=3,atol_W=1e-6,
           layers=[dict(n=1.8,thickness_nm=80)],back_layers=[dict(n=2,thickness_nm=100)],
           front_screen=front,rear_screen=rear)
pad = dict(front=64,rear=32)
wide = wedge.solve(**job,q_padding=pad)
assert wide["status"]=="unresolved"
# Independent, denser, manually widened angular intervals.
base = wedge.solve(**job)
manual = dict(job,samples=384,front_screen=dict(front,q_range=[.19,.23]))
first = wedge.solve(**manual)
manual.update(rear_screen=dict(rear,q_range=[.195,.225]))
last = wedge.solve(**manual)
for a,b,c,d in zip(base["cases"],first["cases"],last["cases"],wide["cases"]):
    for j,key in enumerate(("slit_R_W","slit_T_W")):
        print(key, abs(b[key]-a[key]),abs(c[key]-b[key]),abs(c[key]-d[key]))
        assert abs(abs(b[key]-a[key])-d["front_window_change_W"][j])<1e-8
        assert abs(abs(c[key]-b[key])-d["rear_window_change_W"][j])<1e-8
        assert abs(c[key]-d[key])<1e-8
del job["coherence"]
args = dict(coherence_range=[0,1],channels=[dict(id="flux",port="T",weights=[1],max_W=.00034)])
assert wedge_system.solve(plate=job,**args)["status"]=="pass"
report = wedge_system.solve(plate=dict(job,q_padding=pad),**args)
channel = report["channels"]["flux"]
print(channel)
assert report["status"]=="unresolved" and channel["unchecked"]==[[0,1]]
assert not report["joint_fail"] and report["feasible_witness"] is None
for i,face in enumerate(("front","rear")):
    key = face+"_window_change"
    assert channel[key+"_cap_W"]>=max(case[key+"_W"][1] for case in wide["cases"])
for bad in ({"front":1},{"rear":-2},{"front":200},{"back":6}):
    with np.testing.assert_raises(ValueError):
        wedge_system.solve(plate=dict(job,q_padding=bad),**args)
