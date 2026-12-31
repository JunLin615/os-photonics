"""Registered site maps through common coherence panels and held observations."""
from math import cos,radians
import numpy as np
from os_photonics import wedge_lot
from os_photonics.utilities import guide

job = guide("wedge_lot")["example"]
settings = job["spec"]["conditions"]
settings.update(samples=96,returns=2,atol_W=1e-5)
csv = job["thickness_csv"].splitlines()[0]+"\n"
for key,x,d in [("C",-.05,65),("D",.05,100),("E",.95,115),("F",1.05,75)]:
    csv += f"{key},{x},0,1,0,H,71\n{key},{x},0,1,1,L,{d}\n"
screen = dict(thickness_csv=csv,edges_nm=[-40000,0,40000],q_range=[.19,.24])
for obs in job["observations"]:
    obs.update(reading_W=.0002,atol_W=.0002)
report = wedge_lot.solve(**job,rear_map=screen)
assert report["provenance"]["rear_map_sha256"]
assert set(report["sites"])=={"A","B"}
for name,center,adjacent in [("A",90,[65,100]),("B",92,[115,75])]:
    for medium in report["sites"][name]["media_by_beam"]:
        values = medium["rear_screen"]["thickness_nm"]
        np.testing.assert_allclose(np.ravel(values),center+.4*cos(radians(.08))*(np.array(adjacent)-center))
print(report["fit"],report["holdout"],report["system"])
assert report["fit"]==[[0,1]] and report["holdout"]["status"]=="pass"
assert report["system"]["status"]=="fail"
with np.testing.assert_raises(ValueError):
    wedge_lot.solve(**job,rear_map=dict(screen,edges_nm=[-120000,0,40000]))

# Separate support at each face, front measured in bench coordinates.
front = dict(screen,thickness_csv=csv.replace("H,71","H,85"),edges_nm=[-30000,0,30000])
both = wedge_lot.solve(**job,rear_map=screen,front_map=front)
assert both["provenance"]["rear_map_sha256"] != both["provenance"]["front_map_sha256"]
for name,center in [("A",74),("B",77)]:
    for medium in both["sites"][name]["media_by_beam"]:
        np.testing.assert_allclose(medium["front_screen"]["thickness_nm"],center+.3*(85-center))
        assert medium["rear_screen"]==report["sites"][name]["media_by_beam"][0]["rear_screen"]
print(both["fit"],both["holdout"],both["system"])
assert both["fit"]==[[0,1]] and both["holdout"]["status"]=="pass"
assert both["system"]["fail_on_fit"]==[[0,1]]

# Added directions enter the same fit and system checks as the base map.
settings.update(q_padding=dict(front=48,rear=24))
front.update(q_range=[.20,.22])
screen.update(q_range=[.20,.22])
expanded = wedge_lot.solve(**job,rear_map=screen,front_map=front)
print(expanded["fit"],expanded["holdout"],expanded["system"])
for site in expanded["sites"].values():
    for c in site["channels"].values():
        assert c["front_window_change_cap_W"]>0 and c["rear_window_change_cap_W"]>0
assert expanded["holdout"]["status"]==expanded["system"]["status"]=="unresolved"
