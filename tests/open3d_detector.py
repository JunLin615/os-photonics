"""Finite absorbing receiver and no-feedback controls."""
import math
from os_photonics import open3d, solve
from os_photonics.utilities import guide


def close(a, b):
    assert math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-21), (a, b)


obj = guide("open3d")["example"]
receiver = dict(cells=[dict(ijk=[i,0,z], n=[1.5,.15]) for z in (2,3) for i in (0,1)],
                normal=[0,0,1], irradiance_W_m2=1e6)
out = open3d.detect(**obj, receiver=receiver)
d = out["fine"]["detection"]
plane = d["blank_plane"]
factor = receiver["irradiance_W_m2"]*1e-18
print(out["status"], d)
close(plane["incident_W"], out["area_reference_W"]*math.cos(out["phase_step_rad"][2]/2))
close(plane["total_W"], plane["incident_W"]+plane["scattered_W"]+plane["interference_W"])
close(sum(d["cell_received_W"]), d["received_W"])
close(d["received_W"]+d["object_coupled_W"], out["fine"]["absorption_nm2"]*factor)
close(d["receiver_alone_W"], open3d.solve(**dict(obj, cells=receiver["cells"]))["fine"]["absorption_nm2"]*factor)
empty = open3d.solve(**obj, probes=out["pixel_ijk"])["fine"]
close(d["object_alone_W"], empty["absorption_nm2"]*factor)
close(plane["total_W"], sum(v[2] for v in empty["receiver"]["total"]["flux"])*factor*40**2)
assert abs(d["feedback_W"]) > 1e-13 and abs(d["object_change_W"]) > 1e-13

# An independent continuum volume-integral discretization of the same geometry.
combined = obj["cells"]+receiver["cells"]
ref = solve(dict(task="cubewave", wavelength_nm=532, pitch_nm=40, cells=combined))["result"]
watts = sum(m["absorption_nm2"] for m in ref["moments"][2:])*factor
print("coupled W", d["received_W"], "cubewave W", watts)
assert watts > 0
def refine(cells):
    return [dict(ijk=[2*x+dx,2*y+dy,2*z+dz], n=cell["n"]) for cell in cells
            for x,y,z in [cell["ijk"]] for dx in (0,1) for dy in (0,1) for dz in (0,1)]
fine = open3d.detect(**dict(obj, pitch_nm=20, cells=refine(obj["cells"]), nodes=32),
                     receiver=dict(receiver, cells=refine(receiver["cells"])))
fine_watts = fine["fine"]["detection"]["received_W"]
fine_ref = solve(dict(task="cubewave", wavelength_nm=532, pitch_nm=20, cells=refine(combined)))["result"]
ref_watts = sum(m["absorption_nm2"] for m in fine_ref["moments"][16:])*factor
print("fine W", fine_watts, ref_watts, fine["status"], fine_ref["status"])
assert abs(fine_watts-ref_watts) < abs(watts-d["received_W"])

# Matched receiver, weak-loss limit and touching cells sharing four edges.
matched = dict(receiver, cells=[dict(c, n=1) for c in receiver["cells"]])
dark = open3d.detect(**obj, receiver=matched)["fine"]["detection"]
close(dark["object_change_W"], 0)
close(dark["received_W"], 0)
weak = dict(receiver, cells=[dict(ijk=[0,0,1], n=[1,1e-7])])
vacuum = dict(obj, cells=[dict(ijk=[0,0,0], n=1)])
a = open3d.detect(**vacuum, receiver=weak)["fine"]["detection"]
assert math.isclose(a["received_W"], factor*2*math.pi/532*40**3*2e-7, rel_tol=1e-6)
close(a["received_W"], a["one_way_W"])
b = open3d.detect(**obj, receiver=weak)["fine"]["detection"]
close(b["object_alone_W"], d["object_alone_W"])
for bad in (dict(cells=obj["cells"]), dict(normal=[1,1,1]), dict(irradiance_W_m2=0)):
    try:
        open3d.detect(**obj, receiver=dict(receiver, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
