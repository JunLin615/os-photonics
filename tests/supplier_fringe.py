"""Synthetic linear retardance, missing surfaces and oblique fringe."""
from math import pi, sqrt, isclose, sin, cos
from os_photonics import supplier_fringe as f

case = f.example()
beam = case["beams"][0]
patch = case["patches"][-1]
law = patch["phase_law"]
def run(expected):
    r = f.solve(**case)["beams"][0]
    print(r["detected_W"],expected)
    for x,y in zip(r["detected_W"],expected):
        assert isclose(x,y,abs_tol=2e-13,rel_tol=1e-12)
    return r

run([.5+1/pi]*2)
law["rad_nm"] = 600*pi+pi/4
run([.5+.25/law["rad_nm"]]*2)
law.update(rad_nm=0)
a = sqrt(.5)
beam.update(analyzer=[[a,0],[-a,0]])
run([0,0])
del patch["phase_law"]
assert run([0,1])["missing_phase_W"]==1
beam.update(incident=[[0,0],[1,0]],analyzer=[[0,0],[1,0]])
run([1,1])
beam.update(wavelength_nm=[500,503])
assert run([1,1.5])["missing_power_W"]==.5

case = f.example()
case["patches"][-1]["phase_law"].update(rad_deg=-2.1)
case["beams"][0].update(density_W_nm_deg=[.2,.6,.8,.45])
for r in case["table"]["spectrum"]["rows"]:
    if r["polarization"]=="p":
        r["T_p"] = [(.4+.2*(r["wavelength_nm"]-500)+.1*r["angle_deg"])**2]*2
from scipy.integrate import dblquad
def reference(v,u):
    d = (1-u)*(.2+.4*v)+u*(.8-.35*v)
    p = .4+.4*u+.1*v
    theta = u*pi/2-2.1*v
    return .5*d*((1+p*sin(theta))**2+(p*cos(theta))**2)
run([dblquad(reference,0,1,0,1)[0]]*2)
case["table"]["phase"]["rows"].clear()
try:
    f.solve(**case)
except ValueError:
    pass
else:
    raise AssertionError("missing anchor")
