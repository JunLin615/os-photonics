"""Independent polynomial primitives, shared gates and clipped rectangles."""
import json
import math
import subprocess
import sys
from os_photonics import supplier_area as area

cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = subprocess.check_output(cli+["--example","supplier_area"])
result = json.loads(subprocess.check_output(cli,input=job))["results"]
beam = result["beams"][0]
# x = wavelength - 500, density 1+x, transmission .2+.1x
def primitive(x):
    return .2*x+.15*x*x+x**3/30

known = primitive(2)+primitive(1)
def check(x,y):
    assert math.isclose(x,y,rel_tol=1e-11,abs_tol=1e-22),(x,y)

check(beam["incident_W"],8e-6)
check(beam["uncovered_receiver_W"],2.5e-6)
check(beam["surface_error_A"],.5e-6*.01*5.5)
check(beam["midpoint_difference_A"],.5e-6*3*.1/12)
check(beam["current_A"][0],.5e-6*(known-.055))
check(beam["current_A"][1],.5e-6*(known+.055+2.5))
assert result["contrast_C"]["null"]==[0,0]
print(beam["current_A"],result["charge_C"])

case = area.example()
case["gates"]["early"].update(reading_C=[1e-9]*2,gain="ref")
term = dict(wavelength_nm=500,angle_deg=0,quantity="T",polarization="s",output="s",weight=1.)
case.update(gains={"ref":[.9,1.2]},observations=[dict(terms=[term],gain="ref",reading=[.2,.2])])
for x in area.solve(**case)["charge_C"]["full"]:
    check(x,2e-9)
case["gates"]["full"].update(reading_C=[2.1e-9,3e-9])
assert area.solve(**case)["status"]=="incompatible"

case = area.example()
case["beams"][0].update(wavelength_nm=[500.25,501.75],angle_deg=[.5,1.25],
                        density_W_nm_deg=[1.25,1.25,2.75,2.75])
for p in case["patches"]:
    p.update(error_fraction=0)
out = area.solve(**case)["beams"][0]
check(out["current_A"][0],.5*(.75*(primitive(1)-primitive(.25))+.5*(primitive(1.75)-primitive(1))))
# All missing channels together cannot draw more than the incident power.
case["beams"][0].update(response_A_W=dict(R_s=1,T_p=1))
out = area.solve(**dict(case,patches=[]))["beams"][0]
check(out["current_A"][1],2.25)
check(out["uncovered_receiver_W"],2.25)
