"""Independent direct Jones readout and shared instrument contradictions."""
import cmath
import json
import math
import random
import subprocess
import sys
from os_photonics import supplier_band as sb

cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = subprocess.check_output(cli+["--example","supplier_band"])
result = json.loads(subprocess.check_output(cli,input=job))["results"]
print(result["bands"])
assert all(math.isclose(a,b) for a,b in zip(result["bands"]["monitor"]["current_A"],[1.92e-5,2.976e-5]))
assert len(result["blocks"])==8 and result["status"]=="unresolved"
case = sb.example()
terms = case["observations"][0]["terms"]
case["gains"]["meter"] = [.5,2.]
case["observations"] = [dict(gain="meter",terms=[dict(t,weight=1)],reading=[v,v])
                        for t,v in zip(terms,[.36,.2])]
for row in case["table"]["spectrum"]["rows"]:
    row["R_s"] = [.3,.4]
for o in case["observations"]:
    assert sb.solve(**dict(case,observations=[o]))["blocks"]
assert sb.solve(**case)["status"]=="incompatible"
# Independently synthesized passive matrices with known direct coherent responses.
rng = random.Random(69)
for trial in range(20):
    case = sb.example()
    table = case["table"]
    rows,phases = [],[]
    charge = current = 0.
    measured = 0.
    for ray,term in zip(case["rays"],case["observations"][0]["terms"]):
        def wave():
            return cmath.rect(rng.uniform(.05,.33),rng.uniform(-math.pi,math.pi))
        matrix = [[wave(),wave()] for _ in range(4)]
        measured += .5*abs(matrix[0][0])**2
        a,b = wave(),wave()
        ray.update(incident_sqrt_W=dict(s=[a.real,a.imag],p=[b.real,b.imag]),T_A_W=.6)
        watts = [abs(x*a+y*b)**2 for x,y in matrix]
        amps = .4*sum(watts[:2])+.6*sum(watts[2:])
        current += amps
        charge += amps*ray["duration_s"]
        for j,p in enumerate("sp"):
            row = dict(wavelength_nm=ray["wavelength_nm"],angle_deg=ray["angle_deg"],polarization=p)
            for key,pair in zip(("R_s","R_p","T_s","T_p"),matrix):
                z = pair[j]
                phases.append(dict(row,quantity=key[0],output=key[2],phase_rad=cmath.phase(z),
                                   error_rad=0,extra_opl_nm=0))
                row[key] = [abs(z)**2]*2
            rows.append(row)
    table["spectrum"]["rows"] = rows
    table["phase"]["rows"] = phases
    case["observations"][0]["reading"] = [measured-.0001,measured+.0001]
    case.update(gains={"meter":[1,1]})
    result = sb.solve(**case)
    assert result["status"]=="compatible"
    for name,v in [("current_A",current),("charge_C",charge)]:
        assert all(math.isclose(x,v,rel_tol=1e-12) for x in result["bands"]["monitor"][name])
    case.update(meters=[dict(band="monitor",gain="meter",reading_A=[0,current*.9])])
    assert sb.solve(**case)["status"]=="incompatible"
    case.update(meters=[],gains=dict(meter=[.8,1.2]))
    table["phase"]["rows"] = []
    for row in rows:
        for key in ("R_s","T_s"):
            x = row[key][0]
            row[key] = [x*.9,x*1.1]
    result = sb.solve(**case)
    assert any(b["gains"]["meter"][0]<=1<=b["gains"]["meter"][1] and
               b["bands"]["monitor"]["current_A"][0]<=current<=b["bands"]["monitor"]["current_A"][1]
               for b in result["blocks"])
