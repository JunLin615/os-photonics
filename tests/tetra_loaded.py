"""One-cell capacitor divider with a collecting contact and external RC."""
from math import isclose
import json
import subprocess
import sys
from scipy.constants import epsilon_0
from os_photonics import tetra_bias

mesh = dict(vertices_nm=[[0,0,0],[1000,0,0],[0,1000,0],[0,0,1000]],
            tetrahedra=[[0,1,2,3]],regions=["a"],
            boundaries=dict(left=[[0,1,3]],right=[[0,2,3]],wall=[[1,2,3],[0,1,2]]))
left = dict(voltage_V=0,speed_m_s=0,reservoir_C_m3=0)
right = dict(left,speed_m_s=100)
dt = 1e-9
args = dict(mesh=mesh,dt_s=dt,previous_C=[0],fixed_C=[0],epsilon_r=[2],
            mobility_m2_Vs=[.001],diffusivity_m2_s=[0],recombination_s=None,
            electrodes=dict(left=left,right=right),tolerance_V=1e-11)
cap = 2*epsilon_0*.5e-12/.25e-6
f = dt*100*.5e-12/(1e-18/6)
def close(x,y):
    assert isclose(x,y,rel_tol=1e-11,abs_tol=1e-31),(x,y)

for sign in (-1,1):
    for amps in (0.,1e-9):
        q = dt*amps/(1+f)
        out = tetra_bias.step(**args,sign=sign,generated_A=[amps])
        # Both contacts shorted to ground. The right lead also removes
        # collected charge. The other half of the induced charge goes left.
        close(out["terminals"]["right"]["supply_C"],-sign*(f+.5)*q)
        close(out["terminals"]["left"]["supply_C"],-sign*.5*q)
        close(out["source_J"],0)
        for g,c in [(0,0),(0,1e-16),(2e-7,1e-16)]:
            right["load"] = dict(source_V=.4,conductance_S=g,capacitance_F=c)
            out = tetra_bias.step(**args,sign=sign,generated_A=[amps])
            v = (.4*g*dt+sign*(f+.5)*q)/(c+cap/2+dt*g)
            t = out["terminals"]["right"]
            close(t["voltage_V"],v)
            close(t["displacement_C"],cap*v/2-sign*q/2)
            close(out["potential_V"][0],v/2+sign*q/(2*cap))
            close(t["supply_C"],dt*g*(.4-v)-c*v)
            close(out["field_change_J"],cap*v*v/4+q*q/(4*cap))
            close(out["source_J"],.4*dt*g*(.4-v))
            close(out["field_work_J"],sign*f*q*(sign*q/(4*cap)-v/4))
            close(out["resistor_J"],dt*g*(.4-v)**2)
            close(out["capacitor_change_J"],.5*c*v*v)
            close(out["combined_balance_J"],0)
            close(t["kcl_error_C"],0)
            print(sign,amps,g,c,v,t["supply_C"])
        del right["load"]

left["load"] = right["load"] = dict(source_V=0,conductance_S=0,capacitance_F=0)
try:
    tetra_bias.step(**args,sign=1,generated_A=[0])
except ValueError as exc:
    assert "floating" in str(exc)
else:
    raise AssertionError("unreferenced circuit")
left["load"] = dict(left["load"],capacitance_F=1e-16)
out = tetra_bias.step(**args,sign=1,generated_A=[1e-9])
close(out["electrode_V"]["left"],1e-18/1e-16)
close(out["combined_balance_J"],0)

cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = subprocess.check_output(cli+["--example","loaded_bias"])
result = json.loads(subprocess.check_output(cli,input=job))["results"]
first,second = result["history"]
case = tetra_bias.loaded_example()
case["device"]["electrodes"]["b"]["voltage_V"] = first["electrode_V"]["b"]
restart = tetra_bias.expose(device=case["device"],previous_C=first["transport"]["carrier_C"],
                            frames=case["frames"][1:])
assert restart["history"]==[second]
for frame in (first,second):
    close(frame["combined_balance_J"],0)
    close(frame["terminals"]["b"]["kcl_error_C"],0)
    print(frame["electrode_V"],frame["combined_balance_J"])

# Independent continuous dark charging. The two half-cell capacitances
# appear in series and add in parallel to the external grounded capacitor.
from math import exp
del left["load"]
g,c = 2e-7,1e-16
right.update(load=dict(source_V=.4,conductance_S=g,capacitance_F=c))
exact = .4*(1-exp(-g*dt/(c+cap/2)))
errors = []
for steps in (1,2,4,8):
    right.update(voltage_V=0.)
    for _ in range(steps):
        out = tetra_bias.step(**dict(args,dt_s=dt/steps),sign=1,generated_A=[0],relaxation=1)
        right.update(voltage_V=out["electrode_V"]["right"])
    errors.append(abs(right["voltage_V"]-exact))
    print(steps,exact,right["voltage_V"],errors[-1])
assert all(a>b for a,b in zip(errors,errors[1:]))
