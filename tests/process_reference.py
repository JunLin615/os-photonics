"""Synthetic TE conductance sheet between unlike media with two phase planes."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from os_photonics import process_table as pt

base = pt.pack(dict(id="bench",source="synthetic",stacks=[],rows=[]),
               [dict(ranges=[[]])],True,"feasible","analytic sheet","synthetic")
n = np.array([1.,1.5])
h = .5
q = np.sqrt(n**2-h**2)
angles = np.degrees(np.arcsin(h/n)).tolist()
dist = [47,183]
g = .5
den = q.sum()+g
channels = []
for i,side in enumerate("FB"):
    for label,gain in zip("RT",(2*q[i]/den-1,2*np.sqrt(q.prod())/den)):
        sample = dict(wavelength_nm=600,angle_deg=angles[i],
                      reference=dict(n=float(n[i]),tangent_n=h,distance_nm=dist[i]),
                      matrix=[[[float(gain),0],[0,0]],[[0,0],[0,0]]])
        channels.append(dict(id=label+side,quantity=label,side=side,device="sheet",
                             planes="faces",kind="synthetic",source="TE sheet and p sink",
                             samples=[sample]))
table = pt.attach(table=base,converters=channels[::-1])

def row(label,mu,i=0):
    ray = dict(wavelength_nm=600,angle_deg=angles[i],polarization="jones")
    path = dict(power_W=.001,steps=[dict(channel=("R" if label=="A" else label)+"FB"[i],ray=ray)],
                jones=[[.8,0],[0,0]],counter_jones=[[0,.6],[0,0]],
                coherence=[mu.real,mu.imag],absorb=label=="A")
    return dict(id=label,limits_W=[0,.001],paths=[path])

for i in range(2):
    for mu in (0,1,-1j,.3+.4j):
        rows = [row(label,mu,i) for label in "RTA"]
        reply = json.loads(subprocess.check_output([sys.executable,"-IS",pt.__file__],text=True,
                            input=json.dumps(dict(table=table,rows=rows))))
        assert reply["acceptance"]=="pass"
        # Field continuity and surface current, independently using a covariance
        # matrix at the sheet. Dissipation is G <|E_t|^2>, not an energy remainder.
        y = q[[i,1-i]]
        a,b = np.array([.8,.6j])*np.exp(2j*np.pi*q*dist/600)[[i,1-i]]
        cov = np.array([[abs(a)**2,a*(mu*b).conjugate()],[mu*b*a.conjugate(),abs(b)**2]])
        field = 2*np.sqrt(y)/den
        outputs = np.outer(np.sqrt(y),field)-np.eye(2)
        expected = np.r_[np.diag(outputs@cov@outputs.T),g*(field@cov@field)].real
        print(i,mu,expected)
        for channel,watts in zip(reply["channels"],.001*expected):
            np.testing.assert_allclose(channel["predicted_W"],watts,atol=2e-18,rtol=0)

# A second sheet absorbs only the fraction reaching it. Check S and T
# by the explicit first reflection and one-sided Joule heat.
second = row("A",.3+.4j,1)
second["paths"][0]["steps"] *= 2
meter = dict(id="heat",limits_A=[0,.001],
             paths=[dict(second["paths"][0],port="+",responsivity_A_W=.7)])
result = pt.read(table=table,rows=[meter],calibration_budget=True)["channels"][0]
np.testing.assert_allclose(result["predicted_A"],.0007*expected[0]*4*g*q[1]/den**2)
second["paths"][0]["steps"][0]["ray"]["angle_deg"] = 11
gap = pt.read(table=table,rows=[second])["channels"][0]
assert gap["unmatched_indices"]==[0] and gap["uncovered_W"]==.001
for key,value in (("distance_nm",-1),("n",.4),("tangent_n",.6)):
    invalid = deepcopy(channels)
    for channel in invalid[:2]:
        channel["samples"][0]["reference"][key] = value
    try:
        pt.attach(table=base,converters=invalid)
    except ValueError:
        continue
    raise AssertionError(key)
try:
    pt.read(table=table,rows=[row("A",.8+.8j)])
except ValueError:
    pass
else:
    raise AssertionError("unphysical covariance")

# Insert instrument error on each block of a uniformly attenuated device.
lossy = deepcopy(channels)
for channel in lossy:
    sample = channel["samples"][0]
    sample["matrix"][0][0][0] *= .9
    sample["error_norm"] = .02
interval = pt.read(table=pt.attach(table=base,converters=lossy),rows=[rows[2]],
                   calibration_budget=True)["channels"][0]
lo,hi = interval["predicted_W"]
np.testing.assert_allclose(interval["calibration_budget"]["nominal_jones"]["predicted_W"],
                           .001*(1-.81*sum(expected[:2])))
rng = np.random.default_rng(33)
for _ in range(50):
    varied = .9*outputs+.02*np.exp(2j*np.pi*rng.random((2,2)))
    heat = .001*(1-np.trace(varied@cov@varied.conj().T).real)
    assert lo<=heat<=hi
print(lo,hi)
