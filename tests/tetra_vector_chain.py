"""Synthetic loaded FEM ports and two-window multiple reflection checks."""
import json
import subprocess
import sys
import numpy as np
from os_photonics import tetra_vector as tv


def cli(option, request=None):
    return json.loads(subprocess.check_output(
        [sys.executable,"-BI","-m","os_photonics.tetra_vector",option],
        input=json.dumps(request).encode()))


def pairs(a):
    return np.array(a)@[1,1j]


def check(r):
    assert max(r["reciprocity_error"],r["unitarity_error"],
               r["match_error"],abs(r["balance_W"])) < 1.e-10
    assert all(abs(t["balance_W"]) < 1.e-10 for t in r["segments"])
    assert abs(sum(t["radiated_W"] for t in r["segments"])
               +r.get("radiation",{}).get("radiated_W",0.)-r["radiated_W"]) < 1.e-10


q = cli("--wall-example")
wall,line = q["segments"]
raw = wall["sidewall"]
op = cli("--wall-operator",raw)
assert max(op["power_error"],op["reciprocity_error"],op["match_error"]) < 1.e-10
block = dict(operator=op)
loaded = cli("--wall-chain",q)
check(loaded)
print("loaded",loaded["S"],loaded["segments"][0]["radiated_W"],
      loaded["radiation"]["radiated_W"],loaded["balance_W"])
assert np.linalg.norm(pairs(loaded["segments"][0]["incoming"])[5:]) > .001
# Compare a uniform extension with direct flange reflection, including phase.
lead = line["section"]
phase = np.exp(1j*line["length_nm"]*tv.modes(**lead)["beta_rad_nm"][0])
uniform = tv.wall_chain(**dict(q,segments=[line]))
end = tv.radiate(section=lead,**q["radiation"],incident_sqrt_W=q["incident_sqrt_W"])
np.testing.assert_allclose(pairs(uniform["S"]),phase**2*pairs(end["S"]),rtol=0,atol=1.e-10)
check(uniform)
# Same retained ports, no load. The original solver drives propagating modes only.
drive = [[1,.1],[.5,-.2]]
old = tv.sidewall(**raw,incident_sqrt_W=drive)
new = tv.wall_chain(segments=[block],incident_sqrt_W=drive)
check(new)
np.testing.assert_allclose(pairs(new["S"]),pairs(old["S"]),rtol=0,atol=1.e-10)
assert abs(old["radiated_W"]-new["radiated_W"]) < 1.e-10
two = tv.wall_chain(segments=[block,line,block],incident_sqrt_W=drive)
check(two)

# Single retained TE10 pattern. Sum the geometric round trips between
# two windows with isolated exteriors, comparing reflected amplitude and
# each window's power against the original driven sidewall solver.
single = dict(raw,evanescent_count=0)
one = tv.sidewall(**single,incident_sqrt_W=[[1,0],[0,0]])
(a,b),(c,d) = pairs(one["S"])
block = dict(operator=tv.wall_operator(**single))
beta = tv.modes(**lead)["beta_rad_nm"][0]
powers = []
for length in (80.,430.):
    gap = dict(section=dict(lead,evanescent_count=0),length_nm=length)
    chain = tv.wall_chain(segments=[block,gap,block],incident_sqrt_W=[[1,0],[0,0]])
    check(chain)
    loop = a*np.exp(2j*length*beta)
    forward = c/(1-d*loop)
    reverse = loop*forward
    assert abs(pairs(chain["S"])[0,0]-(a+b*reverse)) < 1.e-10
    first = tv.sidewall(**single,incident_sqrt_W=[[1,0],[reverse.real,reverse.imag]])
    expected = [first["radiated_W"],0.,abs(forward)**2*one["radiated_W"]]
    np.testing.assert_allclose([s["radiated_W"] for s in chain["segments"]],
                               expected,rtol=0,atol=1.e-10)
    powers.append(chain["radiated_W"])
print("two windows",powers)
assert abs(powers[0]-powers[1]) > .001
for bad in [[],[dict(line,length_nm=-1)],[block,dict(line,section=dict(lead,frequency_Hz=210e12))]]:
    with np.testing.assert_raises(ValueError):
        tv.wall_chain(**dict(q,segments=bad))
