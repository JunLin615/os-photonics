"""Discrete rectangular resonator, midpoint work, and heterogeneous pulse."""
from math import pi, sin, asin, sqrt, isclose
import numpy as np
from os_photonics import yee3d
from os_photonics.utilities import guide

case = guide("yee3d")["example"]
out = yee3d.solve(**case,save_fields=True)
print(out["work_J"],out["dissipated_J"],out["balance_J"])
assert out["stored_J"]>0 and out["dissipated_J"]>0
assert abs(out["balance_J"])<1e-13*out["work_J"]
assert out["cells"][0]["dissipated_J"]==out["dissipated_J"]
assert np.asarray(out["H_A_m"][0]).shape==(11,9,8)
trace = out["probes"][0]["E_V_m"]
assert trace[:5]==[0]*5 and max(map(abs,trace))>0
# Rotate all three components and axes. Check full impulse response.
def rotate(row):
    x,y,z = row["ijk"]
    return dict(row,ijk=[z,x,y],**(dict(axis="y") if "axis" in row else {}))
turn = dict(case,shape=[8,10,9])
for key in ("cells","drives","probes"):
    turn[key] = [rotate(r) for r in case[key]]
np.testing.assert_allclose(yee3d.solve(**turn)["probes"][0]["E_V_m"],trace,atol=1e-13)
# A separable Ez mode, constant along z. Its first-step impulse response
# has the exact staggered cosine response, approaching the continuum frequency.
errors = []
for n in (6,12):
    steps = 60
    probes = [dict(ijk=[n//2,n//2,0],axis="z")]
    drives = [dict(ijk=[x,y,z],axis="z",J_A_m2=[-sin(pi*x/n)*sin(pi*y/n)]+[0]*(steps-1))
              for x in range(1,n) for y in range(1,n) for z in range(2)]
    resonator = yee3d.solve(**dict(case,shape=[n,n,2],cells=[],steps=steps,probes=probes,drives=drives))
    omega = 2*asin(.5*sqrt(2)*sin(pi/(2*n)))
    e = np.array(resonator["probes"][0]["E_V_m"])
    np.testing.assert_allclose(e/e[0],np.cos(omega*(np.arange(steps)+.5))/np.cos(omega/2),rtol=0,atol=1e-12)
    errors.append(abs(omega/(.5*sqrt(2)*pi/n)-1))
    assert isclose(resonator["work_J"],resonator["stored_J"],rel_tol=1e-13)
print(errors)
assert errors[1]<errors[0]/3
