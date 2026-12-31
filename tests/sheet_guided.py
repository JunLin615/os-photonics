"""Compare a transparent symmetric slab with independent TE0 and TM0 residues."""
import numpy as np
from scipy.optimize import brentq
from os_photonics.sheet_edges import solve
from os_photonics.utilities import guide

job = dict(guide("sheet_edges")["example"],media_n=[1,1.5,1],contour_depth=.36,
           radial_nodes=64,evanescent_limit=2)
r = solve(**job)
# V < pi/2, only fundamental modes of the symmetric slab. For even TE or odd TM impressed
# surface currents E / (-J) = Z0 / (i*D), so each pole gives pi Z0 / D'.
J = sum(complex(*s["current_A_m"][0]) for s in r["sheets"])/np.sqrt(2)
phi = np.arange(400)*np.pi/200
x,y = np.cos(phi),np.sin(phi)
total = 0.
modes = {}
for tm in (True,False):
    if tm:
        J_even = J
        J = J - np.sqrt(2)*complex(*r["sheets"][1]["current_A_m"][0])
    else:
        J = J_even
    def D(p):
        a,h = np.sqrt(p*p-1),np.sqrt(2.25-p*p)
        return -1/a+2.25/h/np.tan(h*np.pi/4) if tm else a-h*np.tan(h*np.pi/4)
    p = brentq(D,1+1e-10,1.5-1e-10)
    derivative = D(p+1e-12j).imag/1e-12
    shape = np.sinc(.2*p*x)**2*np.sinc(.2*p*y)*(x if tm else y)
    modes["TM" if tm else "TE"] = .5e-18*abs(J*120**2/600)**2*np.mean(shape**2)*2*np.pi*p*np.pi*376.730313/derivative
total = sum(modes.values())
print(total,r["guided_W"],r["balance_W"])
np.testing.assert_allclose(r["guided_W"],total,rtol=1e-8)
q = solve(**dict(job,contour_depth=.45,iteration=dict(restart=2,cycles=3,rtol=1e-10)))
np.testing.assert_allclose(q["guided_W"],total,rtol=1e-8)
assert abs(q["balance_W"])<1e-10*q["extracted_W"]

# One pole per occupied band, plus two empty polarization windows.
s = solve(**dict(job,guided_splits=[1.18],contour_depth=.125,radial_nodes=192))
for i,ch in enumerate(s["guided_channels"]):
    pol = ch["polarization"]
    expected = modes[pol] if (i<2)==(pol=="TM") else 0.
    print(ch["interval"],pol,ch["power_W"],expected)
    np.testing.assert_allclose(ch["power_W"],expected,rtol=1e-8,atol=1e-28)
    assert np.isclose(sum(ch["azimuth_W"]),expected,rtol=1e-8,atol=1e-28)
    np.testing.assert_allclose(ch["azimuth_W"][:24],ch["azimuth_W"][24:],atol=1e-29)
