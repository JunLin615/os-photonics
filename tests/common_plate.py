"""Air-glass-air Airy extrema and an uninformative coarse enclosure."""
import numpy as np
from os_photonics.common_plate import channel, response, scan

args = dict(wavelength_nm=600, angle_deg=0, polarization="s", substrate_n=1.5, indices=[],
            thickness_nm=[[]], electron_weights=[1])
pump = channel(**args)
signal = channel(**dict(args, substrate_n=1.))
y, _ = response(pump,[0.,100.,200.])
low = (1-.04)**2/(1+.04)**2
np.testing.assert_allclose(y,[1,low,1], rtol=1e-14)
case = dict(target=pump, others=[signal], thickness_nm=[0.,200.], ceiling=.49)
box = scan(**case, panels=64)
assert box["minimum"][0] <= low/(1+low) <= box["minimum"][1]+1e-15
assert box["maximum"][0]-1e-15 <= .5 <= box["maximum"][1]
assert box["above"].any() and box["within"].any()
assert scan(**dict(case, thickness_nm=[0.,1e4]), panels=1)["status"] == "unresolved"
