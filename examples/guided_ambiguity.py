"""All-frequency ambiguity with independent direct volume response checks."""
import numpy as np
from os_photonics.guided_ambiguity import pair_bound
from os_photonics.guided_cap import cap_response
from guided_feedback import case


def study():
    thermal = case(8, .2)["thermal"]
    assert .004*1.25 <= .005
    for start, width in ((29, 21), (0, 32)):
        p = np.zeros(100)
        p[start:start+width] = .25
        p[start+width:start+2*width] = -.25
        result = pair_bound(thermal=thermal, peak_W=.004, edges=np.linspace(0., 1., 101),
                            first=1+p, second=1-p, density_cap=1.25, error_K=.001)
        print(start, width, {k: v for k, v in result.items() if k != "dc_edges_K"})
        largest = 0.
        for f in np.r_[0., np.geomspace(1., 1e9, 37)]:
            w = 2*float(np.pi*f)
            temperatures = []
            for density in (1+p, 1-p):
                r = cap_response(**thermal["cap"], support_argument=1e-4*np.sqrt(1j*w*1e4),
                                 support_resistance=1e-6, lateral_per_m2=0., omega=w, slices=8,
                                 source_fractions=(density/100).tolist())
                temperatures.append(.004/1e-8*np.array(list(r["slices_m2K_W"])))
            largest = max(largest, abs(temperatures[0]-temperatures[1]).max())
        print("sampled maximum K", largest)
        assert largest <= result["difference_bound_K"]


if __name__ == "__main__":
    study()
