"""Independent mirrored illumination challenge with a common slit zero."""
import numpy as np
from radial_reference import reference, request
from os_photonics import solve
from os_photonics.slit_gain import search, mirrored_floor


def independent(case, angles, z, offset=0):
    nodes, weights = np.polynomial.legendre.leggauss(16)
    points = np.array(angles)[:,None]+.5*nodes+offset
    result = reference(532,*case,counter=z,angles_deg=points.ravel())
    return np.einsum("ijk,j->ik",result["amplitude"].reshape(-1,16,2),weights/2)


def challenge():
    grid = [(142.08,.001),(142.10,0)]
    exposures = [(1j,[90,45,135]),(-1j,[45,135])]
    truth = [independent(grid[0],angles,z) for z,angles in exposures]
    jobs = [dict(request(532,*case),angles_deg=angles,slit_half_deg=.5,
                 counter=dict(amplitude=[0,z.imag])) for case in grid for z,angles in exposures]
    results = iter(solve(jobs))
    for case in grid:
        channels = []
        slits = []
        for (z, angles), observed in zip(exposures,truth):
            slit = next(results)["result"]["standing"]["slit"]
            slits.append(slit)
            predicted = independent(case,angles,z)
            for i,row in enumerate(slit["angular"]):
                for j,key in enumerate(("S1","S2")):
                    if not abs(complex(*row[key])-predicted[i,j]) <= 1e-7:
                        raise ArithmeticError("off-axis field mismatch")
                    value = observed[i,j]
                    channels.append(dict(slit=slit,angle_deg=angles[i],channel=key,
                                         observed=[float(value.real),float(value.imag)],error=.0001))
        settings = dict(slit=slits[0],gain_center=[1,0],gain_error=.001,offset_deg=[-.1,.1])
        fit = search(**settings,channels=channels[:6])
        joint = search(**settings,channels=channels)
        print(case,"training",fit,"joint",joint)
        pairs = [dict(angle_deg=angle,direct=channels[i]["observed"],mirror=channels[j]["observed"])
                 for angle,i,j in ((45,2,8),(135,4,6))]
        for drift in (0,.0001,.001):
            print("drift",drift,"S1 pair lower bound",mirrored_floor(
                slit=slits[0],channel="S1",pairs=pairs,offset_limit_deg=.1,
                gain_cap=1.001,drift_deg=drift))
        # A constructive drift control. Do not refit gain on held observations.
        if fit["status"] == "not_excluded":
            g = complex(*fit["gain"])
            errors = []
            for (z,angles),observed in zip(exposures,truth):
                shifted = independent(case,angles,z,z.imag*fit["offset_deg"])
                errors.append(np.max(abs(g*shifted-observed)))
            print("opposite offsets, independent maxima",*errors)


if __name__ == "__main__":
    challenge()
