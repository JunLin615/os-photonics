"""Preregistered polar slit challenge. Synthetic only."""
import numpy as np
from radial_reference import reference, request
from os_photonics import solve
from os_photonics.slit_gain import search


def challenge():
    angles = np.array([90,45,135])
    half = .5
    nodes, weights = np.polynomial.legendre.leggauss(16)
    grid = [(142.08, .001), (142.10, 0)]
    problems = [dict(request(532,r,d), angles_deg=angles.tolist(), slit_half_deg=half)
                for r,d in grid]
    for case, item in zip(grid, solve(problems)):
        slit = item["result"]["standing"]["slit"]
        points = (angles[:, None]+half*nodes).ravel()
        ref = reference(532,*case,angles_deg=points)["amplitude"].reshape(3,16,2)
        mean = np.einsum("ijk,j->ik", ref, weights/2)
        if case == grid[0]:
            truth = mean
        channels = []
        errors = []
        for i,row in enumerate(slit["angular"]):
            for j,key in enumerate(("S1","S2")):
                errors.append(abs(complex(*row[key])-mean[i,j]))
                target = truth[i,j]
                channels.append(dict(angle_deg=row["angle_deg"],channel=key,
                                     observed=[float(target.real),float(target.imag)],error=.0001))
        if not max(errors) <= 1e-7:
            raise ArithmeticError(errors)
        print(case,"maximum amplitude difference",max(errors))
        for radius in (0,.01,.1):
            params = dict(slit=slit,gain_center=[1,0],gain_error=.001,offset_deg=[-radius,radius])
            for name,rows in (("training",channels[:2]),("joint",channels)):
                report = search(**params,channels=rows)
                print(radius,name,report)
                if report["status"] == "not_excluded" and name == "joint":
                    gain = complex(*report["gain"])
                    shifted = reference(532,*case,angles_deg=points+report["offset_deg"])
                    check = np.einsum("ijk,j->ik", shifted["amplitude"].reshape(3,16,2), weights/2)
                    residual = np.max(abs(gain*check-truth))
                    print("independent maximum residual", residual)
                    if residual > .0001 or abs(gain-1) > .001:
                        raise ArithmeticError("independent witness replay failed")


if __name__ == "__main__":
    challenge()
