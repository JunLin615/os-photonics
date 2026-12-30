"""Preregistered off-axis receiver test on the two survivors of #989."""
from itertools import combinations
from radial_reference import reference, request
from os_photonics import solve
from os_photonics.complex_gain import compare


def challenge():
    angles = (90, 45, 135)
    grid = [(142.08, .001), (142.10, 0)]
    controls = [reference(532, r, d, angles_deg=angles)["amplitude"] for r,d in grid]
    rows = solve([dict(request(532, r, d), angles_deg=list(angles)) for r,d in grid])
    for case, ref, row in zip(grid, controls, rows):
        readings = []
        errors = []
        for i, item in enumerate(row["result"]["standing"]["angular"]):
            assert item["angle_deg"] == angles[i]
            for j,key in enumerate(("S1", "S2")):
                predicted = item[key]
                errors.append(abs(complex(*predicted)-ref[i,j]))
                target = controls[0][i,j]
                readings.append(dict(split="holdout" if i else "fit", predicted=predicted,
                                     observed=[float(target.real),float(target.imag)], error=.0001))
        if not max(errors) <= 1e-7:
            raise ArithmeticError(errors)
        report = compare(source="synthetic shared gain", gain_center=[1,0],
                         gain_error=.001, readings=readings)
        # If two disks cannot meet, eliminating g by cross multiplication
        # gives a simple independent certificate in amplitude units.
        lower = []
        for i,j in combinations(range(len(readings)), 2):
            a,b = (complex(*readings[n]["predicted"]) for n in (i,j))
            u,v = (complex(*readings[n]["observed"]) for n in (i,j))
            lower.append((abs(a*v-b*u)/(abs(a)+abs(b)), i,j))
        print("pairwise error floor, indices", max(lower))
        print(case, "max error", max(errors), "training gain", report["fit_gain"],
              "45 S1/S2, 135 S1/S2", [x["gain"] is not None for x in report["holdout"]],
              report["status"])


if __name__ == "__main__":
    challenge()
