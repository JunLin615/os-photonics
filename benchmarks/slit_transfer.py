"""Fixed common receiver and opposite-offset control. Synthetic only."""
from copy import deepcopy
from slit_replay import study
from radial_reference import reference, np
from os_photonics.slit_fit import fit
from os_photonics.slit_replay import replay
from os_photonics.utilities import guide


def challenge():
    fit_request = guide("slit_fit")["example"]
    witness = fit(**fit_request)["witness"]
    print("training",witness["gain"],witness["offset_deg"])
    waves = (532,488,405)
    rows = study(waves)["exposures"]
    for row in rows:
        row.pop("force_N",None)
        if row != rows[0]:
            row["split"] = "holdout"
    assert rows[:1] == witness["exposures"]
    nodes, weights = np.polynomial.legendre.leggauss(16)
    for reverse in (False,True):
        exposures = deepcopy(rows)
        if reverse:
            for row in exposures[1::2]:
                row["drift_deg"] = -2*witness["offset_deg"]
        result = replay(**dict(witness,exposures=exposures,drift_limit_deg=.003125 if reverse else 0))
        for i,wave in enumerate(waves):
            errors = []
            discrepancies = []
            for j in (2*i,2*i+1):
                row = exposures[j]
                points = np.array([s["angle_deg"] for s in row["samples"]])[:,None]
                points = points + .5*nodes + witness["offset_deg"] + row["drift_deg"]
                ref = reference(wave,142.10,0,counter=complex(*row["counter"]),angles_deg=points.ravel())
                average = np.einsum("ijk,j->ik",ref["amplitude"].reshape(-1,16,2),weights/2)
                predicted = complex(*witness["gain"])*average
                for sample,expected in zip(result["exposures"][j]["samples"],predicted):
                    for k,value in zip(("S1","S2"),expected):
                        discrepancies.append(abs(complex(*sample[k]["predicted"])-value))
                        errors.append(sample[k]["error"])
            if not max(discrepancies) <= 1e-7:
                raise ArithmeticError("unresolved prediction")
            print("reverse",reverse,wave,"passed",sum(e<=1e-4 for e in errors),
                  "max",max(errors),"solver difference",max(discrepancies))


if __name__ == "__main__":
    challenge()
