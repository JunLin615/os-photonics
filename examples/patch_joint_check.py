"""Frozen monitor prediction vs two independent balanced probe reconstructions."""
from os_photonics import session
from os_photonics.patch_joint import solve
from patch_joint import request, reference
from patch_phase import experiment


def study(run):
    pump = request(run)
    target = reference(pump["forecast"])
    path = sum(target)/2
    probes = {}
    for name, shift in (("control", 0), ("perturbed", 2e-12)):
        probes[name] = experiment(path+shift, 8*10**11)
        del probes[name]["alpha"]
    case = dict(pump=pump, probes=probes, alpha=.05, tolerance_m=1e-12,
                readout="bench 633 nm right minus left reflected path from cold baseline",
                registered=True)
    assert solve(**dict(case, registered=False))["status"] == "unresolved"
    result = solve(**case)
    assert result["status"] == "compared" and result["monitor_alpha"] == .025
    assert result["each_probe_alpha"] == .0125
    outer = result["pump"]["prediction"]["outer"]
    assert outer[0] <= target[0] <= target[1] <= outer[1]
    assert result["comparisons"]["control"]["status"] == "overlap"
    assert result["comparisons"]["control"]["tolerance"] == "within"
    assert result["comparisons"]["perturbed"]["status"] == "separated"
    assert result["comparisons"]["perturbed"]["tolerance"] == "outside"
    assert result["comparisons"]["perturbed"]["absolute_m"][0] > 1e-12
    print("Target", target, "pump", result["pump"]["prediction"]["outer"])
    for name, row in result["comparisons"].items():
        print(name, result["probes"][name]["regions_m"], row)
    return case


if __name__ == "__main__":
    with session() as run:
        study(run)
