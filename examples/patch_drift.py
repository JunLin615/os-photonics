"""Cold calibration, shared phase clock and two synthetic probe groups."""
from os_photonics import session
from os_photonics.patch_joint import solve
from patch_joint import request, reference
from patch_phase import experiment


def control():
    # A late zero reference disambiguates the early science exposure.
    from os_photonics.patch_drift import _condition
    raw = dict(early=dict(combined_turns=[[.125, .125], [.875, .875]],
                          status="bounded", regions_m=[[-.125, .125]]),
               late=dict(combined_turns=[[.125, .125]], status="bounded", regions_m=[[0, 0]]))
    base = dict(wavelength_nm=10**9, zero_turns=[0, 1])
    groups = dict(early=dict(base, prior_m=[-.125, .125]), late=dict(base, prior_m=[0, 0]))
    options = dict(clock="control", times_s=dict(early=0, late=1), max_rate_turns_s=.0625,
                   shared_zero=True, max_pairs=10)
    report = _condition(groups, raw, **options)
    assert report["groups"]["early"]["regions_m"] == [[-.0625, .0625]]
    assert _condition(groups, raw, **dict(options, max_pairs=1))["status"] == "unresolved"
    assert _condition(groups, raw, **dict(options, shared_zero=False))["status"] == "unresolved"
    raw["late"]["combined_turns"] = [[.5, .5]]
    assert _condition(groups, raw, **options)["status"] == "incompatible"


def study(run):
    pump = request(run)
    path = sum(reference(pump["forecast"]))/2
    def probe(d):
        row = experiment(d, 8*10**11, 1e-5)
        del row["alpha"]
        return row
    cold = dict(probe(0), prior_m=[0, 0])
    case = dict(pump=pump, probes=dict(control=probe(path), perturbed=probe(path+2e-12)),
                references=dict(cold=cold), alpha=.05, tolerance_m=1e-12,
                readout="bench 633 nm right minus left reflected path from cold baseline",
                registered=True)
    for rate in (None, 1e-7, 1e-6):
        drift = None if rate is None else dict(clock="synthetic", times_s=dict(cold=0, control=1, perturbed=2),
                                               max_rate_turns_s=rate, shared_zero=True, max_pairs=64)
        result = solve(**case, drift=drift)
        checks = result["comparisons"]
        assert all(row["tolerance"] == "unresolved" for row in checks.values())
        assert checks["control"]["status"] == "overlap"
        assert checks["perturbed"]["status"] == ("separated" if rate == 1e-7 else "overlap")
        for key, offset in (("control", 0), ("perturbed", 2e-12)):
            assert any(a <= offset <= b for a, b in checks[key]["probe_minus_prediction_m"])
        print(rate, checks, flush=True)


if __name__ == "__main__":
    control()
    with session() as run:
        study(run)
