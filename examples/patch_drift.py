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


def aliases():
    from os_photonics.patch_drift import _condition
    groups = {k: dict(wavelength_nm=10**9, zero_turns=[0, 1],
                      prior_m=[0, 0] if k == "middle" else [-1, 1]) for k in ("a", "middle", "b")}
    raw = {k: dict(combined_turns=[[.5, .5]] if k == "middle" else [[.125, .125], [.875, .875]],
                   status="bounded", regions_m=[v["prior_m"]]) for k, v in groups.items()}
    options = dict(clock="control", times_s=dict(a=0, middle=1, b=2), max_rate_turns_s=.0625,
                   shared_zero=True, differences=[dict(first="a", second="b", tolerance_m=.25)])
    result = _condition(groups, raw, **options, max_pairs=4)["differences"][0]
    assert result["second_minus_first_m"] == [[-.875, -.625], [-.125, .125], [.625, .875]]
    assert result["tolerance"] == "unresolved"
    assert _condition(groups, raw, **options, max_pairs=3)["differences"][0]["status"] == "unresolved"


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
        if drift is not None:
            drift["differences"] = [dict(first=i, second=j, tolerance_m=1e-12)
                                    for i, j in (("control", "perturbed"), ("perturbed", "control"))]
        result = solve(**case, drift=drift)
        if drift is not None:
            direct, reverse = result["drift"]["differences"]
            assert reverse["second_minus_first_m"] == [[-b, -a] for a, b in direct["second_minus_first_m"][::-1]]
            groups = result["drift"]["groups"]
            a, b = groups["control"]["regions_m"][0]
            c, d = groups["perturbed"]["regions_m"][0]
            lo, hi = direct["second_minus_first_m"][0]
            assert c-b < 0 < lo < 1e-12 < 2e-12 < hi < d-a
            assert direct["tolerance"] == "unresolved"
            print("change", rate, direct, "separate", [c-b, d-a])
        checks = result["comparisons"]
        assert all(row["tolerance"] == "unresolved" for row in checks.values())
        assert checks["control"]["status"] == "overlap"
        assert checks["perturbed"]["status"] == ("separated" if rate == 1e-7 else "overlap")
        for key, offset in (("control", 0), ("perturbed", 2e-12)):
            assert any(a <= offset <= b for a, b in checks[key]["probe_minus_prediction_m"])
        print(rate, checks, flush=True)


if __name__ == "__main__":
    control()
    aliases()
    with session() as run:
        study(run)
