"""A local search can amplify the cost of omitting angular extremes."""
import json

from os_photonics import solve
from robust_dichroic import candidate


def detector_curves():
    return dict(power_W_nm=dict(source="synthetic band",
                                    rows=[[550, 1e-12], [570, 5e-12], [610, 1e-12], [900, 0]]),
                    quantum_efficiency=dict(source="synthetic detector",
                                            rows=[[550, 0.3], [600, 0.8], [810, 0.65], [900, 0.1]]))


def targets(angles, wavelengths):
    def samples(values):
        return [dict(wavelength_nm=w, angle_deg=a, polarization=p, weight=1)
                for a in angles for w in values for p in ("s", "p")]

    return [dict(id="pump", quantity="T", direction="min", weight=1, limit=0.15,
                 reduction="worst", samples=samples([532])),
            dict(id="signal", quantity="T", direction="max", weight=1, limit=0.70,
                 reduction="mean", samples=samples(wavelengths))]


def search(angles, test):
    case = dict(task="recipe", source="synthetic D500", stack=candidate(500)["stack"],
                groups=[list(range(i, 16, 2)) for i in (0, 1)],
                allowed_materials=["H", "L"], steps_ticks=[4, 2, 1], quantum_nm=0.25,
                max_evaluations=32, targets=targets(angles, range(550, 901, 50)),
                scenarios=[dict(id="thin", relative=-0.01), dict(id="thick", relative=0.01)],
                holdout_targets=targets(test, range(555, 900, 10)))
    result = solve(case)["result"]
    assert result["status"] == "coordinate_stationary" and result["training"]["meets_limits"]
    binding = result["holdout"]["binding"]
    assert binding["condition"] == "thin" and binding["target"] == "pump"
    worst = result["holdout"]["cases"][1]["metrics"][0]
    sample = case["holdout_targets"][0]["samples"][worst["worst_index"]]
    print(json.dumps(dict(angles=angles, change_nm=[0.25*t for t in result["ticks"]],
                          training_margin=result["training"]["binding"]["score"],
                          challenge_margin=binding["score"], leakage=worst["worst"], sample=sample)))
    return result, worst["worst"]


if __name__ == "__main__":
    narrow, failed = search([42, 45, 48], [40, 41, 43, 44, 46, 47, 49, 50])
    assert narrow["ticks"] == [-8, -2] and abs(failed-0.196524725) < 1e-7
    # The first challenge informed this redesign. Reserve new angles.
    wide, checked = search([40, 42, 45, 48, 50], [40.125, 41.625, 44.875, 46.125, 48.625, 49.875])
    assert wide["ticks"] == [-4, -1] and abs(checked-0.137845337) < 1e-7
    assert wide["holdout"]["meets_limits"]

    # Independently test the entire angle range at the pump wavelength.
    # These are three discrete deposition conditions, not a thickness interval.
    for scale in (0.99, 1.0, 1.01):
        stack = wide["stack"]
        scaled = dict(stack, layers=[dict(layer, thickness_nm=scale*layer["thickness_nm"])
                                     for layer in stack["layers"]])
        for pol in ("s", "p"):
            test = dict(task="anglebound", wavelength_nm=532, stack=scaled, polarization=pol,
                        range_deg=[40, 50], limit=0.15)
            bound = solve(test)["result"]
            assert bound["status"] == "bounded"
            print(json.dumps(dict(scale=scale, polarization=pol, peak_sample=bound["peak"],
                                  interval_count=len(bound["intervals"]),
                                  upper=max(i["max"] for i in bound["intervals"]))))

    # Joint continuous check of the common deposition scale and angle.
    for pol in ("s", "p"):
        joint = solve(dict(task="anglebound", wavelength_nm=532, stack=wide["stack"],
                           polarization=pol, range_deg=[40, 50], scale_range=[0.99, 1.01],
                           limit=0.15, max_depth=18))["result"]
        assert joint["status"] == "bounded"
        print(json.dumps(dict(polarization=pol, peak=joint["peak"],
                              rectangles=len(joint["intervals"]),
                              upper=max(i["max"] for i in joint["intervals"]))))

    signal = [r["result"] for r in solve([
        dict(task="bandbound", stack=wide["stack"], angle_deg=45, polarization=pol,
             range_nm=[550, 900], tolerance=0.02, max_intervals=512) for pol in ("s", "p")])]
    assert all(s["status"] == "bounded" for s in signal)
    assert signal[0]["mean_T"][1] < 0.70
    assert sum(s["mean_T"][0] for s in signal)/2 > 0.70
    print(json.dumps(dict(uniform_nm_signal=[s["mean_T"] for s in signal])))

    # The PSD is per polarization. Both use the same detector.
    receiver = detector_curves()
    detected_band = [r["result"] for r in solve([
        dict(task="bandbound", stack=wide["stack"], angle_deg=45, polarization=pol,
             range_nm=[550, 900], tolerance=0.02, receiver=receiver) for pol in ("s", "p")])]
    assert all(s["status"] == "bounded" for s in detected_band)
    counts = [sum(s["transmitted_e_s"][j] for s in detected_band) for j in (0, 1)]
    baseline = sum(s["unfiltered_e_s"] for s in detected_band)
    assert counts[1]/baseline < 0.70
    print(json.dumps(dict(synthetic_e_s=counts, baseline_e_s=baseline,
                          relative=[v/baseline for v in counts])))
