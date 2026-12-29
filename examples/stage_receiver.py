"""Map synthetic reversal calibration to a separately exported receiver."""
import json
import sys
from os_photonics import solve
from read_envelope import instrument


def calibrated_angles(result, encoder_deg, approach):
    if approach not in (-1, 1) or not result["boxes"]:
        raise ValueError("need a nonempty calibration and settled direction")
    # Retain the correlation within the box cover until after projection.
    ends = [encoder_deg + z - approach * gap / 2
            for box in result["boxes"] for z in box["bounds"]["angle_offset_deg"]
            for gap in box["bounds"]["backlash_deg"]]
    return [min(ends), max(ends)]


def calibrate():
    film = dict(task="film", wavelength_nm=532, polarization="s", substrate_n=1,
                layers=[dict(n=2, thickness_nm=180)])
    moves = [(55, 1), (-55, 1), (55, -1), (-55, -1), (40, -1)]
    fields = solve([dict(film, angle_deg=a+.30-.15*d) for a, d in moves])
    observations = [dict(id=str(i), source="synthetic recursion", kind="synthetic",
                         instrument="shared stage", specimen="air", quantity="R",
                         value=fields[i]["result"]["R"], abs_error=.0001,
                         split="fit" if i < 4 else "holdout",
                         samples=[dict(angle_deg=a, approach=d, polarization="s",
                                       wavelength_nm=532, weight=1)])
                    for i, (a, d) in enumerate(moves)]
    case = dict(task="feasible", source="synthetic", observations=observations,
                specimens=[dict(id="air", witness=True, substrate_n=1, source="synthetic")],
                max_boxes=16384, bounds=dict(n=[2, 2], thickness_nm=[178, 182],
                    witness_scale=[1, 1], angle_offset_deg=[-.5, .5], backlash_deg=[0, .6]),
                resolution=dict(n=.01, thickness_nm=.02, witness_scale=.01,
                                angle_offset_deg=.005, backlash_deg=.01))
    result = solve(case)["result"]
    assert result["predictions"][0]["overlap"]
    return result


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        model = json.load(stream)
    fit = calibrate()

    def read(**angle):
        return instrument(model, dict(signal_profile=model["signal_profile"],
                          scale_range=[1.0099, 1.01],
                          pump=[dict(power_W=.001, wavelength_nm=532, polarization="p", **angle)],
                          signal=[dict(power_W=1e-9, polarization="unknown", **angle)]))

    assert read(angle_deg=45.2)["signal"]["uncovered_W"] == 0
    for d in (1, -1):
        span = calibrated_angles(fit, 45.2, d)
        report = read(angle_range_deg=span)
        assert report["pump"]["uncovered_W"] == 0
        assert report["signal"]["uncovered_W"] == (0 if d == 1 else 1e-9)
        print(json.dumps(dict(encoder_deg=45.2, approach=d, incidence_deg=span, **report)))
    # Straddle an internal seam and a real hole, respectively.
    joined = read(angle_range_deg=calibrated_angles(fit, 44.85, 1))
    assert not joined["signal"]["uncovered_W"]
    for a in (45, 49.75):
        assert not read(angle_deg=a)["signal"]["uncovered_W"]
    assert read(angle_range_deg=[45, 49.75])["signal"]["fraction"] == [0, 1]
