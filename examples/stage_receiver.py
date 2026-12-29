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


def operating_ticks(result, read, half_angle_deg, approaches=(1, -1)):
    """Encoder ticks of 0.01° in [44, 45.2] satisfying both channel limits."""
    if not 0 <= half_angle_deg < 1 or not approaches:
        raise ValueError("supply a narrow support and at least one direction")
    offsets = [calibrated_angles(result, 0, d) for d in approaches]
    accepted = []
    for tick in range(4400, 4521):
        reports = [read(angle_range_deg=[tick/100+l-half_angle_deg,
                                         tick/100+h+half_angle_deg]) for l, h in offsets]
        floor = min(r["signal"]["fraction"][0] for r in reports)
        ceiling = max(r["pump"]["fraction"][1] for r in reports)
        if floor >= .70 and ceiling <= .15:
            accepted.append(dict(tick=tick, signal_floor=floor, pump_ceiling=ceiling))
    return accepted


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        model = json.load(stream)
    fit = calibrate()

    def read(unknown=False, **angle):
        return instrument(model, dict(signal_profile=model["signal_profile"],
                          scale_range=[1.0099, 1.01],
                          pump=[dict(power_W=.001, wavelength_nm=532, polarization="p", **angle)],
                          signal=([dict(power_W=1e-9, polarization="unknown", **angle)]
                                  if unknown else [dict(power_W=5e-10, polarization=p, **angle)
                                                   for p in ("p", "s")])))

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

    # Evaluate the two settled directions separately. The light may have
    # any angular distribution inside the stated support.
    ticks = operating_ticks(fit, read, .05)
    unknown = read(unknown=True, angle_deg=45.2)["signal"]["fraction"]
    assert unknown[0] < .70 < read(angle_deg=45.2)["signal"]["fraction"][0]
    assert [r["tick"] for r in ticks] == list(range(4443, 4498))
    wider = operating_ticks(fit, read, .08)
    assert [r["tick"] for r in wider] == list(range(4446, 4495))
    assert not operating_ticks(fit, read, .33)
    controlled = operating_ticks(fit, read, .33, (1,))
    assert [r["tick"] for r in controlled] == list(range(4471, 4500))
    print(json.dumps(dict(tick_deg=.01, unknown_at_45_2=unknown,
                          either_direction_005=[ticks[0], ticks[-1]],
                          either_direction_008=[wider[0], wider[-1]],
                          increasing_only_033=[controlled[0], controlled[-1]])))

    def mixture(low, high):
        return instrument(model, dict(signal_profile=model["signal_profile"],
            scale_range=[1.0099, 1.01],
            pump=[dict(power_W=.001, wavelength_nm=532, polarization="p", angle_deg=45.2)],
            signal=[dict(power_W=1e-9, p_fraction=[low, high], angle_deg=45.2)]
        ))["signal"]["fraction"]

    assert mixture(0, 1) == unknown
    balanced = read(angle_deg=45.2)["signal"]["fraction"]
    assert max(abs(a-b) for a, b in zip(mixture(.5, .5), balanced)) < 1e-14
    # Independent worst mixture of the balanced and unknown responses.
    for half_width in (.08, .09):
        interval = mixture(.5-half_width, .5+half_width)
        expected = [(1-2*half_width)*a+2*half_width*b for a, b in zip(balanced, unknown)]
        assert max(abs(a-b) for a, b in zip(interval, expected)) < 1e-14
        assert (interval[0] >= .70) == (half_width == .08)
        print(json.dumps(dict(split_half_width=half_width, detected_fraction=interval)))

    # Independent table arithmetic. Two lower bounds have opposite
    # slopes in the same normalized layer perturbation.
    cells = [dict(polarization=p, angles=[44, 46], T=[.6, .9],
                  layer_coefficients=[v]+[0.]*37) for p, v in (("s", .07), ("p", -.05))]
    table = dict(model, signal=cells)
    pair = dict(signal_profile=model["signal_profile"], scale_range=[1.0099, 1.01],
                pump=[dict(power_W=.001, wavelength_nm=532, polarization="p", angle_deg=45)],
                signal=[dict(power_W=5e-10, polarization=p, angle_deg=45) for p in ("s", "p")])
    assert abs(instrument(table, pair)["signal"]["fraction"][0]-.6) < 1e-12
    pair["common_signal_footprint"] = True
    signal = instrument(table, pair)["signal"]
    assert abs(signal["fraction"][0]-.65) < 2e-11
    assert abs(signal["channel_gain"]-.05) < 2e-11
    pair["signal"][0]["angle_deg"] = 43
    signal = instrument(table, pair)["signal"]
    assert signal["channel_gain"] == 0 and signal["uncovered_W"] == 5e-10
