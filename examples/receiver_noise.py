"""Synthetic detector budget. Use after multiangle.py --export envelope.json."""
import json
from math import isclose, sqrt
import sys
from read_envelope import instrument, exposure


def request():
    return dict(signal_profile="synthetic-counts-550-900", scale_range=[1.0099, 1.01],
                pump=[dict(wavelength_nm=532, angle_deg=46, polarization="unknown",
                           power_W=.001, qe_e_per_photon=.30)],
                signal=[dict(angle_deg=44.91, polarization=p, power_W=5e-10)
                        for p in ("p", "s")],
                exposure=dict(source="synthetic single well", signal_delivery=1.,
                              pump_delivery=1e-6, mean_limit_e=20000, blanks=4,
                              target_snr=20, read_rms_e=3, dark_e_s=200,
                              time_range_s=[1e-7, .1]))


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        envelope = json.load(stream)
    case = request()
    settings = case["exposure"]
    report = instrument(envelope, case)
    e = report["exposure"]
    assert report["pump"]["fraction"][1] < .15 and report["signal"]["fraction"][0] > .7
    start, end = e["common_time_s"]
    s, high = e["signal_e_s"]
    p = e["pump_e_s"][1]
    # Direct count statistics at both limiting exposures.
    signal = start*s
    shot = start*(p+200)
    noise = sqrt(signal+shot+9+(shot+9)/4)
    assert isclose(signal/noise, 20) and isclose(end*(high+p+200), 20000)
    raw = instrument(envelope, dict(case, exposure=dict(settings, pump_delivery=1)))["exposure"]
    assert raw["common_time_s"] is None
    limit = raw["largest_robust_pump_delivery"]
    assert 6e-5 < limit[0] <= limit[1] < 7e-5
    assert instrument(envelope, dict(case, scale_range=[.99, 1.01]))["exposure"]["common_time_s"] is None
    # Exact shot-noise limit with no nuisance background or readout.
    ideal = exposure([1e6]*2, [0., 0.], dict(settings, dark_e_s=0, read_rms_e=0))
    assert isclose(ideal["common_time_s"][0], 20**2/1e6)
    print(json.dumps(dict(detector_window=e, unblocked=raw)))
