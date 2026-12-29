"""Offline, synthetic first-order scan ambiguity. No instrument control."""
import argparse
import json
from math import exp, tanh
from os_physics import solve as thermal
from os_photonics import solve as optical

PHOTONICS = "05bd3c4fab7168edd255237f224a090bffa4f0ac"
PHYSICS = "c02eef56d1c519d8b876d8063dbd834e85165fa2"
MODELS = {"lag": (12., 0.), "branch": (8., .40)}
LEVEL = 4*1.6/2.6**2


def scan(name, sign, rate, step):
    tau, branch = MODELS[name]
    start = 330. if sign == 1 else 350.
    dwell = rate is None
    dt = 5*tau if dwell else step
    jump = .1 if dwell else rate*step
    count = round(20/jump)
    times = [i*dt for i in range(count+1)]
    command = [start+sign*i*jump for i in range(count+1)]
    # G = 1 W/K. G*(command - sample) equals convection to 330 K
    # plus G*(command - 330 K). Simulated ramps use interval midpoints.
    drive = command[1:] if dwell else [(l+r)/2 for l, r in zip(command, command[1:])]
    heat = thermal(dict(kind="thermal", integrator="exponential", times_s=times,
                        initial_K=[start], capacity_J_K=[tau], power_W=[0.],
                        convection=[[0, 1., 330.]], extra_power_W=[[t-330.] for t in drive]))
    sample = [r[0] for r in heat["history_K"]]
    assert heat["times_s"] == times and len(sample) == count+1
    if dwell:
        a = exp(-5)
        reference = [u-sign*jump*a*(1-a**i)/(1-a) for i, u in enumerate(command)]
    else:
        reference = [u-sign*rate*tau*(1-exp(-t/tau)) for u, t in zip(command, times)]
    error = max(abs(x-y) for x, y in zip(sample, reference))
    assert error < (1e-9 if dwell else .00014)

    # A deliberately monotone mapping on both paths. Only the model
    # with an imposed branch shifts its center in sample coordinates.
    center = 340+sign*branch/2
    indices = [1.6-.2*tanh((t-center)/.8) for t in sample]
    cases = [dict(task="film", substrate_n=n, wavelength_nm=532, angle_deg=0,
                  polarization="s", layers=[]) for n in indices]
    trans = [r["result"]["T"] for r in optical(cases)]
    for n, value in zip(indices, trans):
        assert abs(value-4*n/(1+n)**2) < 1e-12
    assert all(sign*(b-a) >= -1e-13 for a, b in zip(trans, trans[1:]))
    j = next(i for i, y in enumerate(trans) if sign*(y-LEVEL) >= 0)
    assert 0 < j < len(trans)
    f = (LEVEL-trans[j-1])/(trans[j]-trans[j-1])

    def at_crossing(values):
        return (1-f)*values[j-1]+f*values[j]

    rows = [dict(time_s=t, command_K=u, sample_K=x, direction=sign,
                 transmission=y, reference_K=z)
            for t, u, x, y, z in zip(times, command, sample, trans, reference)]
    return dict(model=name, tau_s=tau, imposed_width_K=branch, direction=sign,
                rate_K_s=rate, interval_s=dt, max_temperature_error_K=error,
                crossing_command_K=at_crossing(command), crossing_sample_K=at_crossing(sample),
                crossing_s=at_crossing(times), rows=rows)


def run():
    records, results = [], {}
    for name, (tau, branch) in MODELS.items():
        for label, rate in (("fit", .05), ("holdout", .025), ("dwell", None)):
            pair = [scan(name, s, rate, .25) for s in (1, -1)]
            records.extend(pair)
            up, down = pair
            width = up["crossing_command_K"]-down["crossing_command_K"]
            sample_width = up["crossing_sample_K"]-down["crossing_sample_K"]
            expected = branch+2*rate*tau if rate else branch+.2/(exp(5)-1)
            assert abs(width-expected) < .0003 and abs(sample_width-branch) < .0002
            result = dict(command_width_K=width, sample_width_K=sample_width,
                          expected_K=expected, max_error_K=max(p["max_temperature_error_K"] for p in pair))
            if rate:
                coarse = [scan(name, s, rate, .5) for s in (1, -1)]
                result["coarse_width_K"] = coarse[0]["crossing_command_K"]-coarse[1]["crossing_command_K"]
                assert max(p["max_temperature_error_K"] for p in coarse) > 3.9*result["max_error_K"]
            results.setdefault(name, {})[label] = result
    lag, branch = results["lag"], results["branch"]
    difference = {k: branch[k]["command_width_K"]-lag[k]["command_width_K"] for k in lag}
    assert abs(difference["fit"]) < .0001
    assert abs(difference["holdout"]-.2) < .0001
    assert abs(difference["dwell"]-.4) < .0001
    assert abs(branch["fit"]["sample_width_K"]-lag["fit"]["sample_width_K"]-.4) < .0001
    # Two possible measured widths overlap for errors of ±0.01 K each.
    tolerance = .01
    gaps = dict(difference, sample=branch["fit"]["sample_width_K"]-lag["fit"]["sample_width_K"])
    separated = {k: abs(v) > 2*tolerance for k, v in gaps.items()}
    assert separated == dict(fit=False, holdout=True, dwell=True, sample=True)
    return dict(width_tolerance_K=tolerance, separated=separated, source="synthetic scan", reference_commits=dict(os_physics=PHYSICS,
                os_photonics=PHOTONICS), wavelength_nm=532, crossing_T=LEVEL,
                results=results, branch_minus_lag_K=difference, scans=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", help="write all synthetic samples to a new JSON file")
    args = parser.parse_args()
    record = run()
    if args.out:
        with open(args.out, "x", encoding="utf8") as stream:
            json.dump(record, stream, allow_nan=False, indent=2)
        with open(args.out, encoding="utf8") as stream:
            assert json.load(stream) == record
    for name, groups in record["results"].items():
        for group, result in groups.items():
            print(json.dumps(dict(model=name, scan=group, **result)))
