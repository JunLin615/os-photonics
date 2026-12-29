"""A synthetic index-matched single-pass secondary filter at normal incidence."""
import json
from math import cos, sin, sinh, acosh, pi
import sys

from os_photonics import solve
from receiver_noise import request
from read_envelope import instrument, exposure


CENTER = 532.
RATIO = 1.04
LOW = 1.45
A = (RATIO+1/RATIO)/2
SCALE = (.999, 1.001)


def limit(pairs, wavelength_range):
    left, right = wavelength_range
    phases = [pi*CENTER/2*SCALE[0]/right, pi*CENTER/2*SCALE[1]/left]
    assert 0 < phases[0] <= phases[1] < pi
    f = min(sin(x)**2 for x in phases)
    assert (1+A)*f > 2
    g = acosh((1+A)*f-1)
    return 1/(1+(A*A-1)*f*(sinh(pairs*g)/sinh(g))**2)+1e-12


def interpolate(rows, x):
    for (l, y), (h, z) in zip(rows, rows[1:]):
        if l <= x <= h:
            return y+(z-y)*(x-l)/(h-l)
    raise ValueError("missing detector data")


def lost_fraction(model, step):
    power = model["receiver"]["power_W_nm"]["rows"]
    qe = model["receiver"]["quantum_efficiency"]["rows"]
    lo, hi = model["signal_nm"]
    assert (lo, hi) == (550, 900)
    knots = sorted(set([lo, hi]+[x for x, _ in power+qe if lo < x < hi]+
                       [lo+i*step for i in range(int((hi-lo)/step))]))

    def weight(x):
        return x*interpolate(power, x)*interpolate(qe, x)

    loss = total = 0.
    for l, h in zip(knots, knots[1:]):
        # Exact for nonnegative piecewise cubic electron weights.
        mass = (h-l)*(weight(l)+4*weight((l+h)/2)+weight(h))/6
        delta = pi*CENTER*SCALE[1]/(2*l)
        assert 0 < delta < pi/2
        loss += mass*min(1., (A-1)/(A+1)/cos(delta)**2)
        total += mass
    return loss/total+1e-12


def independent_check(pairs):
    def model(w, scale):
        layers = [dict(n=n, thickness_nm=CENTER*scale/(4*n)) for n in (LOW*RATIO, LOW)]
        return dict(task="film", wavelength_nm=w, incident_n=LOW, substrate_n=LOW,
                    polarization="s", layers=layers*pairs)

    cases = [model(w, s) for w in (531.99, 532., 532.01, 550., 590., 850.) for s in SCALE]
    for case, response in zip(cases, solve(cases)):
        d = case["layers"][1]["thickness_nm"]
        f = sin(2*pi*d*LOW/case["wavelength_nm"])**2
        x = 1-(1+A)*f
        before, now = 0., 1.
        for _ in range(pairs-1):
            before, now = now, 2*x*now-before
        exact = 1/(1+(A*A-1)*f*now**2)
        assert abs(response["result"]["T"]-exact) < 1e-9
        if case["wavelength_nm"] < 540:
            assert exact <= limit(pairs, [531.99, 532.01])


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        table = json.load(stream)
    case = request()
    settings = dict(case["exposure"], pump_delivery=1.)
    stats = instrument(table, dict(case, exposure=settings))
    assert table["pump_nm"] == [531.99, 532.01]
    assert not stats["signal"]["uncovered_W"] and not stats["pump"]["uncovered_W"]
    loss = lost_fraction(table, .25)
    assert loss <= lost_fraction(table, 1.)
    minimum, maximum = stats["signal"]["detected_e_s"]
    after = minimum-loss*table["unfiltered_e_s_per_W"]*stats["signal"]["incident_W"]
    assert stats["signal"]["fraction"][0]-loss > .70 and after > 0
    for count in (128, 144, 160):
        pump = limit(count, table["pump_nm"])
        result = exposure([after, maximum], stats["exposure"]["pump_e_s"],
                          dict(settings, pump_delivery=pump))
        assert bool(result["common_time_s"]) == (count >= 144)
        print(json.dumps(dict(blocking_pairs=count, pump_upper=pump, signal_loss_upper=loss,
                              relative_lower=stats["signal"]["fraction"][0]-loss,
                              common_time_s=result["common_time_s"])))
    independent_check(144)
