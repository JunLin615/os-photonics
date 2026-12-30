"""One set of gain errors for four responses. #1110 comment 8235988316."""
from fractions import Fraction as F
import json
import sys
from os_photonics.jones_probe import _functional, nonnegative_response
from jones_gain import setup, disturbed, KEYS, SHIFT


def trial(row, data):
    _, held, _, probes = data
    r, q = F(7, 8), F(933, 1000)
    main = [1+(-1)**i*F(56, 1000) for i in range(16)]
    anchors = [1-(-1)**i*F(56, 1000) for i in range(9)]
    for factor in (1, 2, 100, 10000):
        gains = [(main[0]+q*(factor-1))/factor, *main[1:]]
        pilots = [(a+q*(factor-1)/r)/factor for a in anchors]
        assert all(abs(g-1) <= F(7, 100) for g in gains+pilots)
        results = {}
        for key, tol in zip(KEYS, SHIFT):
            args = disturbed(row, key, held, probes, .07, None)
            ideal = [F(p[key]) for p in probes]
            shift = q*(factor-1)*ideal[0]
            signals = [(a*y+shift)/b for a, y, b in zip(main, ideal, gains)]
            assert signals[0] == factor*ideal[0]
            assert all(g*r*signals[0]-shift == a*r*ideal[0] for g, a in zip(pilots, anchors))
            observations = list(zip(args["times_s"], args["readings"], args["errors"]))+args["anchors"]
            optical = [g*s for g, s in zip(gains, signals)]+[g*r*signals[0] for g in pilots]
            error = F(row["checks"][key]["error"])
            residuals = []
            for (t, y, budget), value in zip(observations, optical):
                drift = error*(32+4*F(t)+F(t)**2)-shift
                residuals.append(abs(F(y)-drift-value)/budget)
            held_values = [sum(w*signals[i] for i, w in _functional(v).items())/2 for v in held]
            signs = [int(y > F(tol))-int(y < -F(tol)) for y in held_values]
            results[key] = dict(signal=list(map(str, signals)), shift=str(shift),
                                ratio_peak=float(max(residuals)), covered=max(residuals) <= 1,
                                psd=nonnegative_response(signals=signals),
                                held=list(map(str, held_values)), sign=signs)
        yield dict(radius_nm=row["table"]["radius_nm"], fixed=row["fixed"], scale=row["scale"],
                   factor=factor, gains=list(map(str, gains)), pilots=list(map(str, pilots)),
                   responses=results)


if __name__ == "__main__":
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        if item["segments"] == 8 and item["ratio"] == .875 and item["forward_fraction"] == [.5, .5]:
            r, w = (item["table"][k] for k in ("radius_nm", "wavelength_nm"))
            if (r, w) not in cache:
                cache[r, w] = setup(r, w)
            for record in trial(item, cache[r, w]):
                print(json.dumps(record, allow_nan=False))
