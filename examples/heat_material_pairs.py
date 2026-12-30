"""Replay physical parameter alternatives against all training observations. #7 8234383646."""
from itertools import product
import json
import numpy as np
from heat_material import setup_models, EPS, PAD, inputs

R = 1e-6
RESERVE = 1e-17


def candidates(steady, base, more, f0, power):
    times = np.array([.1, 1.1])
    standard = 1e-5*power*np.exp(-times*f0)
    early, late = standard
    safe = EPS-RESERVE
    d0 = np.log((early-safe)/(late+safe))
    d1 = np.log((early+safe)/(late-safe))
    k0, k1 = 1-R+1e-13, 1+R-1e-13

    def train(rate):
        rows = [fn(rate) for fn in (base, more)]
        return tuple(np.concatenate([np.broadcast_to(pair[j], pair[0].shape).ravel()
                                     for pair in rows]) for j in (0, 1))

    y, tail = train(f0)
    for u in f0*(1+np.linspace(-3e-6, 3e-6, 121)):
        z, err = train(u)
        assert np.all(z > err)
        low = max(power-safe/steady, max((power*(y+tail)-safe)/(z-err)))
        high = min(power+safe/steady, min((power*(y-tail)+safe)/(z+err)))
        # s=k/C, f=u/s and f/tau in [d0,d1].
        left = max(k0/k1, u/(d1*k1))
        right = min(k1/k0, u/(d0*k0))
        if low > high or left > right:
            continue
        for m, s in product((low, high), (left, right)):
            k = (max(k0, k0*s)+min(k1, k1*s))/2
            c, p, f = k/s, k*m, u/s
            tau = (max(k0, f/d1)+min(k1, f/d0))/2
            decay = np.exp(-times*f/tau)
            initial = (max((standard-safe)/decay)+min((standard+safe)/decay))/2
            assert (.995 <= p <= 1.005 and .99 <= f <= 1.01
                    and all(1-R <= x <= 1+R for x in (k, c, tau)))
            actual, rem = train(f*k/c)
            errors = [max(abs(actual*p/k-y*power)+rem*p/k+tail*power)+2*PAD,
                      abs(steady*p/k-steady*power)+2*PAD,
                      max(abs(initial*decay-standard))+2*PAD]
            yield dict(k=k, capacity=c, power=p, clock=f, lifetime=tau,
                       initial_K=initial, training_errors_K=errors)


def study(row):
    steady, _, base, _, more, _, _, _, external = setup_models(row)
    for shift, power in product((-.0037, 0., .0061), (.998, 1.002)):
        trials = list(candidates(steady, base, more, 1+shift, power))
        kept = [x for x in trials if max(x["training_errors_K"]) <= EPS]
        result = dict(shift=shift, power=power, tested=len(trials), valid=len(kept),
                      rejected=[x for x in trials if max(x["training_errors_K"]) > EPS])
        if kept:
            bounds = []
            for x in kept:
                y, tail = external(x["k"]/x["capacity"])
                m = x["power"]/x["k"]
                bounds.append([(y+tail)*m+PAD, (y-tail)*m-PAD])
            a, b = np.moveaxis(np.array(bounds), 1, 0)
            gap = b.max(0)-a.min(0)
            result.update(separated=int((gap > 2*EPS).sum()), gap_K=gap.tolist(),
                          pairs=np.stack([a.argmin(0), b.argmax(0)], axis=-1).tolist(),
                          parameters=kept)
        yield result


if __name__ == "__main__":
    for item in inputs():
        if item["axis"] == "x":
            for result in study(item):
                print(json.dumps(result, allow_nan=False), flush=True)
