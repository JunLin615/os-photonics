"""Bounded film synthesis using mixed spectral derivatives and process ticks."""
import json
from decimal import Decimal
import math
import sys

from .film_phase import solve as response, _number


def _evaluate(stack, thickness, nodes):
    total = 0.
    gradient = [0.] * len(thickness)
    rows = []
    for node in nodes:
        offsets = node.get("offset_nm", [0.] * len(thickness))
        if len(offsets) != len(thickness):
            raise ValueError("one process offset per layer")
        layers = [dict(layer, thickness_nm=d + _number(delta))
                  for layer, d, delta in zip(stack["layers"], thickness, offsets)]
        optical = response(**dict(stack, layers=layers), **{
            k:v for k,v in node.items() if k not in ("offset_nm", "targets")})
        if not node["targets"]:
            raise ValueError("empty target set")
        for key, (target, tolerance) in node["targets"].items():
            if _number(tolerance) <= 0:
                raise ValueError("positive absolute tolerance required")
            _number(target)
            if key in ("R", "T"):
                def read(row, suffix):
                    return row[key + suffix]
            else:
                port, field = key.split(".")
                if port not in ("r", "t") or field not in ("phase_rad", "gd_fs", "gdd_fs2"):
                    raise ValueError("unknown port target")
                def read(row, suffix):
                    return row[port][field + suffix]
            actual = read(optical, "")
            error = None if actual is None else actual - target
            if error is not None:
                if key.endswith(".phase_rad"):
                    error = math.remainder(error, math.tau)
                error /= tolerance
                total += error**2
                for i, layer in enumerate(optical["layer_gradients"]):
                    gradient[i] += 2 * error * read(layer, "_per_nm") / tolerance
            rows.append(dict(target=key, value=actual, normalized_error=error))
    errors = [r["normalized_error"] for r in rows]
    if None in errors:
        total, gradient = None, None
    status = ("fail" if any(e is not None and abs(e)>1 for e in errors)
              else "undefined_phase" if None in errors else "pass")
    return dict(status=status, thickness_nm=thickness, score=total, rows=rows), gradient


def solve(*, source, stack, bounds_nm, tick_nm, targets, holdout=(), steps=40, polish=4):
    """Choose by summed squared normalized error, independently check every limit."""
    x = [_number(layer["thickness_nm"]) for layer in stack["layers"]]
    if not source.strip() or not targets or not x or len(bounds_nm) != len(x):
        raise ValueError("require source, targets and bounds per layer")
    if any(type(n) is not int or n < 0 for n in (steps, polish)) or _number(tick_nm)<=0:
        raise ValueError("invalid budget or tick")
    limits = []
    tick = Decimal(str(tick_nm))
    for (lo, hi), d in zip(bounds_nm, x):
        if not 0 <= _number(lo) <= d <= _number(hi):
            raise ValueError("initial thickness outside bounds")
        a,b = math.ceil(Decimal(str(lo))/tick), math.floor(Decimal(str(hi))/tick)
        if a>b:
            raise ValueError("empty process grid")
        limits.append((a,b))
    for node in list(targets)+list(holdout):
        if any(lo + _number(delta) < 0 for (lo,_),delta in
               zip(bounds_nm, node.get("offset_nm", []))):
            raise ValueError("negative fabricated thickness possible")

    def evaluate(values):
        return _evaluate(stack, values, targets)

    initial, gradient = evaluate(x)
    best = initial
    radius = max(hi-lo for lo,hi in bounds_nm) / 4
    history = []
    for _ in range(steps):
        if gradient is None:
            break
        direction = [0 if (d==lo and g>0) or (d==hi and g<0) else -g
                     for d,g,(lo,hi) in zip(x,gradient,bounds_nm)]
        scale = max(map(abs,direction))
        if not scale:
            break
        trial = [max(lo,min(hi,d+radius*(g/scale)))
                 for d,g,(lo,hi) in zip(x,direction,bounds_nm)]
        if trial == x:
            break
        proposal, slope = evaluate(trial)
        if slope is not None and proposal["score"] < best["score"]:
            best, gradient, x = proposal, slope, trial
            radius *= 1.5
        else:
            radius *= .5
        history.append(best["score"])

    def snap(values):
        return [max(a,min(b,round(v/tick_nm))) for (a,b),v in zip(limits,values)]

    def score(ticks):
        return evaluate([float(v*tick) for v in ticks])[0]

    def rank(pair):
        value = pair[1]["score"]
        return math.inf if value is None else value

    seeds = [snap(x), snap(initial["thickness_nm"])]
    ticks, chosen = min([(s,score(s)) for s in seeds],key=rank)
    rounded = chosen
    for _ in range(polish):
        neighbors = [(ticks,chosen)]
        for i,(a,b) in enumerate(limits):
            for v in (ticks[i]-1,ticks[i]+1):
                if a<=v<=b:
                    trial = ticks[:i]+[v]+ticks[i+1:]
                    neighbors.append((trial,score(trial)))
        moved, result = min(neighbors,key=rank)
        if moved == ticks:
            break
        ticks, chosen = moved, result
    final = dict(stack, layers=[dict(layer, thickness_nm=d) for layer,d
                               in zip(stack["layers"],chosen["thickness_nm"])])
    validation = _evaluate(final,chosen["thickness_nm"],holdout)[0] if holdout else None
    statuses = [chosen["status"]] + ([validation["status"]] if validation else [])
    status = next(s for s in ("fail","undefined_phase","pass") if s in statuses)
    return dict(source=source, initial=initial, continuous=best, history=history,
                snapped=rounded, fabricated=chosen, ticks=ticks, stack=final,
                holdout=validation, status=status)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
