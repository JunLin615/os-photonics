"""Replay costed, predeclared follow-up readings on calibrated hot films."""
import argparse
from itertools import combinations, product
import json
import sys

from . import film_lots, film_readings


def _score(ids, scores, hypotheses):
    """Test disjoint boxes while retaining common feasible cells across probes."""
    if len(ids) == 1:
        return scores[ids[0]]["score"], []
    if any(scores[k]["score"] is None for k in ids):
        return None, []
    supports = [scores[k]["by_hypothesis_A"] for k in ids]
    # All support lists come from the same trial loop, in feasible cell order.
    active = supports[0]
    total = weight = 0.
    separated = []
    for a, b in combinations(active, 2):
        w = hypotheses[a]["weight"]*hypotheses[b]["weight"]
        total += w
        left = zip(*(d[a] for d in supports))
        right = zip(*(d[b] for d in supports))
        if all(any(x > v or y < u for (x, y), (u, v) in zip(first, second))
               for first, second in product(left, right)):
            weight += w
            separated.append([a, b])
    return weight/total, separated


def solve(*, study, costs, budget, unit, rounds, bundles=None):
    """Replay actual choices, ranking prospective separation per unit cost."""
    records = study["records"]
    candidates = {r["id"]: r for r in records if r["split"] == "probe"}
    if (not candidates or costs.keys() != candidates.keys() or type(budget) is not int
            or budget < 0 or not unit.strip()
            or any(type(c) is not int or c <= 0 for c in costs.values())):
        raise ValueError("declare integer budget and positive cost per planned probe")
    if len({r["id"] for r in records}) != len(records):
        raise ValueError("duplicate record")
    choices = {k: ([k], c) for k, c in costs.items()}
    for key, offer in (bundles or {}).items():
        ids, cost = offer["ids"], offer["cost"]
        if (not key.strip() or key in choices or not isinstance(ids, list)
                or len(ids) < 2 or len(set(ids)) != len(ids) or not candidates.keys() >= set(ids)
                or len({candidates[k]["clock_s"] for k in ids}) != 1
                or type(cost) is not int or cost <= 0):
            raise ValueError("give a distinct bundle ID, simultaneous probes and positive total cost")
        choices[key] = ids, cost
    training = [r for r in records if r["split"] in ("hot", "standard", "anchor")]
    fixed = [r for r in records if r["split"] != "probe"]
    if (not training or any(r["split"] == "blind" and r["exposure"] == p["exposure"]
                            for p in candidates.values() for r in fixed)):
        raise ValueError("separate training, probe and blind acquisitions")
    clock = max(r["clock_s"] for r in training)
    if any(not p["clock_s"] > clock for p in candidates.values()):
        raise ValueError("schedule probes after initial training")
    spent = 0
    history = []
    cache = {}
    for i in range(len(rounds)+1):
        # Leave out blind rows entirely during planning. Their values cannot
        # change the conditional hypotheses, rankings, or decisions recorded.
        current = fixed if i == len(rounds) else [r for r in fixed if r["split"] != "blind"]
        job = dict(study, records=current+list(candidates.values()))
        if not candidates:
            job.pop("hypotheses")
        report = film_lots._solve(cache=cache, **job)
        options = []
        scores = {item["id"]: item for item in report.get("followup", {}).get("scores", [])}
        for key, (ids, cost) in choices.items():
            if not candidates.keys() >= set(ids):
                continue
            score, pairs = _score(ids, scores, study["hypotheses"])
            valid = spent+cost <= budget and score is not None
            option = dict(id=key, cost=cost, separation=score, per_cost=score/cost if valid else None)
            if len(ids) > 1:
                option.update(ids=ids, separated=pairs)
            options.append(option)
        best = max((o["per_cost"] or 0 for o in options), default=0)
        step = dict(clock_s=clock, remaining=budget-spent, options=options,
                    recommended=[o["id"] for o in options if best and o["per_cost"] == best],
                    feasible_cells=len(report["cells"]))
        history.append(step)
        if i == len(rounds):
            break
        event = rounds[i]
        key = event["id"]
        ids, cost = choices.get(key, ([], 0))
        if not ids or not candidates.keys() >= set(ids) or spent+cost > budget:
            raise ValueError("expired, repeated, unknown or unaffordable probe")
        plans = []
        for k in ids:
            plan = {field: v for field, v in candidates[k].items() if field not in
                    ("clock_s", "source", "kind", "half_width_A")}
            plans.append(dict(plan, split="hot"))
        readings = film_readings.ingest(plans, **event["log"])
        clock = candidates[ids[0]]["clock_s"]
        if any(r["clock_s"] != clock for r in readings):
            raise ValueError("acquisition clock does not match scheduled probe")
        fixed.extend(readings)
        spent += cost
        step.update(acquired=key)
        if len(ids) == 1:
            step.update(acquisition=readings[0]["acquisition"])
        else:
            step.update(acquisitions={r["id"]: r["acquisition"] for r in readings})
        candidates = {k: r for k, r in candidates.items() if r["clock_s"] > clock}
    result = dict(history=history, unit=unit, spent=spent, budget=budget, costs=costs, report=report)
    if bundles:
        result["bundles"] = bundles
    return result


def example():
    """A synthetic shared local oscillator and two opposite coating gradients."""
    job = film_lots.example()
    job["lots"].pop("B")
    job["records"] = [r for r in job["records"] if r.get("lot") != "B"]
    job["lots"]["A"] = dict(
        center=dict(process={k: dict(scale=.98) for k in ("batch", "west", "east")}, bath_shift_K=0.),
        axes=dict(mean=[["process", k, "scale", .005] for k in ("batch", "west", "east")],
                  slope=[["process", "west", "scale", -.02], ["process", "east", "scale", .02]]),
        knots=dict(mean=[-1., 1.], slope=[-1., 1.]))
    job["exposures"]["part"]["patch_groups"] = dict(left=dict(batch="west"), right=dict(batch="east"))
    # A separate acquisition on a second product with the same registered map.
    from copy import deepcopy
    job["exposures"]["scan"] = deepcopy(job["exposures"]["part"])
    job.update(max_cells=6, hypotheses={
        key: dict(weight=1, bounds=[[["lot", "A", "slope"], bounds]])
        for key, bounds in (("falling", [-1., -.8]), ("flat", [-.1, .1]), ("rising", [.8, 1.]))})
    job["calibration"] = dict(
        references=dict(lo=dict(clock_s=[0., 200.], source="synthetic common oscillator",
                                re0=1., im0=0., re1=.98, im1=.08)),
        axes=dict(drift=[["references", "lo", "re1", .01], ["references", "lo", "im1", .03]]),
        knots=dict(drift=[-1., 1.]))
    for m in job["meters"].values():
        m["clock_s"] = [0., 200.]
    for row in job["records"]:
        if row["split"] != "standard":
            row["clock_s"] *= 2
            if row["split"] != "hot":
                row["error_A"] = 3e-6
        elif row["clock_s"] == 100:
            sign = 1 if row["receiver"] == "R" else -1
            value = (row["reference_A"]-sign*2e-6)/(1.+sign*.01)
            row["interval_A"] = [value-1e-7, value+1e-7]

    def ray(z):
        return dict(plane="combiner", wavelength_nm=600, angle_deg=0.,
                    sp_sqrt_W=[[z.real, z.imag], [0., 0.]])

    def reference(z):
        return dict(ray(z), transfer="lo", source="synthetic phase source")

    for m, scale, sign, z in (("R", 1., 1., .01), ("T", 2., -1., .01j)):
        u = .5
        value = (scale*abs(.02+z*(1+u*(-.02+.08j)))**2-sign*2e-6)/(1+sign*.02*u)
        job["records"].append(dict(id=m+"anchor", receiver=m, split="anchor", clock_s=100.,
                                   lot="A", kind="synthetic", source="synthetic optical standard",
                                   signal=ray(.02), reference=reference(z), error_A=6e-8,
                                   interval_A=[value-1e-7, value+1e-7]))
    costs = {}
    for key, clock, z, cost in (("r1", 120., .02, 2), ("i1", 120., .02j, 1),
                                ("r2", 160., .02, 2), ("i2", 160., .02j, 1)):
        job["records"].append(dict(id=key, split="probe", lot="A", receiver="T", clock_s=clock,
                                   exposure="scan", gate_s=[0., 6e-6], footprint=["left"],
                                   kind="target", source="synthetic scan", error_A=3e-6,
                                   half_width_A=1e-6, reference=reference(z)))
        costs[key] = cost
    rounds = []
    for key, time, current in (("i1", 120, .00500275202665), ("r2", 160, .00227871538717)):
        text = ("id,receiver,acquisition,clock_s,current_A,half_width_A\n"
                f"{key},T,scan-{key},{time},{current},1e-6\n")
        rounds.append(dict(id=key, log=dict(csv_text=text, source="synthetic Airy",
                                            kind="synthetic", permission="public example")))
    return dict(study=job, costs=costs, budget=3, unit="synthetic minutes", rounds=rounds)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    print(json.dumps(example() if parser.parse_args().example else solve(**json.load(sys.stdin)), allow_nan=False))
