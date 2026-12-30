"""Segmented thermal observations. Refs #7 registration 8231710207."""
import json
import sys
import numpy as np
from check_inscribed import check, columns, L, MODES
from heat_transfer_readout import search, detectors
from os_photonics.readout_sign import certify, replay
from os_photonics.thermal_receiver import response


def boxes(target, swap):
    xyz = np.array(target["centers_m"])+L/2
    widths = np.array(target["widths_m"])
    sources = xyz[..., None]+widths[..., None]*np.array([-.5, .5])
    regions = np.array([[x, y, z] for y in ([.375, .625], [0., .375], [.625, 1.])
                        for z in ([0., .125], [.875, 1.])
                        for x in ([0., .5], [.5, 1.])])*L
    return sources, regions[:, [1, 0, 2]] if swap else regions


def entries(record):
    if record["kind"] != "interior":
        return
    train, obs = columns(record)
    for j, state in enumerate(check(record)["tied"]):
        if state and state["opposite"]:
            assert j in (5, 6)
            yield train, obs[j], j, np.array([r["power_W"] for r in record["tied"][j][:2]])


def audit(record, train, mode, center, transfer, tail, refined, remainder, budget):
    total = record["total_W"]
    alt = search(record, train, mode, transfer, tail, center, budget)
    cert = certify(training=train[1:], targets=record["training"][1:], tolerance=1e-9,
                   base=np.array(record["target"]["deposited_W"])/total,
                   limit=np.nextafter(record["relative_l1"]+1e-9, np.inf),
                   transfer_K=transfer*total, tails_K=tail*total, reference=center/total,
                   budget_K=budget, signed_projection_K=np.sign(mode@center)*mode*total,
                   weak_K=1e-12)
    def verify(p):
        signal, error = replay(problem=cert["table"], fractions=p/total, rows=len(train)-1,
                               reference=center/total, tails_K=tail*total, budget_K=budget)
        return signal, error

    assert verify(center)[0] > 1e-12
    status = "unresolved"
    rejected = []
    for factor in (1., .99, .9):
        if factor != 1.:
            alt = search(record, train, mode, transfer, tail, center, factor*budget)
        if alt["status"] != "witness":
            break
        p = np.array(alt["power_W"])
        alt["refined_error_K"] = max(abs(refined@(p-center))+remainder@(p+center))
        alt["refined_pass"] = bool(alt["refined_error_K"] <= budget)
        try:
            signed, error = verify(p)
        except ValueError as exc:
            rejected.append(dict(trial=alt, reason=str(exc), factor=factor))
            continue
        if signed >= -1e-12 or not alt["refined_pass"]:
            rejected.append(dict(trial=alt, reason="weak or unrefined", factor=factor))
            continue
        alt["exact_error_K"] = str(error)
        status = "opposite"
        break
    if cert["status"] == "excluded":
        assert status != "opposite"
        status = "sign"
    result = dict(status=status, alternative=alt, certificate=cert, projection_K=mode@center)
    if rejected:
        result.update(rejected=rejected, last_factor=factor)
    return result


def cases(record):
    for train, mode, j, pair in entries(record):
        src, regions = boxes(record["target"], j == 6)

        def matrices(order):
            out = response(length_m=L, conductivity_W_mK=1., sources_m=src,
                           receivers_m=regions, order=order)
            return out["response_K_W"], out["tail_K_W"]

        arrays = (*matrices(64), *matrices(80))
        for a, b in zip(arrays, detectors(record["target"], j == 6)):
            np.testing.assert_array_equal(a[:4], b)
        for n in (4, 12):
            for budget in (1e-14, 1e-12, 1e-10, 1e-8):
                for k, p in enumerate(pair):
                    yield dict(pair=record["pair"], weights=record["weights"], axis=record["axis"],
                               n=record["n"], mode=MODES[j+5], endpoint=k, regions=n, budget_K=budget,
                               **audit(record, train, mode, p, *(a[:n] for a in arrays), budget))


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in cases(row):
            print(json.dumps(result, allow_nan=False))
