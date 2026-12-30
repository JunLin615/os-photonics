"""Prospective paired-shell geometry tests. #1110 comment 8234518991."""
import json
import sys
import numpy as np
from os_photonics import session
from jones_radial_pair import trial as reference, N, generate, SHIFT
from jones_paired_voxel import trial, central, AXES
from jones_paired_transfer import key


def scale(radius, wavelength):
    return radius**2*np.array([1, wavelength, 1, 1])


def train(rows):
    budgets = {}
    for name in ("direct", "radial", "hybrid", "mirror"):
        absolute, normalized = [], []
        for r, w in ((142.08, 532), (161, 488)):
            group = [row for row in rows if row["method"] == name
                     and (row["radius_nm"], row["wavelength_nm"]) == (r, w)]
            if len(group) != 72 or len(set(map(key, group))) != 72:
                raise ValueError("expected 72 windows per training geometry")
            peak = np.max(np.abs([row["residual"] for row in group]), axis=(0, 1))
            absolute.append(peak)
            normalized.append(peak/scale(r, w))
        budgets[name] = np.max(absolute, axis=0), np.max(normalized, axis=0)
    return budgets


def evaluate(row, budgets):
    absolute, normalized = budgets[row["method"]]
    lo, hi = np.array(row["pred"])
    area = normalized*scale(row["radius_nm"], row["wavelength_nm"])
    for name, budget in (("fixed", absolute), ("area", area)):
        direction = np.where(lo-budget > SHIFT, 1, np.where(hi+budget < -SHIFT, -1, 0))
        row[name] = dict(budget=budget.tolist(),
                         covered=(np.abs(row["residual"]) <= budget).all(axis=0).tolist(),
                         sign=np.where(row["resolved"], direction, 0).tolist())
    return row


if __name__ == "__main__":
    trained = train(list(map(json.loads, sys.stdin)))
    beta, offset = -.2+.3j, -.25+.25j
    with session() as worker:
        for radius, wave in ((154, 510), (175, 480)):
            base = dict(radius_nm=radius, wavelength_nm=wave, irradiance_W_m2=1000, core=N)
            saved = [generate(base, i) for i in (0, 1)]
            refs = [r for r in reference(base, saved, beta, offset) if r["method"] == "coupled"]
            modes = central(base, saved, beta, offset)
            for axis, x in AXES:
                for item in trial(worker, refs, radius, wave, beta, offset, modes, axis, x):
                    print(json.dumps(evaluate(item, trained), allow_nan=False), flush=True)
