"""Indistinguishable decay scales and an independent time base. #7 8233731017."""
from fractions import Fraction as F
from itertools import combinations
import json
import numpy as np
from os_photonics.heat_similarity import equivalent
from heat_scale_fit import (source, PHYS, L, boxes, prepare, inputs, PULSES, PAD)
from heat_clock_scale import TIME, D, G


def replay(table, ratios, key, external=False):
    f, k, c, p = [float(ratios[x]) for x in ("clock", "conductivity", "capacity", "power")]
    scale = 1. if external else f
    rates = table["rates"]*k/c
    pulses = sum(g*np.exp(-rates*(near*scale))*(-np.expm1(-rates*((far-near)*scale)))
                 for near, far, g in PULSES[key])
    shifted = (table["rows"]*p/k)*np.exp(-(D[:, None]*scale)*rates)*pulses
    result, tail = [], []
    n = table["order"]
    for start, width in G*scale:
        gate = -np.expm1(-rates*width)/(rates*width) if width else 1.
        result.append(shifted@(np.exp(-rates*start)*gate))
        z = start*np.pi**2/TIME*k/c
        tail.append(56/np.pi**2*np.exp(-z*n*n)/(-np.expm1(-z*(2*n+1)))
                    *table["source_scale"]*p/k*PULSES[key][:, 2].sum())
    return np.array(result), np.array(tail)[:, None]+PAD


def study(row):
    v = source(row, 1)
    depth = v["points_m"][:, 2]+L/2
    args = dict(**PHYS, points_m=v["points_m"]+L/2, power_W=v["power_W"],
                receivers_m=boxes(row["target"], False)[1])
    coarse, fine = [prepare(**args, order=n) for n in (48, 56)]
    times = TIME*np.array([.1, 1.1])

    def common(r):
        f, tau, k, p = [float(r[x]) for x in ("clock", "lifetime", "conductivity", "power")]
        slab = (v["power_W"]*p)@depth/(k*L**2)
        # The independent standard has an unknown initial temperature
        # held fixed across explanations, not a calibrated power reading.
        standard = 1e-5*np.exp(-(times*f)/(TIME*tau))
        return np.r_[slab, standard, replay(coarse, r, "P")[0].ravel(), replay(coarse, r, "Q")[0].ravel()]

    def band(h):
        return 1-F(h), 1+F(h)

    for kc, cc in ((".005", ".012"), (".005", ".000001"), (".000001", ".012"),
                   (".000001", ".000001"), ("0", "0")):
        family = equivalent(clock=band(".01"), lifetime=band(".01"), conductivity=band(kc),
                            capacity=band(cc), power=band(".005"))
        vertices = family["vertices"]
        nominal = common(dict.fromkeys(vertices[0], 1))
        gap = max(np.max(abs(common(r)-nominal)) for r in vertices)
        held = [replay(fine, r, "P", external=True) for r in vertices]
        separation = np.zeros_like(held[0][0])
        pairs = np.full((*separation.shape, 2), -1)
        for i, j in combinations(range(len(vertices)), 2):
            y, e = held[i]
            z, h = held[j]
            delta = abs(y-z)-e-h
            pairs[delta > separation] = [i, j]
            separation = np.maximum(separation, delta)
        yield dict(k_radius=kc, c_radius=cc, family=family, common_gap_K=gap, verified=bool(gap <= PAD),
                   separation_K=separation.tolist(), pairs=pairs.tolist(),
                   ambiguous=int((separation > 2e-12).sum()))


if __name__ == "__main__":
    for item in inputs():
        if item["axis"] == "x":
            for r in study(item):
                print(json.dumps(r, default=str, allow_nan=False))
