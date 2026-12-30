"""Predeclared synthetic monitor design and unseen shading trials."""
from itertools import product
import json
from math import pi, sqrt, sin, cos
from pathlib import Path
from os_photonics.pupil_film import select, bounds

spec = json.loads(Path(__file__).with_suffix(".json").read_text())
cell = spec["cell"]
layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15, 1.45]*8]


def reading(mean):
    err = spec["reading_error"]
    return dict(gain=spec["gain"], offset=spec["offset"], reading=[mean-err, mean+err])


def cut(mask, candidate):
    axis, edge = candidate
    # All u cuts in this design lie on strip boundaries.
    start = round((edge-.62)/.02) if axis == "u" else 0
    return dict(axis=axis, edge=edge, **reading(sum(mask[start:])/(8-start)))


def common(mask):
    keys = "source shift_u shift_v tiles angle_panels panels chromatic_error".split()
    return dict(target_nm=532, pilot_nm=600, stack=dict(layers=layers, substrate_n=1.52),
                target=[dict(cell, incident_W=1, polarization="p")],
                pilot=[dict(cell, **reading(sum(mask)/8))], **{k: spec[k] for k in keys})


def decision(report):
    if report["status"] == "bounded" and not report["dark_not_excluded"]:
        lo, hi = report["fraction"]
        if hi <= spec["limit"]:
            return "exclude high"
        if lo > spec["limit"]:
            return "exclude low"
    return "unresolved"


train = spec["training"]
baseline = bounds(**common(train))
print("Total", baseline["fraction"], decision(baseline))
plan = select(candidates=[cut(train, c) for c in spec["candidates"]], **common(train))
for candidate, report in zip(spec["candidates"], plan["reports"]):
    print("Candidate", candidate, report["fraction"], decision(report))
chosen = spec["candidates"][plan["selected"]]
print("Selected", chosen)


def multiply(a, b):
    x, y, z, w = a
    p, q, r, s = b
    return x*p+y*r, x*q+y*s, z*p+w*r, z*q+w*s


def matrix(h):
    # Characteristic matrix of a pair, squared three times
    # to eight periods. h is sin(theta)^2.
    pair = 1, 0, 0, 1
    for layer in layers[:2]:
        n = layer["n"]
        kz = sqrt(n*n-h)
        y = n*n/kz
        phi = 2*pi*layer["thickness_nm"]*kz/532
        c, s = cos(phi), 1j*sin(phi)
        pair = multiply(pair, (c, s/y, s*y, c))
    for _ in range(3):
        pair = multiply(pair, pair)
    a, b, c, d = pair
    air, glass = 1/sqrt(1-h), 1.52**2/sqrt(1.52**2-h)
    return 4*air*glass/abs(air*(a+b*glass)+c+d*glass)**2


def truth_weights(scale):
    dx, dy = [round(x*1000*scale) for x in spec["truth_shift"]]
    width, height = 160*scale, 80*scale
    area, transmitted = [0]*8, [0.]*8
    for i, j in product(range(width), range(height)):
        if 0 <= i-dx < width and 0 <= j-dy < height:
            u, v = .62+(i+.5)/(scale*1000), -.04+(j+.5)/(scale*1000)
            strip = (i-dx)//(20*scale)
            area[strip] += 1
            transmitted[strip] += matrix(u*u+v*v)
    return area, transmitted


grids = [truth_weights(scale) for scale in (1, 2)]
for name, mask in spec["holdout"].items():
    q = common(mask)
    report = bounds(**q, followup=cut(mask, chosen))
    def dot(weights):
        return sum(a*b for a, b in zip(mask, weights))
    truth = [dot(t)/dot(a) for a, t in grids]
    print("Holdout", name, report["fraction"], decision(report), truth)
    assert all(report["fraction"][0] <= value <= report["fraction"][1] for value in truth)

# Independent four-tile controls of the joint optimizer. With whole
# tile count bounds the vertices are binary (nested area constraints).
from os_photonics.pupil_shift import _solve, _cells
from fractions import Fraction as F
areas = _cells([dict(u=[a/10, (a+1)/10], v=[0, .1]) for a in range(4)])
weight = list(map(F, (2, 3, 4, 1)))
response = [F(a, 10) for a in (1, 8, 2, 6)]


def meter(a, b, lo, hi):
    return dict(u=[a, b], v=[0, .1], gain=[1, 1], offset=[0, 0], reading=[lo, hi])


for l, h in [(1, 1), (2, 3), (3, 4)]:
    for p, q in [(0, 1), (1, 1), (2, 2)]:
        test = _solve(targets=areas, watts=weight, trans=response, source="synthetic",
                      target_nm=532, pilot_nm=600, shift_u=[0, 0], shift_v=[0, 0],
                      pilot=[meter(.2, .4, p/2, q/2), meter(0, .2, 0, 1)],
                      total=meter(0, .4, l/4, h/4), chromatic_error=0, panels=1)
        values = []
        for m in product([0, 1], repeat=4):
            if l <= sum(m) <= h and p <= sum(m[2:]) <= q:
                w = [a*b for a, b in zip(m, weight)]
                values.append(sum(a*b for a, b in zip(w, response))/sum(w))
        if values:
            for name, value in (("low", min(values)), ("high", max(values))):
                assert abs(test[name]["fraction"]-float(value)) < 1e-14
                keep = test[name]["keep"]
                assert l <= sum(m for group in keep for i, m in group) <= h
                assert p <= sum(m for i, m in keep[0]) <= q
        else:
            assert test["status"] == "incompatible"
