"""Subpixel ambiguity and relative lateral shift in a synthetic pupil."""
from itertools import combinations, product
from math import asin, degrees, sqrt
from os_photonics import solve
from os_photonics.pupil_shift import bounds


def pixel(u, v, y):
    return dict(u=u, v=v, reading=[y, y], gain=[1, 1], offset=[0, 0])


def study(target, pilot, du=(0, 0), dv=(0, 0), panels=4):
    return bounds(source="synthetic sine pupil, air incidence", target_nm=532, pilot_nm=600,
                  target=target, pilot=pilot, chromatic_error=0,
                  shift_u=du, shift_v=dv, panels=panels)


v = [-.04, .04]
target = [dict(u=[.62, .70], v=v, incident_W=.5, T=.005),
          dict(u=[.70, .78], v=v, incident_W=.5, T=.085)]
one = [pixel([.62, .78], v, .85)]
r = study(target, one)
assert abs(r["fraction"][0]-.03225/.85) < 1e-14
assert abs(r["fraction"][1]-.04425/.85) < 1e-14
print("One pixel", r["fraction"])
two = [pixel([.62, .70], v, 1), pixel([.70, .78], v, .7)]
assert study(target, two)["fraction"][1] < .04
upper = 1
for panels in (2, 8, 16):
    r = study(target, two, [-.003, .003], [-.001, .001], panels)
    print("Two pixels", panels, r["fraction"], r["low"]["fraction"], r["high"]["fraction"])
    assert r["fraction"][0] <= r["low"]["fraction"] < .04 < r["high"]["fraction"] <= r["fraction"][1] < upper
    upper = r["fraction"][1]
assert study(target, [pixel([.62, .78], v, 0)])["status"] == "dark"
assert study(target, [pixel([.62, .78], v, 1.1)])["status"] == "incompatible"
assert study(target, [pixel([-.78, -.62], v, 1)])["dark_not_excluded"]

# Fixed two-axis displacement. Both monitor pixels consist of 4 x 2
# tiles. Shift by one tile horizontally and vertically. Enumerate all
# binary masks, including independent choices outside the pilot footprint.
layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15, 1.45]*8]
films = solve([dict(task="film", wavelength_nm=532, layers=layers, substrate_n=1.52,
                    angle_deg=degrees(asin(a)), polarization=p)
               for a, p in ((.66, "s"), (.74, "p"))])
target = [dict(cell, T=f["result"]["T"], incident_W=w)
          for cell, f, w in zip(target, films, (.4, .6))]
pilot = [pixel([.62, .7], v, .875), pixel([.7, .78], v, .875)]
r = study(target, pilot, [.02, .02], [.04, .04])
lit = set(product(range(8), range(2)))
left = set(product(range(1, 5), [1, 2]))
right = set(product(range(5, 9), [1, 2]))
free = sorted(lit-left-right)
values = []
for a, b, mask in product(combinations(left, 7), combinations(right, 7),
                          product([False, True], repeat=len(free))):
    passed = lit & (set(a) | set(b) | {k for k, yes in zip(free, mask) if yes})
    w = sum(target[i//4]["incident_W"]/8 for i, j in passed)
    t = sum(target[i//4]["incident_W"]*target[i//4]["T"]/8 for i, j in passed)
    if w:
        values.append(t/w)
for name, truth in zip(("low", "high"), (min(values), max(values))):
    assert abs(r[name]["fraction"]-truth) < 1e-14
    weights = [0., 0.]
    for shares, areas in zip(r[name]["keep"], [{0:3, 1:1, -1:4}, {1:3, -1:5}, {0:5}, {1:4}]):
        if -1 in areas:
            assert abs(sum(areas[i]*keep for i, keep in shares)-7) < 1e-14
        for i, keep in shares:
            if i >= 0:
                weights[i] += target[i]["incident_W"]*areas[i]*keep/8
    assert abs(sum(weights)-r[name]["retained"]) < 1e-14
    assert abs(sum(cell["T"]*w for cell, w in zip(target, weights))/sum(weights)-truth) < 1e-14
    print("Shifted dichroic", name, r[name])

# Off-grid fixed translations must lie within the continuous envelope.
region = study(target, pilot, [-.002, .004], [-.003, .003], 6)
for i, j in product(range(5), repeat=2):
    x, y = -.0017+i*.0013, -.0029+j*.0014
    point = study(target, pilot, [x, x], [y, y])
    assert region["fraction"][0] <= point["fraction"][0]
    assert region["fraction"][1] >= point["fraction"][1]
