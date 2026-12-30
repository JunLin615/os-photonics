"""Post-study numerical refinement and explicit equal-reading counterexamples."""
from fractions import Fraction as F
import json
from math import pi, sin, cos, sqrt
from pathlib import Path
from os_photonics.pupil_film import bounds
from os_photonics.pupil_shift import _variation

spec = json.loads(Path(__file__).with_name("pupil_followup.json").read_text())
layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15, 1.45]*8]


def meter(y):
    delta = spec["reading_error"]
    return dict(reading=[y-delta, y+delta], gain=spec["gain"], offset=spec["offset"])


q = dict(source=spec["source"], target_nm=532, pilot_nm=600,
         stack=dict(layers=layers, substrate_n=1.52),
         target=[dict(spec["cell"], incident_W=1, polarization="p")],
         panels=spec["panels"], angle_panels=spec["angle_panels"],
         shift_u=spec["shift_u"], shift_v=spec["shift_v"],
         chromatic_error=spec["chromatic_error"])
limit = spec["limit"]


def replay(n):
    # Independent characteristic matrices, air to glass. Constant on
    # each row of the mask in v, but the transmission still varies in v.
    totals = [0.]*160
    for i in range(160*n):
        u = .62+(i+.5)/1000/n
        for j in range(80*n):
            v = -.04+(j+.5)/1000/n
            h = u*u+v*v
            a, b, c, d = 1, 0, 0, 1
            for layer in layers:
                index = layer["n"]
                kz = sqrt(index*index-h)
                adm = index*index/kz
                phase = 2*pi*kz*layer["thickness_nm"]/532
                x, y = cos(phase), sin(phase)
                a, b, c, d = (a*x-b*y*adm, a*y/adm+b*x,
                              c*x+d*y*adm, d*x-c*y/adm)
            air = 1/sqrt(1-h)
            glass = 1.52**2/sqrt(1.52**2-h)
            totals[i//n] += 4*air*glass/((air*a+glass*d)**2+(c+air*glass*b)**2)
    return [t/(80*n*n) for t in totals]


def apertures(part, right):
    # Endpoints in thousandths of a direction cosine. Both masks are
    # binary, achromatic and aligned with the target without a shift.
    width = 80*part
    assert width.denominator == 1
    pilot, slots = [], []
    for a, b, count in ((620, 700, 80-int(width)), (700, 780, int(width))):
        cut = b-count if right else a+count
        for lo, hi, value in ((a, cut, int(not right)), (cut, b, int(right))):
            slots.extend([value]*(hi-lo))
            pilot.append(dict(u=[lo/1000, hi/1000], v=spec["cell"]["v"],
                              reading=[value]*2, gain=[1]*2, offset=[0]*2))
    assert len(slots) == 160 and sum(slots) == 80 and F(sum(slots[80:]), 80) == part
    return pilot, slots


grids = [replay(n) for n in (1, 2)]
for name, mask in spec["holdout"].items():
    assert sum(F(str(x)) for x in mask) == 4
    part = sum(F(str(x)) for x in mask[4:])/4
    observation = dict(pilot=[dict(spec["cell"], **meter(sum(mask)/8))],
                       followup=dict(axis="u", edge=.70, **meter(sum(mask[4:])/4)))
    original = bounds(**q, **observation, tiles=spec["tiles"])["fraction"]
    assert original[0] < limit < original[1]
    for n in (8, 24):
        r = bounds(**q, **observation, tiles=[n, 1], combine_edges=True)
        lo, hi = r["fraction"]
        assert not r["dark_not_excluded"]
        if n == 8:
            assert original[0] <= lo < limit < hi <= original[1]
        print("Joint edges", name, n, lo, hi)
    pair = []
    for right in (False, True):
        pilot, slots = apertures(part, right)
        fixed = dict(q, pilot=pilot, shift_u=[0, 0], shift_v=[0, 0], chromatic_error=0)
        witness = bounds(**fixed, tiles=[32, 1])["fraction"]
        values = [sum(t*m for t, m in zip(grid, slots))/80 for grid in grids]
        assert all(witness[0] <= x <= witness[1] and lo <= x <= hi for x in values)
        pair.append(witness)
        print("Equal readings", name, float(part), right, witness, values)
    if name == "interrupted":
        assert pair[0][1] < limit < pair[1][0]
    elif name == "soft":
        assert hi < limit
    else:
        assert lo > limit


# One tall tile next to two short tiles. Shared vertical edge jumps
# 1 to 3 and 1 to -2. Horizontal internal jump 3 to -2.
rects = [(0, 1, 0, 2), (1, 2, 0, 1), (1, 2, 1, 2)]
assert _variation(rects, [1, 3, -2], 1, 0) == (2+2+3+3+2)/2
assert _variation(rects, [1, 3, -2], 0, 1) == (1+1+3+5+2)/2
assert _variation(rects, [1, 1, 1], 1, 1) == 4
