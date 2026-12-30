from fractions import Fraction as F
from os_photonics.scale_dual import certify, system

case = dict(samples=[[(65, 65), (35, 35)], [(60, 60), (40, 40)]],
            reference=[(50, 50)]*2, reference_share=[.4, .6], gain=[.8, 1.2])
model = system(colors=[case], reference_scale=[1, 1], normalizer=100)
rows, cost, caps = model
values = [F(1), F(1), F(13, 20), F(3, 5), F(1, 2), F(1, 2), F(1)]
assert all(0 <= v <= b for v, b in zip(values, caps))
assert all(sum(a*x for a, x in zip(row, values)) <= row[-1] for row in rows)
for seed in range(20):
    y = [(i*seed % 11)-5 for i in range(len(rows))]
    assert certify(model, y, 1) <= F(5, 8) <= certify(model, y, -1)
assert [certify(model, [0]*len(rows), s) for s in (1, -1)] == [0, 1]
