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

# The second reference is 1% brighter. Its two arms encode a local
# scale and must not inherit the first reference share times scale.
from os_photonics.paired_scale import common

other = dict(case, reference=[(F(101,2),F(101,2))]*2)
pair = dict(colors=[case,other], reference_scale=[F(99,100),F(102,100)])
truth = values[:6]+values[:4]+[F(101,200),F(101,200),F(1)]
for gap in (F(0), F(9,1000), F(1,100), F(2,100)):
    model = system(**pair, normalizer=100, scale_gap=gap)
    rows, cost, caps = model
    assert all(0 <= v <= b for v,b in zip(truth,caps))
    assert all(sum(a*x for a,x in zip(row,truth)) <= row[-1] for row in rows) == (gap>=F(1,100))
    lohi = common(**pair, panels=64, scale_gap=gap)
    if gap>=F(1,100):
        assert lohi == (F(5,4), F(5,4))
        for seed in range(10):
            dual = [i*seed%13-6 for i in range(len(rows))]
            assert certify(model,dual,1) <= F(5,4) <= certify(model,dual,-1)
    else:
        assert lohi is None
