# Continuous endpoint cover / 多层终点连续包络

```python
from os_photonics import solve
q = solve({"task":"examples"})["growthcover"]
for case in (dict(q, observations=[o for o in q["observations"] if o["id"] != "c"]), q):
    r = solve(case)["result"]
    print(r["status"], r["visited"], r["predictions"])
```

This complements [growth](growth.md) for readings at layer completion.
Use the same growth order. For each layer enter a known transparent n
and inclusive nonnegative reference thickness range_nm. stage counts
completed layers starting from 1. The newest layer faces the incident
medium. Use witness and/or product half spaces (incident_n defaults to 1,
substrate_n required) with positive scale_range multiplying the reference
thicknesses, default [1,1]. The enclosure relaxes the scale independently
for each layer and ray, so correlated settings remain covered but may yield
loose bounds. No back reflection, rate model, internal history, loss,
unknown indices or evanescent layers.

Provide source, instrument and kind (synthetic or measured). Each
observation has a unique id, stage, specimen (witness or product),
quantity R or T, positive-weight [samples](calibrate.md) and split.
Fit and holdout rows use value ± abs_error as hard intervals.
A probe requires neither. The numerical example assumes the same
magnitudes as the discrete case's sigma for illustration only.
Hard bounds and statistical uncertainties have different meanings.

Use the [process reflection bounds](marginbound.md) for every ray.
Reject a box on any disjoint fit interval. Mark inside only when all fit
enclosures lie inside their respective intervals. Otherwise bisect the
widest thickness dimension until resolution_nm or max_boxes (default 4096).
Keep all unresolved boxes. Floating-point padding is used without directed
rounding. A budget stop retains the larger boxes. excluded means none
remain, possible means none proven inside, covered means at least one
inside. For holdout rows excluded means disjoint from every retained
box. An overlap does not demonstrate simultaneous feasibility. Probes
and holdouts never affect the cover.

示例把两层终点分别放宽至 70–230 和 40–60 nm，见证片基底折射率为 1，
成品基底为 1.52，成品厚度倍率为 0.99–1.01。仅用两次 600 nm 读数时，
532 nm 成品透射包络约 [0.90956, 0.96933]，加入第二层结束时的
500 nm 读数后约 [0.95191, 0.96886]。450 nm 见证片留出反射包络
约 [0.09141, 0.09693]。这些合成范围不代表实测合格率。
