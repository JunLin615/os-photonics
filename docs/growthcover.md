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

## Lossy endpoints / 有损沉积终点

Select method="taylor" for R, T or total A with known passive complex
indices and transparent propagating exterior ports. Each discrete ray
evaluates the supplied material laws at its own vacuum wavelength.
Allow internal evanescence. The default reflection method above remains
limited to transparent stacks. Do not infer A from 1−T.

Use [Taylor enclosures](bandbound.md) at a point wavelength and angle.
Their two unused coordinates now describe the widest two reference
thickness ranges at this stage. Keep a third coordinate for the common
specimen scale. Include products of scale and reference errors in the
remainder. Other thicknesses vary independently within their radii.
Sum signed coefficients across rays before applying absolute values.
Different observation rows can still admit incompatible scales. The
cover does not infer a single batch scale or continuous growth rates.

安装检查 `python tests/smoke.py` 用独立单层 Airy 公式生成合成数据。
从空气入射，见证片基底 n=1，单层 n=2+0.03i，厚度 110 nm，
搜索 20–190 nm。600 nm 正入射透射率约 0.719957，仅凭该读数
保留约 42.8、110 和 182.8 nm 附近的解。加入同波长反射率
0.224311 后只剩中间一组。两次均用 ±0.001 绝对误差，530 nm
见证片吸收作为留出。成品基底 n=1.52，厚度倍率 0.99–1.01，
600 nm 成品吸收外界从约 [0.0260,0.1059] 收紧至 [0.0543,0.0589]。
无背面返回，材料无额外不确定度。
