# Phase stepping with a shared offset / 共用零偏的相移干涉

```python
from os_photonics import solve
q = solve({"task":"examples"})["phasefit"]
print(solve(q)["result"])
```

Use 3 to 48 stationary exposures. A phase t on the reference amplitude
multiplies the signal-reference cross term z by exp(−it). The calibrated
plus-minus reading in watts is b + 2 Re(z exp(−it)) with constant
unknown b. Give each command phase_rad, absolute phase_error_rad,
balanced_W, absolute error_W and saturated=false. Include independently
known cross_limit_W C ≥ |z|, for instance the square root of the product
of upper bounds on the two arm powers. No arm drift, differential
gain change or wavelength-dependent phase step is modeled.

A phase error ≤ e changes the reading by at most 4 C sin(min(e,π)/2).
Widen the linear strips by this amount. A common b exists when every
lower endpoint is no larger than every upper endpoint. Clip a circumscribed
64-sided polygon of the allowed disk by these pairwise constraints.
The nearest point to zero bounds the amplitude below. Its direction
defines an unwrapped phase branch, so phase_rad can extend beyond ±π.
If the origin is possible or too close, phase_rad is null. The result
is an outer enclosure. Apparent consistency does not verify stationarity.
Refuse saturated, rank-deficient or inconsistent data.

合成数据取 [rectscan](rectscan.md) 示例，参考引线长 12000 nm，
延迟 75 fs。两臂相干量约为 (0.09230−1.16413i) pW。四次参考相位
分别为 0、π/2、π、3π/2，平衡功率都加上 0.4 pW 的固定零偏。
指定交叉项幅值上限 2.3 pW、每帧误差 0.02 pW、相位误差 0.01 rad，
得到幅值约 1.133–1.204 pW，相位约 −1.521 至 −1.460 rad。
相位步进能消除共同零偏，不能消除波导数值模型本身的相位误差。

`node tests/phasefit.cjs` checks the independent four-step difference
formula, nonuniform commands with phase errors, phase wrapping, a null
and contradictory frames. Installed tests also replay the optical model.
