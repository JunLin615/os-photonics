# Interferometric Jones estimate / 相移干涉测 Jones 矩阵

```python
from os_photonics import solve
q = solve({"task":"examples"})["jonesfit"]
print(solve(q)["result"]["singular_range"])
q["observations"][1]["scale_W"] = [-2e-12, 0]
print(solve(q)["result"]["holdouts"])
```

One deterministic passive two-polarization port at one wavelength,
with exp(−iωt), fixed illumination direction and aperture. Specify
incident and exit power bases, reference planes and propagation sense
in frame. Require a common calibrated phase origin and stationarity.
Independent intensities or independently reset reference phases cannot
recover this matrix. Use [Mueller measurements](mueller.md) for
depolarization.

For each observation specify a unique id, split, known complex scale_W
as [real,imaginary], and [phasefit](phasefit.md) frames in watts.
The scale is incident amplitude times conjugate reference amplitude
including the known reference phase at step zero. At commanded phase
t the balanced signal is

    b + 2 Re(scale_W · analyzer† J incident · exp(−it)).

Use four fit rows with incident and analyzer indices 0,1 in all
combinations. Each quartet can have a different constant additive
offset. Use normalized complex Jones vectors in holdout rows, up to
28 checks. No unknown gain, spectral averaging or phase drift.
Each scalar projection has magnitude at most one by passivity, so
the magnitude of scale_W bounds the cross term.

Keep real and imaginary intervals even if an individual element
phase is unresolved near zero. Divide complex cross terms by scale_W.
center is the transformed box midpoint. envelope lists real then
imaginary ranges, ordered by output row and input column. For linear
holdout predictions enumerate the 256 original corners, preserving
the rotation of each calibrated complex interval. A convex operator
norm is bounded above by its largest corner value. Bound it below by
the center norm minus the maximum Frobenius perturbation.

passive_cover concerns this port only. An overlap does not prove
joint feasibility. passivity_unresolved means the box crosses the
unit threshold. nonpassive rules out the passive model within the
supplied assumptions. An unresolved held-out measurement does not
modify the fit.

合成例为主轴旋转 45° 的衰减延迟片，两主值为 0.8 和 0.4i。
基底为功率归一的正交偏振，按输入列、输出行排列。四个投影各有
独立的恒定差分零偏，使用同一相位原点和已知复标度。最大奇异值
范围约 [0.79434,0.80402]，包含 0.8。留出输入 (1,i)/√2，
检偏 (1,−i)/√2，复标量为 0.2+0.4i。把一个通道参考反号，
四个元素的强度不变，但留出交叉量虚部至少差 0.788 pW。
各通道分开测功率或各自重置相位时不能使用此反演。误差覆盖仅限
给定相移和差分功率硬界，未包含标度误差或相位漂移。
