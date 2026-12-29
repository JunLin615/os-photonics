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

## Photon counters / 双端光子计数

Run `python examples/count_phase.py`. Supply counting with source,
model="poisson", wavelength_nm, qe=[plus,minus] in electrons per
photon and family error probability alpha in [1e−12,1). Use plus_e,
minus_e (integer events through 10⁹) and seconds in each frame in
place of calibrated balanced_W and error_W. Require linear unsaturated
counters with fixed known conversion, no analog read noise, and stationary
arm powers. Constant independent dark Poisson rates can differ between
ports. Their mean difference becomes part of the common offset.
Frame count and exposure times must be chosen before observing counts.

For k events invert μ−k+k log(k/μ)=log(4N/alpha) on either side of k.
When k=0 use [0,log(4N/alpha)]. Poisson Chernoff bounds control each
one-sided miss. A union bound over both sides, both counters and N
frames gives simultaneous coverage at least 1−alpha before selection.
Multiply by hc/(λ QE seconds) and subtract opposite interval endpoints.
converted reports midpoint and half-width in W. The result is a
confidence enclosure under the model, without a conditional guarantee
among runs reporting non-null phase. Hard phase errors and the independent
cross-power bound still apply. Do not search exposure durations and
then report the selected trial at its unadjusted confidence level.

合成双体素取 [subvoxel](subvoxel.md) 的四步光功率，两个理想计数器
量子效率 0.7、0.6，暗计数率 12、15 每秒。使用四舍五入期望值，
没有生成实测或随机抽样。每组取 alpha=0.05，1 ms 时相位仍不确定，
1 s 时交叉量虚部区间跨零，10 s 时虚部下限约 2.54×10⁻¹⁷ W。
这是单组预定曝光下的统计区间，不能保证实际一次观测必然如此。
另用两束入射的周期结构验证相差 π 的功率平均恢复非相干和。

## Calibrated modulation / 已知调制

Each frame optionally takes modulation with a source, complex
phasor=[x,y] of magnitude at most one, and a nonnegative absolute
disk radius (default zero). It multiplies the signal cross term
before the reference phase step. The two normalized coefficients
become x cos t + y sin t and x sin t − y cos t. Enlarge the strip
by the disk radius plus 2|phasor| sin(min(e,π)/2) in normalized
units. Keep the unknown offset common. A zero phasor contributes
an offset measurement. The count path uses the same coefficients
after conversion. Exposure normalization, calibration and the
cross-power bound must be mutually consistent.

各相移帧可有独立复调制，但底层两臂相干量和公共偏置须不变。
调制随参考相移之前的信号臂定义。参见 [逐帧运动例](fringes.md)。
未知轨迹不能视作精确调制。

## Shared linear offset drift / 共同线性零偏漂移

Optionally add offset_drift with source, clock and the signed pair
range_W_s. Give every frame time_s on this clock, the effective time
at which the balanced offset is sampled. In fringes this option
belongs to the channel. The coherent signal must still be stationary
after applying any specified modulation. Limit to 3–16 frames.
For counts use calibrated powers after the exposure normalization.
A linear dark contribution averaged over a rectangular integration
uses the exposure midpoint. A gated optical bias can have a different
effective time. Do not substitute the phase command timestamp.

After eliminating the common intercept each constraint has form
d·p + g m ≤ h for normalized quadratures p and offset slope m.
Intersect with the allowed slope interval and eliminate m by pairing
each positive g with each negative g. The offset slope is shared
by all readings. Comparing frame pairs with separate slopes can
admit inconsistent data. The quadratic number of constraints can
lead to fourth-order work after the second elimination.

在 t=0、1、2、3 s 取相移 0、π/2、π、0，交叉量 (0.6+0.2i) nW，
零偏从 0.1 nW 开始每秒增加 0.4 nW。读数 1.3、0.9、−0.3、2.5 nW，
误差 ±0.001 nW，交叉量上界 1 nW。前三帧若误设固定零偏会得到
[0.4616,0.4657] rad。允许漂移 [0,0.5] nW/s 后范围扩大到
[0.2970,0.4657] rad，加入重复帧收紧到 [0.3202,0.3233] rad，
包含 atan(1/3)。四帧同时拟合固定零偏会报告不一致。
没有约束非线性背景或信号自身随时间变化。
