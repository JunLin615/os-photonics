# Angular power ceilings / 连续角度功率上限

```python
from os_photonics import solve
case = solve({"task": "examples"})["anglebound"]
for depth in [0, 12]:
    r = solve(dict(case, max_depth=depth))["result"]
    print(r["status"], r["peak"], r["unresolved"])
```

Use a lossless isotropic [film](film.md) stack at one vacuum wavelength
and polarization with propagating waves throughout. range_deg is a closed
subinterval of [0,90). Choose a ceiling limit on R or T (default T).
A violation has a sampled witness. A bounded result requires every
subinterval upper estimate to lie below the ceiling with a margin of
1e−10. Other cases are unresolved when the depth or interval budget
runs out. Peak is the largest **sample**, not the continuous maximum.
An interval containing a witness need not be entirely above the limit.

Start from zero return in the substrate. Carry a disk of possible
reflections with complex centre c and radius r. Rotate c by the middle
round-trip phase and add 2|c| sin(min(π, half phase span)/2) to r.
The longitudinal wavenumber is monotone. At an interface set
u = log(Y₁/Y₂)/2 with Y the tangential admittance. Its extrema occur at
the endpoints because the ratio of the two longitudinal wavenumbers
is monotone, and the p ratio inverts it up to a constant. Apply
(z+t)/(1+tz) for t = tanh(midpoint u) using the exact image disk when
it excludes the pole. Compose the residual interface shift bounded by
δ = tanh(half span u). For physical |z| ≤ 1 the change is at most
2δ/(1−δ). Fall back to the entire unit disk on unresolved transformations.
Convert radial extrema to R and use T = 1−R.

These enclosures assume real arithmetic. Double-precision evaluations
use small padding and direct sample consistency tests without directed
rounding. They are numerical diagnostics, not formal certificates.
Large phase, critical angles, near-singular stacks and uncertain optical
constants require independent checks.

示例为合成无损平板，33.3° 处往返相位恰为 90 个周期。端点和中点
最大透射只有 0.75577，直接采样不能判定上限。细分在 33.125° 得到
0.99677，超过 0.99。区间上界来自反射复圆盘，不能用采样最大值替代。
无定向舍入，数值结果不构成严格浮点证明。

运行 `python examples/recipe_challenge.py` 复查重新设计的二向色镜。
对 532 nm、40°–50° 的连续角度范围，分别求 s、p 及 0.99、1、1.01
三档厚度比例的透射上界。薄档 p 偏振在 50° 取样达 0.14122，超过
此前内部留出角的最大值 0.13785。下文另查连续厚度比例。

## Shared thickness variation / 共同膜厚偏差

Supply `scale_range=[0.99,1.01]` for a common positive multiplier
on every layer. The phase range combines the lowest angle and highest
scale for its upper end, and conversely for its lower end. Test four
corners and the centre, subdividing the longest normalized side.
max_intervals counts rectangles and max_depth applies across both axes.
The disk bounds discard correlations between layer phases inside a
rectangle, so a larger budget may be required.

同一比例同时乘到所有层。角度和比例在矩形内连续变化，透明传播条件下
往返相位在角度最小、比例最大时取上端点，反之取下端点。扫描四角与
中心检查违规，不能判定时沿相对跨度较大的轴二分。重新设计例在
max_depth=18 时 s、p 各用 8、175 个矩形，透射率上估约 0.11806、
0.14999。后者接近限值是自适应划分的停止结果。最高直接采样仍为
0.14122。仅覆盖共同厚度比例，未处理层间独立误差、折射率变化或连续
信号波段。

For finite substrates see [finite plate / 有限基底](bandbound.md#finite-plate--有限基底).

## Narrow pump bands / 有限泵浦谱宽

Set wavelength_range_nm=[lo,hi] around wavelength_nm to enclose all
wavelengths in addition to angle and shared thickness. Only constants
and piecewise linear transparent tables are supported in this mode.
Index ranges include all interior knots. Bound transverse momentum,
longitudinal wavenumbers, admittances and phase intervals independently.
Direct probes still evaluate wavelength_nm alone. A resolved violation
requires an actual witness. The subdivision axes remain angle and
thickness. Split a broad wavelength range manually if it stays unresolved.

多角度脚本的匹配后膜采用合成折射率约 1.37329、厚度约 116.69 nm。
输入为 532 nm 中心、5 GHz 半高全宽的高斯频率功率谱。角度 40°–50°，
前后膜层共同倍率 0.99–1.01，在 531.99–532.01 nm 内按全部往返相位
包络。用频率端点分别积分高斯两尾，区间外按被动器件全部透射计入上界。
这里不包含独立层差、折射率标定误差、角度漂移或未建模的谱线。界限使用
普通双精度，未做形式化舍入证明。

## Additional individual errors / 各层独立残差

Optional layer_radius_nm lists absolute tolerances in nm, front layers
then back layers, excluding the substrate. The physical thickness is
scale times nominal plus δ, |δ| ≤ radius for each layer independently.
The lowest possible thickness must be nonnegative. The phase ranges
include the full error box. Subdivision still splits angle and common
scale only. A remaining unresolved box is not evidence of a violation.

For propagating front layers, evaluate the signed corner suggested by
the front-only power derivative at three angles and the common scale
endpoints. These trials leave the back additive error at zero. Recheck
the resulting **actual plate**, with coherence and rear coating, before
reporting a violation. An early witness returns no intervals and null
unresolved. The peak includes delta_nm for a signed trial, otherwise
the offsets are zero. Neither this heuristic nor the corner probes find
a guaranteed maximum. Check fabrication limits separately.

Run `python examples/multiangle.py`. For the fixed 36 layers, p,
40–50°, 531.99–532.01 nm, common scale 0.99–1.01 and no extra rear
error, the synthetic front radius 0.001 nm passes the 0.148 test.
0.005 nm was unresolved with the initial reflection disk alone and passes with the additional transmission bound below. At 0.05 nm an explicit 50°, 0.99 corner gives
0.1581873 transmission even after 5 GHz Gaussian averaging. All front
thicknesses remain between 50 and 110 nm. These test radii explore
sensitivity and are not estimates of manufacturing capability.

各层在共同厚度比例之后另加独立有符号残差，先列前膜再列后膜，略过基底。
各层相位取完整范围，但只对入射角和共同倍率二分。导数仅用于寻找可复算
的违规实例。返回未解决时不能认定为失败。上述合成算例中，0.05 nm 残差
就足以使匹配后膜的方案超过 15% 泄漏限值，不代表真实工艺的发生概率。

## Retaining the transmission product / 逐界面透射上界

For a real interface reflection a and the phased downstream return z,
the new lossless transmission is T(1−a²)/|1+az|². Let t be the chosen
interface center, |a−t|≤δ, and let |z−c|≤r. The actual downstream
structure is passive, so |z|≤1 even when the enclosing disk extends
outside the unit circle. Thus |1+az|≥|1+tc|−|t|r−δ. If this lower
bound is positive, use it with |a|≥max(0,|t|−δ) to propagate a second
upper estimate on T. Intersect it with the one from the reflection disk.
This is particularly useful in stop bands where uncertain reflection
phase need not imply uncertain reflected power.

The same script reserves 0.05 nm at each process bound and retrains the
36 layers from the earlier frozen stack, using a 0.12 front leakage target
and unit target weight. It then audits a fixed tick vector. With the matched
back and 0.05 nm independent offsets on **all 37 coatings**, the 5 GHz
pump upper estimates are below 0.011 (s) and 0.148 (p). The signal check
remains restricted to 40°, +1% front, nominal rear, incoherent returns,
no individual offsets. It cannot establish a signal guarantee over the
pump tolerance box. All numbers refer to synthetic inputs.

反射圆盘可能伸出单位圆，但实际下游反射幅值不超过一。用这一条件给
逐界面透射分母估计下界，能减少高反射区的高估。重新优化的配方在
前后共 37 层分别允许 ±0.05 nm 残差时通过泵浦复核。信号仍只核对
40°、前膜整体增厚 1%、后膜标称、无独立层差的一种条件。

## Lossy or evanescent layers / 有损层与倏逝波

For method="homogeneous" use quantity="R", fixed thicknesses,
one wavelength and a semi-infinite substrate. [Prism](prism.md)
provides an installed example. No simultaneous thickness or spectral
uncertainty is accepted in this mode. Use valid film samples away
from exact cutoffs. Energetic passivity gives the initial ceiling 1.

Carry a numerator and denominator as in the [phase test](criticalbeam.md).
The magnitude of a disk with center z and radius r lies between
max(0, |z|−r) and |z|+r. Divide the numerator limits by the opposite
denominator limits and square. If the denominator disk contains zero,
retain the physical upper bound 1. Subdivide ambiguous intervals.
Any reported violation has a direct film witness. A conservative
disk or exhausted budget can leave an interval unresolved. These
are exact-arithmetic inequalities evaluated in floating point.

本方法固定波长和膜厚，对被动膜系的反射率给出区间。分子分母分别包围，
避免内部倏逝反射极点导致的除零。若分母圆盘含零，则保留无源上限并细分。
未解决与直接求解确认的超限分开报告。
