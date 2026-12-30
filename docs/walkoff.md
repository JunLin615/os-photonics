# Parallel-plate walkoff / 平行板回光走离

```python
from os_photonics import solve
q = solve({"task":"examples"})["walkoff"]
out = solve(q)["result"]
print(out["step_nm"], out["plane"]["R"], out["reflection"])
```

Use a [backside](backside.md) stack. The tangential electric field envelope
on the entrance face is proportional to exp(−x²/w²), w=waist_nm.
This is the **surface footprint**, along the in-plane projection of
the incident ray for positive angle. Width along y cancels. Incident power
is one. Each return is a displaced copy with the same carrier, fixed
central Fresnel factors and plane-wave phase at a common x. Do not add
another phase for the displacement. Reflection centers start at 0 and
transmission at D/2, where D=2d tan(substrate angle). Each additional
round trip shifts by D. The transmitted series uses flux-normalized
amplitudes with its common phase dropped.

For total power the interference of paths i,j is multiplied by
exp(−((i−j)D)²/(2w²)) and coherence raised to |i−j|. For coupled power
project each path onto a unit Gaussian of the same width, carrier and
polarization at reflection_x_nm or transmission_x_nm (defaults 0 and D/2)
before averaging. Each projection uses that same exponential with the
distance to the receiver center. The two coupled outputs are fractions
of **incident** power. Missing mode power is not heat. residual is one
minus both total powers. On a lossy plate this includes physical loss.

returns counts extra round trips for transmission and delayed beams for
reflection. For each port, the omitted amplitude norm is bounded by the
first omitted magnitude divided by 1−|g| for complex round-trip gain g.
If that bound is B and retained magnitudes sum to L, truncation = B(2L+B)
bounds either power error under these assumptions. status checks only
that tail against atol. Edge clipping, wedge, diffraction during transit,
rapid angular changes of coatings, coating shifts, and beam curvature
need separate treatment. The rigid envelope approximation requires
narrow divergence and negligible spreading over significant paths.

合成 532 nm、45°、s 偏振、1 mm 玻璃板，表面光斑半径 0.30 mm。
相邻回光间距 1.069 mm。平面波反射率 0.15032，有限光束总反射率
0.16847，接收前表面匹配模式的功率比例 0.09195。
`node tests/walkoff.cjs` 另按高斯横向波数谱逐角重算复反射，
保留实际相位曲率和菲涅耳变化。128 与 256 点积分差小于 1e−10，
两项与平移近似偏差分别约 2.26e−6 和 2.76e−6。此误差仅适用于该例。
测试还覆盖法向有损双面镀膜、反向角度、无相干极限与截断界。

## Coherent angular check / 相干角谱对照

Set angular_samples to 16–2048 for a direct calculation using one
coherent multilayer including the substrate. Both exterior indices
and the substrate must be real and support all sampled waves. No
matched attenuation. Either coating can absorb. This uses a one-dimensional
**power-normalized** angular mode. In the paraxial limit it has the
surface envelope above. With u = w (kx − kx0), integrate exp(−u²/2)
between ±8 and renormalize. Each spectral amplitude is normalized
to unit normal flux. For matched_T take the squared modulus of the
weighted mean of t sqrt(Yout/Yin) exp(i u xt/w). For matched_R use
r and xr. The matched receivers have flat envelope phase on their
respective surfaces. A refocused receiver needs a different phase.

Compare angular.minus_rigid against application tolerances. The status
checks sample doubling and a phase-step diagnostic for one round trip
plus receiver shift. Neither excludes aliasing of high finesse resonances
or rapid coating variation. Agreement between the two physical models
is not part of status. Compare angular.A with the loss residual separately.

```python
print(solve(dict(q, waist_nm=30000, angular_samples=512))["result"]["angular"])
```

将表面半径缩至 30 µm，角谱的匹配透射功率比平移近似低 0.003437，
总透射率差仅约 −0.000011。作为独立校验，将所有折射率设为 1，
法向入射传播 1 mm、半径 10 µm。总功率保持 1，平面接收匹配度约
0.763159，菲涅耳近似 1/√(1+(d/(k₀w²))²) 给出 0.763179。

## Dichroic replay / 二向色镜接收反例

```sh
python examples/multiangle.py --export envelope.json
python examples/plate_modes.py envelope.json
```

Reuse only the synthetic nominal 36-layer prescription and rear layer.
Replace the source and receiver by the coherent 45° beam above with
0.30 mm surface radius. The receiver is centered on the first transmitted
ray and matched to the incident envelope on the back surface. Fractions
are relative to incident power. Keep both faces parallel.

| wavelength, polarization | rear | plane T | total T | matched T |
|---|---|---:|---:|---:|
| 532 nm p | bare | .001947 | .001605 | .001590 |
| 532 nm p | coated | .001518 | .001604 | .001602 |
| 575 nm p | coated | .984853 | .981669 | .981593 |
| 575 nm s | coated | .015227 | .010880 | .010504 |
| 780 nm s | bare | .773880 | .864322 | .860356 |
| 780 nm s | coated | .985404 | .909486 | .907414 |

532 nm 的 p 偏振平面波透射率因背面处理而下降，但首束匹配泄漏反而略增。
平面波包含后续回光的相干干涉，横向错开的回光对匹配接收的贡献较小。
575 nm 下两种偏振差异很大。这里仅用标称层厚与指定单色光束，
没有继承原整机角度、批次、光谱权重或曝光结论。光斑位置、相干条件和
装配偏差需要另行核对，表内小差值不能作为实际制造改进的证据。

## Substrate tolerance / 基底厚度误差

Set thickness_radius_nm to a nonnegative radius below nominal thickness,
with zero matched attenuation. Both receiver centers stay at their nominal
coordinates. The rigid model encloses each pair contribution independently.
For order difference k, rotate the nominal cross term over the phase
half-width 4π |k| n cos(θ) radius/λ. Bound the cosine by its extrema and
the spatial overlap by the minimum and maximum distance to the mode or
other beam. Multiply the intervals and sum with the omitted-tail bound.
Inspect reflection.bounds and transmission.bounds. The bounds can extend
outside physical power limits due to lost correlation. They exclude
roundoff, angular corrections and all coating or alignment tolerances.

上述二向色镜在 532 nm、p 偏振下，基底增加 50 nm 即可颠倒平面波的
泄漏排序。固定接收位置，厚度半径 1 µm 时，平移模型的匹配透射比例
裸背面约 [0.00158816,0.00158953]，镀膜约 [0.00160239,0.00160280]。
总透射区间仍有重叠。角谱需要单独求界。

## Thickness bounds on an angular grid / 固定角谱网格厚度界

When both angular_samples and thickness_radius_nm are supplied, inspect
angular.matched_T_band. At each angle obtain the first transmitted path
from the full amplitude times (1−g), then advance by g. For order j and
offset h, remove the common central phase (2j+1) kz₀ h. The residual factor
is exp(i β h/radius), with β=(2j+1)(kz−kz₀)radius. Accumulate the complex
constant and linear terms across angles. Bound the remainder per ray by
β²/2 times amplitude magnitude. Triangle and reverse triangle inequalities
bound the coherent sum across orders, with an additional geometric tail.
Intersect with the nominal amplitude widened by the summed drift, using
|exp(iφ)−1| ≤ min(2,|φ|) for each central phase relative to order zero.

The substrate thickness is continuous. Angular quadrature is discrete.
Grid doubling checks the band endpoints along with the powers. This does
not certify continuum quadrature, spectral truncation or floating point.
In the 532 nm p example with ±1 µm thickness uncertainty the 256-point
grid yields matched ranges approximately [0.00158819,0.00158961] and
[0.00160241,0.00160288]. Coatings, mode placement and incidence are fixed.

两个区间仅约束给定角谱网格上的厚度变化。若出现高精细度共振或
包络变化迅速，须提高角度采样并检查其他误差。不可将离散界当作实测公差。

## Finite collecting slit / 有限接收狭缝

```python
from os_photonics import solve
q = solve({"task":"examples"})["walkoff"]
r = solve(dict(q,slit_nm=[-150000,150000]))["result"]
print(r["reflection"]["slit"], r["transmission"]["slit"])
```

slit_nm gives increasing x limits in nm on each surface, both measured
from the projected entrance origin, with unrestricted y. Integrate local
intensity inside each opening. passed and outside are fractions of incident
power. The original total and coupled describe separate unmasked receivers.
This calculation uses rigid Gaussian replicas even if angular_samples
is present. Angular checks of the same slit are available below.

For each pair multiply the ordinary overlap by the probability in the slit
for a normal distribution centered halfway between their axes with standard
deviation w/2. Eight-point Gauss panels span at most one standard deviation,
clipped at ±10. With thickness_radius_nm, bounds.passed encloses each
pair by varying that midpoint. The maximum occurs closest to the slit
center and the minimum at a displacement endpoint. Combine with the
phase and separation bounds before summing. The path tail estimate applies
to the masked norm as well. No quadrature or rounding allowance is included
in truncation or bounds. Check convergence before interpreting tiny signals.

合成 45° 玻璃板在两面各取中心为零、全宽 0.30 mm 的狭缝。
反射侧通过 0.062816，剩余 0.105649 落在缝外。透射侧直达束
中心已移至 0.53452 mm，缝内只有 0.004270，整面为 0.831535。
缝外光未计入吸收。此模型不含狭缝后续衍射及回授。

## Angular flux through a finite interval / 狭缝内角谱通量

Set angular_samples=128 along with slit_nm above (maximum 512 coarse
samples when a slit is present). angular.slit_R and angular.slit_T give
outward normal flux integrated over that interval at nominal thickness,
normalized by whole incident power. The angular change check includes
these two observables. Check status and the grid-doubling difference.
The thickness bounds on the rigid replicas do not bound this angular model.

On the discrete spectrum, let aᵢ be flux-normalized output amplitudes,
Yᵢ the real tangential admittances, Δk the wavenumber spacing, L the
slit width and c its center. Evaluate Re(E H*) over x. For the pair i,j
multiply aᵢ conj(aⱼ) by

    (√(Yᵢ/Yⱼ)+√(Yⱼ/Yᵢ))/2 × exp(i δk c) sinc(δk L/2) × Δk L/(2π)

where δk=kᵢ−kⱼ and sinc(z)=sin(z)/z. Sum all pairs and divide by the
incident spectral norm. A full numerical period recovers whole flux
by orthogonality, but that width can include periodic replicas. Local
net flux is signed. This is a field diagnostic at the surface, with no
scattering by slit edges or model of a detector behind an aperture.

合成玻璃板例中，128 到 256 点变化约 3e−12。狭缝内反射与透射
通量分别比平移近似高约 1.19e−7、6.15e−8。该差值只适用于这组
参数。另用斜入射 p 偏振、不同出射介质、偏心窗口在空间重建
电磁场并直接积分，检验相位符号和不同方向之间的导纳因子。

## Nominal synthetic dichroic / 标称二向色镜

After installation, export to a fresh path and reuse its layer prescription.

```sh
python examples/detector_redesign.py --export plate.json
python examples/slit_plate.py plate.json
```

Use the 32-layer nominal recipe and bare rear surface. Recompute the fields
for two separately coherent monochromatic lines at 45°, with no mutual
interference. The exported incoherent power rows alone cannot provide
these fields. The pump is 1 mW at 532 nm. The signal is 1 µW at 687.25 nm
with equal s,p powers. Take a 300 µm entrance footprint radius and a
300 µm wide observation interval on the exit face.

For collected pump fractions S,P in pure s,p and incident pump p fraction
x, compare 0.001 [(1−x) S+x P] W to 10% of collected signal power.
The illustrative constraint concerns optical watts, before any detector
efficiency or electronic response. Report grid changes separately from
the rigid translation error. This is a two-line calculation at nominal
thickness. There is no guarantee over bandwidth, angle or process drift.

以入射原点为中心时，接收信号不足 5 nW。将狭缝中心移至 530 µm
后约为 550 nW。若规定泵浦漏光不超过接收信号的 10%，在这个
合成条件下泵浦 p 分量占比从 2% 增至 3% 即跨越限制。算例逐项
输出两偏振、两波长的整面通量和狭缝通量。

## Shared position error / 同一狭缝的位置误差

With angular_samples and slit_nm, specify slit_shift_nm=[low,high]
in increasing order. Add the displacement to both limits, keeping the
width fixed. In angular, slit_T_shift_samples contains transmitted
flux at 129 equally spaced displacements including both endpoints.
slit_T_shift_error bounds absolute linear interpolation error.
slit_T_shift_band encloses all displacements. Replace T by R for reflection.

For step h, each spectral difference term Re(c exp(i δk x)) contributes
at most |c| (δk h)²/8 to the interpolation error by its second derivative.
Sum after combining terms with the same difference order. The bands apply
to the chosen discrete angular grid and nominal thickness only. Grid
doubling is a diagnostic. Roundoff and omitted spectral tails are excluded.

In examples/slit_plate.py use a 2.7% pump p fraction. Form the margin
pump watts minus 0.1 times signal watts at each common shift. Enlarge
the extrema by the sum of interpolation errors weighted by absolute
coefficients in watts. Compare with independent extrema, which also
allow different shifts for different lines and polarizations.

在标称中心 530 µm 附近取 ±50 µm。若各项独立取极值，漏光余量区间
跨过零。按同一位置组合，漏光减去信号的 10% 约为 −1.355 至
−1.237 nW。若两谱线有未知相对指向偏差，共用位移假设可能失效。

### Relative translation / 两谱线相对位移

```sh
python examples/slit_plate.py plate.json shifts.json
python -I os_photonics/slit_margin.py shifts.json 12000
python -I os_photonics/slit_margin.py shifts.json 15000
```

Use a fresh output file. The last two commands use only the standard
library and the exported data. Set x to the opening shift relative to
the pump in nm, positive along the projected incident direction. Set y
to its shift relative to the signal. The table covers x in ±50000 nm
and y in ±100000 nm, at the same 530 µm nominal center. Only a lateral
translation changes. Input angles, wavelengths, powers, widths, plate,
phase model and angular discretization remain fixed.

worst_gap bounds the **maximum** of pump_W(x) minus limit times
signal_W(y) subject to |y−x| ≤ relative_nm. Within each pair of linear
segments this objective is affine. Check knot pairs and intersections
with both strip boundaries. Widen by pump_error_W + limit × signal_error_W.
These are absolute interpolation errors on the discrete spectrum.
Missing coverage yields unresolved. A positive lower bound means at
least one allowed shift pair exceeds the limit. It does not imply that
every pair does.

在 2.7% 泵浦 p 占比下，允许两束光相对横移 12 µm 时，最坏差值
约 −0.173 nW。放宽到 15 µm 时，约 +0.152 nW，候选位置为泵浦
+50 µm、信号 +65 µm。只检查网格点会漏掉位于相对位移边界的
候选。指向角变化、未知相干性、测量和网格误差未包括在内。

### Alignment budget with minimum signal / 最低信号与位移容差

```sh
python -I os_photonics/slit_margin.py shifts.json --floor-W 5e-7
python -I os_photonics/slit_margin.py shifts.json --floor-W 5.2e-7
```

For an integer radius in nm, require **both** the leakage criterion and
a minimum signal for every allowed displacement pair. Compute the largest
shortfall from the minimum using the same strip with a constant numerator
and a unit multiplier. Enlarging the strip cannot lower either maximum.
Separate monotone searches find the last radius guaranteed within both
limits and the first with a demonstrated failure somewhere. Between them
the interpolation error prevents a decision. A null endpoint indicates
that the corresponding determination was unavailable within coverage.
Inspect candidate_shift_nm separately for each constraint.

本合成表要求信号至少 500 nW 时，半径 13603 nm 以内满足两项约束，
13623 nm 已有漏光超限位置。改为至少 520 nW 时，6202 nm 以内满足，
6214 nm 已有信号不足的位置。中间的整数半径留作未决。单位 nm 仅为
搜索步长，未证明实际装调精度。适用范围沿用上面的固定配方与离散角谱。

## Is reduced throughput identifiable? / 横移和通量损失

The same shifts.json supports a separate signal-only experiment.
Remove pump contributions first. Supply dark-corrected W, absolute
reading errors in W, exact dither offsets in nm and a positive prior
for the common flat power multiplier q. Set fixed_linear_response
only for synchronized, unsaturated, stable linear measurements.

```python
import json
from os_photonics.slit_identify import identify
with open("shifts.json", encoding="utf8") as stream:
    table = json.load(stream)
case = dict(source="synthetic",shift_nm=[-50000,50000],throughput=[.8,1],
            fixed_linear_response=True,predict_offset_nm=-25000,
            readings=[dict(offset_nm=0,power_W=525.776e-9,error_W=.2e-9),
                      dict(offset_nm=25000,power_W=499.151e-9,error_W=.2e-9)])
result = identify(table,case)
print(result["shift_nm"],result["throughput"],result["prediction_W"])
```

Alternatively pipe the case JSON to python -I os_photonics/slit_identify.py
shifts.json. Split the allowed base shift x at each shifted response knot,
including the prediction offset. With z=1/q and interpolated signal F,
the necessary inequalities for power m±e, offset d and table error E are

    (m−e)z ≤ F(x+d)+E
    (m+e)z ≥ F(x+d)−E.

Clip each rectangle in x,z by these half planes. Keep the resulting
polygons as pieces, including disconnected regions. Global extrema are
marginals. Predicted power (F±E)/z attains its extrema at the vertices.
Interpolation residuals may be correlated, so report an outer set.
An empty set indicates inconsistent assumptions or inputs. Unknown
response or incomplete coverage remains unresolved.

仅给出 525.776±0.2 nW 时，约 0.9565 的均匀衰减和 +50 µm 横移
都能解释信号。加测 +25 µm 的读数后，基准横移约为 +49 至 +50 µm，
通量系数至少约 0.9979。留出 −25 µm 的合成读数约 542.936 nW。
这里只能辨识所给二参数模型中的偏移与倍率。倍率也可能来自光源或
探测增益，不可单独归因于膜层。未计角谱误差、位移标定偏差或漂移。

### Common additive background / 共同加性背景

Add background_W=[minimum,maximum] to the identification case for
a single residual background B in output watts, default [0,0].
Now m ≈ q F(x+d)+B. The same B must apply to all offsets including the
prediction. Independent power and interpolation errors may still vary.

Introduce h=Bz. Every observation gives a lower and upper affine
limit on h. Require each lower limit to lie below every upper limit.
This eliminates h while keeping shared-background correlations. To
recover extrema, partition the surviving polygon by the active maximum
lower plane and minimum upper plane. The triples in
shift_nm_inverse_q_scaled_background_W are [x,z,h] at the resulting
vertices. Evaluate B=h/z and (F+h±E)/z there. These ratios have
positive denominator throughout. Numerical roundoff is not enclosed.

合成例取 q=0.9、横移 +25 µm、背景 40 nW。三个读数各允许 ±0.2 nW，
保留 −50 µm 的读数检验。当背景只知在 0 到 80 nW 之间时，
通量系数约 0.828 到 0.972。另有独立暗背景约束 40±0.2 nW 后可
收窄到 0.89 至 0.91 以内。若背景随狭缝位置或曝光改变，不能套用
这个共同背景模型。以上为合成条件，没有反推硬件参数。

### An angle mean cannot substitute for a distribution / 平均角度的局限

```sh
python examples/slit_plate.py plate.json shifts.json directions.json
python -I os_photonics/slit_margin.py directions.json --mean-deg 45 0
```

Provide new output paths. The last argument is the maximum relative
translation in nm. Use only the listed discrete central directions.
The two lines share the same nonnegative angular weights. Directions
add incoherently. Within each incident beam the angular spectrum is
coherent. Each line retains the specified s and p power split and
the same surface footprint radius at each incidence angle.

At fixed shift pair the excess over the leakage limit is linear in
the angular weights. Normalization and the single mean constraint
imply at most two nonzero weights at an extreme point. For each such
mixture combine both complete response curves and their interpolation
error budgets before maximizing over shifts. The maximum of the lower
bounds and the maximum of the upper bounds enclose the overall worst
case. trials retains the direction weights and candidate shift pair.
This does not bound unlisted intermediate angles. Different angle
distributions for pump and signal require a different joint model.

合成对照只允许 44°、45°、46° 三个中心方向，均值 45°，两线无
相对位移。单一 45° 时最大漏光差约 −1.24 nW。44° 与 46° 各占
一半时，最大漏光差约 +3.87 nW。即使知道均值，仍存在超限分布。
这里给出的是绝对光功率差，未计算探测器电流。

### Independent bound on angular spread / 角展宽约束

```sh
python -I os_photonics/slit_margin.py directions.json --mean-deg 45 0 0.50
python -I os_photonics/slit_margin.py directions.json --mean-deg 45 0 0.51
```

The optional last argument is the maximum RMS deviation of **beam center**
directions from the specified mean, in degrees. It excludes the angular
spectrum inside each beam. Keep each admissible one- and two-point vertex.
A third positive weight is possible only at the variance limit V. For
three distinct centered angles x,y,z the weight at x equals
(V+yz)/((x−y)(x−z)) by averaging the quadratic cardinal polynomial.
Reject negative weights. A zero weight recovers a smaller support.
No feasible weights means the assumptions conflict. Use small discrete
sets since the number of triples grows cubically.

在 44、45、46° 三个给定方向上，均值 45° 使两侧权重相等。RMS
上限 0.50° 时，两侧最多各占 1/8，最坏漏光差约 −0.037 nW。
上限改到 0.51° 时已有约 +0.016 nW 的超限情形。两者均仅约束
给定模型及角谱网格，余量很小。实际应用需另计角度标定、光功率、
光谱、相干性、工艺偏差与数值误差。

### Layer sensitivity at the slit / 狭缝读数对膜厚的灵敏度

Set slit_sensitivity=true with slit_nm and angular_samples. Read
angular.slit_T_per_nm in front stack, substrate, back stack order.
Each component differentiates nominal transmitted normal flux fraction
per nm at **fixed surface coordinates**. Hold incidence, material and
wavelength fixed. Inspect sensitivity_change_per_nm separately from
the dimensionless power convergence test. No thickness interval is
implied. Gradients are evaluated at zero shift even when scanning.

Use the film transmission log derivative for each angular component.
In a beat term cᵢⱼ proportional to Aᵢ conj(Aⱼ), accumulate cᵢⱼ on the
first component and its conjugate on the second. Include both on the
diagonal. Take the real part of their contraction with the complex log
derivatives. Work grows as samples² + samples × layers. Tests compare
both polarizations to centered perturbations of a lossy front layer,
a millimetre substrate and a rear coating.

沿用 2.7% 泵浦 p 分量、标称狭缝中心及 45° 入射。按泵浦功率减
信号功率的 10% 计算，32 层中第 27 层的导数绝对值最大，约
−2.666 nW/nm。只把前表面各层厚度共同乘以比例因子，导数为
−4.090 µW/单位比例。减薄 0.05% 后，一阶预测约 +0.704 nW，
完整重算约 +0.746 nW。对照见 examples/slit_plate.py。未根据
单层导数推断批次公差或成品良率。

### Move thickness between layers / 保持每种材料总厚度

Use os_photonics.redistribute.redistribute(layers, slopes, quantum_nm,
max_ticks, moves). Each layer supplies material_id, thickness_nm and
bounds_nm. Use common units of objective per nm for slopes. The initial
thickness must be on the specified grid. The bounds may lie between
ticks. Decimal tick capacities are rounded inward. For each material
transfer at most moves ticks in total, at most max_ticks per layer.
Within the same material ID remove a tick at the largest available
slope and give it to the smallest. Stop when no exchange improves the
linear objective. Marginal gains cannot increase since both queues
advance toward smaller gains. This solves the discrete linearized
problem only. Check that a common ID really denotes the same material.

The synthetic example keeps separate H and L totals, allows two
0.25 nm ticks per layer and transfers up to four ticks per material.
It checks the linear allocator separately against complete enumeration
on a four-layer decimal grid.

完整角谱重算时，标称 45°、687.25 nm 信号下漏光差从 −1.341 nW
降至 −4.119 nW。但 46° 留出点约 +21.84 nW，改信号波长为
581.375 nm 的 45° 留出点约 +15.39 nW。两者均超限。此候选只在
训练点评价时有所改善，不可据此接受全波段设计。

### Worst linearized cost / 最坏一阶代价

os_photonics.redistribute.minimax takes layers, scenarios, quantum_nm,
max_ticks, moves and mixtures. Each scenario provides baseline and
slopes in the same objective units and units per nm. Each supplied
nonnegative mixture is normalized. Minimizing that weighted objective
by discrete redistribution gives a lower bound on the minimum worst
linearized cost. Evaluate all scenarios for each allocation and retain
the best upper bound including the original recipe. lower_weights gives
the maximizing sampled mixture. No exact minimax solution or nonlinear
bound is assumed. The four-layer test enumerates the discrete domain.

In the next experiment all three former evaluation points become
design inputs. Try 101 mixtures of the two off-design points. The
nominal point still enters every worst-case check. Use positive cost
for excess pump light in W. Each tick is 0.25 nm.

- Eight ticks per layer, 24 transfers per material. The minimum worst
  linear prediction lies between approximately 9.41 and 9.49 nW.
- Fifteen ticks per layer, 120 transfers per material. The selected
  candidate has three negative predicted costs. Recompute all fields
  and retain the failed candidate and signed errors in the output.

第二轮已用到前一轮的两个留出条件，不能继续把它们当独立验证。
大步调整后三点的一阶预测约 −19.96、−0.18、−0.41 nW，但完整
角谱计算得到约 +25.99、+76.37、+64.19 nW。该方案全部超限。
只有线性模型的最坏值有上述上下界，不能据此断言实际配方不可行。

### Two displaced beams / 两束横向错开的平行光

```python
from os_photonics import solve
q = solve({"task":"examples"})["walkoff"]
q.update(slit_nm=[420000,750000], angular_samples=128,
         slit_pair=dict(source="synthetic", offset_nm=300000, fraction=.5,
                        mu=[0,0], radius=1))
print(solve(q)["result"]["angular"]["pair"])
```

Same frequency, polarization, incidence and footprint width. Apply the
same carrier exp(i kx0 x) to both envelopes. The first envelope is
centered at zero. The second is translated by offset_nm, giving a
spectral factor exp(−i (kx−kx0) offset). fraction is the second share
of the sum of separately illuminated powers. For unit mean-square
complex drives a,b, mu = E[b conj(a)] in [real,imaginary] form. Supply
an absolute uncertainty disk radius (default zero) within the unit
disk. Internal plate returns remain fully coherent. At most 256 coarse
samples. This option requires fixed thickness, fixed slit and no gradient.

Only angular.pair describes the two beams. incident and passed use the
sum of isolated beam powers as the unit. Each has base, linear and value
for base + linear · [Re mu,Im mu]. Three coherent runs at +1,−1,i give
the coefficients. transmission divides the receiver reading by the
**actual combined input**. For ratio level t the tangent condition is

    (passed.value − t incident.value)²
        = radius² ‖passed.linear − t incident.linear‖².

Solve around the nominal ratio for the two range endpoints. If minimum
input is at most 1e−10, return unresolved. Also inspect angular.status
for grid resolution. No uncertainty from angular truncation or beam
shape is included.

两束孤立功率相等、间距为一个光斑半径时，整面输入的干涉系数
为 exp(−1/2)。以各自单独照明的功率之和为单位，合并入射最小为
0.39347。互相干度未知时，同一狭缝透射比例约 0.23218 至 0.44897。
分子和分母必须使用同一互相干度。若两束重合、等强且允许完全
相消，分母可以为零，比例未决。

### Independent incident reference / 入射参考约束

In the example add
`q["slit_pair"]["reference"] = dict(source="synthetic",range=[.99,1.01])`
before solving. The interval bounds **combined** incident power divided by
the sum of the two isolated incident powers. Use the same exposure and
stationary source, with dark subtraction, reference gain, polarization
response and denominator errors already included. These are not raw counts.

An affine input power interval cuts the coherence disk by a strip.
For a trial transmission t maximize or minimize passed − t incident.
In coordinates along and perpendicular to the incident gradient, clamp
the unconstrained optimizer's first coordinate to the strip, then take
the appropriate end of the remaining chord. Positive input makes each
extremal function decreasing in t. Bisect its zero. nominal is null when
the disk center violates the reference. incident.value and passed.value
still describe the original disk center. An empty intersection gives
pair.status inconsistent. Check angular.status for numerical resolution.

合并输入相对功率在 0.99 到 1.01 时，示例接收比例范围缩至约
[0.40487,0.40774]。参考范围改为 [1.29,1.31] 则原圆心已不可行，
比例约 [0.43150,0.43325]。若参考报告 [1.9,2]，与给定光束重叠
不相容。参考只能约束沿输入梯度的相干分量，不能单独恢复相位。

### Reusing a failed condition / 失效工况回流

Run `python examples/detector_redesign.py --export plate.json` and
`python examples/slit_search.py plate.json search.json` to write the
original search plus exchange.
The original results remain available. The 46° / 581.375 nm failure now
belongs to training along with the former nominal and two search points.
The new proposed steps use 35 nonnegative mixtures of four gradients
on a quarter simplex, with unchanged tick and material constraints.
Accept a step only after the actual four-point maximum decreases on
the 128/256 replay and all four numerical screens pass. Stop at the
first rejected proposal, no movement, a nonpositive maximum or eight
attempts. A rejected step does not establish optimality. Fresh holdouts
are (45.5°,581.375), (46°,581.5), (46°,580.5) and (44.5°,623.5) in nm.

在 search.json 中原结果保留，exchange 单独记录四点再设计、每次候选的
预测和复算、独立工况。只按加密复算接受候选。原先失败的点已参与优化，
不能再作独立证据。新留出点覆盖邻近波长和中间角度，仍不足以覆盖全带。

### Finite single-layer changes / 单层有限改动

```json
{"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64,"slit_layer_steps":[{"layer":0,"delta_nm":-80},{"layer":0,"delta_nm":30},{"layer":1,"delta_nm":12}]}
```

By default each slit_layer_steps entry changes one zero-based front layer relative
to the original stack. angular.slit_step_T gives separate transmissions
in input order at the same fixed slit. Other fields refer to the original
stack. At each transverse wavenumber the inverse transmission is a sum
of two exponentials in that layer thickness. Put β = k₀q, g = ∂ log t/∂d.
For a change h this gives t(d+h)/t(d) = 1/[cos(βh)−g sin(βh)/β].
Integrate the changed complex amplitudes with the original flux kernel.
Both grids include the step results in the sampling screen. As with the
nominal grid, abrupt angular structure can evade two-grid checks.

Use at most 256 alternatives with 4 × angular_samples² × count ≤ 8 million.
Keep |βh| ≤ 40. Underflow and near cancellation can invalidate this update.
Recompute the full stack when ill-conditioned. The changes cannot be
combined by summing their effects. Use a single beam and fixed substrate
and slit position.

合成例中第二层增加 12 nm，导数为 −1.164×10⁻⁵ /nm，但透射比例由
0.58796835 增至 0.58810098。前层含损耗，完全去掉该层得到 0.69275302。
测试按各次改动分别重建完整膜系，核对 s 和 p 两种偏振。每项只相对原膜系
单独改变一层，不能累加推断多层改动。其他输出仍为原膜系结果。

### Discrete fabrication challenge / 单层工艺偏差

In the four-point exchange above, eight accepted steps reduce the
worst excess from 12.272 to 6.954 nW. Three new holdouts still exceed
zero (+1.023, +6.922, +7.166 and −35.528 nW in listed order).
This candidate fails the stated test before any manufacturing deviations.

challenge in search.json takes the nominally worst training point and
tests every allowed single front layer ±0.25 nm step. Use the same
physical change for pump, signal and both polarizations. Compare the
finite and linear costs, retain the changes and rebuild the worst stack
independently. Check status before interpreting the discrete results.
No search over continuous or simultaneous errors is implied.

四点再设计的最大超额虽降至 6.954 nW，仍超限，新留出四点中亦有三点超限。
对训练集中标称最差的工况，逐层尝试界内 ±0.25 nm 偏差，所有通道共用同一
偏差。此处模拟独立单层制造偏差，允许材料总量变化。保留所有离散代价、
最大一阶偏差及最坏膜系重新求解结果，不能外推为连续多层容差。

#### Between thickness endpoints / 端点之间的误差

For step h, angular.step_error gives an absolute interpolation allowance
on the fine angular grid. At any fraction 0≤u≤1 compare the actual
transmission to (1−u) slit_T + u slit_step_T[j]. A null allowance leaves
that interior unresolved even if both endpoints were computed.

For each plane wave write D = cos(βt)−g sin(βt)/β. With b=|β|, x=b|h|,
a lower bound for |D| is L=1−(cosh x−1)−|g h| sinh(x)/x by the power series.
Use the continuous limit at zero. With L positive, |D′/D| is at most
B=(b sinh x+|g| cosh x)/L. Because D″=−β²D, the magnitudes of the
field and its first two derivatives are bounded by its initial magnitude
divided by L times (1,B,b²+2B²). Convert to electric and magnetic field
weights at each angle. Sum magnitudes before applying the product rule to
Re(E H*), integrating over slit width and multiplying by h²/8. This drops
all phase cancellations and can give large overestimates.

challenge.continuous_upper_W combines errors with absolute channel weights,
keeping a common interpolation fraction. The maximum of the linear
interpolant is at an endpoint. The bound covers only the listed feasible
segments on one layer at a time. It excludes floating point, angular grid,
source, material and instrument errors.

step_error 按原厚度和每个终点之间的线性插值计算透射比例误差界。分母下界
过小则该项为空。对通道误差按权重绝对值合并，可给同一层连续偏差下的代价
上界。此界只覆盖固定角谱离散和列出的厚度区间，不含数值舍入和其他物理误差。

#### Which layer can attain the maximum? / 哪一层可能最差

For 62 feasible segments the worst replayed endpoint is −0.25 nm in
zero-based layer 8, with +7.345141 nW excess. A constant allowance gives
continuous_upper_W = +7.348820 nW. To sharpen that comparison, use
`os_photonics.redistribute.rank_segments`. Supply only allowances E derived
from a second derivative bound as above. The variable allowance is
4E u(1−u), which vanishes at both endpoints. Maximizing the chord plus
this allowance adds E max(0,1−|f1−f0|/(4E))² to the better endpoint,
or zero for a straight line. Compare each upper bound with the largest
attained value. Keep ties and unresolved segments. peak_W and
possible_layers use this screen with zero-based layer indices.

同一厚度变化分数 u 对各通道相同。用两端为零的抛物线界收紧最大值，
再排除上界低于已达到代价的区间。保留并列和未决情况。此方法要求由二阶
导数上界推导的插值余量，不能直接传入实测中点偏差。

### Restart and stress tests / 接续搜索与失效检查

The first exchange ends with only layer 8 still possible at the maximum
on the stated grid. Its endpoint attains the upper bound to roundoff.
The restart section in search.json compares a 12-tick move budget per
site against proposals capped at three ticks per site. Both start from
that same checkpoint. The restart uses the coarse grid to decide which
small moves to pursue, then replays the final geometry at 128/256.
Inspect sampled for each row. The earlier holdouts are now revisited.
The four additional stress wavelengths are 580, 575, 570 and 555 nm at
46°. They are diagnostic probes, without a statistical sampling claim.

In the synthetic replay, 15 more small moves put the original eight
costs below zero. The margin at 46° / 581.375 nm is only about 0.192 nW.
A single layer perturbation can reverse it. The 555 nm probe misses
the target by about 31 nW. These points cannot establish performance
throughout 550–900 nm. The large move also worsens the four-point maximum.

第一轮接续后，完整单层区间内最坏层为从零计数的 8。第二轮从相同起点比较
大步调整和小步搜索。原八点通过仍不足以支持采用候选，单层偏差可翻转训练点
判定，另加的 555 nm 检查也失败。曾查看过的留出点仅列为复查。记录每项实际
代价、采样状态和最终膜系以便独立复算。

### Common round-trip phase across the spectrum / 角谱共享往返相位

```json
{"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":2.2,"substrate_thickness_nm":1000000,"coherence":0.4,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64}
```

For 0 ≤ coherence μ < 1 the angular model uses a **single** random
unit phasor Z for every transverse wavevector, with moments μ^|m|.
One common single-pass phase can be dropped in transmitted power.
Keep deterministic path phases even at μ=0. A given return still
interferes across angles. This idealization does not model an arbitrary
wavelength distribution, diffuse scatter or independent phase screens.

Write a directional amplitude as P + C Z/(1−gZ), with g the complex
round-trip factor. Reflection uses the prompt field and first return.
Transmission uses first pass P and C=gP. Define a=P+μC/(1−μg),
b=C/(1−μg). Summing equal- and unequal-order path pairs gives
E[Fᵢ Fⱼ*] = aᵢ aⱼ* + (1−μ²)bᵢ bⱼ*/(1−gᵢ gⱼ*).
Use its diagonal for total power, all pairs for the matched projection
and finite-slit flux, and independently average plate absorption.

Use up to 256 samples, a fixed single beam and geometry, zero substrate
attenuation and propagating transparent exterior media. Exclude layer and
position scans and sensitivity flags. Inspect angular.change and refine
the grid independently, especially near resonances. At μ=0.4 the example
gives T=0.715786, slit_T=0.207993 and A=0.0563954. Tests independently
integrate bare-interface Fresnel fields at 48 common phases for μ=0 and
0.4, including the slit power cross terms.

角谱所有方向共用同一个往返随机相位，保留各自的确定性传播相位。即便 μ=0，
同阶路径的不同方向仍需相干叠加。上例中总透射约 0.715786，狭缝内约
0.207993。仅适用于固定结构与光束，最多 256 个初始角谱样本，不同时
扫描厚度、位置或双束相干度。无法由此推断真实谱宽或粗糙面散射。

### Ambiguous coherence / 相干度多解

```json
{"task":"walkoff","waist_nm":100000,"source":"synthetic","stack":{"substrate_n":3,"wavelength_nm":532,"substrate_thickness_nm":107.32360305776318,"coherence":0.5,"polarization":"s"},"angular_samples":64,"slit_nm":[-400000,400000],"slit_coherence":{"source":"synthetic","range":[0,1],"observed_T":[0.61,0.611]}}
```

slit_coherence.range must include the nominal μ. Supply source and
optionally observed_T, a background-corrected interval for transmitted
slit power divided by incident power. Angular outputs retain the nominal
setting. angular.slit_coherence reports 129 uniform samples, an enclosing
bound and, with an observation, possible as a list of outer intervals.
An empty list means incompatibility within this fixed model. Verify
angular resolution before excluding any parameters.

Let Kᵢⱼ include the slit kernel, incident weights and first-pass product
divided by 1−gᵢgⱼ*. Group return pairs by order difference. The slit
fraction is ΣKᵢⱼ + 2 Re Σ aᵢ μ/(1−μgᵢ), with aᵢ=gᵢΣⱼKᵢⱼ.
For upper endpoint H the absolute second derivative is bounded by
4 Σ |aᵢgᵢ|/(1−H|gᵢ|)³. Enlarge each chord by that bound times
the squared interval width divided by eight and intersect with the reading.
This covers interpolation on the fixed angular grid. It omits rounding,
model, calibration and angular discretization errors.

At normal incidence a wide beam sees interface reflectance 1/4.
With cos of round-trip phase 16/65, the plane-wave mean is
0.6(1−h²)/(1−32h/65+h²), h=μ/4. It peaks at μ=0.5, near 0.619048.
The finite slit example gives possible μ near [0.15847,0.17833]
and [0.81522,0.83428]. Endpoint scans alone miss both.

合成例中透射比例为 0.610–0.611 时，保留相干度约 0.15847–0.17833
与 0.81522–0.83428 两段。只算两端或假设单调都会误判。输入需按入射
功率归一化并含读数误差，输出为固定角谱上的保守可行外包。没有观测时
仅给正向范围。内插界不含角谱截断、离散和仪器模型误差。

### Shared readout calibration / 多角度共用读出标定

```python
from os_photonics.coherence import angle_intervals
scan = {"task":"walkoff","waist_nm":100000,"source":"synthetic","stack":{"substrate_n":3,"wavelength_nm":532,"substrate_thickness_nm":107.32360305776318,"coherence":0.5,"polarization":"s"},"angular_samples":64,"slit_nm":[-400000,400000],"slit_coherence":{"source":"synthetic","range":[0,1]}}
rows = [dict(angle_deg=0, reading=[.610,.611], source="synthetic zero"),
        dict(angle_deg=50, reading=[.447,.448], source="synthetic tilt")]
fit = angle_intervals(scan, rows, gain=[.99,1.01], background=[-.03,.03],
                      source="synthetic common")
print(fit["status"], fit.get("possible"), fit.get("sufficient"))
```

Assume one μ, positive gain G and signed residual offset B for all
readings. Values are dimensionless ratios from a common incident power
normalization. Only the angle varies. The instrument reports G T + B.
At μ=106/128 each reading can be explained with its own allowed offset
at unit gain. A common offset would cancel in the difference. The
predicted difference 0.13611 even multiplied by 1.01 falls below the
observed minimum 0.162. The shared model still admits μ=21/128.

Within each coherence bin let F be the linear interpolant and E its
error allowance. Set y=1/G. For reading [l,h], require
ly−F−E ≤ By ≤ hy−F+E and bound By by the two background limits
times y. Compare every lower with every upper and clip the rectangle
of local interpolation fraction and y. Project surviving polygons and
merge adjacent intervals. possible is the resulting necessary set.
Reverse the sign of E for sufficient, an inner set on the fixed angular
grid. The gap can contain either outcome. No angular convergence,
floating point enclosure or statistical confidence guarantee.

观测量为 G T + B，所有角度共用增益、相干度和扣除后残余背景。应独立
确认这个假设。示例中分别调整背景可使高相干分支符合两条读数，但同一个
背景在作差后抵消，高分支被排除。possible 为外包，sufficient 为内包。
两者之间保留未决。最多 12 条读数，角谱未通过采样检查时不作排除。

#### A third angle / 留出角度

Add `predict_angle_deg=30` to the angle_intervals call above. Keep
the two readings unchanged. reading_ranges contains outer intervals for
a new instrument reading with the same calibration before additional
readout noise. At μ=21/128, unit gain and zero offset, direct propagation
predicts about 0.555644. Test intersection with an observed interval
including the new readout uncertainty. Agreement is a compatibility check.

For each surviving polygon, each affine upper bound on By can be active
where it lies below all others. Clip to that part before maximizing
(Fnew + Enew + By)/y over its vertices. The denominator y remains positive.
Repeat with lower bounds and −Enew for minima. A change of active bound
can put an extremum inside the original polygon. Project bins separately
and merge overlapping reading intervals without filling excluded gaps.

在上例加入 predict_angle_deg=30，不把第三个读数用于拟合。预测沿用同一个
增益和背景，返回读数区间并集。各段按当前起作用的背景约束再次裁剪，
防止遗漏多条约束相交处的极值。新读数的不确定度需另行计入。区间相交只说明
未排除此模型。

### Correlated front-layer changes / 两层联动

```python
from os_photonics import solve
q = {"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93},{"n":[2,0.03],"thickness_nm":50}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64,"slit_layer_steps":[{"layer":0,"delta_nm":2,"partner":{"layer":2,"delta_nm":-2}},{"layer":0,"delta_nm":2},{"layer":2,"delta_nm":-2}]}
print(solve(q)["result"]["angular"]["slit_step_T"])
```

A step may name one distinct partner, also indexed from zero. A single
fraction f between zero and one multiplies both specified changes h,k.
They need not have opposite signs. For a 2 nm redistribution from the
third layer to the first in the synthetic plate above, the p slit fraction
changes from 0.48621433 to 0.48943284. Adding the separately computed
changes gives 0.48953446. This difference is larger than the angular
grid change in this example. It is not a tolerance guarantee.

At each transverse wavenumber, write C = cos(βhf), S = sin(βhf)/β
for the first layer and use primes for the partner. The normalized
inverse transmission has the form

    D = C C' − g S C' − p C S' + M S S'

where g,p are nominal log transmission slopes. Recompute after changing
the first layer alone. The partner slope q there gives M S(1) = C(1)p −
D(1,0)q by differentiation. Compute the endpoint by the single-layer
update on that second stack. Bound the mixed coefficient times hk
using |S(1)/h| ≥ 2−sinh(x)/x, x=|βh| ≤ 1. For both layers use the
hyperbolic absolute series to bound each factor and its first two
derivatives with respect to f. Remove the constant term to bound |D−1|.
Use the resulting lower bound on |D| for reciprocal differentiation
and the same finite-slit curvature integral as for single steps.

step_error is an absolute chord allowance on the **fine discrete**
angular grid. Return null for a weak denominator bound or phase
magnitude above one radian in either change. Angular quadrature,
material model uncertainty and floating point errors remain separate.
Limit paired steps times angular_samples times total layers including
substrate to 100000.

两层共用同一进度参数，给出整条线段的弦插值余量，不覆盖两个误差独立变化的矩形区域。
示例中第 3 层向第 1 层转移同种膜料 2 nm。独立测试调换两层顺序，直接重算两种
偏振的终点与中间厚度，检查同层重复或负厚度会被拒绝。

#### Minimum over a transfer / 连续转移的最小值

Using the Python input above, compare endpoints to an interior witness.

```python
from os_photonics.redistribute import slit_floor
transfer = dict(q)
del transfer["slit_layer_steps"]
result = slit_floor(transfer, 0, 2, 30, tolerance=.0001, max_segments=32)
print(result["status"], result["minimum_T"], result["witness_nm"])
```

Move a continuous amount between 0 and 30 nm from front layer 0 to
layer 2. The two n specifications and optional material IDs must match.
Check optional fabrication bounds_nm on both layers. Both endpoints
exceed T=0.48. An interior transfer of 13.125 nm gives about 0.47652.
Thus an endpoint-only test could accept the wrong recipe.

For each segment bound the negative power by its chord plus the
second-derivative remainder 4 e f (1−f), with e from step_error.
Use the maximum of that quadratic to lower-bound the minimum power.
Bisect the longest unbounded segment first, then the segment with the
lowest bound. One segment can return a null lower bound. The budget is
1–128 final segments with at most twice that many solves. bounded_grid
requires a sufficiently narrow interval and all final angular sampling
checks to pass. It describes the fixed fine grid only. The angular
sampling heuristic compares endpoints and cannot establish convergence
for interior points. No rounding, process yield or other layers vary.

保持同种材料总厚度，用每段弦和二阶余量筛查可能出现低透射的位置。
0 和 30 nm 两端均高于 0.48，中间有低于该值的直接重算点。网格、材料和
其他各层均固定。达到计算预算时保留未决区间和见证点。

#### Incoherent lines on one specimen / 多谱线共用膜厚

```python
lines = [dict(source="synthetic equal power", wavelength_nm=w,
              polarization="p", power_W=1e-6) for w in (450,800)]
device = dict(transfer, angular_samples=32, waist_nm=450000, atol=1e-6)
print(slit_floor(device,0,2,30,lines=lines,tolerance=.00015)["minimum_T"])
```

Supply 1–12 mutually incoherent components in incident watts. Each
overrides the stack wavelength and polarization. All other conditions
including angle, slit geometry and deposition transfer are shared.
Normalize by total incident watts. Combine the chords and their absolute
error allowances with the same positive weights **before** minimizing.
The output is a fraction of the total incident optical power. It excludes
detector gain and spectral sensitivity.

If 450 nm experiences a 20 nm transfer and 800 nm sees no change, the
mean is about 0.40685. Independent minimization can only give the same
or less on that grid. A shared specimen on the stated grid stays above
0.408. Check the witness with twice as many angular samples separately.
The denser sample is a diagnostic at one thickness only.

两条等功率谱线共用同一片膜，先加权再求最小值。按波长分别选择厚度会把同一个
样品当成两个样品，可能导致错误的淘汰决定。这里的 0.408 仅为合成示例判据。

For equal propagation constants and opposite changes, C′=C and S′=−S.
Combine the complex terms before taking absolute values,

    D = 1 + (p−g) C S − (β²+M) S².

To bound the coefficient of S², add β sin(βh) to C(1)p−D(1,0)q
before bounding the division by S(1). Use the same curvature procedure.
For adjacent layers of identical material, redistribution preserves
the entire transfer matrix. Both variable coefficients vanish. The
synthetic absorbing example checks this limit to roundoff. Separating
the layers with a different material restores the dependence on f.

同材质等量反向变化时，先合并复数项再计算上界。两层直接相邻时，移动虚拟
分界面不改变透射。夹有其他材料时，单谱线示例用六段得到约 0.476497–0.476522
的最小值范围，仍只针对角谱离散模型。

#### Keeping the missing tick on the plate / 余料分配

In the slit_search.py output see restart.redistribution. At the training
condition with greatest nominal leakage cost, start from the isolated
worst decrement. Restore the same amount on each other feasible front
layer of identical material in turn. A common transfer acts on both
polarizations and both wavelengths. Rank the finite endpoints by pump
watts minus one tenth of signal watts. At both extreme recipients rebuild
the stack and repeat the field integration. Also report the outer peak
range along the paths to these recipients and all other tested endpoints.
The candidate set holds the donor fixed. No inference about independent
deposition errors, multiple simultaneous transfers or other conditions.

以最不利的单层减薄为起点，把同量材料分别转到同材质且满足厚度限制的其他层。
只固定一个供料层，保持材料总量和膜层顺序，另对两个极端接收层直接重算。
输出中的功率单位是 W，正代价表示泵浦泄漏超出信号功率的十分之一。

In [the synthetic fixed run](https://github.com/JunLin615/os-photonics/actions/runs/52645903664),
at 46° and 581.375 nm, moving 0.25 nm from layer 20 to layer 22 left
the cost negative at −0.18820 nW. Moving it to layer 30 instead made
the cost +0.01171 nW. Indices start at zero. The isolated decrement
gave +0.13413 nW. Recheck other scenarios separately.


#### Angular comparison along the path / 全路径角谱对照

The walkoff result angular.step_grid_gap bounds the absolute difference
in slit transmission between angular_samples and twice that value.
For each segment take the larger absolute endpoint discrepancy and add
the two interpolation allowances. This covers the entire segment by
convexity of absolute value on its chord. Return null if either allowance
is unavailable. It does not control angular truncation outside the grid
or a common error shared by both discretizations.

Use `slit_floor(transfer,0,2,30,tolerance=.0001,grid_tolerance=.001)`
to require both a narrow minimum on the fine grid and agreement between
grids along the full transfer. The weighted sum of component bounds
covers an incoherent mixture. Refine the largest grid discrepancies
first. Report grid_gap even when no grid tolerance was requested.
This example needs refinement outside the region near the minimum.
The same max_segments budget covers both goals.

两档角谱网格的端点差很小，不能直接外推到整个厚度区间。加上两档各自的弦
插值余量，取各段上界的最大值。指定 grid_tolerance 后，须同时满足最小值
范围和两档网格差要求。共同的角谱截断误差仍可能存在。

#### Transfer at the leakage limit / 泄漏限值处的转移量

In restart.redistribution.crossing inspect the recipient with the
largest endpoint cost. When the nominal cost is negative and that
endpoint positive, continuity implies at least one zero. For a chord
L(f) and midpoint error e, each of L(f) ± 4e f(1−f) has exactly one
zero between 0 and 1 by its degree and endpoint signs. Bisect the
two quadratics separately. The lower end of the upper curve's root
bracket and the upper end of the lower curve's bracket enclose **all**
possible crossings. Missing curvature information leaves the whole
interval. Multiply by the transferred thickness in nm. Direct full
field solves check both sides and a point inside. The actual cost need
not be monotone. No process probability or continuum angular claim.

名义代价为负、所选接收层的终点代价为正时，求二次上下包络各自的根。
所有可能零点都落在两根之间。未假设真实代价单调。无曲率界时保留整段。
区间内外分别直接重算并报告采样状态。

#### Offline transfer decision / 离线判定

After generating search.json as above, read the restart using just
the standard library. This reader is specific to the synthetic D490
slit search. Reuse only with its unchanged illumination, slit, angular
grid, original worst training point and recorded donor.

```sh
python -I -S os_photonics/transfer_readout.py search.json .25 .25 --recipient 22
python -I -S os_photonics/transfer_readout.py search.json .25 .25 --recipient 30
python -I -S os_photonics/transfer_readout.py search.json .25 .25 --recipient 30 --extra-W 2e-11
python -I -S os_photonics/transfer_readout.py search.json .20 .25
```

The two numbers specify an inclusive interval of transferred thickness
in nm. Omit recipient to consider all **listed** partners. For each one,
maximize the upper quadratic and minimize the lower over that interval,
including any interior vertex. Add the supplied nonnegative absolute cost
error on each side. A cost at most zero throughout gives within. Strictly
positive throughout gives exceeds. Mixed outcomes, unknown interior
curvature or missing coverage remain unresolved. Ranges are in watts
of pump leakage minus one tenth of signal throughput. extra-W defaults
to zero, so angular, material and measurement errors require separate
allowances. This consumes a trusted intact report and checks array and
transfer consistency. It does not authenticate the file.

独立读取同一合成搜索输出，输入转移量闭区间和可选接收层。省略层号时仅覆盖
报告列出的接收层。例中 22 层满足限值，30 层超过限值。若允许额外 20 pW
代价误差，30 层也只能给出未决。未知厚度范围或未覆盖接收层不可外推。

### Finite slit correlation / 狭缝能流相关

For at least 128 angular nodes, the forward slit integral without
adjoint derivatives now uses a zero-padded linear cross correlation.
With angular amplitudes a and square-root admittance p, transform
a/p and a p. Inverse transforming twice the real part of the first
transform times the conjugate of the second combines both directed
flux products. Halve the zero lag. Pad to at least 2N−1 points to
prevent circular overlap. The padding operates on the lag sum only.
It leaves the physical angular samples and slit sinc weights unchanged.
The plan reuses scratch arrays within one solve. Derivative requests
retain the direct pair sum for the affected channel. The independent
test compares every complex lag at 128, 137 and 256 points.

补零仅用于线性相关，角度网格、传播相位和狭缝积分权重均保持原定义。
零频差项只计一次。加速不消除采样误差，仍需检查角度加密结果。
