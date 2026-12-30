# Spectral shape from complementary pairs / 用互补分光反演谱形

See [decision-directed analyzer design / 按余量选择检偏设置](pupil_decision.md) for prospective follow-up.

Pass JSON on stdin to `python -m os_photonics.pupil_spectrometer` or
use compare. After installation run `python benchmarks/pupil_spectrometer.py`
with NumPy and Node for the four-knot study.

```python
from os_photonics.pupil_spectrometer import compare
from os_photonics.pupil_profile import enclose

def frame(name, split, t, c, response):
    return dict(id=name, split=split, T=t, C=c, response=response, gain_ratio=[1,1])

result = compare(source="synthetic",kind="synthetic",alpha=.05,offsets_nm=[-1,1],
    independent_dark_free=True, simultaneous=True, unsaturated=True,
    fixed_shape=True, complete_support=True, frames=[
        frame("blue","fit",6000,4000,[[1,1],[0,0]]),
        frame("red","holdout",4000,6000,[[0,0],[1,1]])])
if result["status"] == "not_excluded":
    print(enclose(profile=result["profile"], center_nm=[532,532],
                  stack=dict(substrate_n=1.5), polarization="p", angle_deg=[45,45]))
```

Assume a nonnegative piecewise-linear **source power per vacuum nm**,
zero outside the knots, with a fixed normalized shape. Brightness
may vary by setting. Give 2–4 increasing offsets relative to one
calibrated anchor wavelength. The instrument's complementary T and
C spectral fractions are r and 1−r. Supply hard lower and upper
r values at every knot, linear between knots. Calibration must cover
the full anchor uncertainty, polarization and angular distribution.
Detector response within a port must be spectrally flat after these
assumptions. gain_ratio is the positive T/C full-beam response ratio.
Response and gain errors may vary separately for every exposure.
A common systematic calibration error could make this conservative.

Use 2–32 fixed simultaneous pairs, raw independent dark-free Poisson
channels with no clipping, and predetermine the family risk, response
curves and roles. Do not subtract dark counts. Any unmodeled wings
can invalidate both the calibration and the [film transfer](pupil_profile.md).
Measured input requires actual data and evidence for the assumptions.
The specified risk concerns this fixed spectrometer family only.
To combine with other noisy monitors, allocate error across families
before collecting counts.

## Why normalized mass matters

Condition on each total. With source-weighted share f and gain g the
T probability is g f / (g f + 1−f). Invert the two-sided binomial
deviance at log(2N/alpha) for N pairs. Transform opposite endpoints
of probability and gain to enclose f. Zero pairs are uninformative.

Write the normalized spectrum as a convex combination of normalized
triangular basis functions. Each coefficient is its integrated power
share. On a linear half-hat from knot i to j, mean response is
(2rᵢ+rⱼ)/3. Average adjacent segments by length. Require the
lower response dot mass to be at most the observed upper share,
and conversely for upper response and lower share. Eliminate the
last mass, enumerate vertices of the clipped simplex by rational
determinants and optimize each held response over fit vertices only.

The returned profile carries all fit vertices as mass_rays. Each
row is proportional to a normalized mass vector. Integer strings
preserve exact weights through JSON. Keep the full object together.
The [0,1] height pairs are placeholders, since correlations live in
mass_rays. The profile bounds optimize over that convex hull.
joint_masses gives one rounded mass vector satisfying all rows.
A holdout_mismatch blocks acceptance even though the fit profile
remains available for diagnosis.

## Synthetic holdout / 合成留出

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223419006).
The benchmark uses 12-point Gauss integration per segment to generate
the Poisson means and check a joint witness. Recursive Fresnel powers
give a separate p-polarized reference at 47.5°. Each row is a
separate .05 family.

| Relative heights | True held share | Predicted share | Reference T | Predicted T |
|---|---:|---:|---:|---:|
| 0,1,.5,0 | .62564 | .61849–.62963 | .055029 | .054979–.055097 |
| .2,.1,1,.4 | .53881 | .52952–.54799 | .055720 | .055620–.055822 |
| 1,0,0,0 | .43333 | .43133–.44187 | .053965 | .053935–.054027 |

All three share widths are below .05 and T widths below .001.
Adding 50,000 to held T counts rejects all three cases without
changing either prediction. The results do not establish a unique
spectrum or characterize a physical instrument.

光源谱密度和互补分光响应在同一组 2 至 4 个波长偏移节点间线性，
节点外光源功率为零。各次亮度可变，归一化谱形不变。输入同步无暗
泊松计数、逐节点响应区间和通道满束增益比。按总计数条件化后转为
份额区间，在积分功率单纯形上裁剪，保留节点间相关性。mass_rays
每行为一个顶点的整数比例，必须与原谱形记录一起传递。留出不参与
拟合，失配时预测仅供诊断。不同计数族须预分配总风险。三组合成
例均达到宽度与覆盖要求，无新增实测。

## Two photon response curves / 两路光子响应

To calibrate with wavelength-dependent quantum efficiencies, supply
photon_anchor_nm, the fixed vacuum wavelength at offset zero during
calibration. Replace response in **every** row by efficiency_T and
efficiency_C. Each is one [low,high] detection probability per knot
for an incident photon, including the optical split and spectral
detector response. Interpolate each end-to-end probability linearly.
A product of separately interpolated filter transmission and quantum
efficiency requires different integration. The total probability
can be less than one. Require a strictly positive total lower bound
at each knot, and enforce T+C ≤ 1 there. gain_ratio is the ratio of
remaining spectrally flat multiplicative detection probabilities.
The model uses photon events, with no analog multiplication or
read noise. Source shape transfer to a new condition requires its
own stability evidence.

For a given normalized source **power** density P(λ), the photon
event means before the flat gain factor are proportional to

    t = ∫ λ P(λ) ηT(λ) dλ     c = ∫ λ P(λ) ηC(λ) dλ

The common factor 1/(hc) cancels in f = t/(t+c). On a half-hat
from node i to j write λ = a + dx z, η = b + dy z with z in [0,1].
The normalized density 2(1−z) gives mean λη equal to
ab + (a dy + b dx)/3 + dx dy/6. Sum these terms by segment length.
Use the lower T and upper C to minimize f, the opposite to maximize,
clipping upper efficiency by one minus the opposite lower. Here
observed and predicted shares refer to the fraction of **detected
photons before the flat response ratio**. This differs from an
optical power split.

Cross-multiplying a share ceiling H gives (1−H)t − Hc ≤ 0 and
likewise for the floor. Hence the feasible source masses still
form a polytope. Each held fraction is linear-fractional with
positive denominator and takes extrema at vertices. The returned
profile still describes input power.

Run `python benchmarks/pupil_spectrometer.py --photons` for
[the fixed synthetic test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223486981).

| True held fraction | Prediction | Predicted film T | Using ideal complementary filters |
|---:|---:|---:|---|
| .64730 | .63750–.65502 | .054964–.055104 | fit mismatch |
| .51220 | .50280–.52386 | .055624–.055825 | holdout mismatch |
| .53457 | .53094–.54356 | .053935–.054030 | fit mismatch |

All three references and witness checks pass and increasing held T by
50,000 rejects each case. The last column changes both spectral
detection curves and the photon conversion. It cannot isolate either
contribution alone. These are synthetic detectors.

提供固定锚点 photon_anchor_nm，并将每行 response 替换为 efficiency_T
和 efficiency_C。分别给各节点光子被两路检出的概率硬区间，已经包含
分光和探测谱响应。假定两路总效率不超过一，端到端效率各自线性插值。
增益比仅代表其余光谱平坦的相对检出率。源仍按功率归一，计数积分
要乘真空波长，输出份额指额外增益前的检出光子比例。三组合成例均
通过，强行当作理想互补分光会两例拟合失配、一例留出失配。

For calibrated spectral Stokes components see [pupil color](pupil_color.md).
颜色相关偏振见[联合泄漏](pupil_color.md)。

## One shared blocked exposure / 共用遮光帧

For equal-duration science frames, replace the dark-free declaration
with the following fields. This example uses synthetic counts.

```json
{
  "independent_dark_free": false,
  "stable_poisson_dark": true,
  "dark": {"id": "off", "T": 1600000, "C": 320000, "duration_ratio": 8}
}
```

Require independent Poisson counts, fixed background rates per port,
and unchanged response. Give the blocked/science exposure duration
ratio. For n pairs the two-sided Poisson deviance inversion uses
log(4(n+1)/α) for all 2(n+1) means including the blocked pair.
Scale the blocked intervals to one science exposure. For each
raw mean interval [a,b] and dark [l,h], the nonnegative signal has
outer limits [max(0,a−h), b−l]. If b < l the row is incompatible and
its observed interval is null. Zero net brightness is allowed.

For the fit-only power hull, each row can use the full dark intervals
independently. A held row's not_excluded flag uses that relaxation.
A joint not_excluded status additionally needs one raw witness.
For each port, clip the dark ceiling by all raw upper bounds and
take the midpoint. Fix gains to midpoints and average the two
extreme response curves. Refit all frames together for a witness
only. Given response integrals t,c and gain g, use the smallest
nonnegative scale s giving signals (sgt,sc) above both floors.
Check both raw means after adding the same offsets to every
exposure. The witness reports masses, dark means per science
duration, scales, gains and reconstructed raw means. The scale
absorbs exposure and normalization constants. A failed midpoint
search leaves status unresolved. A different calibration or shared
dark pair may work. The fit-only prediction stays unchanged.

Run `python benchmarks/pupil_blocked.py` for the
[fixed synthetic design](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223816496)
using the [wing case](pupil_color.md). Only the spectral pairs and
blocked exposure are new Poisson draws. Pilot counts remain fixed.

| Held truth | Fit-only share | Residual (mW) | Independent integral (mW) |
|---:|---:|---:|---:|
| .68130 | .67461–.68499 | +2.380 to +8.265 | +5.272 |
| .31870 | .31490–.32568 | −9.133 to −4.590 | −6.952 |

Both raw witnesses replay under separate Gaussian quadrature.
Both held T +200000 controls fail with identical fit rays. Ignoring
background rejects both fits. A half splitter with opposite observed
T−C signs outside the count intervals illustrates why the joint
witness matters. Each row separately admits a different background.

科学帧等时，遮光曝光时长为科学帧的 duration_ratio 倍。各路背景率
固定，原始计数独立且满足泊松模型。按同一族风险对全部原始均值
和两路暗均值作双侧反演。先用每帧各自允许的暗区间生成保守谱形外界，
再固定共用暗均值、增益中点及两端响应曲线的平均值，寻找包含留出帧
在内的联合见证。逐帧报告亮度系数和加回背景的均值。见证不回填预测。
单行未排除仍可联合未决，中点没找到解不能证明全部不相容。

上述两组合成光谱与暗场采用泊松抽样，辅助帧不变。两种符号均判对，
单独高斯求积重放全部原始均值。人为增加留出 T 二十万，两例均拒绝，
拟合顶点不变。忽略暗场会让两个拟合都失败。理想等分器反例中两帧
要求方向相反的暗差，逐帧放宽仍可行，但没有共用暗场见证。

## Bounded power outside the knots / 有界带外功率

For a photon calibration, an alternative to complete support is

```json
{
  "complete_support": false,
  "outside": {"max_fraction": 0.001, "max_lambda_efficiency_nm": 126}
}
```

The first bound is a fraction e of **total incident power** in [0,1).
The second is one nonnegative hard ceiling B in nm on wavelength times
efficiency in each port, before flat gain, for every outside wavelength,
polarization and setting. For a blind detector give B = 0. Neither bound
is inferred from in-band counts.

Normalize the modeled core to one. Each unknown outside photon integral
is then between zero and Be/(1−e). Add that ceiling to C alone for a
lower share, T alone for an upper share. These outer bounds apply in
both fit inequalities and held predictions. Joint acceptance requires
an additional witness with zero outside power, also using a common dark
pair when requested. A relaxed fit without this witness is unresolved.
A witness establishes consistency only and does not estimate the
actual outside fraction. The profile carries e as missing_fraction.
With pupil_color, the same scalar mask and incident angular distribution
apply to all colors. Before optimizing the stop, mix the in-band cell
responses with arbitrary passive transmission in [0,1] at fraction e.
The outside signal can thus affect both the inferred core and the film.

Run `python benchmarks/pupil_outside.py` for the
[synthetic test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223912377).
The underlying core uses the [paired wing example](pupil_color.md).
Add a 630 nm Q = +1 line at 0.1% of 1 W, with T and C detection
probabilities .1 and .2. Using rounded means, both held fractions
.68102 and .31872 fall within widths below .006. Residuals +5.963
and −6.248 mW lie inside +3.057 to +8.303 and −8.503 to −4.353 mW
respectively. A separate characteristic matrix integral supplies
the line response. The core uses recursive Fresnel quadrature.

For an instrument blind to that line, variable brightness allows
exactly the same paired counts with and without 1% outside power.
The second residual moves from −6.952 to +0.0885 mW. The enclosure
−8.741 to +3.394 mW correctly leaves its sign unresolved.

光子标定可给带外功率占总入射功率的上界 e，以及所有设置、偏振、
带外波长下每路波长乘效率的上界 B（nm，平坦增益前）。带内归一后
每路带外贡献不超过 Be/(1−e)，逐边加到分母或分子对应通道，覆盖拟合
与留出。只有另找到零带外联合见证才报未排除；该见证不估计实际带外
功率。各色仍共用入射角分布与标量遮挡。逐格按被动透过率 [0,1]
混入带外上限后再优化遮挡。

合成 630 nm 线占 0.1% 时两种偏振仍判对。若分光仪完全看不见该线，
亮度可变时有无 1% 带外可给相同计数，第二种余量却从 −6.952 变为
+0.0885 mW，模型保留未决。分光计数本身不能提供这两个带外硬界。

## Independent guard measurements / 独立带外监测

Use `os_photonics.pupil_guard.compare` to bound the power missed by a
blind spectrometer. Use `solve` in that module or JSON on stdin to
`python -m os_photonics.pupil_guard` to combine the bound with
[pupil_color](pupil_color.md). The main spectrometer request must set
complete_support to false and omit outside. Additionally pass
blind_outside=true, same_distribution=true, guard_risk and guard.
The total alpha pays guard_risk first and splits the remainder equally
between main spectrometer and pilot. A guard example follows.

```json
{
  "source": "synthetic guard",
  "kind": "synthetic",
  "bands": ["core", "outside"],
  "fixed_distribution": true,
  "independent_poisson": true,
  "unsaturated": true,
  "simultaneous": true,
  "frames": [
    {"id":"a","split":"fit","T":1300,"C":1000500,
     "dark":{"id":"off-a","duration_ratio":10,"T":3000,"C":5000},
     "signal":[[0,0],[0.98,1]],"reference":[[1,1],[1,1]]},
    {"id":"b","split":"holdout","T":800,"C":1000500,
     "dark":{"id":"off-b","duration_ratio":10,"T":3000,"C":5000},
     "signal":[[0,0],[0.48,0.52]],"reference":[[1,1],[1,1]]}
  ]
}
```

Supply 2–4 disjoint exhaustive bands, core first, and 2–32 fixed pairs.
Each pair has a separate stable blocked exposure and independent Poisson
channels. The two ports must sample the same brightness simultaneously.
Calibrate nonnegative signal and strictly positive reference count
responses **per unit incident power**, including spectral photon conversion,
in common relative units for each setting. Bounds must cover all relevant
wavelengths, angles and polarizations. Unknown coefficients can vary
independently within these hard bounds. Correlated calibration may
make the result conservative.

Let w be the band power fractions. Before dark, T and C means are a
common unknown exposure scale times t·w and c·w. At fixed w the
ratio ranges from (t_low·w)/(c_high·w) to (t_high·w)/(c_low·w).
Cross-multiply using T/(T+C) for count constraints even if the net
reference can vanish. Intersect only fit rows with the simplex for
outside_fraction and predicted held T/C ratios. All rows determine
joint_weights. Only the fit upper bound enters film prediction.
An upper bound of one leaves the core normalization unresolved.

Because the main detector is blind outside the knots, changing the
core fraction from one to any positive value can be absorbed by
rescaling the unknown exposure inversely. The nested spectrometer
witness uses unit core power. Top-level joint_power_fractions rescales
its components to the guard witness and appends outside bands.
This is a witness for the interval model. The spatial stop and unknown
outside film response are still bounded separately.

Run `python benchmarks/pupil_guards.py` with NumPy and SciPy for the
[fixed synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223991010).
Guard draws use Poisson noise and finite dark exposures. The original
spectrometer and pilot examples retain rounded means.

| True red fraction | Fitted total outside | Held T/C prediction | Residual mW |
|---:|---:|---:|---:|
| .001 | .000869–.001156 | .000906–.001100 | −8.472 to −4.254 |
| .010 | .009478–.010516 | .005079–.005916 | −8.767 to +3.902 |

Independent linear programs using response contributions agree on
all 12 band endpoints within 10⁻⁸. Each single fit setting can miss
an entire band. Together they cover both true held ratios and both
independent power references. Adding 100000 to either held signal
rejects without changing fit bounds. The larger tail remains unresolved.

用 pupil_guard 的 compare 反演独立监测计数，用 solve 串联盲分光仪和
高 NA 遮挡。将功率分成互斥且完整的 2 至 4 段，首段为带内。每个设置
要同步采集两路原始计数并有独立稳定遮光曝光。标定为每单位入射功率的
相对计数响应，包含光子换算，区间需覆盖所有波长、角度和偏振。参考路
下界严格为正。总风险先分配 guard_risk，再将余额平分给分光仪和辅助光。

以带功率份额为共同未知量，拟合帧单独形成带外份额上界和留出的净
T/C 预测。若上界为一，则带内归一化未决。仅限带外完全不可见且亮度
可变的主分光仪。其内层见证按单位带内功率表示，外层联合见证按监测
权重缩放。真实标定相关性可能让独立区间模型偏宽。两组泊松抽样均
覆盖留出和独立功率积分，单独一个设置都不能限制全部带外功率。12 个
波段端点经独立线性规划复核。1% 案例仍无法判号。

## Transfer by guard band / 按监测波段传播

In pupil_guard.solve optionally pass
`bands_nm={"blue":[479,481],"red":[689,691]}, band_panels=8`.
Each outside band needs an absolute vacuum wavelength interval.
These disjoint supports and the core must cover all incident power.
The same constant, lossless stack must apply throughout. The intervals
are calibration inputs. Counts alone cannot establish them.

For each angle cell, bound transmission over the subintervals at
both s and p with the Taylor matrix method at zero detuning and
a variable center. The extremes bound arbitrary polarization and
spectral weighting. Keep the exact rational fit_vertices (band
fractions encoded as strings). For any fixed mask the transmitted
power is affine in these weights at fixed core spectrum and affine
in core weights at fixed band powers. Check every pair of fit vertices.
Combine the envelopes before optimizing one shared mask. This adds
a factor equal to the number of guard vertices to the mask solve.

Run `python benchmarks/pupil_guards.py --bands` for the
[synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224080314).
A nominal-ray scan informed band selection. The same negative core
and 2% outside power yield opposite signs. With only a total upper
bound both are unresolved. With band support, independent angular
quadrature gives −7.287 mW at 480 nm in [−9.072,−5.206] and
+10.483 mW at 690 nm in [+7.484,+13.020]. Guard holdouts pass.
Adding 100000 held counts rejects without changing either prediction.

可选 bands_nm 指定各带外区间的绝对真空波长范围，应互斥、覆盖全部
带外功率，并适用同一无损常折射率膜系。这些范围需另行标定。对每格
按 s、p 的全区间极值覆盖任意偏振。固定遮挡时对带权重和带内权重
分别仿射，故遍历两组拟合顶点的组合后再优化同一遮挡。中心光线扫描
用于选带。合成带外占比均为 2%，仅知上限时均未决，增加波段范围后
蓝、红分别判负和正。独立积分、监测留出和人为增加十万的负控均通过。

## Visible outside bands / 带外光在主仪器可见

Install from the repository, then use NumPy, SciPy and Node to replay
the [fixed synthetic design](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224275331).

```sh
python benchmarks/pupil_joint.py
python benchmarks/pupil_joint.py --export red | python -I -m os_photonics.pupil_joint
```

Use `pupil_joint.compare` with spectrometer, guard, same_distribution,
main_risk and guard_risk to fit counts only. For a film prediction
use `pupil_joint.solve` with the pilot and design of [pupil_color](pupil_color.md),
absolute bands_nm and band_panels as above. Give total alpha instead
of main_risk. The remainder after guard_risk is split equally between
main and pilot. Preserve the guard format. For the main instrument
use photon_anchor_nm, two mixture_axes, offsets_nm, source, kind,
fixed_shape, independent_poisson, simultaneous, unsaturated and frames.
Every main frame requires its own stable dark pair in guard format
and an outside_nm object, for example

```json
{"blue":[[285.12,290.88],[47.52,48.48]],"red":[[54.648,55.752],[478.17,487.83]]}
```

These are T then C response intervals per band, in nm of vacuum
wavelength times detection probability **including** analyzer selection
and **before** flat gain. Require a positive total response floor.
The bands must be disjoint, exhaustive together with the core, and
calibrated over wavelength, angle and polarization. Assume independent
Poisson counts, separate dark observations, simultaneous paired ports,
one normalized incident distribution, and arbitrary brightness by
setting. The common scalar mask acts on all colors. Do not use this
model for a rotating stop, overlapping bands or shared dark frames.

Stack two columns per core knot in mixture order, then one per outside
band in guard order. Duplicate the guard core calibration over the core
columns. Intersect ratio constraints from both instruments on **one**
unit power simplex using rational clipping. Independent response boxes
are an outer relaxation. Joint weights witness this interval model,
not a common wavelength or correlated calibration inside each band.
Held predictions are optical T/(T+C) before main gain and net guard
T/C. Only fit vertices enter them and the film. Sum all weighted
cell responses at each such vertex before optimizing the mask.
Vertex counts may grow rapidly as constraints and bands are added.

安装后用上面的命令复算。compare 只反演计数，solve 联合辅助光与膜系。
总风险先扣 guard_risk，余量平分给主仪器与辅助光。按示例为每个主
设置给出独立遮光帧、两路同步计数和每个带外区间的 outside_nm。
依次为 T、C 两路真空波长乘探测概率的界（nm），已含检偏选择，
未含平坦增益。总响应下界须为正。各区间互斥，连同带内覆盖所有
入射功率，标定须覆盖相关波长、角度及偏振。要求独立泊松计数，
各设置亮度可以变化，归一化分布与各色遮挡相同。

按结点依次放置两个偏振分量，再追加监测次序的带外功率份额。监测
带内列复制到各分量，两套仪器共同裁切一个单位功率单纯形。仅拟合
顶点参与留出预测和膜系传递，每个顶点先合并所有颜色再优化同一
遮挡。留出分别预测主仪器增益前的 T/(T+C) 和监测净 T/C。独立区间
可放宽实际标定相关性，见证只适用于该区间模型。顶点数可能快速增长。

| 2% line / 谱线 | Main share / 主份额 | Guard T/C / 监测 | Reference and bounds / 参考与界 (mW) |
|---|---|---|---|
| 480 nm | .33387 in [.33247,.33519] | .00649 in [.00604,.00697] | −7.287 in [−8.713,−5.433] |
| 690 nm | .30911 in [.30787,.31076] | .01049 in [.00976,.01128] | +10.483 in [+7.720,+12.760] |

Both use synthetic Poisson and blocked draws with the original rounded
pilot. Numerical quadrature and floating linear programs reproduce all
12 power endpoints within 1e−8. Adding a million counts to either held
T rejects in both cases with identical fit vertices. This uses exact
core analyzer axes. The original blind 1% result remains unresolved.

两组合成泊松抽样沿用原舍入辅助光。独立求积和线性规划复核全部
12 个功率端点，差小于 1e−8。分别增加两台仪器留出 T 一百万计数，
四次均拒绝，拟合顶点不变。带内检偏轴在此视为精确，原 1% 盲测仍未决。

### Science analyzer calibration / 科学光检偏标定

Optionally pass both `alignment` (see [roll](pupil_roll.md)) and
`visibility=[.975,.985]` to pupil_joint.compare or solve. The reference
contrast and science visibility are separate. Supply laboratory
mixture_axes and **instrument** analyzer_quv. Use the same roll and
scalar science visibility over all core settings. The outside_nm boxes
must already cover both effects. Without these options the analyzer is
given in lab coordinates with no additional contrast loss.

At each absolute roll θ from the reference fit, rotate the analyzer
Q,U components by +2θ and leave V unchanged. The T probability before
port efficiencies is (1 + visibility × rotated axis · state)/2.
Sweep endpoints and stationary points over all fit arcs, include both
visibility endpoints and pad each share by 1e−11. Relax correlations
for outer bounds only. Apply complementary shares to C before mixing
with the outside responses. The angle sweep uses floating point.

For a consistency check, use the midpoint of the first joint relative
arc plus the reference angle midpoint (zero if absent) and midpoint
science visibility. Refit all science and guard rows at this fixed
setting. Missing that one witness does not exclude every calibration.
An outer fit admitting the held rows then remains unresolved. An
incompatible held reference blocks acceptance. Never use the joint
angles to tighten the fit predictions.

可选同时给出独立参考 alignment 和科学光可见度 visibility。混合偏振
态按实验室坐标给出，科学检偏轴按仪器坐标给出。所有带内设置共用
方位和可见度，另给的带外响应区间须覆盖这两种变化。将轴 Q,U 按
正两倍方位角旋转，V 不变，再将轴乘科学光可见度。对拟合角弧端点、
驻点及可见度两端取极值，按 1e−11 扩宽份额，C 用互补份额。角度
采用浮点数。独立放宽只用于外界。另在首个联合相对角弧中点、参考
绝对角中点（缺省为零）、可见度中点检查共同见证。若外界允许但未找到
该见证则保留未决。参考留出失配会阻止接受，留出不收紧预测。

Run `python benchmarks/pupil_visibility.py` with NumPy, SciPy and Node.
The [new synthetic cases](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224402048)
use .98 visibility and independent Malus calculations. At +7° the
480 nm case gives −7.287 mW in [−10.167,−4.547]. At −12° the 690 nm
case gives +10.483 in [+5.852,+14.527]. Held main widths .0332 and
.0479 (rounded up) pass the .05 budget. Both altered reference holds
reject with unchanged fits. Assuming perfect +Q also passes both count
checks, so the counts alone cannot validate registration.

新合成数据采用独立马吕斯定律求积，可见度 .98。+7° 蓝与 −12° 红
两例均判对，主留出宽度小于 .05。分别污染参考留出后均拒绝，拟合不变。
误设为理想 +Q 同样能解释两组计数，因此计数本身不足以验证配准。

### A common projection can conceal the sign / 共同投影可隐藏符号

For a fixed illumination model, `os_photonics.pupil_alias.enclose`
accepts the following arguments in Python or as JSON on stdin via
`python -m os_photonics.pupil_alias`.

```json
{
  "masses": [0.7,0.2],
  "apparent_q": [0.25,-0.25],
  "projection": [-1,1],
  "response_W": [[-0.01,0.01],[0.03,-0.01]],
  "fixed_W": 0.001
}
```

Assume every polarization-sensitive measurement depends on each
component's signed mixture q only through the same kq, with known
nonnegative component power fractions (omit zeros). For example, for
lab ±Q and an instrument +Q analyzer, k is visibility times cos(2θ).
One component may also denote two opposite polarization profiles
with identical total spectrum. All other responses and the scalar
mask must remain fixed. Supply the exact apparent kq per component
as a hypothesis, a closed projection interval, signed residual watts
for each of its ± pure states **per unit fraction**, and a fixed
contribution in watts. These are model inputs, not estimates from
noisy counts. Additional independent Stokes projections may break
the equivalence.

At nonzero k, physicality requires |k| at least the largest absolute
apparent value. On each remaining interval the observable is affine
in 1/k. At k=0 all apparent values must vanish, and independent q
values may span [−1,1]. The rational extremizers preserve the same
apparent data. The returned residual interval is a hull, possibly
over disconnected alternatives. Optical coefficients supplied as
decimals retain their original numerical uncertainty.

若所有偏振观测仅通过同一个 kq 依赖各分量的有符号混合量 q，则不同
标定与光源可能给出完全相同的读数。以实验室 ±Q 和仪器 +Q 为例，
k 为可见度乘两倍方位角的余弦。分量也可代表总光谱相同的两种反向
偏振分布。给出固定功率份额、假设的精确表观 kq、投影区间、单位
份额两种纯态的余量及固定贡献（瓦）。要求其余响应及遮挡不变。
按物理约束 |q|≤1 分段，非零 k 时对 1/k 仿射，零投影须单独处理。
输出为包络和有理数极值见证，不能反推带噪计数已确定这些表观值。

Run `python benchmarks/pupil_alias.py` for the [selected synthetic
counterexample](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224500498).
The 690 nm fraction .005 and roll 35° were chosen using prior nominal
film results. At .98 visibility the negative wing core gives −2.593 mW.
An ideal analyzer with reduced incident polarization gives +1.450 mW.
The largest normalized mean difference is 2.23e−16 or less. Both pass
the same main and guard count checks. The separate angle reference
excludes ideal registration. Even so, the calibrated optical interval
[−15.879,+7.861] mW remains unresolved. Assuming an ideal analyzer
without the reference also leaves [−12.018,+14.985] mW unresolved.

该合成反例按先前膜系结果选取 690 nm 占比 .005 和 35° 方位。原光源与
理想检偏器下偏振减弱的光源分别给出 −2.593 和 +1.450 mW，主仪器和
监测归一化均值最大差不超过 2.23e−16。独立参考排除理想配准，但两种
解释各自的计数反演余量区间仍跨零。

## Offline paired records / 双仪器离线原始记录

Run the [synthetic intake study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224558523)
after installation. No device, network or third-party packages needed.

```sh
p=examples/pupil_counts
python -I -m os_photonics.pupil_records "$p/plan.json" "$p/calibration.json" "$p/frames.csv"
python -I tests/pupil_records.py
```

Or use `pupil_records.audit(plan_path, calibration_path, counts_path)`.
The report retains input byte digests, parsed plan, calibration and
CSV records. It may contain private data. Keep originals offline.
When accepted for analysis, replay via `pupil_joint.compare(**report["request"])`.
This checks count compatibility only.

1. Use the [calibration](../examples/pupil_counts/calibration.json)
   format for both instruments, including names, first invalid codes
   and settings in the joint model's units. Retain evidence for the
   common spectrum, independent calibration acquisitions, detector
   response bounds, illumination, clock and photon statistics.
   Optional alignment and visibility belong at calibration top level.
2. Before acquisition assign unique open and blocked IDs to each pair
   in the [plan](../examples/pupil_counts/plan.json), with the same
   setting, an integer science duration in ns and a positive integer
   dark multiple. Pin the raw calibration file bytes with
   `hashlib.sha256(Path(path).read_bytes()).hexdigest()`. The digest
   detects changes against a retained plan. It cannot establish
   authorization, chronology, independence or calibration accuracy.
3. Preserve unsigned uncorrected T,C in the [CSV](../examples/pupil_counts/frames.csv).
   Start and duration must match across ports, using one clock and
   nonoverlapping integrations per instrument. Different instruments
   may run concurrently. Equal recorded timestamps need independent
   synchronization evidence. Use sat_T and sat_C false only if verified.
   Keep related exposures in the same acquisition group. Groups must
   not cross fit, held or calibration boundaries. Unknown backgrounds,
   corrected analog levels or drifting spectral shape do not qualify.

Malformed files or plans raise errors. Record defects block fitting
with line numbers and unresolved status. Identical repeated counts
with distinct timestamps may be genuine. Synthetic rounded means at
2% outside yield [1.9714%,2.0288%], covering held main .5 and guard
.01098. Adding 100000 to held guard T rejects with unchanged predictions.

按上述命令离线读取计划、标定、原始计数。只检验计数模型。计划预先
绑定标定文件字节摘要、独立遮光与科学帧 ID、设置、拟合或留出用途、
整数纳秒曝光和正整数遮光倍数。两仪器使用同一时钟，每台仪器内曝光
不可重叠，双路起始和时长相同。须另有同步、独立泊松计数、稳定暗场
和固定谱形依据。保留未扣暗场的整数，确认未削顶才能填写 false。
相关采集同组，禁止标定、拟合、留出间复用。报告保留原始字段和行号，
可能含私有数据。摘要不能证明许可或独立性。结构错误抛异常，记录
缺陷阻止拟合。合成 2% 带外功率得到 [1.9714%,2.0288%]，两项留出
均覆盖。监测留出 T 增加十万后被拒，预测不变。

### Choosing a distinguishing exposure / 选择区分观测

For two specified families, call
`os_photonics.pupil_design.design` with a fixed list of settings,
candidate instrument axes [Q,U] and a conditional misclassification risk.
Use `classify` on **one new pair** at the selected command. Both also
accept JSON on stdin via `python -m os_photonics.pupil_design`.

```python
from os_photonics.pupil_design import design, classify

base = dict(core_count=10000, visibility=[.97,.99], roll_deg=[[-2,2]],
            extra_T=[90,110], extra_C=[130,160])
study = dict(settings=[dict(id="wings", hypotheses=[
    dict(base,q_u=[.5,.1]), dict(base,q_u=[-.4,.1])])],
    axes=[[1,0],[0,1]], risk=.01)
best = design(**study)["selected"]
if best:
    result = classify(**study,setting_id=best["id"],axis=best["axis"],T=7500,C=2740)
    print(result["status"],result.get("index"))
```

Use equal conditional core efficiencies and equal port gains. For each
setting and family give the expected total detected core count and its
normalized photon-weighted laboratory q_u after the common spectral
filter. Specify hard absolute roll arcs in degrees and visibility
bounds. extra_T and extra_C are hard bounds on **mean** background and
outside counts combined, valid at all candidate axes. Uncertain
brightness relative to those backgrounds needs separate treatment.

Project each candidate over both roll and visibility ranges. For
core total S and core share f the probability for raw T is
(Sf + extra_T)/(S + extra_T + extra_C). Rank by the distance between
closed probability intervals, taking the first maximum. Overlapping
intervals give zero. For positive gap g use the midpoint between the
closest endpoints. Conditional on total N, independent Poisson counts
give a binomial draw. On either side the one-sided Hoeffding bound is
exp(−Ng²/2). Below the required total abstain. This is a conditional
two-family discrimination guarantee under the numerical bounds.
It excludes calibration risk, repeated selection on fresh data and
models outside both families. It does not resolve every film decision.

候选设置需满足带内两路条件效率相同、增益相等。分别给出两个假设的
预计带内总计数、按滤光后光子加权的实验室 q_u、绝对方位角弧和
可见度界。extra_T 和 extra_C 是覆盖所有候选轴的背景及带外计数
均值之和的硬界。按原始 T 概率区间的最小间距排序，选择最大者。
仅用选定后的新计数。给定总数，独立泊松通道服从条件二项模型，
以最近端点中点判别，两侧各按单侧 Hoeffding 界控制风险。间距为零
或总数不足则未决。仅限两个已给假设，不能覆盖标定错误和其他模型。

Run `python benchmarks/pupil_design.py` for the [fixed synthetic
comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224641469).
Among 12 commands the zero-based filter 5 with +U yields gap .20461
and minimum total 220 at .01 conditional risk. A 1001-point roll
sweep with independent Malus integration agrees within 1e−10. Both
fresh draws classify correctly. Adding the new actual observation
as fit after the earlier study excludes the ideal model but leaves
the calibrated film interval [−12.498,+.780] mW unresolved.

上述合成试验在 12 个候选中选中滤光设置 5（从零编号）及 +U 轴。
概率间距 .20461，风险 .01 时至少需 220 个计数。新抽样两次均判对。
事后加入实际假设的新增拟合帧可排除理想模型，标定后膜系余量仍跨零。

### Preserving shared calibration / 保留共享标定相关性

With alignment and visibility, optionally set
`calibration_grid=[4,2]` in pupil_joint.compare or solve. Divide
each fitted roll arc into four parts and visibility into two.
The default [1,1] keeps the original combined outer bound. Fix the
grid before interpreting new results. Each subbox applies to **all**
analyzer frames. Fit their power polytope together, retaining every
nonempty fit box even if a held row later fails. Predict each held
share within the same box as its power vertices, then take the hull.
The film transfer uses all distinct vertices across the union. No
single preferred box is selected. The fixed joint trial for acceptance
is unchanged. The relaxation may still lose correlations inside each
box and the angle step remains numerical.

The same count intervals enter all boxes. This is a subdivision of a
calibration uncertainty set, not repeated independent observations.
The cost grows with the number of boxes and surviving vertices.
For more than four components the clipper works on primitive integer
rays, using incident vertices of common tight faces to identify edges.
Only final rays are normalized to unit rational weights.

有独立配准和科学可见度界时可选 calibration_grid=[4,2]，把每个拟合
方位弧分四段、可见度分两段。缺省 [1,1] 保留原统一外界。每个子区间
同时约束所有检偏设置，保留所有有解的拟合区域。留出按同一区间的
顶点预测后再取包络，不能用留出筛选拟合区间。膜系采用全部不同
顶点。仍以原固定共同试点检验接受条件，子区间内仍可能放宽相关性。
各子区间复用同一计数区间，不增加独立观测次数。计算量随区间和
顶点数增加。超过四个分量时用整数射线裁切，最后才归一为有理数。

Run `python benchmarks/pupil_boxes.py` for the
[fixed numerical comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224710088)
on the same augmented 35° observation. This is a post-hoc analysis.

| Roll × visibility | Residual mW / 余量 | Held main share / 主留出 |
|---|---|---|
| 1 × 1 | −12.498 to +.780 | .39933–.46448 |
| 2 × 1 | −8.889 to −.008 | .41116–.45585 |
| 4 × 1 | −6.566 to −.582 | .41955–.44840 |
| 4 × 2 | −6.390 to −.663 | .42042–.44769 |

Every interval covers −2.59346 mW and each held main range covers
.43543. For three support directions per polytope, floating LP extrema
agree within 1e−8. Separate active-set enumeration matches all exact
vertices in the five-component degeneracy tests. The original 1 × 1
decision remains unresolved.

同一组 35° 增补数据的事后分析。逐步细分后各界均覆盖 −2.59346 mW
和主留出份额 .43543。每个区域三个方向的浮点线性规划极值差小于
1e−8，五分量退化测试与独立有理数枚举一致。原单区间判定仍为未决。

### Add a raw pilot for film transfer / 接入辅助光原始记录

After installation, with NumPy, SciPy and Node, export two complete
synthetic examples to **new** directories 32 and -36 under the chosen
parent. Replay either using only the installed package.

```sh
python benchmarks/pupil_transfer.py --export transfer
p=transfer/32
python -I -m os_photonics.pupil_records "$p/plan.json" "$p/calibration.json" "$p/frames.csv"
```

For an optical decision include a third instrument named by the
`pilot` role in both plan and calibration. Assign every pilot pair to
fit and identify an active or clear [pilot pattern](pupil_counts.md).
Supply the same calibration across pilot patterns via unit_ratio and
optional panels. Map raw T to signal, C to reference and supply each
blocked pair on the same clock as the two other instruments. Explicitly
declare common_geometry, shared_ratio and linear_poisson in the plan.
The main and guard must share a distribution. The pilot illuminates
the same stop and need not share the science spectrum.

Replace main_risk by total alpha. Allocate guard_risk first and split
the remainder equally between main and pilot. Include the optical
inputs to pupil_joint.solve in the calibration's optics object, which
pins the assumed pattern geometry, spectral supports and numerical
grid. Independently confirm that the commanded patterns match the
design and optical transfer. The software cannot verify what an
instrument displayed. Replay via pupil_joint.solve when entry equals
solve and pupil_joint.compare for the two-instrument entry compare.
A report with input defects provides neither a request nor a result
for physical interpretation.

第三台仪器按 pilot 角色加入计划与标定。辅助光设置映射至实际图案，
所有辅助光帧用于遮挡拟合。T 为信号，C 为参考，每帧须有配对暗场。
计划明确共同几何、跨图案共用响应比及线性泊松假设。主分光仪与带外
监测仪共用入射分布，辅助光照射同一遮挡但可用不同光谱。以总风险
alpha 代替 main_risk，扣除 guard_risk 后平分余额。标定文件 optics
固定光学参数及离散设置，实际显示图案须另行核实。三仪器时 entry 为
solve，双仪器时为 compare。上列命令导出完整合成样例，需用新目录。

The [new synthetic transfer](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224793731)
uses asymmetric spectral heights and fresh Poisson draws including
both pilot pairs. Raw replay matches the direct count requests.
The independent characteristic-matrix residuals change by less than
1e−10 W under reference refinement. At +32° with .4% red, −5.387 mW
falls in [−8.827,−3.078]. At −36° with 1.4% red, +3.350 mW falls in
[−.722,+5.925]. Both cases cover all three held readings and meet
width goals. Only 1/2 resolves the sign. A changed clock on a pilot
dark prevents inference in both.

新合成试验采用非对称谱形，含辅助光的三台仪器均重新泊松抽样。原始
记录重建的输入与直接计数一致，独立特征矩阵参考细化差小于 1e−10 W。
两例均覆盖三类留出且宽度达标。+32°、红线占 .4% 时判负，−36°、
红线占 1.4% 时未决，判号仅 1/2。篡改辅助光暗场时钟均阻止拟合。

### Where the residual interval comes from / 余量区间拆分

A pupil_joint.solve result with optical endpoints now includes each
extremizing power vertex index, the corresponding zero-translation
mask bound and component responses before the stop. Use the **nested**
result from pupil_records.audit when reading a three-instrument capture.

```python
from os_photonics.pupil_attribution import compare

budget = compare(result=result,source="independent characteristic matrices",
    kind="numerical",weights=reference_fractions,component_W=reference_watts,
    survival=.95)
print(budget["lower"]["increments_W"])
```

Supply decimal fractions totaling one with positive total core power
and one signed residual in watts for each pure component at full
incident power **before** masking. Use fit vertex order (two states
per knot, then outside bands). The reference mask has the same
spatially uniform survival at every wavelength. The helper accepts
synthetic, analytical and numerical references and JSON on stdin via
`python -m os_photonics.pupil_attribution`.

At each endpoint start with this reference. Substitute the fitted
band powers while preserving the reference proportions within the
core. Next use the vertex core shape including polarization. Then
replace the reference optical coefficients by their numerical bounds,
first inside and then outside the knots. Replace uniform survival by
the pilot-constrained bound at zero translation with the same power
vertex. Finally restore the translation allowance including any passive
cap. Re-optimize over pilot gain panels at the fixed vertex. The signed
increments telescope to the reported endpoint. They depend on the
order. They are neither independent uncertainty estimates nor evidence
that any one film or mask attains the bound.

从三仪器审计报告取内层 result。按每个结点两种偏振、再接带外波段
的次序给出功率份额（十进制之和为一）、各纯态承受全部入射功率时
遮挡前的余量（瓦）和统一存活率。在每个极值顶点先换各带总功率，
保持带内相对分布，再换带内谱形与偏振，随后依次代入带内、带外光学
界。固定该顶点，换为零平移的辅助光约束遮挡，再恢复平移与被动上限。
各步有符号增量之和可重建端点。分解依赖顺序，不能当作独立方差或
可由真实器件同时达到的误差。

Run `python benchmarks/pupil_attribution.py transfer` on the export
above for the [fixed analysis](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224885349).
Every unit response changed by less than 1e−10 W on quadrature refinement.
All four endpoints reconstruct to 1e−12 W. Signed increments below
are rounded in mW.

| Case | Bands | Core shape | Core optics | Outside optics | Mask | Registration |
|---|---:|---:|---:|---:|---:|---:|
| +32° low | −.211 | −2.388 | −.377 | −.022 | −.168 | −.273 |
| +32° high | +.232 | +1.146 | +.439 | +.029 | +.078 | +.384 |
| −36° low | −.558 | −3.042 | −.360 | −.075 | −.018 | −.018 |
| −36° high | +.568 | +1.172 | +.440 | +.098 | +.113 | +.183 |

For −36° the first two changes already move the lower estimate
through zero from +3.350 mW. The original sign score stays 1/2.
对 −36° 下界，从 +3.350 mW 出发前两项就已跨零。四个端点重建差
小于 1e−12 W，原判号仍为 1/2。

### Correlated response changes / 双仪器相关响应漂移

Add drift to pupil_joint.compare or solve, for instance for two
frames on each instrument

```json
{
  "source":"synthetic linear calibration",
  "coordinate":[-0.04,0.04],
  "main":{"a":1,"b":-1},
  "guard":{"c":-1,"d":1},
  "panels":8,"shared":true
}
```

Provide the hard range of one dimensionless coordinate d and a
calibrated slope s for every open frame ID. Multiply expected net T
counts by 1+s d, including outside light, before adding dark. The
factor must be positive and multiplies any existing gain ratio.
Keep C, pilot, alignment and any separate marker readings unchanged.
This models a scalar response drift with known relative sensitivities.
It cannot bound arbitrary color or intensity dependence. Held science
shares and guard ratios remain **before** drift and flat gain.

Split the range into equal intervals and relax the factors separately
within each. Propagate the union of all fit-feasible power vertices.
Test the same d at a panel midpoint across all frames for a joint
witness. trial_drift gives its exact rational value. The outer_status
in drift_panels refers only to the relaxed model. A missed midpoint
without a proof of exclusion leaves an unresolved result. For a
control use shared=false and panels=1 to allow each factor to change
independently. This control gives no common drift witness.

给定无量纲公共漂移 d 的硬界和每个开光帧的斜率 s，暗计数加入前将
T 净计数期望乘以 1+s d，包括带外信号并保留原增益。C、辅助光、
角标定和独立参考不变。留出仍报告漂移和增益前的量。不能由此约束
任意谱响应或强度依赖。等分区间，在区间内放松各帧增益，传播全部
拟合可行顶点。outer_status 仅指放松结果。仅公共中点可同时重放全部
计数才报告见证 trial_drift。中点未命中不能判定失配。令 shared 为假、
panels 为一可作逐帧独立的对照，此时没有共同漂移见证。

Run `python benchmarks/pupil_drift.py` after installation for the
[synthetic alternating-gain test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225854363).
At 2% outside power, a single panel gives the right conditional signs
but no shared witness (0/2). Four and eight panels each give 2/2.
At eight, the two intervals are [−10.645,−4.982] and [3.549,13.588]
mW. The common witnesses at .015 and −.015 also pass direct net
brightness checks using Gaussian quadrature. Fixed zero fails the
blue fit and red held comparison. Free drift admits both.

合成交替增益试验中带外占 2%。单段虽有正确条件符号，仍无共同见证，
保留 0/2。四段和八段均 2/2。八段见证 .015、−.015 通过独立高斯积分
和净亮度复核。固定零漂移时蓝线拟合失败、红线留出失败，逐帧放松
则两例相容。

### Four-instrument raw counts / 四仪器原始计数

```sh
python benchmarks/pupil_capture.py capture
python -I -m os_photonics.pupil_records capture/plan.json capture/calibration.json capture/frames.csv > audit.json
```

Use a fresh output directory. Add marker to the spectrometer, guard
and pilot schedule, with separate open and dark records under the
same clock, a distinct instrument name and independent calibration
acquisitions. Keep fitting and held acquisition groups disjoint.
Set stationary_line and independent_marker in the plan, assign
marker_risk **in addition to** alpha, and give the calibration a
transfer_source and hard marker_minus_center_nm interval. Store
marker source, marker_nm, optional profile or mixture and each setting's
gain_ratio and absolute efficiency table under instruments.marker.
Use source_interval_nm in the main spectrometer and T_curve/C_curve
per setting in place of a fixed photon anchor and relative responses.
An optional calibration drift object applies to the main and guard
only. The entry marker_solve replays through pupil_marker.solve.
The digest binds the supplied calibration bytes. Physical independence
and the validity of the transfer must still be established separately.

在新目录运行上述命令。为主分光、监控、辅助光计划增加独立参考仪器，
沿用相同时钟和逐帧暗场规则，仪器名称须不同，拟合与留出采集组分离。
计划声明谱线稳定、参考独立，在 alpha 之外另分配参考风险。标定给出
传递来源、参考减源中心的硬界、参考位置先验、线形、各设置增益与绝对
响应表。主分光仪使用中心区间和绝对曲线。漂移只作用于主分光及监控。
按 marker_solve 入口调用 pupil_marker.solve。摘要核对输入标定文件，
独立性及标定有效性仍须另证。

In the [synthetic four-instrument replay](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225946379),
32 raw records recover the same request and [−8.652,−2.574] mW
interval as the first unknown-shape case. All seven input defects
prevent inference. The .005 nm marker width failure still applies.
合成回放从 32 条记录恢复同一请求与余量。七项输入故障均阻止推断。
参考线位置宽度仍超限。

### Power and polarization moments / 功率和偏振谱矩

Pass an optional moments object to pupil_joint.compare or solve,
or as calibration metadata in pupil_records. For example

```json
{
  "source":"hypothetical core characterization","scale_nm":24,
  "limits":[
    {"component":"I","order":1,"interval":[-0.02,0.02]},
    {"component":"Q","order":2,"interval":[-0.1,0.1]}
  ]
}
```

Let x be the wavelength offset from the source anchor divided by
scale_nm. Each interval bounds the integral of x to the specified
power times the incident spectral Stokes component, divided by
total in-band core power. Use the same laboratory Q,U,V basis as
mixture_axes. Orders 0 through 5 are supported. The second I moment
is about the anchor, not necessarily the centroid. Use **power**
moments, before analyzer, photon weighting or masking. The absolute
wavelength of the anchor may change, but the limits must then
remain valid relative to it. These are independent hard bounds.
The count risk does not cover an erroneous prior.

On each side of a normalized triangular hat the fractional distance
t from the peak has density 2(1−t), giving the m-th moment
2/((m+1)(m+2)). Weight sides by length. Use pupil_moments.coefficients
to obtain per-component intervals in vertex order. Multiply by
unknown core power before clipping. Outside coefficients vanish.
When no core is present these homogeneous constraints are vacuous.
Keep inspecting band_fractions before interpreting normalized data.

通过 moments 声明独立硬界，计数风险不含标定错误。以相对中心偏移除以
scale_nm 得 x。约束 x 的指定次幂乘入射谱斯托克斯分量的积分，再除以
带内总功率。支持 0 至 5 阶，实验室偏振基与 mixture_axes 一致。I 二阶
矩关于源锚点，未必关于质心。使用分析器、光子换算和遮挡之前的功率。
若中心移动，标定仍须对相对偏移成立。每个三角基分两边按长度加权，
峰值起算的归一距离密度为 2(1−t)。乘回带内总功率后约束公共顶点，
带外系数为零。无带内功率时约束自动满足，解释前检查带内功率下界。

Run `python benchmarks/pupil_moments.py` for the [synthetic
sensitivity study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226054874).
At −36° with 1.4% red, I orders 1 and 2 leave [−.722,5.925] mW.
Adding Q orders 0,1,2 gives [1.844,4.917] mW. Both cover 3.350 mW
and both held readings. The .002 radii are assumed around known
synthetic moments. Shifting the mean by .30 rejects the fit. The
original sign score remains 1/2.
合成敏感性试验给已知谱矩假定 .002 半宽。仅 I 的前两阶不能判号，
再加 Q 的 0 至 2 阶可判正。两例均覆盖参考与留出。均值偏移 .30
则拒绝拟合。原判号仍为 1/2。

An [installed moment ambiguity example](pupil_moments.md) gives
two distinct spectra with identical low-order Q moments.
[离线谱矩退化算例](pupil_moments.md)给出低阶 Q 矩相同的两种不同谱。
