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

## Joint thickness and extinction / 厚度与消光系数同时未知

With method="taylor", optionally supply
`extinction={"stage":1,"range":[0,0.1],"resolution":0.0002}`.
Use a positive real scalar n for this layer. The unknown dimensionless
imaginary part k of n+ik is nonnegative and constant across rays,
wavelengths, products and stages after deposition. Each output box
pairs range_nm with k_range. Retain the pairs when propagating errors.
The split uses the largest width divided by its coordinate resolution.
The third Taylor coordinate now tracks k after deposition. Only the
widest reference thickness keeps a signed coefficient then. Extra
thickness radii enter the remainder. The cover may overestimate the
feasible set, particularly at budget exhaustion.

对上例改用实部 2，k 未知，预算 8192 个盒。独立 Airy 公式验证下列
三对参数均落在同一 600 nm 的 T 和 R 误差区间内。

| 厚度 nm | k | T600 | R600 | T530 |
|---:|---:|---:|---:|---:|
|40|0.0541|0.720054|0.224456|0.686643|
|110|0.0300|0.719957|0.224311|0.808125|
|190|0.0144|0.719534|0.223895|0.615517|

再加入 530 nm 的 T=0.808125252369361 ±0.001，保留厚度外界
[109.814,110.230] nm。见证片 A530 仅作留出，未参与剪枝。
若 A 由相同的透射读数推导，则不能当作独立验证。该判断依赖
两个波长共享 n 和 k 的合成假设，未验证真实材料色散。

## Choosing the next reading / 追加测量

Run `python examples/growth_probe.py`. Optionally supply
`plan={"stage":1,"count":1}` and absolute errors on all probe rows.
Project retained boxes onto reference thickness of the indicated layer.
Use the same worst-pair criterion as [feasible](feasible.md) for the
disjoint connected components of that projection. Touching intervals
are merged. All possible boxes count even when no box is fully inside
a component's fit constraints. Groups report the number of fully
inside boxes and the predicted readout intervals including probe
error in probe_ids order. The regular predictions exclude readout
error. A positive margin separates groups within the model, without
resolving ambiguity within a group. Coarse boxes can merge groups
or hide separation. No design is returned for an excluded fit.

在上例的两个 600 nm 拟合读数之后，仅用候选设置做选择。每个候选
由中心及其左右各 2 nm 的三个离散分量等权组成，误差 ±0.005。
八选一时，700 nm 的最小间隔约 0.10081。再生成该通道合成透射，
回代后用 530 nm 透射留出检查。若误差为 ±0.06，当前外界无法
保证任一候选单独区分。这里没有连续狭缝、杂散光或未知色散。

## Dispersive witness / 色散见证片

For a source-labelled table of passive n,k replace the scalar layer n
with that table and set `extinction={"stage":1,"mode":"scale",
"range":[0.25,3],"resolution":0.025}`. The shared dimensionless
coordinate k_scale_range multiplies the interpolated imaginary part
at each ray. The real part is fixed. This conditional model is useful
for stress testing over the stated band. It does not enforce causal
dispersion or identify a fabrication mechanism.

运行 `python examples/oxide_witness.py`。由 [表中来源](../examples/oxide_indices.json)
的 Ta₂O₅ 光学常数合成 110 nm、k 倍率 1.25 的样本。独立 Airy
公式给出 600 nm 的 R=0.218957、T=0.760633。按上例通道和误差
从 500、550、600、700 nm 四个中心选一，700 nm 的最小间隔约
0.1421。在读出增益精确为 1 时，加入该读数后固定原 k 曲线的模型被排除，允许倍率变化
得到 [1.0449,1.4317]，厚度 [109.814,110.147] nm。另留出 530 nm
三线读数 0.876872，预测外界 [0.8710,0.8832]。这里只对合成
读数作条件推断，没有测量新样品或推翻原资料。

## Common monitor gain / 共同读出增益

Set gain_range to a positive pair and apply_gain=true on each affected
row, including at least one fit row. The observed ratio is g times the
physical power fraction plus bounded additive error. Unmarked rows
remain physical. Only use this option if a single multiplicative factor
is justified by the reference and readout chain across those settings.
An apparent ratio can exceed unity. No dark offset or detector saturation
is modelled.

For each optical box intersect the original gain interval with all fit
constraints g×upper ≥ observed minimum and g×lower ≤ observed maximum.
Keep the paired gain_range with the box. Use it for affected probes,
planning and holdouts. These necessary conditions can still overestimate
feasibility. The inside flag requires the entire original gain range to
fit, so a feasible subset may have status possible.

同一脚本用原始消光曲线、110 nm 和 g=0.996 作独立反例。600 nm
的 T、R 偏差约 0.000111、0.000001，700 nm 和留出 530 nm 的 T
偏差约 −0.001308、+0.004303，均未越界。增益在 [0.97,1.03] 时
不能排除原曲线。独立标定若能限制到 [0.999,1.001]，厚度分辨率
0.01 nm 时原曲线再度被排除。该标定范围仅为假设。增益可随通道
独立变化时不能套用这个结论。

## Consequence for a product / 成品吸收判定

The final section of the same example changes the substrate to 1.52,
uses thickness scale [0.99,1.01], and predicts physical absorption at
532 nm, 45° external incidence from air. No monitor gain is applied to
the product. At 1 mW incident on the film the following numbers are in
µW. They equal thermal input only under complete local thermalization.

| 条件 | 名义 110 nm，s | s 外界 | s/p 比例未知时的外界 |
|---|---:|---:|---:|
| 表中 k，增益 [0.97,1.03] |27.021|[24.35,29.71]|[24.35,33.91]|
| k 倍率待拟合，增益固定为 1 |33.636 (倍率 1.25)|[25.08,41.73]|[25.08,47.82]|

独立特征矩阵检查两组具体参数在名义厚度与厚度倍率端点的 s、p
吸收。假定吸收上限 30 µW，第一组在已知 s 时的外界满足要求。
同样能通过见证片读数的第二组已有明确超限例。即使第一组成立，
纯 p 名义值也有 31.795 µW。两种模型分开给出，未包含增益和 k
同时任意漂移的情形。没有横向功率分布或温升预测。

## Joint uncertainty and numerical refinement / 联合不确定度与数值加密

On either specimen set scale_parts (integer 1 to 64, default 1) to
subdivide its scale_range uniformly. Evaluate each **closed interval**
for the entire observation, then take the hull. This is not a point
scan. Work scales with the number of parts. Keep the same physical
tolerance and check refinement separately from measurement error.

在同一算例最后，同时放开读出增益和消光倍率。增加 500 nm 的
R、T 两个单色读数（各 ±0.001，共用增益），仍留出 530 nm。
厚度分辨率 0.06 nm，消光倍率分辨率 0.025。成品倍率始终
[0.99,1.01]，只改变计算分段数。1 mW 下未知偏振的吸收外界
从一段 [28.21,44.86] µW 到四段 [30.21,43.30] µW、八段
[30.31,43.21] µW。独立矩阵检查生成参数在每段边界上的值。
有具体可行解，且细分后整个外界下限高于假设的 30 µW。
这是当前合成模型内的超限判断，约 0.3 µW 的间隔没有包含
折射率实部误差、杂散光或材料模型误差。不能据此判定实物。

## Reflection against a phase reference / 反射相移监测

With method="taylor", a row may specify quantity="fringe",
reference_plane="substrate" and phase_rad in [−2π,2π]. Equal coherent
input powers, ideal 50:50 output combiner, unit reference amplitude.
At each ray use the tangential electric reflection amplitude r at
the top of the film, external normal wave number
kz = 2π n_in cos(angle)/λ and total physical film thickness D.
Normalize one port to the total two-arm power **before reflection**.

    F(θ) = |r exp(−2i kz D) + exp(iθ)|² / 4
    F(θ) + F(θ+π) = (1+R)/2

The substrate entrance plane stays fixed as the stack grows towards
the source. Removing incident medium subtracts phase in both passes.
A spacer matched to that medium must leave F unchanged for any thickness.
Average mutually incoherent rays after forming each interference signal.
Assume calibrated phase common across rays relative to that plane,
perfect mode overlap and no additional polarization rotation.
Unknown phase, substrate motion or partial coherence require other models.

运行 python examples/growth_probe.py。仍用 600 nm 双功率读数，
四个候选参考相位 0、π/2、π、3π/2，每个读数误差 ±0.005。
任取单个均无法保证区分，选择 π/2 与 π 后最小间隔约 0.05354。
由独立 Airy 公式生成 0.541359、0.279233 两个读数，只余 110 nm
附近，另用 530 nm 留出。若生成时忽略两程参考面修正，误给
0.168594、0.498889，将导致错误排除所有解。

### Moving reference / 有限曝光下的参考镜

Optionally supply reference_motion on a fringe row, using the
[piston](piston.md) history_s_nm, source, clock, frame, positive,
window_s, interpolation and optional motion_bound. Assume a separate
normally reflecting reference in vacuum and synchronized rectangular
exposure. Use each ray's own wavelength. The sample is stationary
throughout the exposure. No offset search here. Missing coverage
or unspecified intersample motion rejects the request. Without this
field the reference is stationary.

With S = r exp(−2i kz D) and C the time average of exp(4πiz/λ)
in the reference arm, use

    F = (1+R+2 Re[S conj(C exp(iθ))])/4

Keep the reference intensity even when C vanishes. A bounded
acceleration propagates the piston coherence disk through the cross term.

同一脚本加上 0 至 1 s 一整周期三角波，600 nm 下 ±75 nm 对应
C=2/π，两次读数的最小间隔仍有约 0.03017。±150 nm 对应 C=0，
任一相位都得到 (1+R)/4，双读数不能排除薄膜的低厚度分支。
两种运动平均位移均为零。镜位移正向远离分束器，参考光相位增加。

For a calibrated gate common to the two arms, add gate to
reference_motion as in [piston](piston.md). Normalize by gated input
energy. At ±150 nm and 600 nm in the example, a synchronized triangular
transmission [0,1,0] changes C from zero to i/π. The selected phase pair
now has a margin of about 0.00971 **at the prescribed error**.
曝光能量减半，实际读出误差可能增大。该比较没有假设光子噪声不变，
应按新曝光给定误差后重新判断。

## Finite count budget / 有限计数预算

Run `python examples/growth_probe.py`. The additional test freezes
the selected 0 and π/2 phases before forming two synthetic raw counts.
The complex gate factor i/π rotates each static cross term to the next
quadrature and divides it by π. The mean reference count at unit
throughput is also **halved** by the gate. With 100 ungated reference
counts, the low-thickness branch remains possible. At 10⁶ only the
higher branch remains in this control. Counts are rounded expectations,
not draws or hardware readings. This comparison is not a probability
of choosing the right branch.

Use `python -m os_photonics.count_limits` with one JSON object on stdin,
or import solve from that module.

```json
{"source":"synthetic example","kind":"synthetic","linear_poisson":true,
 "alpha":0.05,"frames":[{"id":"port","count":0,
 "scale_counts":[100,100],"dark_counts":[0,0]}]}
```

Specify a fixed family of raw integer counts. For each frame assume
a Poisson mean dark + scale × F, F∈[0,1]. Give hard bounds on the
**expected** dark and unit-throughput counts, including gate and
exposure. A noisy reference reading alone is not a known mean.
No saturation, pileup, multiplication noise, analog offsets, background
subtraction of the raw count, threshold drift or adaptive stopping.
Do not reuse frames that selected the settings. Keep source, calibration
and the fixed family with the record.

For N frames invert the Poisson exponential tail bound
n log(n/μ)+μ−n ≤ log(2N/alpha) for each mean μ, taking the first term
as zero for n=0. Each tail has failure probability at most alpha/(2N).
The union bound does not require independence among frames. Map the
result through the nuisance intervals, retaining null for an empty
intersection. A zero count in the example gives an upper limit
log(40)/100. The script also sums Poisson probabilities directly.
Growthcover treats supplied limits as fixed sets. Their simultaneous
coverage is conditional on the count model, independently established
calibration bounds and validity of the optical assumptions.

按预先选定的帧族同时控制计数误差。输入原始整数，暗计数和满量程计数
给出均值范围。统计覆盖不能当作硬件保证。示例只对新增的两帧应用
联合置信区间，原先的膜系功率测量仍使用给定绝对误差。

### Noisy simultaneous monitor / 同步参考也有计数噪声

For a paired acquisition the frame itself can instead be

```json
{"id":"comparison","count":100,"reference_count":4,
 "unit_ratio":[50,50],"independent_dark_free":true}
```

Require simultaneous independent raw Poisson channels, negligible
background, linear operation, common flux and one known interval for
g, the expected signal/reference ratio at unit optical throughput.
These assumptions must hold before conditioning. A common incident
scale λ may differ by frame. The means are λ g F and λ. Conditional
on total count m the signal is binomial with p=gF/(1+gF). Invert the
same two-tail budget using the sum of Poisson deviances at mp and
m(1−p). This equals m times the binary relative entropy. Transform
the probability endpoints as odds divided by g, considering both
calibration extremes. With m=0 retain [0,1]. A zero reference count
alone does not license division by zero or automatic rejection.

At family error 0.05 for this one synthetic frame the throughput range
is about [0.1584,1]. Replacing the reference count 4 by a known mean
of 4 would falsely exclude 0.7 under the paired assumptions. The script
checks conditional coverage by exact binomial probability sums at two
small totals. This is a conservative inversion. The stated coverage
does not include calibration failure or unknown detector background.

参考读数含噪声时，按总计数条件化以消去共同强度。无计数的帧没有
透射率信息。若暗背景不可忽略、两路计数不独立或曝光错时，不能套用
这项条件模型。标定区间是外部条件，不从这两个观测反推。


### Two finite dark acquisitions / 有限暗场曝光

Run `python -m os_photonics.count_limits` with this stdin object.

```json
{"source":"synthetic on/off control","kind":"synthetic","alpha":0.05,
 "linear_poisson":true,"frames":[
 {"id":"raw","count":15000,"reference_count":11000,"unit_ratio":[1,1],
  "stable_background":true,
  "signal_dark":{"count":1000000,"duration_ratio":100},
  "reference_dark":{"count":100000,"duration_ratio":100}}]}
```

Both light exposures must share the same flux history. Each shuttered
exposure has its own known duration divided by its channel's light
duration (supported ratios 1e−9 through 1e9). Its dark rate must also
apply during illumination. Keep raw integer counts. The four marginal
Poisson means in signal on, reference on, signal off, reference off order
are λgF+D, λ+B, tD, uB. Here t and u are the two duration ratios.
Use log(8N/α) for each inversion in a family of N frames. A union bound
covers all four intervals per frame without requiring independent draws.
Subtract each rescaled dark interval from its on interval with opposite
endpoints, then intersect with nonnegative means. For net ranges [a,b]
and [c,d] use [a/d/g_max,b/c/g_min] intersected with [0,1]. When c=0
there is no upper restriction. If d=0, a positive signal lower bound
is incompatible and otherwise all fractions remain possible at λ=0.
Empty intersections flag incompatibility at this budget.

The example uses synthetic counts at the means for λ=10000 and F=0.5.
At 95% family coverage the conservative interval [0.44274,0.56169]
excludes 0.7. With dark counts 100 and 10 over 0.01 times the on
duration it becomes [0.09786,0.99422]. These are separate fixed designs.
Longer dark integrations only help under the assumed stability. Source
stray light absent from shuttered exposures, gain drift, saturation
and read noise need other models.

两路分别记录原始暗场计数和暗场时长与亮场时长之比。直接相减的
计数差不满足此处的泊松假设。若暗电流随时间漂移，延长暗场曝光
也无法保证上述覆盖率。


### Repeated inspection of a stable port / 连续查看同一端口

For a predeclared family of N streams use cumulative totals from the
start of each stream, keeping the same N, IDs, alpha and gain bounds
at every look. Include unstarted streams with both counts zero. For
example, use this object with `python -m os_photonics.count_limits`.

```json
{"source":"synthetic stable port","kind":"synthetic","alpha":0.05,
 "linear_poisson":true,"frames":[
 {"id":"port","count":100,"reference_count":200,"unit_ratio":[1,1],
  "independent_dark_free":true,"constant_mark_stream":true}]}
```

The optical fraction F and g must stay fixed. Conditional on all past
events and the next arrival time, the next photon goes to the signal
channel with probability p=gF/(1+gF). Independent dark-free Poisson
streams with a common time-varying illumination factor satisfy this.
No selective drops, changing filters, drifting relative gains, fresh
starts after a bad result or subtraction of an estimated background.
The caller keeps the cumulative history. The stateless API cannot
detect a reset. Ordinary fixed-frame rows still allow only one look.

For k signal photons and r reference photons, m=k+r, mix the ordered
label sequence likelihood uniformly over alternative probabilities.
Dividing by its likelihood under p gives
1/[(m+1) binom(m,k) p^k (1−p)^r]. This nonnegative likelihood ratio
martingale (supermartingale at the endpoints) starts at one. Ville's
inequality bounds the chance of ever reaching N/alpha by alpha/N.
Invert in binary deviance coordinates. Add to log((m+1)N/alpha)
the log binomial mass at k under the MLE k/m, conservatively bounded
above using Robbins' factorial inequalities by
min(0, log(m/(2πkr))/2 + 1/(12m)) when kr>0, zero otherwise.
The union over streams allows choosing a stopping time. The output
is the current interval, with no intersection across earlier looks.

Synthetic cumulative pairs (10,20), (100,200), (1000,2000) give upper
limits 1, 0.749623 and 0.576342. Only the last of these three excludes
0.7. The example independently sums surviving path probabilities
through 24 arrivals and checks each exclusion against the exact mixture.

同一组固定端口可按事件反复查看累计计数。每次提交完整预定端口族，
不可只保留有利端口或在途中清零。变更膜厚、相位或相对增益会改变
标签概率，不能沿用该累计区间。
