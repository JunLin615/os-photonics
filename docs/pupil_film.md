# Continuous coating response inside a pupil pixel / 像素内连续膜系响应

Run `python benchmarks/pupil_film.py` after installation. The Python
entry point takes keyword arguments. Send the same request as JSON
to `python -m os_photonics.pupil_film`.

```python
from math import sqrt
from os_photonics.pupil_film import bounds
cell = dict(u=[.62,.78], v=[-.04,.04])
layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15,1.45]*8]
request = dict(source="synthetic air pupil", target_nm=532, pilot_nm=600,
               stack=dict(layers=layers, substrate_n=1.52),
               target=[dict(cell, polarization="p", incident_W=1)],
               pilot=[dict(cell, reading=[.5,.5], gain=[1,1], offset=[0,0])],
               shift_u=[-.003,.003], shift_v=[-.001,.001], chromatic_error=0,
               tiles=[8,1], angle_panels=16, panels=4)
r = bounds(**request)
print(r["fraction"], r["low"]["fraction_range"], r["high"]["fraction_range"])
```

## What can one pixel tell us?

This synthetic pump illuminates a rectangular part of the air pupil.
The transmission of the central direction (0.70,0) is 3.51632%.
A monitor pixel reports 50% survival averaged over its area before
the filter. Two masks compatible with that reading have the following
transmitted fractions of surviving pump watts.

| Mask | Pilot shift (u,v) | Enclosed fraction | Independent midpoint replay |
|---|---|---:|---:|
| low | (−0.003,−0.001) | 1.79271–2.69422% | 2.43033% |
| high | (+0.003,−0.001) | 4.75466–7.29575% | 6.24555% |

The conditional intervals for these masks lie on opposite sides of
4%. The benchmark separately multiplies 16 characteristic matrices
with p admittances at each of 160 × 80 area midpoints. It also checks
the original pilot reading including area outside the target. That
quadrature is a diagnostic. The mask intervals use continuous angular
enclosures. No measured accuracy or actual aperture is inferred.

## Input model and computation

Use [the translated monitor model](pupil_shift.md) for power density,
gain and offset intervals, subpixel shading, chromatic mean error and
shared translation. Replace target T with local polarization s or p.
Each target rectangle has uniform unmasked watts per projected area
du dv and a fixed local polarization label. This is angle-dependent
polarization in laboratory axes. Sum incoherent ray powers. Use
air incidence (incident_n omitted or numeric 1), positive z toward
the first layer, and one shared [anglebound](anglebound.md) stack
at target_nm in vacuum. The pilot monitors only pre-coating survival.
Require lossless media and propagation away from cutoff and grazing.
No uncertainty in indices, layer thicknesses, source density or
wavelength is included. Diffraction, detector blur and polarization
mixing are outside this model.

Partition each target into tiles=[nx,ny], default [1,1]. Divide
incident watts exactly by nx ny, retaining the original pilot pixels.
The nearest point of a tile to the origin and its farthest corner
give the extrema of sin θ. Expand the converted angle interval by
10⁻¹⁰ degrees and split it uniformly into angle_panels pieces (default
16). On every piece use the complete reflection-disk power enclosure
and pad the transmission by 10⁻⁹ within [0,1]. A unit-ceiling test
can remain unresolved. Its interval still applies, including [0,1]
when uninformative. No sampled peak replaces an interval. This uses
ordinary double precision in the film and angle kernels without
certified directed rounding.

For any fixed mask and shift the denominator does not depend on the
film. Replacing each tile's transmission everywhere by its minimum
bound or maximum bound encloses the ratio for that mask. Pass both
sets through the area optimizer. The lowest lower and highest upper
results, including the continuous registration allowance, give the
outer fraction interval. To find a feasible low mask, minimize the
upper surrogate on the shift grid. For a high mask maximize the
lower surrogate. Replay both envelopes on each fixed mask to get
fraction_range. These are feasible configurations, with no claim that
they attain the true extremes. If their intervals overlap, further
evidence may be needed. Use the status and dark_not_excluded rules
of the translated monitor.

The rows array lists target_index, angle_deg range and T range for
each tile in target order, then increasing v, then increasing u
fastest. Witness keep indices address this flat array, with −1 still
denoting area outside the target. The reported survival on each
intersection may be realized as a constant gray attenuation.

With one tile the outer range is 0–10.92032%. With eight tiles and
2 then 4 translation panels per moving axis it is 1.45985–7.97595%
then 1.64149–7.60478%. Increasing the number of tiles can enlarge
the registration allowance because each tile edge contributes
separately. Refine panels alongside tiles and check angle_panels
separately. Rounded table values are for display.

## 中文

沿用[二维平移模型](pupil_shift.md)的像素平均读数、增益、零偏、
跨谱线误差和方向余弦位移。每个目标矩形给出未遮挡瓦数和局部 s 或 p，
在投影面积上均匀照明，各方向非相干叠加。全瞳共用空气侧入射、
沿正 z 排列的无损膜系。两条波长均为真空 nm。辅助光只监测膜前保留比例。
要求全角域远离掠射与截止，不含厚度、折射率、波长、衍射或探测器模糊误差。

每个目标矩形切成 nx × ny 块，保持原辅助像素的平均约束。由离原点最近点
和最远角点求整块的入射角范围。每段调用[角度界](anglebound.md)，
使用整个区间的功率上下界。将整块分别替换成透射下界和上界，再求遮挡
与配准范围。fraction 是连续位移外界。low 是使透射上估较低的可行遮挡，
high 是使透射下估较高的可行遮挡。各自的 fraction_range 由同一遮挡
在两组膜系界下回放。keep 的下标对应 rows，顺序为目标区、v、u，
其中 u 变化最快。−1 仍指目标外区域。

上述合成算例的中心方向透射率为 3.51632%。同一 50% 辅助像素读数
允许两组遮挡，其透射范围分居 4% 两侧。独立特征矩阵和二维中点积分复算
得到 2.43033% 与 6.24555%。加细目标分区会增加参与位移外界的边数，
应同步检查平移网格密度。浮点角度界未经形式化舍入证明，结果没有实测含义。

## One additional exposure / 同一探测器补测一次

Keep the same full monitor and target geometry. For a second exposure
illuminate only the part of the monitor at or above edge along axis u
or v. Normalize by the unmasked reading of **that part**. Assume a
stationary scalar mask, uniform illumination on the chosen region, no
diffraction at the illumination boundary, and the same registration
in both acquisitions. The uncertainty intervals apply simultaneously.
Gain, offset and readout errors can vary independently. Any cut-position
uncertainty would need a separate allowance.

Starting from the request above, compare two hypothetical readings
for a design mask that passes only the lower half in u.

```python
from os_photonics.pupil_film import select
cal = dict(gain=[.995,1.005], offset=[-.002,.002])
study = dict(request, chromatic_error=.005,
             pilot=[dict(cell, reading=[.497,.503], **cal)])
options = [dict(axis="u", edge=.70, reading=[-.003,.003], **cal),
           dict(axis="v", edge=0, reading=[.497,.503], **cal)]
plan = select(**study, candidates=options)
print(plan["selected"], [q.get("fraction") for q in plan["reports"]])
trial = bounds(**study, followup=options[0])
```

The Python select function takes candidate predictions supplied by the
caller. It chooses the smallest outer upper leakage bound among bounded
results excluding darkness. Ties go to the first candidate. The result
is a zero-based selected index or None if none qualifies. Each report
uses only its own candidate alongside the original full reading. A
different design mask, calibration or numerical resolution can change
the choice. For new data call bounds with the actual followup or pass
it in the CLI JSON. The first two keep groups now represent the measured
part and its complement. Remaining groups still cover unmonitored areas.

In open-area units, let [L,H] constrain the entire pilot, [a,b] its
illuminated part, and c be the geometric area of the complement.
The same mask requires 0 ≤ total − part ≤ c. Reject impossible pairs,
then tighten to [max(L,a), min(H,b+c)] and [max(a,L−c), min(b,H)].
Expand each range by chromatic_error times its own area for the target.
This models errors in the **two measured means**. It places no separate
chromatic error on the unmeasured complement. The projected bounds
suffice because for any proposed target pair with physical difference,
intersecting each pilot interval with the corresponding error box
leaves two intervals whose differences meet [0,c]. This follows from
the tightened endpoint inequalities and the target difference bounds.

For the linear residual at a trial transmission, take the highest
scoring mandatory open area of the part first. Keep the next best
increments up to its maximum. Merge them with the complement's
increments in descending score order and enforce the total interval.
This maintains both area constraints even when maximizing conditions
are different in the two regions. The same procedure bounds surviving
power. The benchmark checks nine paired interval cases against all
binary assignments of four equal tiles with unequal powers. Their
integer area constraints give binary vertices.

### Frozen design and holdout / 预登记与留出

Run `python benchmarks/pupil_followup.py`. The
[fixed study](https://github.com/JunLin615/os-photonics/blob/21e2bca36cc801dac0a791faa4213600bf748849/benchmarks/pupil_followup.json)
uses the same optical model and numerical grid as the first example,
with the calibration ranges in the snippet. The gain covers ±0.5%
relative response. Normalized offset and readout uncertainty are 0.002
and 0.003 in absolute units. Each measured mean may change by 0.005
between wavelengths. All are synthetic assumptions.

Total alone gives an upper bound of 7.69336%. Training upper bounds
for u cuts 0.66, 0.68, 0.70, 0.72, 0.74 are 6.25271%, 5.07280%,
3.39229%, 3.93773%, 4.71766%. Cutting at v=0 retains 7.69336%.
Only the selected u=0.70 cut is applied on the three unseen masks.

| Holdout | Leakage interval | Matrix 160 × 80 | Matrix 320 × 160 | 4% decision |
|---|---:|---:|---:|---|
| soft | 1.64782–4.25652% | 2.68582% | 2.68583% | unresolved |
| interrupted | 1.96495–6.12680% | 3.60990% | 3.60992% | unresolved |
| opposite | 3.61692–7.68176% | 5.95828% | 5.95833% | unresolved |

**0 of 3 holdouts resolved.** All independent characteristic-matrix
midpoint replays fall inside the predicted intervals. Their inputs
include the hidden strip pattern and the true displacement, which
are unavailable to the inference. Crossing the threshold with an
outer interval alone cannot prove that both outcomes are feasible.

保持原探测几何和光阑不动，另一次只照亮 u 或 v 大于等于指定切口的区域，
按该区域无遮挡信号归一。两次曝光共用配准，允许各自的增益、零偏与读数
误差，假定切口位置准确、区内均匀、忽略照明边缘衍射。先以整窗和局部的
开放面积约束反推同一辅助光阑，按各自面积扩展跨波长误差。对未测补区
不另设色差限制。先在局部区填入必须开放的最高分面积，再将可选部分
和补区统一排序，满足整窗总量。keep 前两组依次为局部区和补区。

select 按调用方给定的训练读数比较各次独立补测，取排除全暗且泄漏外界
上端最小的方案，同分取首项，无可用方案时返回 None。实测条件下应以实际
读数调用 bounds。预登记的六个候选中，训练遮挡选出 u ≥ 0.70，
泄漏上界降至 3.39229%。留出遮挡固定用这一切口，三项均未能判定 4%
门槛，成功 0/3。已知遮挡和位移的独立数值回放均落在区间内。不能用训练
结果声称未知遮挡下能排除高泄漏，也不能从外界跨线断言两种情况均可达。

### Numerical slack or indistinguishable masks? / 数值余量还是读数无法区分？

Run `python benchmarks/pupil_witness.py`. This is a **post-study
diagnostic**. The original registered procedure still resolved 0/3.
Keep the same u=0.70 cut, calibration and shift boxes, observations,
4% decision, 16 angular panels and four translation panels. Add the
[shared-edge allowance](pupil_shift.md#shared-edges--公共边界),
then refine the target from eight to 24 equal strips in u.

| Observation | Shared edges, 8 strips | Shared edges, 24 strips |
|---|---:|---:|
| soft | 1.73520–4.14618% | 2.09094–3.91134% |
| interrupted | 2.04235–5.98407% | 2.44566–5.51413% |
| opposite | 3.70625–7.47200% | 4.37347–6.81262% |

With 24 strips the soft and opposite intervals lie on different
sides of 4%. The previous uncertainty in those decisions included
numerical slack. The interrupted case has a stronger obstruction.
Consider two **alternative** binary achromatic masks, perfectly
aligned, unit gain, zero offset. All these conditions are inside
the original uncertainty ranges. Across the whole v span open only

* A at u in [0.620,0.670] or [0.700,0.730].
* B at u in [0.650,0.700] or [0.750,0.780].

Each passes 0.080 of the 0.160 full width and 0.030 of the 0.080
right width. They give exactly the same 50% and 37.5% normalized
readings, including with error-free electronics. To check each
hypothesis separately, encode its known open and closed intervals
as exact regions for the solver. These regions are **not** added
to the observations. At 32 target strips the continuous-angle
estimates for A and B are 2.69208–3.01618% and 4.49575–5.06124%.
Independent 16-layer characteristic-matrix midpoint integrals give

| Mask | 160 × 80 | 320 × 160 |
|---|---:|---:|
| A | 2.91226% | 2.91228% |
| B | 4.84135% | 4.84139% |

Thus the two readings cannot decide the threshold under this model.
Neither constructed mask is asserted to be the hidden holdout.
The angle estimates share the ordinary floating-point limitations
above. These calculations contain no measured evidence.

本节是事后数值诊断，原预登记仍为 0/3。保留切口、读数、校准和配准
区间及 4% 判据，合并公共边后的 8 条分区仍全未决。增加到 24 条时，
soft 的上界低于 4%，opposite 的下界高于 4%。对于 interrupted，
另构造两种无色差、零错位、理想校准的二值遮挡。整窗及右半窗保留
比例都精确为 50% 和 37.5%，但连续角度界与独立特征矩阵积分均使两者
分处门槛两侧。用已知开口单独核对假设时没有把开口信息加入原观测。
这说明即使消除电子读数误差，这两个读数仍不足以支持该项判定。

For mask-independent exposure design using a signed power residual,
see [weighted patterns](pupil_weighted.md).
可直接针对功率差设计[两次非负加权曝光](pupil_weighted.md)。
