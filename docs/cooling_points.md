# Pulsed point heating / 脉冲点热源

Install NumPy for the calculation. The bundled example and this guide
also work without it. In that case solve and the CLI report
missing_dependency with an empty list of gates.

```sh
python -m os_photonics --python-example cooling_points | python -m os_photonics.cooling_points
```

Call os_photonics.cooling_points.solve with the example fields.
Supply a source description, positions points_m in [0,length_m]³,
and one nonnegative integrated power_W in watts per point.
Use a homogeneous cube with conductivity_W_mK and volumetric heat
capacity capacity_J_m3K. The z=0 face stays at bath temperature and
all others are insulated. Each receivers_m box has three [low, high]
intervals in x,y,z in metres. Spatial coordinates use the cube origin.
Translate a centered optical rule before submitting it.

Each history row [a,b,g] applies g times the listed powers from −b
to −a seconds, 0 ≤ a < b and g ≥ 0. Start at bath temperature and
add overlapping pulses. Omit history for a steady load switched off
at zero. total_W is the unscaled sum. energy_J integrates all pulses
and is null for steady heating. Each gate [t,d] starts at positive
time t after zero and averages over d seconds. Use d=0 for an instant.
Optional offsets_s delays each receiver by its own nonnegative time.
Read start_s, rise_K above bath and the series truncation bound tail_K
in input receiver order. Increase order (terms per axis) to check
the bound. Computed does not guarantee positive estimates or meet a
particular accuracy budget. Save the input with the output.

The source distribution stays fixed. By default no optical conversion, finite
detector response, timing uncertainty, quadrature or floating-point
error is included. See [independent checks](winding_green.md).

以立方体角点为原点，底面恒温、其余绝热。每个点输入积分瓦数，
每个接收区输入三轴上下界。history 每行给出距零点的近端秒数、
远端秒数和非负功率倍率，重叠累加。省略表示稳态关断，能量返回
空值。gates 每行为正起始秒数和非负曝光秒数，零宽度为瞬时。
offsets_s 为各接收区的额外延时。按接收区顺序读取实际起点、
平均温升及谱尾界。需单独判断精度，未包含浮点、光学、仪器误差。

## Shared time scale / 共用时标

For finite pulse histories use the Python functions in cooling_clock.
Pass the points, powers, receivers, thermal properties and order to
prepare. Supply its result as prepared to envelope together with
history, gates, offsets_s and a fractional radius r in [0,1).
All times, including pulse endpoints, exposure widths and delays,
scale by the same f=1+δ for |δ|≤r. Power levels stay fixed so energy
changes with f. Different thermal configurations require fresh tables.

Modes with equal i²+j²+k(k+1) share a decay rate. For each grouped
rate λ and pulse [−b,−a], use the difference of exponentials at
ages start+offset+a and start+offset+b. For positive gate width d,
subtract the same terms delayed by d and divide by λd f. Expand the
exponentials in δ to degree five. For u=λ times age the absolute
remainder per exponential is bounded by exp(−u(1−r))(ur)⁶/720.
Divide its weighted sum by at least 1−r for finite gates. Add the
shell bound at the earliest start including the scaled receiver delay.

Evaluate the final axis of coeff in ascending powers of δ, divide
rows marked divided by f and use error_K as the absolute remainder.
deviation(model) bounds change from the computed center. An exact
nominal temperature would need its own tail. deviation(model, reference)
bounds the difference at a common clock by subtracting coefficients
before taking absolute values. Match gate and receiver order. For
independent clocks add both deviations and the absolute center gap.

Run `python -I tests/cooling_clock.py` and
`PYTHONPATH=$PHYSICS python examples/heat_clock_scale.py < inscribed.jsonl`
using [the earlier inputs](winding_green.md).
[Registration K](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233444265).
Use x, history Q and 12 staggered receivers. At radii 1e−5, .001, .01
the absolute bound meets 1e−12 K for 6, 0, 0 of 36 readings for each
rule. Independent clock comparison resolves none. Shared-clock
differences from the full 53 angles meet the budget in all 36 for
both 9 and 17 angles at every radius. Largest bounds are 4.40e−13
and 8.60e−14 K, respectively. Direct order 56 versus order 48
expansion at four offsets per radius shows excess up to 3.34e−19 K
after tails, inside the numerical check allowance 1e−18 K.
The direct replay shares modal grouping. Separate point sums check
the grouping on a small case. No rounding enclosure is included.

同一时标误差同时作用于发热和读出全部时间，功率不变。先对共用
时标的系数求差再取绝对值，能保留压缩前后的相消。三档半径下
压缩差均满足预算，绝对温升相对标称的变化仍多项未决。以上仅限
合成 x 向双脉冲 Q，不改变 P 的历史超差或 9 点训练失败。

## Shared power and clock inference / 同时反推功率与时标

Pass the training receiver subset of an envelope as model to
clock_fit.fit. Supply bands_K with a [lower,upper] pair per gate
and receiver, a multiplier interval for nonnegative heat scaling,
fractional clock resolution, max_nodes and optional padding_K.
The returned boxes contain clock limits followed by power limits.
Use clock_fit.predict on a new envelope and the same boxes only when
both factors transfer. The new radius must cover all retained clocks.

Interval Horner evaluation bounds each numerator on a clock branch.
Divide by the positive scale where required, include both the
envelope error and the optional numerical allowance, and intersect
with nonnegative temperature rise. If the resulting temperature per
unit multiplier lies in [a,b] and the measurement is in [l,h], then
a feasible nonnegative multiplier m satisfies ma≤h and mb≥l.
Intersect these linear inequalities over all rows before bisecting.
An empty cover gives incompatible. An outer cover does not establish
existence. On budget exhaustion even untested branches remain in the
cover. No directed rounding is used.

Run `python -I tests/clock_fit.py` and
`PYTHONPATH=$PHYSICS python examples/heat_scale_fit.py < inscribed.jsonl`.
[Registration L](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233504481)
fits only the first four asynchronous receivers at each of the three
Q gates. Use clock offsets −.0037, 0, .0061 and powers .998 or 1.002
times nominal. The synthetic 56-term observations have 1e−12 K bands
with reference tails and 1e−18 K numerical allowance. Compare fifth
degree, order 48 predictions with clock ±.01 and power [.995,1.005].

| Angles | Held Q coverage | Q within 1e−12 K | P coverage | P within 1e−12 K |
|---|---|---|---|---|
| 53 | 144/144 | 72/144 | 216/216 | 96/216 |
| 17 | 144/144 | 72/144 | 216/216 | 96/216 |
| 9 | 132/144 | 72/144 | 192/216 | 102/216 |

All 18 outer fits contain the generating clock and multiplier.
Forcing unit multiplier is incompatible in all 18. Each search uses
at most 3029 of 8192 nodes with 1e−8 clock resolution. Coverage tests
whether the whole reference band (series tail and numerical allowance)
lies inside the forecast. The accuracy column asks separately whether
the entire forecast fits the 1e−12 K budget around the reference.
No angular model error is added. Nine angles can exclude the reference
center by up to 2.36e−13 K even with the true parameters retained.

逐时标分支先相交全部功率限制，再二分时偏。预算不足时保留剩余分支，
非空外包不证明存在。训练仅用 Q 前四区。固定单位功率时全部不相容，
允许功率变化则 18 组均保留真参数。9 点预测漏掉 36 个留出中心值，
即使部分区间仍满足绝对误差预算。表中未给角向离散误差另加余量。

## Interior witnesses / 训练相容见证

Save the L output above as fit.jsonl and use the same environment.
Run both the [original search](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233562203)
and the [inset search](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233590263).

```sh
PYTHONPATH=$PHYSICS python examples/heat_scale_witness.py fit.jsonl < inscribed.jsonl
PYTHONPATH=$PHYSICS python examples/heat_scale_witness.py fit.jsonl --reserve < inscribed.jsonl
```

Use clock_fit.inner on the training model with bands shrunk for
reference uncertainty. At each retained branch midpoint require
ma≥l and mb≤h, where [a,b] encloses the model and [l,h] is the
measurement band. Keep both ends of each surviving multiplier interval.
For each unresolved reading select two extremes among these candidates
and recompute every training gate and that held value directly at
order 56. Held values never enter the training constraints.

With 53 angles, 168/360 satisfy the L outer budget. In the first
search 260/384 endpoint checks exceed the training budget including
the direct series tails. These are rejected. That leaves 62 readings
with confirmed misses and 130 unresolved. Reserving an extra 1e−17 K
inside the training bands for candidate generation gives 384/384
valid endpoint checks under the same direct limit. All 72 remaining
Q and 120 remaining P readings now have two compatible predictions
more than 2e−12 K apart after error deductions. No one estimate can
meet 1e−12 K for both. This statement concerns deterministic bounded
readout errors and the specified source and time-scale model. The
extremizing witnesses may differ across held readings.

仅用 53 角规则。第一轮端点的直接复算含双侧尾界，有 260 项超训练
限，不能当作可行见证。另在训练带内预留 1e−17 K 后，仍按原限值
复算。192 项逐项都有两种相容解释，差超过两倍预算。不同读数的
最坏参数可不同，不说明同一参数会导致全部超差。

## Choose additional receivers / 补充读数设计

With the L fit.jsonl run
`PYTHONPATH=$PHYSICS python examples/heat_augment.py fit.jsonl < inscribed.jsonl`.
[Registration N](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233620895).
Keep the original 53-angle training and held data. Add Q receivers
with side 1/8 centered at all eight triples of 3/8 and 5/8 in cube
units. Consider simultaneous gates starting at .002 or .012 with
duration .002 in diffusion times. Flatten gate first, then x, y, z
with z fastest.

clock_fit.choose_pair scores pairs of proposed readings using the
existing and proposed clock expansions. At nominal power and time
scale take columns for power multiplier and clock offset. For finite
gates differentiate the denominator too. For equal noise scales,
maximize the determinant of the two-column Gram matrix using a sum
of squared two-row minors. No held readings are used. Apply
clock_fit.restrict to intersect existing outer boxes with additional
training bands. This is a local design criterion. It does not
guarantee the smallest nonlinear prediction error.

All four designs retain all six true parameter pairs and cover
360/360 reference values. With no supplement 168/360 predictions
fit the full 1e−12 K budget. The first two candidates give 240/360.
The selected pair (indices 2 and 6), index 2 alone, and all sixteen
each reach 252/360, comprising 108/144 Q and 144/216 P predictions.
The remaining 108 bounds are insufficient for this decision.

按名义导数选补测位置，逐分支与新增训练带相交。全部 16 项与单独
第 2 项（从零编号）达标数相同，不能据此认定可行域相同。剩余
108 项仍未决。新训练未使用原留出，不改变 M 的原训练歧义。

## Independent calibration exposures / 独立校准曝光

Save the N output as augment.jsonl. Run
`python -I tests/thermal_standard.py` and
`PYTHONPATH=$PHYSICS python examples/heat_standards.py augment.jsonl fit.jsonl < inscribed.jsonl`.
[Registration O](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233680202)
uses the selected pair of additional Q readings.

The standard-library thermal_standard.scale divides a positive
steady-rise interval by its predicted unit-multiplier interval.
In this separate exposure the same optical heat pattern is held
until steady. The full top eighth of the cube lies above every point
source. The temperature rise is the depth moment divided by area
and conductivity, 8.04312868e−6 K at unit multiplier. The thermal_slab
kernel and the direct centroid agree within 1e−18 K.

For two positive instantaneous rises on a separate unforced first-order
standard, thermal_standard.clock uses τ log(early/late)/Δt − 1.
The unknown initial amplitude cancels. Supply the nominal separation
in seconds and an interval for the physical lifetime in seconds.
Reject a None return (inconsistent decay) before calling intersect,
where omitted constraints and None mean no calibration for that axis.
The study uses nominal times .1 and 1.1 in diffusion units, nominal
lifetime one, initial rise 1e−5 K times the power multiplier, and
absolute reading bands 1e−12 K. Generate at the nominal lifetime.

| Relative lifetime radius | No steady standard | With steady standard |
|---|---|---|
| no clock standard | 252 | 264 |
| 0 | 360 | 360 |
| 1e−6 | 276 | 276 |
| 1e−5 | 252 | 264 |

Entries count predictions entirely within the original accuracy budget
out of 360. All eight configurations retain six true pairs and cover
every target. These results assume a shared clock with a known model
and stable heating between exposures. They do not establish actual
reference lifetime accuracy.

稳态独立曝光用上部八分之一全截面平均温升约束倍率，另用单指数
自由冷却两次读数之比约束共同时间尺度。时间常数精确时可覆盖并
满足全部 360 项预算，允许百万分之一不确定性时仅 276 项满足。
合成真值均在名义时间常数处。不能据此推断实物校准能力。

## Which scales can the data separate? / 可辨尺度

In a linear cube with known length, all time intervals scaled by f,
fixed spatial pattern and power multiplier P, the temperatures depend
on P/k and kf/C for conductivity k and volumetric capacity C. An
independent exponential standard with unknown initial rise and lifetime
τ adds f/τ. A steady temperature gives no further combination.
Relative to any fixed model, the ratios of clock and lifetime can thus
both equal x, power and conductivity both y, and capacity xy. This
constructs an equivalent family. It need not be the full inverse set.

Use heat_similarity.equivalent with positive ratio intervals expressed
as exact fractions or decimal strings. In log coordinates the constraints
are a rectangle intersected with a strip on the sum. Enumerate its
corners by rational products and quotients without evaluating logarithms.
The result gives coordinate ranges and attaining vertices. Incompatible
means this particular family misses the input intervals.

Run `python -I tests/heat_similarity.py` and
`PYTHONPATH=$PHYSICS python examples/heat_similarity_study.py < inscribed.jsonl`.
[Registration P](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233731017).
Hold the initial rise of the independent standard at 1e−5 K across
explanations. It is not a second power meter. With 53 angles, compare
all 72 P and Q readings at order 48 plus the steady and decay standards.
Clock and lifetime have relative radii .01, power .005. The largest
common-clock change is 5.09e−21 K or less. Now drive **all** times
in P from a separate exact time base. Count gates with a vertex pair
differing by more than 2e−12 K after order-56 tails and numerical pads.

| k radius | C radius | Separated pairs found, out of 36 readings |
|---|---|---|
| .005 | .012 | 36 |
| .005 | 1e−6 | 36 |
| 1e−6 | .012 | 36 |
| 1e−6 | 1e−6 | 16 |
| 0 | 0 | 0 |

电热模型中可观测的是倍率与热导率之比、热扩散率与时标的乘积。
单指数参考另约束时标与寿命之比。各输入同时缩放可保留全部共钟
读数，独立时基下却出现不同预测。表中仅查等效族顶点，未发现
分离不证明达标。热导率和热容都精确时该族退化为一点。

## Continuous independent-clock transfer / 连续时基迁移

Call clock_hull.ranges with an envelope, fractional offsets [lo,hi]
inside its radius, a positive panel count and optional padding_K.
On each panel write the numerator and the positive denominator
(1 or 1+δ) in Bernstein form of the same degree. The quotient is a
convex combination of the coefficient ratios, with weights proportional
to denominator coefficients times Bernstein basis functions. Enclose
these ratios, then add the quotient error. The returned center_K
minimizes maximum absolute error on the enclosing interval. It need
not be the exact center of the true image.

Run `python -I tests/clock_hull.py` and
`PYTHONPATH=$PHYSICS python examples/heat_similarity_hull.py < inscribed.jsonl`.
[Registration Q](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233774249).
On the previous family an exact external time base gives an effective
multiplier 1/x. For equal material radii r≤2e−6 the other priors
are inactive, so its range is [(1−r)/(1+r),(1+r)/(1−r)]. Check
the two ends and three quartiles with direct order 56 modal sums,
using their tails and 1e−18 K numerical padding. At r=5e−7, 1e−6,
2e−6 the order 48 bounds meet the 1e−12 K radius for respectively
36, 20 and 18 of 36 readings. The remaining readings have separated
endpoint witnesses. One and sixteen panels classify identically.

The largest common material radius allowing a separate constant
prediction per reading lies between 5.59577e−7 and 5.59584e−7
for this family. The lower end follows from outer enclosures, the
upper end from a separated pair. Both orders give the same search
bracket. This uses nested physical families. No monotonicity of
individual temperature readings is assumed.

仅在给定等效族中，独立时基下可将材料变化归结为有效时间比例。
用有理多项式的 Bernstein 系数比包围每个读数，另以两端直接值
验证不能统一达标的情形。两种材料半径均为百万分之一时，20 项
可达精度，16 项有分离见证。只计谱尾和指定数值余量，不保证
一般反演、舍入或真实材料容差。

## Installed fit and transfer / 离线联合反演

```sh
python -m os_photonics --python-example clock_report | python -m os_photonics.clock_report
```

With NumPy, call clock_report.solve with the same JSON fields.
geometry contains the shared cube, sources and receivers. Each of
training and forecast provides history, gates and offsets_s with the
units above. Supply absolute rise intervals bands_K indexed by
training gate, receiver and endpoint. radius and resolution refer
to the fractional time offset. The unknown multiplier scales all
point powers. Both factors transfer unchanged to the forecast.
padding_K is an additional allowance per unit multiplier. Keep the
request with the result. The model uses grouped modes and the
degree-five common-clock expansion.

The synthetic example uses two gates to constrain a two-pulse load.
It predicts a new one-pulse gate at the same two boxes with different
delays. The first rise is about 2.58398e−8 to 2.58446e−8 K. Read
prediction_K by forecast gate, receiver, then low and high. The
offset and multiplier ranges are separate projections. To preserve
their dependence set include_boxes to true and read the joint boxes.
A witness is one midpoint-based feasible pair under the stated bands,
subject to floating-point error. Null means none was obtained.
Status budget includes untested boxes, outer means search completed
to the requested resolution, incompatible returns no prediction.
Without NumPy expect missing_dependency.

训练和预测各自给出脉冲、时间窗与延迟。假设两个协议共用光学
空间分布、功率倍率和时标。训练区间按时间窗、接收区、上下端
排列，留出预测格式相同。两个参数的单独范围不能任意组合。
预算耗尽仍保留待查分支，未找到可行点不代表矛盾。缺 NumPy 时
不返回预测。未包含未知材料、光源形状变化或严格舍入界。

### Material and timing transfer / 材料与异钟预测

Run `python examples/heat_material.py < inscribed.jsonl` with the same
53-angle source as the clock study. The Q fit uses the first four
receivers, additional boxes 2 and 6 at the first proposed gate, a
steady slab and two decay readings with free common initial amplitude.
The last eight Q receivers share the training clock. Every P time,
including pulse edges and offsets, uses an exact external clock.

`os_photonics.material_clock.project` takes fitted boxes and positive
factor intervals relative to nominal conductivity k, volumetric
capacity C, power p, clock f and lifetime tau. Supply decay as the
ratio f/tau from the separate reference. The fit radius must cover
the full allowed fk/C minus one and the fitted amplitude must bound
p/k. For this study the steady reading already constrains p/k.
Each returned index points back to an input box.

The nodes 1, k, C, p, C/f, C tau/f and C/forecast_clock encode each constraint
as a bound on a ratio. Multiply bounds along paths and take minima.
A cycle below one excludes a box. Otherwise the closed distances to
any fixed node give feasible node values after normalizing by the
first value, attaining each ratio bound separately. Closure uses
rational arithmetic on supplied endpoints. Only final projections
are rounded outward. A joint corner of these projections may be
unattainable. Training, mode sums and forecasts remain floating point.

输入为各正量相对标称值的范围，衰减观测约束时钟与寿命之比。
逐框收紧共同速率、独立速率和幅度。坐标投影不能随意组合成见证。
合成对照中 Q 留出与训练共钟，P 全部独立计时。两者使用同一
固定空间分布、同一材料和功率。未达整区间预算时仍记未决。

Pass an optional material object to clock_report to predict with a
separate time base. For example, after installation run

```python
from os_photonics.utilities import guide
from os_photonics.clock_report import solve
case = guide("clock_report")["example"]
bounds = dict(conductivity=[.999, 1.001], capacity=[.999, 1.001],
              power=[.995, 1.005], clock=[.995, 1.005],
              lifetime=[.999, 1.001], decay=[.999, 1.001],
              forecast_clock=[1.002, 1.003])
result = solve(**case, material=bounds, include_boxes=True)
print(result["status"], result["prediction_K"])
```

The same material object works in JSON. The independent forecast_clock
defaults to [1,1] and scales every forecast time. A known shared clock
requires the original common-clock mode with no material object.
Radius and multiplier are additional hard priors on the effective
training offset and amplitude. With include_boxes, projections reports
the remaining boxes after intersection. External offsets of magnitude
one or more are unsupported. No inner witness is sought in this mode.
A budget result can still contain loose forecast bounds.

安装版可传 material 对象，独立预测时钟默认精确，倍率作用于所有预测
时间。训练半径与幅度仍是硬约束。外框保留不代表已找到联合可行解。
若两个时钟实际共用，不能靠填写相同的范围来表达这种相关性。

### Joint alternatives / 联合参数见证

Run `python examples/heat_material_pairs.py < inscribed.jsonl`.
At material and lifetime radii 10⁻⁶, sample 121 effective training
rates u about each synthetic truth. At fixed u, intersect the
admissible p/k ranges from steady and transient readings and the
k/C ranges from the material, clock and decay priors. Use inward
reserves of 10⁻¹⁷ K on training and 10⁻¹³ on material and lifetime
ratios. Reconstruct the dimensional ratios and free initial rise.
Replay every constraint at order 56 with tail and rounding allowances.
The search only proposes candidates. Validity requires the replay.

All 1472 candidates passed the training bounds. Each pairs entry
indexes parameters for the low and high prediction respectively.
Across six truths, 105 of 216 independent P readings have a gap
strictly above 2×10⁻¹² K including tails. These are disjoint from
the 99 readings already within budget. Gate index 1 at receivers
0 and 1 remains unresolved in all six cases. This is evidence for
a fixed finite point source, not a spatial continuum certificate.

材料和寿命半径均为百万分之一时，全部 1472 个候选满足训练带。
独立钟 P 的 216 项中，105 项有严格分离见证，99 项整区间达标，
余下 12 项仍未决。数组从零开始编号。有限扫描找不到反例不能
推出可辨识性。

Run `python examples/heat_material_pairs.py < inscribed.jsonl > pairs.jsonl`
then `python examples/heat_joint_hull.py pairs.jsonl < inscribed.jsonl`.
The same training and retained parameter boxes give tighter forecasts
using clock_hull.forecast. Apply the Bernstein ratio enclosure before
scaling by the amplitude range in each box. This preserves the common
offset in the numerator and finite gate denominator. One and eight
panels both give 111/216 P within budget and 105 separated. The old
99/216 Horner result remains reproducible. Q improves from 120/144 to
132/144 with 12 unresolved. All targets stay covered. No separation
bound exceeds its corresponding outer width. Rounding remains empirical.

同框内按相同参数计算分子分母的 Bernstein 系数比，独立钟 P
先前余下的 12 项全部收紧至预算内。共钟 Q 仍有 12 项未决。
一段与八段计数相同，未作浮点严格证明。

### Reset detector / 重置探测器

Pass a positive reset_tau_s to cooling_points for a first-order
detector reset to zero rise at each gate start. Divide the final
detector value by its response to a constant unit rise. This is a
normalized measurement. A zero-duration gate reports the right
limit. Omit the field for the original uniform mean.

For a mode with decay rate λ and duration w, write x=λw and z=w/τ.
The readout weight is exp(−min(x,z)) times
[1−exp(−|x−z|)]/|x−z| times z/[1−exp(−z)].
The middle factor is one at coincidence. This form avoids growing
exponentials. The kernel is positive with unit mass, so the same
earliest-time truncation bound applies. It assumes a new reset
even for overlapping gates. No detector memory is carried across
exposures. clock_report still assumes uniform gates.

```python
from os_photonics.utilities import guide
from os_photonics.cooling_points import solve
print(solve(**guide("cooling_points")["example"], reset_tau_s=1.7e-9))
```

每门开始将探测器温升置零，按相同门宽的单位常量响应归一化。
零门宽取右极限。尾界使用最早时刻，对归一化正核仍成立。
不含跨门记忆、读出噪声或时间常数误差。原共钟拟合仍用均匀门。

Run `python -I tests/cooling_reset.py` and
`python -I benchmarks/cooling_reset.py`. Order 32 compared with
order 40 instantaneous samples integrated by eight Gauss nodes
agrees within both tails plus 10⁻¹⁸ K for 2, 6, 6 and 4 of six
readings at 0.5, 5, 50 and held 1.7 ns respectively. At 24 nodes
all 24 agree. Uniform gates meet 10⁻¹² K only at zero width.

八节点积分在最快探测器和留出时间常数下分别只有 2/6 与 4/6
符合对照要求。24 节点全部符合。错用均匀曝光时所有非零门均
超出预算。求积比较不属于严格积分误差证明。

### Continuous detector bounds / 连续时间常数

Use `reset_band.enclose` on a cooling_clock.prepare table with the
finite history, gates, offsets_s, positive tau_s endpoints in seconds,
panel count and optional padding_K. The resulting arrays are indexed
by gate and receiver. They bound separate readouts, without asserting
that different extrema can occur together.

For fractional elapsed time t in [0,1], the normalized detector
weight is proportional to exp(z t), z = duration / tau. The second
derivative of the weighted temperature with respect to z is the
covariance of temperature with (t−E[t])². Cauchy-Schwarz bounds
this by a quarter of the temperature range since the squared
deviation lies in [0,1]. Bound the range by summing the absolute
change of each grouped exponential over the gate. Linear interpolation
on a z panel of width d therefore costs at most d²/32 times that sum.
Apply this to the finite series before adding the earliest shell tail.
A zero-width gate has no interpolation cost.

在门宽与时间常数的比值上等分。对有限模态求加权温升的二阶导界，
把插值误差与截断尾项分别返回。各门和接收器单独取界，不保证
各极值能共用同一时间常数。未含舍入严格证明。

Run `python -I tests/reset_band.py` and
`python -I benchmarks/reset_band.py`. For the four synthetic time
constants above, a ±1% range gives 12 of 24 within a 10⁻¹² K radius
using one panel, 14 with 16 panels. Ten have two readings separated
by more than twice the budget including reference errors. At relative
radii 10⁻⁴ and 10⁻⁶ all 24 meet the budget. Five ungrouped evaluations
per interval at order 40 are consistent throughout.

相对半径 1% 时，单段有两项未决，十六段后 14 项达标，
10 项有分离见证。相对半径万分之一与百万分之一均全数达标。

### Transferring stored witnesses / 复用留出见证

Run `python examples/heat_multigate.py pairs.jsonl < inscribed.jsonl`
using the unedited heat_material_pairs output from the same source.
Indices refer to its parameters array in each truth record. No
parameters are refitted. Q retains its training clock. P, R and S
use the independent nominal clock with the same source and materials.
Pulse rows for R and S are in PROTOCOLS, times in units of C L²/k
using nominal values. The output compares order 56 readings including
tail and rounding allowances.

The original P gaps reproduce exactly here. The remaining 12 Q
readings now have separating witnesses at gate index 2 and original
receiver indices 10 and 11. Of 216 values per new protocol, 108 R
and 84 S have separating pairs. Absence of such a pair alone gives
no upper bound on the full range.

六组真值保持同一批拟合见证，Q 最后两列末门均有严格分离。
独立时标新协议 R 和留出 S 各有 108 与 84 个分离见证。
未找到见证不等于满足精度要求，需另求外界。

### Extra independent timing data / 追加独立计时数据

Run `python examples/heat_time_anchor.py pairs.jsonl < inscribed.jsonl`.
Use the same material and lifetime radii 10⁻⁶. Split each external
rate projection into eight parts before applying independent-clock
Q readings at the first proposed gate. Both the existing fit and the
new readings use 10⁻¹² K half widths. The saved alternatives must
satisfy the additional readings including tails to count as witnesses.

With no extra data the independent P, R and S protocols have 111,
108 and 132 of 216 within budget and 105, 108 and 84 separated.
Repeating just boxes 2 and 6 on the new clock retains all 1472
alternatives. Using all eight retains 1126. No additional forecast
meets the budget. Separations decrease to 96, 108 and 60, leaving
9, 0 and 24 unresolved. All three designs cover every target.
Removing witnesses does not establish prediction accuracy.

独立时钟增加两个读数未能剔除原候选，增加八个后保留 1126 个。
三种预测的整区间达标数都未提升。分离见证减少后，P 和 S
分别有 9 和 24 项回到未决，R 仍有 108 项明确分离。

### Supplementary instrument precision / 补充读数精度

Add `--precision` to the heat_time_anchor command to vary only the
eight extra training half widths. Use clock_hull.batch_forecast for
one Bernstein panel per subdivided box. Original training and the
forecast criterion stay at 10⁻¹² K. The totals below combine P, R
and S over six truths. All 648 target intervals are covered in every
setting. Retained counts refer to the 1472 stored alternatives.

| Extra half width (K) | Retained | Within, 8 parts | Within, 64 parts | Separated |
|---|---:|---:|---:|---:|
| 1e−12 | 1126 | 351 | 369 | 264 |
| 5e−13 | 484 | 360 | 504 | 72 |
| 2.5e−13 | 252 | 384 | 648 | 0 |
| 6.25e−14 | 8 | 420 | 648 | 0 |

At 5e−13 K and 64 parts, 168 P, 120 R and 216 S meet the budget.
Twelve P and 60 R readings have separating witnesses. The remaining
72 are unresolved. Subdivision changes the outer cover alone. These
synthetic half widths are assumptions, without evidence of achievable
absolute precision.

仅改变八个新增读数的假设精度，不改变原始训练和预测门槛。
新增半宽为 2.5e−13 K 时，64 分段全数达标，8 分段仍有
264 项未决。分段只影响外界，不代表实物仪器性能提升。

### Common clock with independent detector time constant

Run `python -I benchmarks/reset_clock.py` after installation. The clock
factor f multiplies pulse ages, offsets, gate starts and widths together.
At fixed detector lifetime τ and nominal width w, put β = w/τ. With
normalized time u in [0,1], the reset readout averages the finite modal
sum T under density proportional to exp(fβu). Its second f derivative is

    E[T_ff] + 2β Cov(T_f,u) + β² Cov(T,(u−E[u])²).

For each pulse endpoint bound the exponential at the earliest age and
smallest f, and the derivative factors at the latest nominal age. Summing
absolute contributions gives H0, H1, H2 for T and its two derivatives.
The covariance bound by a quarter of the product of ranges gives curvature
at most H2 + β H1 + β² H0/2. Multiply by the squared f step divided by
eight, in addition to the inner detector interpolation and shell tail
(the earliest f covers the tail). Floating point rounding is unverified.

Under #7 registration 8235166449 all 96 order-32 intervals at each
resolution overlap their order-40 checks on a 5 by 5 grid with tails
and 1e−18 K padding. Corners miss no sampled extrema beyond uncertainty,
which cannot establish a bound between samples. One panel per axis gives
36 within radius 1e−12 K, 58 separated by more than twice that and two
unresolved. Sixteen per axis gives 38 within and 58 separated.

合成重置探测器的独立时间常数与共钟因子联合变化。时钟相对半宽
1e−4 的 48 项均有超差见证，1e−6 时细分后 38 项达标、10 项超差。
四角未漏掉网格极值不保证覆盖连续域。未计跨门记忆，未严格控制舍入。

### Continuous detector memory / 连续探测器记忆

Add the following field to the installed cooling_points example.
Omit reset_tau_s. The two initial rises are exact model inputs in K.

```json
{"tracking":{"activation_s":4e-9,"initial_K":[0,0],"tau_s":5e-9}}
```

The detector obeys τ dy/dt = T − y even in gaps. Each channel shifts
both activation and gate times by its offset. For elapsed time d from
positive activation to gate end, rise_K is exp(−d/τ) times initial_K
plus the normalized exponential readout over d times 1−exp(−d/τ).
Only the latter term contributes a modal tail. A snapshot reads the
current detector state. Gate order and overlaps do not change it.

Run `python -I benchmarks/cooling_memory.py` after installation. Gauss
integration of order-40 instantaneous fields at 24 and 64 nodes agrees
with the order-32 analytic convolution within 1e−12 K on 24/24 each
(including eight initial values). Only 3/16 later states agree with
starting each gate at zero without normalizing. Quadrature and rounding
errors lack rigorous bounds. The sources are synthetic point powers.

安装示例增加上述 tracking 字段，省去 reset_tau_s。各接收器在启动时刻
和各门同时加偏移，门间持续跟踪，零宽门也读取当前状态。初值按精确温升
处理。合成点源对照中，若逐门清零且不归一，后续 16 项有 13 项超差。

### Joint timing and material errors / 时标与材料误差

Run `python -I benchmarks/memory_band.py`. For positive conductivity and
capacity factors k,c, common time multiplier f and absolute lifetime τ,
`memory_band.enclose` uses thermal time q=fk/c, amplitude 1/k and
detector argument z=df/τ for nominal elapsed seconds d. Bounding these
three separately enlarges the feasible set. Initial conditions stay fixed.
Bilinear interpolation on q,z has error bounded by the sum of each
second derivative bound times its squared step divided by eight.
For q, sum both pulse edges in absolute value with the earliest
exponential and latest squared age times squared nominal decay rate.
For z, integrate the absolute second derivative of z exp(−zv) over
normalized age v in [0,1], bounded by min(1+z/3,4/z²), and add
the decaying initial term. Use the earliest thermal activation for
the omitted shell and maximum detector mass for its weight.

The synthetic example checks 16 later readings over eight boxes
(k and c each independently ±1 or 100 ppm at the same grade, f ±1
or 100 ppm, τ ±100 or 10000 ppm). Both one and sixteen panels per
axis give 12 radii within 1e−12 K, 113 separated by physical samples
and three unresolved. Order-40 corners and center agree with all
order-32 boxes allowing both tails and 1e−18 K padding per side.
No directed rounding or measured calibration.

热时间与探测器时间共用时钟，分别取界会放宽联合范围。固定启动初值，
保留门间记忆。两档细分各 128 项中达标 12 项、分离 113 项、未决 3 项。
假定误差仅用于合成分析，未包浮点舍入。

Use `physical=True` to interpolate in k, 1/c, f, 1/τ directly, with
panels on the last axis only. The thermal error field then includes
all first three axes. Write B0,B1,B2 for pulse-edge absolute bounds on
the temperature and its first two q derivatives, including 1/k.
For k, the second derivative times k² is bounded by
2B0+2qB1+q²B2. For reciprocal capacity scaled similarly it is q²B2.
Both q and z move with f. The mixed derivative term after multiplying
by f² costs at most 4qB1 since the integrated absolute first derivative
of the exponential kernel times z is at most two. Add q²B2, 4B0 and
the initial-state curvature. Maximize terms separately on the box.

```sh
python -I benchmarks/memory_band.py | python -I benchmarks/physical_band.py
```

One of the previous three unresolved readings meets the target at
16 panels. At 128 all three do, with widths about 1.102, 0.937 and
1.936 in units of 1e−12 K. The 113 separations remain.

按物理参数保留共同变化后，原未决三项在 16 段解决一项，128 段全部
达标。共 15/128 达标，余下 113 项仍有分离见证，未改精度判据。

### Independent heat kernel / 独立镜像核

Run `python -I benchmarks/cooling_images.py` with NumPy and SciPy.
`cooling_images.probabilities` integrates a unit point impulse over a
rectangular receiver at each positive age. Each axis has image centers
2jL ± x. Use equal signs laterally and alternating periods with odd
reflection in depth. Integrate Gaussian mass with variance twice the
diffusivity times age. Multiply the three masses and integrate first
over the source pulse, then over the detector history. Divide deposited
joules by receiver volume and volumetric heat capacity.

Add a third box spanning [.21,.64] × [.36,.84] × [.28,.69] times L
with a 1 ns delay. At either ±1 or ±3 image periods, 8 nodes per time
axis meet 1e−12 K in 18/24 later states. Both 24 and 64 nodes meet it
in 24/24. The largest difference including modal tail and 1e−18 K
padding at 64 nodes and ±3 periods is below 1.01e−18 K. This checks a
separate numerical representation of the same point problem. No
rigorous image, quadrature or floating-point error enclosure is implied.

用镜像高斯积分独立核对混合边界的真实点源。第三接收区仅覆盖各轴一部分。
两重时间积分每轴 8 节点时仍有 6 项超差，24 和 64 节点均 24/24 达标。
这是数值对照，未验证网格沉积或真实仪器。

### Deposited volume / 体元沉积

`cooling_cells.deposit` returns points_m, power_W and widths_m for
cooling_points, plus centroid_shift_m and power_error_W to retain
separately. With positive widths per axis, the point coordinates become
box centers. Each power is spread uniformly in that box, multiplying
each source factor by sinc of half the phase across the box. The upper
face check allows one floating-point step. Without widths the original
point model applies. Nearest deposition uses the containing cell,
breaking exact interior ties toward larger indices. Linear deposition
uses weights on neighboring centers and rejects extrapolation.

Run `python -I benchmarks/cooling_cells.py`. Compare the same 24 states
as the image study to the original point targets at 1e−12 K.
At 8 cells per axis, integrating each deposited volume with 4 and 8
Gauss nodes per axis differs from the analytic box by at most 1.58e−17
and 8e−23 K. This integration check does not bound deposition error.

| Cells per axis / 每轴格数 | 8 | 16 | 32 | 64 | 128 | 256 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Nearest / 最近 | 0 | 0 | 0 | 0 | 0 | 1 |
| Linear / 三线性 | 0 | 0 | 0 | 2 | 6 | 12 |

表中为每 24 项达标数，其余均有超过目标的数值差。三线性分配保持
总功率和质心，256 格时最大温升差仍约 7.29e−12 K。最近体元的误差
随网格加密并不单调。体元内部是均匀体热源，不能等同于真点源。

### Recovering point readings / 从体元读数外推点源

For linear deposition on grids with identical fractional positions
relative to cell centers, each source displacement has the same
distribution scaled by cell size. Its first moment vanishes.
`cell_recovery.weights` preserves constants and cancels moments two
and optionally three. Apply the signed weights to computed readings,
never to physical source powers. `spatial_error` requires exact
rational position fractions and the validated nominal geometry,
a zero detector initial state and common protocol. It rejects
unmatched phases. For a mode with dimensionless wave vector k the
directional derivative of order m is bounded by |k|^m, by expanding
the sine/cosine product into exponentials. Each displacement is at
most 1.5√3 cell widths. Sum the mth Taylor remainder in absolute value
for retained modes, then add both point and weighted box tails.

Run `python -I benchmarks/cell_recovery.py`. Entries count 24 later
readings within 1e−12 K. The bounds include nominal rounding padding,
without rigorous floating-point enclosure.

| Refinements / 倍率 | N=8 | 16 | 32 | 64 |
| --- | ---: | ---: | ---: | ---: |
| 1,6 observed | 5 | 24 | 24 | 24 |
| 1,6 bounded | 0 | 0 | 0 | 0 |
| 1,6,11 observed | 24 | 24 | 24 | 24 |
| 1,6,11 bounded | 0 | 0 | 16 | 24 |
| 1,2 blind | 0 | 0 | 2 | 8 |
| 1,2,3 blind | 0 | 1 | 8 | 17 |

三线性分配在亚格相位相同时可抵消二阶与三阶项。外推针对读数，实际
体元功率不变。表中逐项对照与独立余项界分列，盲用不匹配倍率没有
此余项保证。各组最高分辨率不同，不能作为等成本比较。

### Phase-independent spreading / 不要求亚格相位相同的分配

Set method to cubic in both deposit and spatial_error. The cubic cardinal
B-spline assigns nonnegative weights to four centers on each axis and
requires the point to be at least 1.5 cells from the faces. In cell units
the centered moments of orders one to four are 0, 1/3, 0 and
1/3−t²(1−t)² at fractional position t. Adding a uniform displacement
within each cell raises the variance to 5/12 and the fourth moment to
at most 41/80. By independence the fourth moment along a unit direction
is at most 3(5/12)². Odd moments through degree three vanish. Thus
(4 fine − coarse)/3 cancels all terms through degree three except
the point value even at unrelated subcell phases, for a doubled grid.

Run `python -I benchmarks/spline_cells.py`. At base N=8,16,32,64
the original and held point sets each meet 1e−12 K on 0,5,24,24
of 24 readings. The independent fourth-order bounds give 0,0,11,24.
At N=64 the linear unaligned control reaches 8/24 on each set.
This changes the source representation and costs more cells per point.
It does not justify modifying a prescribed physical volume source.

每轴最多四个相邻中心，格内均匀。两档读数外推不再要求相同的亚格
相位，负权只用于计算外推。两个点集在 64 与 128 格联合时各 24/24
达标。边界外推未支持，真实体热源不能用这种方法替换。

### Folded image weights / 边界镜像权重

`cooling_cells.folded` supports the cubic stencil near boundaries
for this cube only. Mirror cell centers across each face, negating
the weight only across the bath. The mode extension has precisely
these parities. Each negative weight pairs with a nearer positive
one of at least equal size because the cubic kernel decreases with
distance. cancelled_W records twice the lower ghost mass per point.
At z=0 the entire source cancels in this boundary limit. The sum
of equivalent watts and cancelled watts recovers input watts.
Do not send the equivalent weights as physical deposited powers.
Use method folded for the fourth-moment remainder, evaluated before
reflection. Setting odd_bath false is an intentionally wrong control.

Run `python -I benchmarks/mixed_fold.py`. The near-face and on-face
point sets each reach 24/24 at base grids 32 and 64. Independent
bounds reach 11 and 24 respectively. Treating the bath as even
reaches only 1/24 and 0/24 at 64 on the two sets.

恒温面奇反射，其余面偶反射。折回得到的是模态响应的等效体元权重，
与逐点抵消瓦数合计才等于输入功率。恰在恒温面时取内部点的极限。
此分解不能作为实际热沉积或浴面瞬时热流。对照沿用原温升目标。

[Calibrate detector lifetime from a separate step / 独立阶跃标定](step_decay.md)

[Steady top contrasts with Physics / 稳态顶面空间对照](top_moment.md)

For an interior steady harmonic receiver only, see
[positive six-point deposition](top_moment.md#positive-six-point-deposition--非负六点分配).
The gaussian5 weights are available in deposit. The two-grid
spatial_error and folded rules do not use them.
六点分配的稳态调和余项不能直接用于瞬态误差或边界折回。

### Transient three-grid recovery / 瞬态三网格读数恢复

For three positive grids with interior support, spatial_error also
handles transient gaussian5 recovery. Use method="gaussian5" for
both deposit and spatial_error and call
`cell_recovery.weights((1,2,4), even=True)` for the readout coefficients
(1,−20,64)/45. Keep the deposits positive and extrapolate only the
readings. The folded option still uses its own cubic rule.

Adding an independent uniform displacement in each receiving cell to
the six-point displacement gives variance 7/12, fourth moment 81/80
and zero odd moments through degree five. The sixth moment is at most
83/40 + 15(3/4)/12 + 15(1/2)/80 + 1/448 < 25/8. Independence and the
bounds 81/80 ≤ 3(7/12)² and 15(7/12)³ ≤ 25/8 give the same sixth
moment limit along every unit direction. The second and fourth terms
scale as N⁻² and N⁻⁴ even at differing subcell phases. Cancel them by
interpolating at zero in inverse grid size squared. For a modal wave
vector of dimensionless norm k, bound the residual on each grid by
(25/8)(k/N)⁶/6!, then sum with absolute extrapolation coefficients.
Add all modal tails separately.

Run `python -I benchmarks/gaussian_recovery.py` for the
[transient comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238392377).
Both point sets meet 1 pK on 24/24 readings at finest N=64 with
either rule. The old cubic bound gives 11/24 and the six-point
bound 23/24 on each. At 5 ns the last unresolved upper bound is
1.416 pK rounded up. Both rules bound all readings at finest
128 and 256. These are continuous volume-kernel evaluations at fixed
finest resolution, with different costs. No transient network error
is included.

三档 gaussian5 正体元只在读数上外推，消去二阶和四阶。各轴再加
均匀体元位移，六阶方向矩统一不超过 25/8。最细 64 格时两点集各
24 项数值均通过，余项界各由三次双网格 11 项增至 23 项。最细 128
和 256 格时均能界定全部读数。此处未计热网络离散误差或严格舍入，
同最细分辨率也不代表等计算量。

### Choosing grid sizes / 选择三档分辨率

```python
from os_photonics.cell_recovery import allocate
plan = allocate(candidates=range(16,65), max_cells=16**3+32**3+64**3,
                max_amplification=3)
print(plan["grids"], plan["coeff"])
```

Pass cells=1 and factors=plan["grids"] to spatial_error for these
absolute grid sizes. Check source support against the smallest grid.
Enumerate triples from the finite list, minimizing Σ|w|/N⁶ with a
cap on Σ|w| for additive errors. Break ties by amplification, then
cell count, then lexicographically. None means no admissible triple.
This objective controls only the spatial term. Check all other pads
on the chosen grids. Cost counts logical cells, independent of
implementation, sparsity and caching.

Run `python benchmarks/grid_budget.py` for the
[fixed budget comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238424606).
Before looking at receiver values, limiting amplification to 3 selects
19,40,61 with 297840 cells and amplification 2.949 rounded up.
A limit of 6 and the unrestricted search both select 23,45,58 with
298404 cells and amplification 5.095 rounded up. Each bounds 48/48
at 1 pK, with maximum total pads below 0.757 and 0.620 pK respectively.

在相同逻辑格数上限下，单按六阶余项系数和允许的误差放大选取三档
分辨率。放大限值 3 时选 19、40、61，限值 6 时选 23、45、58。
两点集共 48 项均满足 1 pK，仍需另计实际求解器偏差与舍入。

### Pulse ages to a Physics grid / 脉冲年龄转瞬态网格

With NumPy call `os_photonics.cooling_exchange.request` after deposit.
Pass the common length_m, conductivity_W_mK, capacity_J_m3K, cells per
axis, deposited points_m and power_W, receivers_m, offsets_s, history,
positive ends_s, bath_K and load multiplier scale. For the mixed cube
the bottom is at bath_K and the remaining faces are insulated. The
linear model starts at bath temperature at the oldest pulse onset.
If T is the oldest age, pulse [a,b] contributes on [T−b,T−a).
Overlaps add. Read each receiver at T plus the requested elapsed time
and its own offset. This gives instantaneous temperatures. No detector
lag or activation reset is applied.

Send the returned request field to Physics solve. indices[i][j]
selects the saved time for end i and receiver j. From grid_probes[str(j)]
subtract bath_K from history_K then divide by scale. For grid_modal
history_rise_K simply divide by scale. Both are on the same cell grid.
The bench frame uses x fastest and integrated watts per cell. The
pulse format and the point-power exchange remain unchanged.

With [Physics e56c8ce5](https://github.com/JunLin615/os-physics/tree/e56c8ce5cee9358d5b5127a432731490cf533161)
run `python -I tests/cooling_exchange.py` and
`python -I benchmarks/cooling_exchange.py` for the
[network check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238475666).
Use 300 K bath and scale 1e8. At 4, 17 and 32 ns plus receiver offsets,
sparse exponential agrees with the Physics mixed-grid transform within
1.20e−21 K across all 54 readings. None reaches 1 pK against the
order 32 continuous point series. Worst differences are 15.54,
6.84 and 3.88 nK rounded up at 8,12,16 cells per axis. At 16 cells
the continuous volume-source discrepancy reaches 5.17 nK. Changes from
source spreading and the network can partially cancel.

以最早一次脉冲开始为时间零点，将各段年龄倒序映射到物理时间，
重叠功率相加，按各接收器偏移插入独立读数时刻。原点与留出两点集
各三接收器、三瞬时读数、三网格。离散两解 54/54 一致，对连续点源
0/54 达 1 pK。体元扩散误差与格网误差可能抵消。此处未加探测器
滤波，不能替代连续跨门结果。

### Match a detector activation / 对齐探测器激活时刻

For a saved one-pole response y on times_s and exact desired rise u
at sample i, use `cooling_exchange.activate`. Supply indicated_K and
its optional absolute radius_K in scaled units, baseline_K (bath for
absolute temperature, zero for rises), start=i, initial_rise_K=u in
physical K, lag_s and scale. Let v=(y−baseline)/scale. Return samples
from i onward as v(t)+(u−vᵢ) exp(−(t−tᵢ)/lag). At activation the
radius is zero. At later times add the two scaled radii with the
same exponential. This removes memory of earlier input without
resetting subsequent gates. It requires a common constant pole and
the same post-activation input. No timing uncertainty is included.

Run `python -I benchmarks/lag_grid.py` with the same Physics pin for
the [four-lifetime replay](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238511999).
Activate at 4 ns plus each offset with zero indicated rise. At 17
and 32 ns plus that offset, the two continuous volume implementations
at order 32 agree to 2.39e−22 K across 144 readings. Physics tail
radii after activation replacement reach 4.18 nK rounded up because
the triangle bound carries pre-activation errors. The independent
Photonics tail starts at activation. Agreement of truncated values
does not remove the omitted tail.

At grids 8,12,16 the mixed cell modes meet 1 pK against continuous
point readings on 0,0,1 of 48 respectively. At 16 the largest change
from using linearly interpolated saved grid temperatures instead of
the grid modes reaches 1.45 nK. The continuous volume versus point
change reaches 3.12 nK. Each comparison answers a different question.

按接收器偏移后的激活时刻替换一阶指示初值，以后不复位。两仓
连续体元有限模和 144/144 一致，但保守地传播激活前的尾项会使
Physics 半宽达到约 4.17 nK。离散模态读数对连续点源仅 1/144
达 1 pK，保存温度插值也有独立误差。不可把有限和一致当作点源精度。
