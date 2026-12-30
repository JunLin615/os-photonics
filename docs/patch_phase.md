# Signed probe paths from counts / 由计数反演有符号光程

```python
from os_photonics.patch_phase import solve

def port(count):
    return dict(count=count, dark_count=1000, duration_ratio=10)

def frame(bias, d, s):
    return dict(bias_turns=bias, difference=port(d), sum=port(s),
                response_ratio=[.999999,1.000001], visibility=[.9999999999,1])

request = dict(source="synthetic complementary counts", kind="synthetic",
               wavelength_nm=633, prior_m=[-1e-10,1e-10], zero_turns=[-1e-7,1e-7],
               frames=[frame(0, 5252, 799999994948),
                       frame(.25, 399935800100, 400064200100)],
               alpha=.05, max_arcs=64, stationary=True, simultaneous=True,
               unsaturated=True, linear_poisson=True, stable_background=True)
print(solve(**request)["regions_m"])
```

Or send the request as JSON to
`python -I -m os_photonics.patch_phase < request.json`. This readout
uses no pump calibration or mechanical solver. Supply a signed
optical path d in metres as a bounded search interval prior_m.
For the [guided cube](patch_loads.md) d is twice the difference of
the two front displacements along +z. Do not double it again.
A single unknown phase zero z in zero_turns applies to all settings.
For a stationary weak probe with exact positive vacuum wavelength λ,
known additive phase step b in turns and visibility V in (0,1],

    p = (1−V)/2 + V sin²(π(b + z + d/λ))

is the optical power fraction in the difference port. The sum port
receives 1−p. Include imperfect overlap and unequal arm powers in
visibility. There is no additive stray light beyond the supplied
background model. V and the positive detector response ratio r
(difference over sum) may vary independently within their intervals
at each step. Include static reflection phases in the common zero.

## Inversion / 反演

Each port supplies raw illuminated and dark counts and the dark/on
duration ratio. Require fixed exposures, simultaneous complementary
readings, linear unsaturated Poisson observations, stable backgrounds
and a stationary path across all steps. Use synthetic or measured
provenance. For m settings invert each of the 4m Poisson means with
the existing numerical Chernoff calculation at log(8m/alpha). Apply
one family budget, including when inspecting a step alone. No repeated
stopping rule is included.

Subtract time-scaled background means. For net means D,S the fraction
is D/(D+rS). Allow either port to go dark and require some positive
light overall. Invert the resulting fraction and visibility intervals
to bound sin². Bisect on [0,1/2] turns using rational sine enclosures.
When a comparison is unresolved, use the bound

    |sin²(πu) − sin²(πv)| ≥ 4 |u−v|²     for u,v in [0,1/2]

from the product of sines. Include both signs and every integer
translate inside the prior for z+d/λ. Intersect these unions across
steps **before** widening by the common zero and clipping to prior_m.
max_arcs limits generated arcs per intersection. Inspect status.
An empty intersection is incompatible. Missing acquisition assumptions,
exceeding the arc budget or retaining the entire nontrivial prior
gives unresolved. A bounded union can still contain both signs or
multiple periods. Endpoints are rounded outward after the numerical
count inversion. Nonempty regions do not establish the instrument
model or bias calibration.

## Synthetic replay / 合成复算

Run `OPENBLAS_NUM_THREADS=1 python examples/patch_phase.py` with Node,
SciPy and [Physics 29aba356](https://github.com/JunLin615/os-physics/tree/29aba3565a57575e12641019502b8d84563d8936).
Use the [declared design](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223451679)
with the earlier 610 nm left-half pump continuum path near −16.1693 pm
as generator. Compute the 633 nm difference and sum by complex field
subtraction and addition, separately round the signals, then add 100
background counts per port. Dark totals are 1000 over ten times the
duration. Use alpha=0.05 per two-step experiment, prior ±100 pm,
response ratio 1±10⁻⁶ and visibility from 1−loss to 1.

| Signal per step / 每步信号 | Zero half-width / 零位半宽 (turns) | Loss | Joint outer / 联合外界 (pm) | Relative upper estimate / 相对误差上估计 |
|---:|---:|---:|---:|---:|
| 10¹⁰ | 10⁻⁷ | 10⁻¹⁰ | [−21.123,−11.216] | 30.64% |
| 8×10¹¹ | 10⁻⁷ | 10⁻¹⁰ | [−16.637,−15.638] | 3.29% |
| 8×10¹¹ | 10⁻⁵ | 10⁻¹⁰ | [−22.904,−9.372] | 42.04% |
| 8×10¹¹ | 10⁻⁷ | 10⁻⁶ | [−16.637,−15.514] | 4.06% |

Zero bias alone retains both signs in all four cases. The quarter-turn
step resolves sign in each case. Both the quarter-turn step and joint
range meet the 5% comparison in rows two and four. With a ±1 µm
prior the separate control keeps three aliases. Another control
rejects inconsistent repeated steps even though separate zero shifts
would permit zero path in each one. These are deterministic synthetic
totals, without measured visibility, detector performance or resolution
evidence. A failed 5% outer check need not exclude a better estimate.

在给定双程光程先验中搜索，探测波长为真空波长。差端功率份额按上式
计算，和端为其补数。相位步为已知加性周数，反射等固定相位进入共用
零位。每步给出正可见度范围与差端对和端响应比。两个端口分别提供
原始亮暗计数和暗对亮时长比。所有相位步共用一次固定计数风险预算。
先反演扣暗后的功率份额，再枚举平方正弦的两支与整数周期。各步在
包含共用零位的相位轴上求交后，才消去零位并裁到先验内。结果可以
多段、跨零或未决。

在固定合成条带上，零偏置单独使用无法定符号。四分之一周相位步可
定符号，联合结果中仅表中第二、四行满足 5% 目标。扩大先验后仍有
三段别名。另有两帧各自允许零光程，却无法共用一个零位。所列计数
由复场正向生成，不表示仪器实测分辨率，也不含泵浦与探测两组联合
统计保证。

## One comparison risk / 合并计数风险

```python
from os_photonics.patch_joint import solve
result = solve(pump=pump, probes={"control": probe, "repeat": repeat},
               readout="bench 633 nm right minus left from cold baseline",
               registered=True, tolerance_m=1e-12, alpha=.05)
print(result["comparisons"])
```

Use the [counted pump request](patch_gain.md#counted-relative-powers--由计数约束相对功率)
and named probe requests above. Omit monitor and probe alpha fields.
Send the same arguments through
`python -I -m os_photonics.patch_joint < request.json`.
Set registered only for the same nominal loading, coordinate frame,
path order, phase baseline and readout. Give the probe an independent
prior. Do not restrict it to the predicted sign or predicted interval.
The software cannot establish registration or prior independence
from these fields. The pump model must report paths in metres.

Spend half of alpha once on the shared pump count family and divide
the rest equally among the fixed probe groups. The union bound requires
no statistical independence between groups. Include any further
calibration risks separately. All deterministic model and coefficient
bounds remain assumptions. The intervals describe model predictions
conditional on those assumptions.

For predicted interval [l,h] and every probe interval [a,b] report
[a−h,b−l] as probe minus prediction. Merge overlapping pieces only.
Compare each named probe against the same prediction separately.
A separated result rejects equality under the specified bounds.
Overlap alone cannot validate the model. Separately, within requires
all possible absolute differences to be at most tolerance_m and
outside requires all to be larger. Other cases give unresolved.
This distinction matters when there are aliases. A probe can overlap
the prediction in one branch but still admit large differences.

### Synthetic 488 nm pump / 合成 488 nm 泵浦

Run `OPENBLAS_NUM_THREADS=1 python examples/patch_joint.py` for the
pump forecast and `python examples/patch_joint_check.py` to generate
the complementary counts and compare. See the
[fixed design](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223537806)
and [frozen forecast](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223550056).
The 488 nm pump uses a synthetic index 1+i. The same 450 and 532 nm
training strips and eight-division response box apply. Each monitor
uses N=2×10⁶, ±0.2% response limits and the previous dark exposures.
Take two 633 nm probes at the high signal setting with zero half-width
10⁻⁷ turns. Assign 0.025 risk to the monitor and 0.0125 to each probe.

The pump prediction [−11.784,−11.573] pm contains the continuum
target near −11.678 pm. The control probe returns [−12.201,−11.063] pm.
The absolute discrepancy upper estimate is 0.721 pm, within the 1 pm
allowance. Adding 2 pm only to the generated probe path gives a signed
difference [1.362,2.749] pm, entirely outside. The generator offset
does not enter inversion. This is a deterministic example with
rounded counts, without claim of detection probability or measured
instrument performance.

共用泵浦监测只分配一次总风险的一半，余下一半平分给预先确定的各组
探测读数。输入需自行确认同一名义加载、基准、方向和坐标。探测光程
先验必须独立，不能按预测筛选符号。逐个探测读数与同一预测比较，
保留全部分支。交集非空不等于模型正确。容差判据另行检查全部允许
差值，有部分超限时保持未决。

合成 488 nm 泵浦预测先冻结再求连续目标。633 nm 探测端对照例的
绝对差上估计为 0.721 pm。在生成时仅给探测光程附加 2 pm，复算差值
区间为 [1.362,2.749] pm，整体超出 1 pm 容差。以上没有实测或检出概率
结论。

## A drifting common phase zero / 共用零位漂移

In the patch_joint request, optionally add references, a dictionary of
additional named probe requests. Give each a prior_m valid without
the pump model, for example [0,0] for an exact cold reference.
These exposures share the probe half of alpha equally with the
science groups and never enter the pump training set. Without drift
each group keeps its independent zero prior.

```python
drift = dict(clock="synthetic", times_s=dict(cold=0, control=1, perturbed=2),
             max_rate_turns_s=1e-7, shared_zero=True, max_pairs=64)
```

Add drift to assert that all groups use the same wavelength and
a common unwrapped phase zero on one clock. Provide an exact time in
seconds for each group. Simultaneous groups have the same zero. Keep
the path and zero constant during each group's phase steps. For
adjacent times require |zⱼ−zᵢ| ≤ max_rate_turns_s × |tⱼ−tᵢ|.
A change of readout convention, clock ambiguity or an unbounded jump
invalidates this assumption. Use shared_zero=False for unverified
registration. This leaves the requested comparison unresolved.

The single-group solver reports combined_turns for d/λ+z. Subtract
each prior path interval in turns to obtain a union of possible
zeros, intersecting with the given zero_turns. In time order, expand
each surviving union by the allowed drift and intersect with the
next union. Repeat backwards. A prefix and suffix with the same
central zero can be joined, so no continuous interpolation grid
is needed. Subtract each surviving zero interval from each measured
phase interval and clip back to the original path prior. max_pairs
limits this product per group. The original probe reconstructions
remain in probes. The projected groups in drift.groups determine
the comparisons. Different marginal extrema may require different
zero histories.

Run `python examples/patch_drift.py` in the same environment.
Use the [post-hoc stress test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223603937)
on the 488 nm example with an additional cold reference and all
initial zero limits widened to ±10⁻⁵ turns. Synthetic zero offsets
are zero throughout. The two probe groups compare separately to the
same pump prediction.

| Drift limit / 漂移界 (turn/s) | Control difference / 对照差 (pm) | Added 2 pm / 干扰差 (pm) |
|---|---:|---:|
| Independent / 独立 | [−6.908, 7.001] | [−4.918, 9.029] |
| 10⁻⁷ | [−1.311, 1.404] | [0.615, 3.495] |
| 10⁻⁶ | [−1.881, 1.973] | [−0.524, 4.634] |

At 10⁻⁷ turn/s the perturbed path excludes equality. All six 1 pm
tolerance checks remain unresolved. The finite count reference has
phase uncertainty even with a known cold path. These bounds give
no evidence for a physical clock's stability.

在联合请求中加入独立命名的 references，用先验给定参考光程，
例如冷态已知为零。探测端风险由所有参考组和工作组平分。可选 drift
要求同一波长、同一未折返相位零位与时钟，并指定各组时刻和每秒
最大漂移周数。组内相位步期间仍按静止处理，组间按相邻时差扩张
零位区间并与下一组求交，再逆序回传。按保留下来的零位重新投影
光程，保留不连续的多解。逐组极值未必对应同一漂移轨迹。

把既有 488 nm 合成例的各组初始零位放宽至 ±10⁻⁵ 周。每秒漂移
不超过 10⁻⁷ 周时，干扰组可排除零差，但仍不能确定绝对差是否超过
1 pm。表中六项容差检查均未决。已知冷光程也不能消除参考计数误差。

### A signed change with one zero history / 同一零位轨迹下的变化量

```python
drift["differences"] = [dict(first="control", second="perturbed", tolerance_m=1e-12)]
```

In drift.differences inspect each status, second_minus_first_m and
tolerance. The quantity is the change of measured path, with no
subtraction of the pump forecast. For identical pump response across
groups it is also the change of discrepancy. If loading changes
between groups, justify that interpretation separately.

Use turns. Let x be minus the first path divided by wavelength,
z the current phase zero and C the interval for z−x. Start with
each allowed first phase arc as C. For path interval X and zero
interval Z, tighten X against Z−C, Z against X+C and C against Z−X.
These are the three projections of a rectangle clipped by two
parallel lines. For drift allowance h, eliminating the previous
zero expands Z and C by h on both sides and leaves X unchanged.
Intersect Z with each surviving next zero interval and tighten
again. Keep these branches separate.

At the second group let y be minus its path in turns and D bound
z−y from a measured phase arc. Tighten y and D against the same Z
to obtain Y and the reduced D. The change x−y must lie in both
X−Y and D−C. These bounds suffice on that branch: the difference
constraints between x and y pass through the origin or z, and
the individual projections already include paths through both.
Merge overlapping results only at the end. The pair budget also
limits candidate states per transition. An exhausted difference
budget leaves the single-group projections available.

For the [same drift cases](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223673087),
compare the 2 s probe minus the 1 s probe. All entries below
are outward summaries in pm.

| Rate / 漂移界 (turn/s) | Subtract marginal intervals / 边缘区间相减 | One history / 同一轨迹 |
|---|---:|---:|
| 10⁻⁷ | [−0.577, 4.595] | [0.889, 3.129] |
| 10⁻⁶ | [−2.286, 6.304] | [0.319, 3.698] |

Both joint changes are positive, but the 1 pm change criterion
remains unresolved. All previous single-exposure results stand.
The script also checks reversed time order, three disconnected
aliases across an intermediate reference and pair exhaustion.

在 drift.differences 中指定两组名称及变化量容差。返回第二组减
第一组的光程差集。仅在预测载荷响应确实相同时，才可解释为偏差
的变化。以首帧负光程周数及当前零位为变量，保留两个区间及其差值
区间。随时间推进，扩张零位和差值区间，与下一时刻各分支分别求交。
末端同时用两组光程之差和同一零位下的相位差约束，再合并重叠部分。
两种漂移速率下单独区间相减均跨零，加入共同轨迹后可确定增量为正，
但相对 1 pm 容差的判定仍未决。各次绝对误差检查不变。
