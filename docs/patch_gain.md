# Pump gain and prediction / 泵浦增益与预测

```python
from os_photonics.patch_gain import patch_gain
square = dict(frame="bench", nodes_m=[[0,0,0],[1,0,0],[1,1,0],[0,1,0]],
              triangles=[[0,1,2],[0,2,3]])
sensor = dict(square, source="analytic", unit="K", heat_per_W=[1]*4,
              force_per_N=[[0]*3]*4,
              absolute_error=dict(heat_per_W=[1]*4, force_per_N=[[0]*3]*4))
row = dict(source="uniform", footprint=square, flux_W_m2=[1]*4, traction_Pa=[[0]*3]*4)
training = [dict(row, gain_group="a", interval=[1, 1.25])]
out = patch_gain(sensitivity=sensor, observations=training, forecast=dict(row, gain_group="b"),
                 gain_limits={"a":[.5,2], "b":[1,3]})
print(out["status"], out["outer"])  # computed [0.5, 6.0]
```

Use the [spatial calibration](patch_loads.md) inputs. Assign every
training row and the one unlabeled forecast a gain_group. Supply
an ordered pair of strictly positive power multipliers for each group.
A gain scales both absorbed power and all three traction components.
It does not scale the observation interval. All rows share the same
box of nodal readout sensitivities. The readout remains linear and
the spatial distributions must be known up to these scalar gains.
Do not use this model for intensity-dependent absorption, changes of
beam shape or separate drifts of force and heating.

In the snippet the nominal response to 1 W lies in [0,2] K. The
training interval with multiplier a gives [0.5,2] K at unit gain.
The independent b makes [0.5,6] K possible. With gain_group="a"
for both rows and only a in gain_limits, the prediction instead
stays in [1,1.25] K.

## Computation / 计算

Let x be the shared coefficient vector with center c and half-widths
e. For training row Aᵢ in group k, gain gₖ, require
lᵢ ≤ gₖ Aᵢ x ≤ hᵢ. Write G for the forecast gain, f for the new
load row and zₖ = G/gₖ. Replace x with Gx = Gc + e ⊙ p. Then

    −G ≤ pⱼ ≤ G
    gₖ,min zₖ ≤ G ≤ gₖ,max zₖ
    lᵢ zₖ ≤ Aᵢ (Gc + e ⊙ p) ≤ hᵢ zₖ

For rows sharing the forecast gain zₖ=1. The objective is
f(Gc + e ⊙ p). This is a linear program including G itself.
SciPy proposes endpoint vectors and training weights. Feasibility
uses rational checks after restoring gains and coefficients. Returned
gains, heat_per_W and force_per_N in witnesses are rational strings
readable with fractions.Fraction. Convex interpolation in transformed
coordinates gives an inner interval, rounded inward. It can be null
if the endpoint span leaves no representable interval.

For either sign s, any weights w, put r = s f − Σ wᵢ Aᵢ. Define
B = r·c + Σ |rⱼ| eⱼ and Sₖ = Σᵢ∈ₖ max(wᵢ lᵢ, wᵢ hᵢ). An upper bound
on s G f x is

    S_forecast + max_G G (B + Σ_other groups max_{gₖ} Sₖ/gₖ).

Compute each maximum at the two endpoints after summing within the
group. Rational evaluation with outward rounding gives outer.
The two witnesses report the weights for s=−1 and +1 respectively.
Use the gap between inner and outer to check tightness. Missing
sensitivity or failure to verify feasibility gives unresolved.
That status does not establish incompatibility.

## Synthetic comparison / 合成比较

Run `OPENBLAS_NUM_THREADS=1 python examples/patch_gain.py` with
SciPy, Node and [Physics 29aba356](https://github.com/JunLin615/os-physics/tree/29aba3565a57575e12641019502b8d84563d8936).
Reuse the [two-pump comparison](patch_loads.md#changing-the-heat-to-force-ratio--改变热力比)
with every pump gain in [0.97,1.03]. The known target is the unit-gain
700 nm continuum response. This [post-hoc robustness check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223219967)
keeps the original calibration intervals fixed.

| Gain sharing / 增益关系 | Predicted OPD / 预测光程 (pm) | Relative upper estimate / 相对误差上估计 |
|---|---:|---:|
| All common / 全共用 | [−28.52185, −28.51936] | 0.00676% |
| Common training, independent test / 训练共用 | [−30.28609, −26.85804] | 6.193% |
| Per wavelength / 各波长独立 | [−30.61058, −26.55242] | 7.331% |

The first two cases also follow from the 1.68 and −0.68 load
combination, multiplying the resulting interval by the forecast
to training gain ratio. All inner endpoints are within 10⁻²⁰ m
of the corresponding outer endpoints in this run. Both independent
forecast cases admit errors exceeding 5%. There are no measured
gain or response data.

每次加载给出 gain_group。同组的正功率倍率同时缩放热流与牵引，
不改变观测区间、空间形状或灵敏度系数。设预测增益为 G，各组增益为
gₖ，代入 zₖ=G/gₖ 与上式中的 p 后得到线性规划。用有理数复核候选
增益和系数，返回的见证按有理字符串保存。在变换后的空间内作凸组合
得到内界。外界按训练权重先在同组求和，再在增益端点取最大值。
覆盖不全或未核实可行性时保持未决。

合成条带仍用既有 450 和 532 nm 训练观测、单位增益的 700 nm
连续目标。各组均有 ±3% 增益误差时，全共用仍通过 5% 目标。
改为预测增益独立，或各波长独立，均有超限见证。这是已知目标的
事后压力测试，不代表仪器误差统计。

## Ratio measurements / 相对功率信息

```python
ratio = dict(numerator="b", denominator="a", interval=[.99,1.01])
out = patch_gain(sensitivity=sensor, observations=training, forecast=dict(row, gain_group="b"),
                 gain_limits={"a":[.5,2], "b":[1,3]}, ratios=[ratio])
print(out["inner"], out["outer"])
```

Use the unit square above. The interval bounds the ratio of **gain
multipliers** b/a. The actual optical power ratio also includes the
nominal powers. If using detector readings, first account for dark
response, wavelength sensitivity, timing and all other uncertainties.
The calculation uses deterministic simultaneous limits. It does not
infer them from counts.

For each upper ratio gᵢ/gⱼ ≤ U include zⱼ ≤ U zᵢ in the program.
The lower limit supplies a second inequality with reversed indices
and reciprocal limit. For a nonnegative multiplier t add t(U zᵢ−zⱼ)
to the expression being bounded above. This replaces Sᵢ by Sᵢ+tU
and Sⱼ by Sⱼ−t in the previous formula. Returned ratio_multipliers
follow input order, upper then reciprocal lower.

To produce feasible endpoint witnesses, compute the tightest implied
upper ratios along paths by multiplying limits. A unit reference
group represents absolute gain bounds. A cycle with product below
one proves incompatible ratios. Otherwise choose gains in succession,
respecting both directions of every implied limit against all prior
choices. Check the training observations again after this projection.
The code uses exact rational ratios of binary inputs. Specify enough
width to account for rounding of empirical limits.

### 610 nm comparison / 610 nm 对照

Run `OPENBLAS_NUM_THREADS=1 python examples/patch_monitor_check.py`.
The [registered study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223297082)
and [frozen predictions](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223323489)
use the same training conditions with a new 610 nm pump. Set the
synthetic index to 1+1.5i. The finite film and opaque heat and pressure
agree within 3×10⁻¹⁶ relative in the recorded run. At unit gain the
independent continuum target is [−16.16986,−16.16881] pm including
the original tail and numerical allowances.

| Additional ratios / 增益比约束 | Outer OPD / 光程外界 (pm) | Relative upper estimate / 相对误差上估计 |
|---|---:|---:|
| None / 无 | [−17.17005, −15.22694] | 6.193% |
| 610/532 | [−16.45852, −15.88899] | 1.792% |
| 610/532 and 532/450 | [−16.35628, −15.98288] | 1.160% |

Every absolute gain stays in [0.97,1.03] and each listed ratio in
[0.99,1.01]. The continuum interval lies inside all three inner
ranges. With no ratio there is a verified witness missing by more
than 5%. Both monitored cases pass the 5% comparison over the entire
family. This is a synthetic information study. No real monitor,
power synchronization or responsivity calibration was tested.

可选 ratios 输入限定两个组的功率**增益之比**，实际功率比还包含标称
功率比。若由探测器读数推导需先计入暗响应、波长响应、同步和相关误差。
每个上限在变换后成为线性约束，下限取倒数并交换组。外界按输入顺序
给出上限与倒数下限的非负乘子。生成可行见证时先沿所有路径乘积求得
隐含比值界，若环路上限乘积小于一则约束不相容。逐组选择满足既有
赋值的增益后，再复核训练读数。

新增 610 nm 合成泵浦光程预测先冻结再核对。三波段绝对增益均保留
±3% 范围。无相对信息时存在超出 5% 的见证。给定 610/532 的
±1% 比值约束后全族通过，追加 532/450 比值后范围继续缩小。
全部目标均落在各自内界内。此处没有实测标定或硬件同步证据。

## Counted relative powers / 由计数约束相对功率

```python
from os_photonics.patch_monitor_counts import solve
# Use sensor, row and training from the first example.
frames = [dict(gain_group=k, count=20100, dark_count=1000, duration_ratio=10,
               response=[19960,20040]) for k in ("a","b")]
monitor = dict(source="fixed synthetic on/off totals", kind="synthetic",
               alpha=.05, frames=frames, simultaneous=True, unsaturated=True,
               stable_background=True, linear_poisson=True, common_scale=True)
request = dict(sensitivity=sensor, observations=training, forecast=dict(row, gain_group="b"),
               gain_limits={"a":[.5,2], "b":[1,3]}, monitor=monitor)
result = solve(**request)
if result["status"] == "computed":
    print(result["prediction"]["outer"])
```

Send the same request as JSON with
`python -I -m os_photonics.patch_monitor_counts < request.json`.
For only the joint count constraints use
`from os_photonics.patch_monitor_counts import prepare` and
`prepare(gain_limits=request["gain_limits"], **monitor)`.

Use one fixed on/off pair per gain group. Keep raw nonnegative integer
counts up to 10¹². duration_ratio is dark exposure time divided by
illuminated time. Declare synthetic or measured provenance. Require
synchronized illuminated monitoring with constant gain for the
corresponding loads, linear unsaturated Poisson counts, stationary
background and one common unknown positive scale s. Unverified flags
leave the prediction unresolved. Flag declarations alone give no
evidence of measurement quality.

For channel i let dᵢ be the background mean during illumination.
The on mean is dᵢ + s gᵢ rᵢ and the dark mean is duration_ratio × dᵢ.
response bounds rᵢ in counts at nominal gain and unit scale, including
nominal exposure, wavelength, split ratio and detector response.
Allow an independent interval per channel. Any calibration uncertainty
outside these limits needs its own error budget.

Use the existing Poisson Chernoff inversion with threshold
log(4m/alpha) for each of m on/off pairs. The union bound covers the
two tails of each of the 2m means. This is a fixed family without
optional stopping. Subtract the time-scaled dark interval and divide
by the positive response interval to get [aᵢ,bᵢ] for s gᵢ. Given
positive gains, a common positive s exists if the intervals
[aᵢ/gᵢ,bᵢ/gᵢ] have positive upper endpoints and intersect pairwise.
Thus require aᵢ/bⱼ ≤ gᵢ/gⱼ ≤ bᵢ/aⱼ, omitting the upper restriction
when aⱼ=0. Intersect with the original gain limits. No ratio is
clipped at one. Count inversion is numerical. Subsequent constraints
use exact rational arithmetic on those floating endpoints. Each
forecast witness includes a compatible monitor_scale.

Run `OPENBLAS_NUM_THREADS=1 python examples/patch_monitor_counts.py`.
The [fixed count study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223376236)
uses the known 610 nm target. Each of the three channels has on count
N+100, dark count 1000, duration ratio 10 and response N with the
listed fractional half-width. Use alpha=0.05 separately per design.

| N | Response / 响应 | Gain ratio / 增益比 | Relative upper estimate / 相对误差上估计 |
|---:|---:|---:|---:|
| 200 | ±0.2% | [0.94174,1.06186] | 6.193% |
| 20 000 | ±0.2% | [0.94934,1.05337] | 5.344% |
| 2 000 000 | ±0.2% | [0.99134,1.00874] | 0.880% |
| 2 000 000 | ±3% | [0.94174,1.06186] | 6.193% |

Only the third case meets 5% over the whole compatible family. Each
other case admits a witness above 5%. These are synthetic integer
examples, with no statistical power study or simultaneous confidence
claim across designs.

每个增益组给出一对预先固定的原始亮暗计数。暗场时长比为暗场曝光
除以亮场曝光。要求亮场同步、增益适用于对应加载、未饱和、背景稳定、
线性泊松及共用未知正尺度。缺少任一前提时未决。响应区间需含波长、
分光、探测器及标称曝光差异。用联合风险约束全部亮暗均值，扣除暗场
后换算成增益乘共用尺度的区间。由各路尺度区间两两相交得到成对
增益比范围。净下界为零时不强行相除，结果也不截断至一。

已知 610 nm 目标上按表中固定合成读数复算。各设计单独使用 0.05
风险。只有第三组全族满足 5% 要求。最高计数下若相对响应半宽为
3%，仍存在超限见证。没有实测、统计功效或跨设计联合覆盖率证据。

## Independent probe counts / 独立探测计数

Use [signed path inversion](patch_phase.md) to compare the predicted
path with complementary probe counts. The pump monitor does not
supply a probe phase. Compare the regions only after checking phase
zero, synchronization and any joint confidence budget.

可用[有符号光程反演](patch_phase.md)独立检查探测端计数。
泵浦监测不提供探测相位。联合比较需另查零位、同步与联合风险。
