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
