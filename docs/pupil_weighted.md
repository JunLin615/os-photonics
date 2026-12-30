# Two nonnegative monitor patterns / 两次非负加权曝光

Can leakage be decided without identifying the stop? Choose limit L
and test **transmitted watts minus L times surviving watts**. A strictly
positive residual implies leakage above L. A strictly negative one
implies leakage below L. Both imply a nonzero denominator. Keep zero
and possible darkness unresolved.

```python
from math import sqrt
from os_photonics.pupil_weighted import Monitor
layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15,1.45]*8]
design = dict(source="synthetic p pupil in air", target_nm=532, pilot_nm=600,
              stack=dict(layers=layers, substrate_n=1.52), limit=.04,
              target=[dict(u=[.62,.78], v=[-.04,.04], incident_W=1, polarization="p")],
              tiles=[64,1], angle_panels=16, levels=255)
monitor = Monitor(**design)
print(monitor.recipe())
def meter(x):
    return dict(gain=[.995,1.005], offset=[-.002,.002], reading=[x-.003,x+.003])
assessment = dict(calibration_source="synthetic boxes",
                  readings=dict(positive=meter(.05014124), negative=meter(.76650452)),
                  weight_error=1/510, chromatic_error=.005,
                  shift_u=[-.003,.003], shift_v=[-.001,.001])
print(monitor.assess(**assessment))
```

For the CLI pass a JSON object with design and optionally assessment
to `python -m os_photonics.pupil_weighted`. Run
`python benchmarks/pupil_weighted.py` after installation.

## Exposure design

Use the [continuous film model](pupil_film.md). Hold the direction
cosine rectangles, power per projected area, polarization and coating
fixed. For each tile i use the midpoint of the continuous transmission
enclosure minus L, times unmasked target power density. Use its positive
and negative parts as separate patterns. Scale each nonempty pattern to
peak integer code levels, round to nearest with ties to even, and return
codes in tile order alongside [u_min,u_max,v_min,v_max] rectangles.
Divide by levels to obtain intended relative intensity. A duty pattern
can use time multiplexing if the detector is linear, the stop stationary
and the angular intensities add incoherently. The detector collects
the entire pilot before the coating after the stop. Assume no light
outside the specified support and a common frame. No negative illumination
or simultaneous pixel readout is required. Only active patterns need
readings. Previous total and partial observations are unused.

Normalize each reading by a calibrated unmasked reference for its
actual illumination pattern. Apply independent positive gain, offset
and reading intervals as in [the sector monitor](sector_pupil.md).
Reference calibration must be included. Assume simultaneous error
coverage. The actual illumination relative to peak is in [0,1] within
weight_error of the command **including commanded zeros**. This is a
pointwise assumption over the pupil, requiring verification before use.
Blur or stray light outside these bounds invalidates the model.

For nominal intensity d and actual d+e let m and m' be their normalized
means of pilot survival M. Then

    (m−m') ∫d = ∫ e (m'−M).

The absolute difference is bounded by the larger of the possible
integrated increases and decreases divided by ∫d. Compute these using
min(weight_error,1−d) and min(weight_error,d). Enlarge the calibrated
interval by this allowance and by chromatic_error. Here the latter
bounds each **nominal weighted mean** difference at corresponding
pilot and target mask coordinates. Knowledge of the difference in
uniform whole-pupil means alone does not supply this bound. Report
the resulting constraints in diagnostics. Contradictory individual
readings give incompatible. The relaxation need not detect every joint
inconsistency.

## Bounding the sign

At nominal alignment solve separately with the lower and upper film
envelopes. Each pattern gives one interval on Σ areaᵢ dutyᵢ Mᵢ.
Nominal supports are disjoint. Sort by signed residual watts per unit
of weighted area and fill from the best end, respecting both bounds.
All zero-code tiles have free survival. Thus any quantization loss,
including a vanishing duty, is included. The midpoint used to choose
the exposure never substitutes for the response enclosure. To cover
registration, apply the [shared-edge variation](pupil_shift.md#shared-edges--公共边界)
to each signed density using the maximum absolute shift in each axis.
Intersect with the unconditional passive-mask range. residual_W is
an outer interval. Its endpoints need not be attained. The optical
envelopes have the floating-point limitations of anglebound.

## Synthetic replay

The [fixed design](https://github.com/JunLin615/os-photonics/blob/ce66aa23227f0b886f2fb27efa44170762824331/benchmarks/pupil_weighted.json)
uses the same air pupil, threshold and registration box as the earlier
[unweighted study](pupil_film.md), with an additional absolute half-code
intensity allowance. The two masks A and B both previously gave 50%
and 37.5%. All five masks are known examples. The original frozen
holdout study remains 0/3. Results below are retrospective. Independent
16-layer characteristic matrices use two midpoint grids.

| Mask | Positive reading | Negative reading | Residual mW | 160 × 80 mW | 320 × 160 mW |
|---|---:|---:|---:|---:|---:|
| A | 0.05014 | 0.76650 | −8.307 to −2.704 | −5.43868 | −5.43860 |
| B | 0.74788 | 0.48958 | 0.713 to 7.489 | 4.20674 | 4.20694 |
| soft | 0.03666 | 0.90607 | −8.513 to −3.948 | −6.48877 | −6.48871 |
| interrupted | 0.28213 | 0.65158 | −5.205 to 0.917 | −1.92012 | −1.92000 |
| opposite | 0.96334 | 0.09393 | 6.219 to 11.602 | 9.54815 | 9.54840 |

The sign for interrupted remains unresolved. Registration alone adds
1.743 and 1.870 mW to the two sides of the bound. The nominal-mean
allowances due to pattern error are 0.01112 and 0.00547. These exceed
the absolute illumination error because the patterns use different
fractions of full brightness. Separate synthetic checks perturb duty,
gain, offset and target survival together. No hardware performance,
noise floor or empirical calibration is claimed.

## 中文

以透射瓦数减去门槛乘幸存瓦数，严格正负分别支持高于、低于门槛。
区间包含零时未决。设计时取每块连续透射界中点减门槛，再乘投影功率
密度，正负部分分别归一到峰值编码 levels 并取整。只需非负亮度，
可在光阑稳定、线性且非相干的前提下用占空比实现。每次以实际图案的
无遮挡参考归一。光阑后、膜前总量读数各自含增益、零偏和读数误差。

weight_error 是相对峰值的逐点绝对误差，覆盖指令为零的位置。区外
假定无杂散光。按上式计算参考变化引起的加权平均误差。chromatic_error
需覆盖两个名义图案各自的跨波长保留均值偏差，整窗均值偏差不能替代。
每组按单位加权面积的有符号残差排序分配开放面积，零编码区域保留自由度。
用膜系透射上下界分别求残差两端，再按公共边跳跃计入连续配准误差。
中点只用于设计。结果沿用膜系的浮点局限。

上述均为已知遮挡的事后合成复验，未替换原预登记的 0/3。旧读数完全相同
的 A、B 用两次加权读数可判定在 4% 两侧，interrupted 仍未决。独立积分
值已知具体遮挡形状，不能直接用于读数推断。没有实测或实际仪器精度声明。

For one incompletely characterized source state across the target,
see [shared polarization](pupil_stokes.md).
若入射偏振未完全标定且全瞳共用，参见[偏振与遮挡](pupil_stokes.md)。
