# Common calibration changes / 共模校准与配准预算

Run `python benchmarks/pupil_budget.py` after installation. Use
`from os_photonics.pupil_budget import compare` with the design and
assessment from the [two-lobe example](pupil_stokes.md).

```python
from os_photonics.pupil_budget import compare
readout = {k:v for k,v in assessment.items() if k not in ("shift_u", "shift_v")}
budget = dict(design=design, assessment=readout, source="synthetic common scale",
              common=dict(center_nm=5.32, scale=.01, pilot=[.003,.001], target=[.003,.001]),
              independent=dict(center_nm=.1, scale=.0001, shift=[.0001,.0001]),
              fwhm_nm=[.4,.5], spectral_panels=2)
result = compare(**budget)
print(result["shared_all"])
```

The CLI `python -m os_photonics.pupil_budget` accepts this budget as
JSON. Keep the original duty codes, measured intervals, shared source
state and pre-coating mask model. Supply the shift model here only.
The pilot and target positions below refer to registration coordinates.
A common coordinate offset does not rotate the physical beam, change
its angle relative to the film or shift the stop independently.

## Which quantities move together?

Assume one dimensionless common factor x in [−1,1]. Inputs under
common are signed slopes, while independent gives nonnegative radii
of free symmetric residuals. For target design wavelength λ₀,

    center = λ₀ + common.center_nm x + eλ
    thickness multiplier = 1 + common.scale x + es
    shift = (common.pilot − common.target) x + ep

Bound |eλ|, |es| and the two components of |ep| by independent.center_nm,
independent.scale and independent.shift respectively. Use vacuum nm
and direction cosines (u,v). The Gaussian wavelength width fwhm_nm
is an independent closed range. See [spectral transfer](pupil_stokes.md)
for the core and passive tail assumptions. A calibration claim needs
a physical basis for each common slope and residual. A correlation
coefficient alone does not establish these hard bounds.

The independent_box control allows different factors throughout.
shared_position links the two registration coordinates of pilot and
target to one factor while optical changes remain independent.
shared_optics links wavelength and coating scale only. shared_all
uses one factor for all three equations. The last two subdivide x
into panels equal segments, default 1. Each segment keeps full
residual allowances. Optimize over all masks and allowed Stokes
states in each case. Take the outer interval across segments.
This can discard some remaining correlations inside each segment.
Read segments for transfer and relative registration inputs.
An unresolved enclosure alone cannot prove an adverse condition.

For constant scalar indices on a semi-infinite substrate the coating
phase depends on wavelength and thickness multiplier s via λ/s.
Admittances are unchanged. The extrema of center/s on a segment
occur at the two factor ends and residual corners because the
denominator is positive and the ratio of affine functions is
monotone or constant. Scale both center and width into effective
wavelengths, then use the nominal stack. effective_wavelength=true
marks these transformed transfer records. This keeps exact common
scaling of center and thickness even within a segment. The width
and center intervals are then relaxed independently. For dispersive
tables and finite plates keep physical wavelengths and film scales
and rely on segment refinement. No constant-index substitution is
made for tabulated data.

## Extra registration error

extra_shift gives additional symmetric relative shift radii retaining
the sign of the power residual. Use **less than** the reported radius.
u and v are separate one-axis options with the other axis unchanged.
equal is one radius allowed on both axes simultaneously. Never combine
the two separate maxima. Values of zero offer no additional budget.
These are sufficient numerical allowances for this calculation.

At a fixed source polygon vertex, the [jump bound](pupil_shift.md#shared-edges--公共边界)
on residual watts is linear in the two shift radii. Divide the
remaining signed margin by its slope on the requested axis, or by
the sum of slopes for equal increments. Limit the result to keep
the shift range within ±2. A strict sign cannot come from the
unconditional passive cap, which includes zero. Take the smallest
allowance across vertices, then the larger of that and the bound
from relaxing source states independently if it establishes the same
sign. Finally take the minimum across segments. This calculation is
also available with `SharedMonitor.assess(..., allocate=True)`.
No extra allowance is assigned to a result spanning both signs.

## Synthetic evidence / 合成复核

Using the same 95% pilot reading and 4% leakage limit, the upper
bounds on transmitted minus limit times surviving target power are

| Calibration hypothesis | Upper mW | Decision |
|---|---:|---|
| independent_box | +42.994 | unresolved |
| shared_position | +29.161 | unresolved |
| shared_optics | +8.627 | unresolved |
| shared_all | −4.331 | below |

With all changes linked, the effective center interval is about
531.84527–532.15476 nm and each relative shift radius is 0.0001.
Either single axis admits about 0.00260908 more. The equal increment
is about 0.00137075. Recomputing at 99% and 101% of the latter gives
upper estimates −0.04331 and +0.04331 mW. The second result is
undecided. It does not establish excess leakage.

Direct characteristic matrices evaluate physical wavelengths and
scaled physical thicknesses. For a uniform 95% stop and pure x
source, set center to 532 s and FWHM to 0.45 s nm for s=0.99,1,1.01.
This is one admissible width choice per case. All three residuals
agree within 10⁻¹⁴ W on each midpoint grid. Refining 5 × 5 × 20
to 10 × 10 × 40 gives −9.98160 then −9.97796 mW. Conversely the
independent case permits center 537.32 nm, width 0.45 nm and s=0.99.
The replay gives +9.52299 then +9.53087 mW. The common model
excludes this combination. Unequal position slopes and a dispersive
layer are checked separately with two factor panels and remain
unresolved. All values assume the stated model and ordinary
floating-point film enclosures. No device calibration is implied.

将中心波长、膜厚倍率、辅助光和目标光坐标的带符号误差系数乘以同一个
[−1,1] 因子，另给独立残差半径。配准只取两坐标的相对变化，不能将物理
入射角漂移当作坐标平移。共模需要实际校准依据，相关系数不足以给出
硬区间。常数折射率和半无限基底下，按波长除以膜厚倍率计算等效中心与
线宽。色散表或有限基底保留真实波长和膜厚，按公共因子分段求外界。

上述例子仅在全部共模假设下支持低于 4%。独立特征矩阵在同一均匀遮挡和
纯 x 入射下复核了等比例变化，并给出独立变化时的正余量实例。extra_shift
中的 u、v 是分别单独增加的配准半径，不能同时使用。equal 才是两个轴
同时可增加的相同半径。应严格小于给定值，跨过外界只能说明无法继续
判定。所有输入均为合成假设，未替换原预登记的留出结果。

For raw paired counts and a shared response calibration, see
[split-reference counts](pupil_counts.md).
原始亮暗帧及公共增益见[分光计数](pupil_counts.md)。
