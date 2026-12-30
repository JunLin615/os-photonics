# Register analyzer and pupil axes / 检偏轴和瞳面坐标配准

Supply an optional alignment object to [pupil_analyzer](pupil_analyzer.md),
[pupil_poisson](pupil_poisson.md) or [analyzer_swap](analyzer_swap.md)
in Python or JSON. Keep the same normalized beam and known polarization
transport as before. Express the target analyzer axes in instrument
coordinates. Alignment estimates the instrument x direction in the
laboratory from a separate calibrated linear reference. The analyzer
and lab optical axes must be related by a common roll around +z.
A positive angle turns x toward y. Without alignment the caller
already supplies lab coordinates.

```python
from os_photonics.pupil_roll import transport
alignment = dict(source="synthetic angular reference", contrast=[.7,.9],
    reference_roll_deg=[1,3],
    readings=[
        dict(analyzer_deg=0, reference_deg=0, split="fit", share=[.8889,.8989]),
        dict(analyzer_deg=45, reference_deg=0, split="fit", share=[.4255,.4355]),
        dict(analyzer_deg=22.5, reference_deg=0, split="holdout", share=[.7244,.7344])])
lab = transport(Q=[.59,.61], U=[-.41,-.39], projections=[],
                alignment=alignment)
print(lab["alignment"]["absolute_deg"],lab["Q"],lab["U"])
```

The standalone JSON equivalent is `python -m os_photonics.pupil_roll`.
Provide hard share intervals for the separate reference. Its contrast
is the modulation of the reference calibration signal. Any uncertainty
in the science analyzer vectors needs a separate model. The calibration
share intervals and angle assumptions sit outside the Poisson family.
When reference_roll_deg is absent the absolute angle covers the whole
180° period even if relative roll is tightly known.

## Fit-only angular transport

Intersect the fitted analyzer projection strips with the outer disk
polygon in instrument coordinates. At instrument state (q,u), the
laboratory linear Stokes components at roll θ are

    Q = q cos 2θ − u sin 2θ
    U = q sin 2θ + u cos 2θ

V does not change. For each fixed laboratory projection direction
(a,b), extrema over the instrument polygon at any fixed roll occur
at its vertices. At each vertex evaluate aQ+bU on every allowed
absolute arc, at its ends and at stationary angles, padding by
10⁻¹¹ (|a|+|b|). Retain the same projection directions and take
an outer hull. The resulting constraints can lose correlations.
This is a numerical enclosure. It does not rotate the physical
intensity pattern or replace relative translation calibration.

The lab result contains the reference audit and the instrument
constraints. The optical prediction uses only the fit arcs. A
reference holdout mismatch blocks top-level acceptance even when
optical intervals under the fit assumptions are decisive.

## Synthetic rotation study / 合成旋转留出

Run `python benchmarks/pupil_roll.py` after installation with
NumPy and Node. [Fixed cases](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223082319)
reuse synthetic counts from the dark swap example.
The reference shares use an orthogonal Malus mixture. Midpoint
integration rotates the real coherency matrix directly. Residuals
are mW relative to the 4% limit.

| True roll | Fit absolute degrees | Held reference share | Midpoint mW | Outer mW |
|---:|---:|---:|---:|---:|
| 7° | 5.589–8.419 | .72943 | −26.133 | −29.226 to −22.265 |
| −12° | −13.487 to −10.518 | .88252 | 9.178 | 2.506 to 17.176 |
| 35° | 33.524–36.470 | .35665 | −2.242 | −7.106 to 3.541 |

All three axis checks and the altered holdout controls pass.
Only 2/3 leakage signs resolve. The last case fails the fixed
criterion. The unanchored controls include all rotations.

目标光检偏向量使用仪器坐标，另给独立线偏振参考的硬区间及参考方位。
仪器 x 朝实验室 y 方向转动为正。只用拟合绝对角弧域，把仪器 Q,U
多边形按双倍角旋转。逐顶点取投影在各段端点和驻点的极值。这个变化
不移动实际光斑，也不能代替平移误差。没有参考方位时必须保留整周期。
留出失配阻止接受，不能反向收紧拟合。复用旧合成计数做旋转测试，三例
轴校准通过，35° 光学余量区间跨零，故泄漏判定只通过两例。
