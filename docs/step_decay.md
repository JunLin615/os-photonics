# First-order step calibration / 一阶阶跃标定

Run `python -I benchmarks/step_decay.py` after installation. This uses
only the standard library. See [the registration](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236601726).

```python
from os_photonics.step_decay import solve
print(solve(readings_K=[0, 2e-7, 3e-7], errors_K=[1e-12]*3,
            interval_s=5e-9, clock_radius=.001))
```

Use a separate constant step after which the readout is A+B exp(−t/τ).
A and B are unknown constants, including gain and offset. Zero contrast is
allowed. Take three equally spaced samples, with independent closed error
intervals in K. For r = exp(−Δt/τ), the relation
y₂ − (1+r)y₁ + r y₀ = 0 is necessary and sufficient. The two extrema
over the reading box are affine in r. Intersect their constraints with
0 < r < 1, keeping the middle reading shared. Incompatible means no such
step fits. Fraction strings are limiting values for decimal inputs
(float inputs use their string representation). A zero or unit endpoint
is open. Times are rounded numerical conversions, without directed rounding.

nominal_s gives lifetime in clock units. Supply a fractional clock_radius
to obtain lifetime_s for true spacing in (1 ± radius) times interval_s.
Otherwise lifetime_s is null. A null upper endpoint means no finite bound.
The method cannot separate lifetime and clock from these data alone.

对恒定阶跃后的三个等间隔读数消去固定增益和偏置。允许零对比度，读数
区间相交时任意正寿命均可能。标称秒与独立校准后的秒分列。真实间距
与标称间距之比须在 1 ± clock_radius 内。未给时基时不返回绝对寿命。
端点时间只作数值换算。点源冷却过程本身不满足恒定阶跃假设。

In the synthetic corner study all 384 calibrated intervals include truth.
At 1e−12 K half-width 144/192 lie within ±5% of truth, including all 48
held 1.7 ns cases. At 1e−9 K none do. These are numerical results for
the specified step amplitudes and spacings, with no measured validation.

合成角点共 384 例，均覆盖真值。半宽 1e−12 K 时 144/192 满足寿命
±5% 目标，含 48/48 留出。半宽 1e−9 K 时为 0/192，未作实测。
