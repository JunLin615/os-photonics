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

## Longer trains / 多点联合标定

Use `os_photonics.step_train.solve` with the same arguments and at
least three samples. It returns decay_outer as fraction strings. For
fixed r each reading gives a closed strip in (A,B). By the planar Helly
theorem it suffices to intersect every triple. For offsets 0,p,q the
middle value is a convex combination of the endpoints with first weight
(rᵖ−rᑫ)/(1−rᑫ). This is the probability of exponents p through q−1
under weights proportional to rⁱ on 0 through q−1. It increases strictly
as r increases because every upper-to-lower weight ratio increases.
The two interval overlap tests therefore constrain one interval of r.
We intersect across triples with the same offsets before inverting.

Each interior endpoint is bracketed to 2⁻ᵇⁱᵗˢ (default bits=48) by rational
bisection. Disjoint outer constraints mean incompatible. A common inner
point gives compatible. Otherwise unresolved can include an isolated
feasible point. Conversion to seconds is rounded. Cost includes a cubic
loop over triples. Use short trains.

Run `python -I benchmarks/step_train.py` for [the registered extension](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236643210).
An unknown reading can be within e of both the nominal and candidate
values exactly when these differ by at most 2e. We use this larger box
around 60-digit synthetic values to include all error realizations.
The clock is nominal for truth and ±1000 ppm for candidates. At 3, 5, 9
and 17 samples the outer interval stays within ±5% in 18, 18, 20 and 20
of 24 cases at e=1e−12 K. At e=1e−9 K all four counts are zero.
All 192 intervals include truth. This is a numerical comparison.

固定衰减因子后每个读数限定一个二维条带，遍历所有三元组即可检验
联合可行性。按相对位置合并后用有理二分夹住边界，内界不交而外界
相交时保留未决。使用双倍半宽覆盖连续读数误差及拟合容差。低误差档
增加到九点时由 18/24 提升到 20/24，十七点未再改善。高误差档均为
0/24。限制与三点标定相同。
