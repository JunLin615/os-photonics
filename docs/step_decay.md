# First-order step calibration / 一阶阶跃标定

After installation replay three or five synthetic readings offline.
Both examples have decay 1/2 per 5 ns and an independent ±1000 ppm
clock constraint. Remove clock_radius to see the absolute ambiguity.

```sh
for task in step_decay step_train; do
    python -I -m os_photonics --python-example "$task" | python -I -m "os_photonics.$task"
done
```

安装后可直接复算三点和五点示例。每五纳秒衰减一半。删除独立时基约束
clock_radius 后只能得到标称寿命范围。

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

## Can more samples always help? / 加密采样的极限

For the [continuous challenge](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236683852)
run `python -I benchmarks/step_ambiguity.py` with NumPy and SciPy.
The standard-library function
`os_photonics.step_ambiguity.contrast(tau_s=5e-9, alternative_s=5.55e-9, amplitude_K=1e-7)`
uses the signed exponential coefficient B in A+B exp(−t/τ).
Add offset_K to A and leave B unchanged for the alternative.

Let x be the slower exponential and f>1 the lifetime ratio. The faster
curve is xᶠ. On [0,1], x−xᶠ vanishes at both ends and has maximum
D at x=f^(−1/(f−1)). Shifting one curve by half the signed peak gives
uniform error |B|D/2. No affine adjustment can improve it. The residual
at the interior peak differs from linear interpolation of the endpoint
residuals by |B|D, so their range is at least that large. This applies
in either direction and includes the infinite-time limit. Taking the
midpoint trace gives identical observations within |B|D/4 for both.
A smaller hard error excludes that pair with complete time coverage.
A finite observation window may lose this exclusion.

For |B|=1e−7 K the common half-widths for ratios 1.11 and 1.12 are
about 9.594e−10 and 1.042e−9 K. At 1e−9 K the first pair can coincide
even with exact clocks and continuous sampling, yet their ±5% targets
are disjoint. Neither pair can coincide at 1e−12 K. Across four lifetimes
the 10001-point discrete LP differs from the normalized uniform error
by less than 3e−8 in all eight comparisons. These are deterministic
error bounds for a synthetic step, with rounded numerical evaluations.
No statistical independence or measured noise level is inferred.

寿命比 1.11 的两条曲线在各自 ±5% 目标不交时仍可给出完全相同的连续
读数。允许固定暗偏变化，取两曲线中点即可，所需误差半宽约
9.594e−10 K。寿命比 1.12 需要约 1.042e−9 K。排除结论依赖完整时间
覆盖，有限窗口需另验。独立离散线性规划八次对照均在登记容差内。

## Independent lifetime reference / 独立寿命参考

`os_photonics.step_transfer.solve(target=sample, references=[pilot])`
takes three-point dictionaries with readings_K, errors_K and interval_s.
Omit clock_radius. Each pilot also supplies lifetime_s as an independent
positive lower and upper bound in physical seconds. Use distinct steps
with independent unknown offsets, gains and errors, all sharing one
positive clock multiplier. No separate clock precision is assumed.

If the nominal pilot interval is [l,h] and its known lifetime is [a,b],
the multiplier must lie between a/h and b/l. Intersect across pilots
before multiplying by the target nominal interval. Endpoint zero is a
limit and null denotes an unbounded upper endpoint. No reference or a
flat unconstrained reference gives no absolute scale. Conversion uses
rounded logarithms and ratios. Recheck nearly touching bounds before
drawing an exclusion.

Run `python -I benchmarks/step_transfer.py` for the
[registered step comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237116318).
A 4 ns reference times a 5 ns target, both sampled every nominal 5 ns.
All 18 synthetic ranges include truth. At 1e−12 K error only exact
and ±0.1% references keep the target within ±5% at all three clock
scales. At 1e−9 K even an exact lifetime reference fails this goal.

独立参考和目标共享时钟，分别允许未知固定增益和暗偏。先用已知寿命
区间限制共同钟倍率，再换算目标寿命。18 组合成情形均覆盖真值，6 组
满足 ±5%。独立时钟不能这样转移。对数和区间端点未严格包围舍入。

## Unknown initial state across gates / 连续跨门记忆

For one receiver use `os_photonics.memory_fit.compatible` with zero-state
lower_K and upper_K from memory_band, elapsed_s since activation, a
lifetime interval tau_s, readings_K and errors_K, and intervals gain
and initial_K. All gates share the same positive gain, unrestricted
dark offset and nonnegative initial rise. For a fixed clock the
detector state at time t adds initial_K times exp(−t/τ) to the
zero-state response. The inputs are gate-end states, including gaps.

Let g be gain and c the gain times initial rise. Each reading y±e
allows dark between y−e−gU−c exp(−t/τmax) and
y+e−gL−c exp(−t/τmin). Compare every lower bound with every upper
bound, clipping the (g,c) trapezoid by linear inequalities. The clip
uses rational arithmetic on decimal representations, with rounded
exponentials and numerical response envelopes. True leaves a candidate
cell. Different times may still require incompatible lifetimes in it.

Run `python -I tests/memory_fit.py` with SciPy for 160 independent LP
checks and `python -I benchmarks/memory_fit.py` with NumPy for the
[continuous example](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237968465).
Split 0.25–100 ns into 256 geometric cells. Use order 32 and two
interpolation panels per cell against synthetic order 40 data. The
three original gate ends and nine ends including those three keep the
true lifetime in all 16 comparisons. None meets ±5%. For 5 ns and
1 pK error the nine-end hull is about 4.15–6.32 ns compared with
3.28–11.08 ns. Retain individual cells for disconnected sets.

两接收器分别允许固定未知增益、任意固定暗偏和初始温升，寿命共用。
激活后不复位，以各门末经过的时间限制初态残留。消去暗偏后逐对裁剪
增益和增益乘初温的联合范围。16 项均保留真寿命，均未达 ±5%。
分片内放宽相关性可能留下额外候选，不能据此断言物理不可辨识。
此处时钟及热参数固定，指数函数和前向包络未严格包围浮点舍入。

## Matching histories / 同读数检验

`os_photonics.memory_pair.solve` compares two fixed thermal histories
on one receiver. Supply two zero-initial histories_K, corresponding
retention factors, absolute zero-state pads_K, and allowed gain and
initial_K intervals. Each hypothesis has its own constant calibration
and unrestricted constant dark. Include uncertainty in retention times
maximum initial rise in the pads if needed. SciPy proposes an LP
solution. A solver failure leaves unresolved.

The error half-width needed for identical readings is one quarter
the range of the difference between calibrated curves before dark.
One factor of two comes from centering with the dark difference and
one from using the midpoint readings. The range is the maximum over
ordered pairs of gates. A convex combination of those pair differences
gives a lower bound minimized at corners of the two gain and stored
signal trapezoids. Clip proposed parameters to the trapezoids for
the upper bound. Both checks use rational arithmetic on decimal inputs.
The pad contribution to each half-width bound is at most half the
largest summed gate pad times the maximum gain.

Run `python -I tests/memory_pair.py` and
`python -I benchmarks/memory_pair.py` with SciPy. In the
[nine-end comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238238728)
use two independently calibrated receivers and lifetime ratio 1.11.
For base lifetimes 0.5, 1.7, 5 and 50 ns the required half-widths are
about 4.57, 11.41, 12.84 and 19.48 pK. Order 32 lower bounds and
order 40 witness replay agree within 2.3e−18 K. Each uses a numerical
1e−18 K allowance beyond the analytical mode tail. This is not a
directed floating point proof. All four pairs can give the same
readings at 1 nK. None can at 1 pK on these nine gates.

比较两条给定寿命的完整跨门读数，分别允许固定增益、初态和暗偏。
用误差差值极差的四分之一判断可否同读数。寿命比 1.11 的四对在
1 nK 时均可同读数，1 pK 时均排除。这里只检验九个门末与指定寿命对，
不能推得 1 pK 下所有可能寿命都能达到 ±5%，也不能推及连续时间。

### Common input for all later times / 激活后所有时刻

For a sum of exponentials with nonnegative rates, call
`os_photonics.memory_uniform.bound` with rates_per_s, signed amplitudes_K,
a uniform omitted input tail_K, initial_K, gain and two lifetimes tau_s.
Both one-pole receivers have the same initial state, gain and dark.
Write a≤b for their lifetimes and D for the peak of
exp(−t/b)−exp(−t/a). This step difference has integral b−a.
It multiplies the initial mismatch and convolves with the input
derivative. A mode of rate r and amplitude A thus costs at most
|A| min(D,r(b−a)) in the convolution. The derivative of the step
difference has absolute integral 2D, so a common omitted input
costs 2D times its uniform bound. Halve the total after applying gain
to obtain a sufficient error for identical midpoint readings.

Run `python -I tests/memory_uniform.py` and
`python -I benchmarks/memory_uniform.py` for the
[all-time study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238278409).
The order 32 thermal shell bound at activation holds thereafter
because each mode decays. With gain 0.8 and initial rises about
18.76 and 70.57 nK the worst receiver bounds are below 0.079,
0.266, 0.743 and 2.156 nK for the four pairs. The first three
therefore admit matching records at 1 nK. The last remains unresolved
by this test. Order 40 samples through 5 µs check, but do not establish,
the uniform result. Numerical allowances are 1e−18 K, without a
roundoff proof.

对同一热输入、相同初态和固定增益，利用双指数差的峰值与积分，
给出所有后续时刻同读数的充分条件。三对寿命在 1 nK 下均可同读，
50 ns 对本界未决。四对均不满足本方法的 1 pK 充分条件，排除依据
仍是上节九门下界。无复位，未引入额外观测噪声分布。

### Finite horizon and remaining tail / 有限时域与以后时刻

Use `os_photonics.memory_uniform.interpolate` with the same arguments
as bound, plus horizon_s, panels and padding_K. For retained input
modes let M be the larger of absolute initial rise and the sum of
absolute amplitudes, and B the sum of absolute amplitude times rate.
A detector state y stays within ±M. From τy′=x−y, its second
derivative is bounded by B/τ+2M/τ². Add both bounds and multiply by
step²/8 for linear interpolation. After time T, retain at most
M exp(−T/(2τ)) from the first half of the history plus the absolute
input envelope at T/2. Add the common omitted term from bound,
including any modes below the numerical trim threshold. Return
half-width contributions in K. Use the smaller of the two complete
bounds, with a separate rounding allowance for each.

Run `python benchmarks/memory_grid.py` for the
[5 µs comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238309514).
The previously unresolved 50 and 55.5 ns pair needs at most 0.812 nK
at 2048 panels and 0.677 nK at 8192. This gives matching continuous
readings for all four pairs at 1 nK with the same calibration choices.
The 1 pK exclusion on nine gates still holds. Numerical evaluation
uses a 1e−18 K allowance and is not a formal floating point enclosure.

5 µs 前用二阶导数界控制线性插值，以后把卷积从中点分开控制。
50 和 55.5 ns 一对原先充分条件未决，现在 8192 片半宽上界小于
0.677 nK。四对在 1 nK 下都允许连续同读数。1 pK 仍由九门排除。
