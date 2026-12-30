# Pump and detector envelope / 激发泄漏与探测器响应

```sh
python examples/multiangle.py --export envelope.json
echo '{"signal_profile":"synthetic-counts-550-900","scale_range":[1.0099,1.01],"pump":[{"wavelength_nm":532,"angle_deg":46,"polarization":"unknown","power_W":0.001}],"signal":[{"angle_deg":44.91,"polarization":"p","power_W":5e-10},{"angle_deg":44.91,"polarization":"s","power_W":5e-10}]}' | python -I examples/read_envelope.py envelope.json
```

Use a fresh filename. Send the table and [reader](../examples/read_envelope.py)
to a separate Python environment. No solver imports are needed to evaluate
it. The exporter repeats the design and verification example. It freezes
the revised 36 front layers and one matched rear layer, the transparent
index tables, detector QE, signal spectral density and provenance. The
pump and signal apply to one specimen but use different coherence assumptions.

* scale_range is an assertion about the common coating thickness multiplier.
  Each layer may additionally vary by ±0.05 nm. Substrate thickness is fixed.
* Pump rays supply wavelength_nm, angle_deg, polarization and power_W. Only
  531.99–532.01 nm, 40–50° and scales 0.99–1.01 are enclosed. [anglebound](anglebound.md)
  admits any rear phase. Include out-of-band tails as uncovered watts.
* Each signal row supplies integrated incident power in W, angle_deg and
  polarization. It must have exactly the normalized **shape** of the table's
  signal profile over 550–900 nm and use its QE. The label asserts this
  match. Use separate local s and p powers, or unknown for a worst-case
  mixture with wavelength-independent proportions. No angular interpolation.
  Only the listed bins and scales 1.0099–1.01 are enclosed. Each ray is
  weighted by the model's unfiltered electron rate per watt.
* Intensities add incoherently. No field phases or interference between
  rays are modeled. The output is a range, with passive [0,1] for uncovered
  channels. signal.fraction is relative photoelectron throughput.
  pump.fraction is transmitted optical power fraction. width_status
  describes a quadrature stopping target. The enclosing interval still
  applies if the width remains unresolved. See [bandbound](bandbound.md).

示例的激发角度为 46°，偏振未知；信号为 44.91° 等功率 s,p，固定光谱
和探测器下，相对电子响应包络约 0.723–0.814。扩大到 ±1% 共同厚度偏差时，
激发仍在有效域，信号全部标作未覆盖。42° 位于信号角度空档，即使相邻角度有数据也不插值。
表中仅有合成计算，不能用来推断实际批次合格率。更换光谱、探测器或相干条件需重新计算。

## Can a common exposure work? / 共同曝光时间

Run `python examples/receiver_noise.py envelope.json` after generating
the envelope above. The same optional exposure dictionary works through
the standalone reader. See [request()](../examples/receiver_noise.py) for
all fields. This is a separate, synthetic detector assumption. Each pump
row requires qe_e_per_photon at its wavelength. Never extrapolate the
550–900 nm signal quantum efficiency to 532 nm. Convert pump watts to
electron rate with QE λ/(hc). signal.detected_e_s already includes QE.
Use wavelength-independent delivery fractions between the plate and one
sensing element, separately for each band. Impose the same pump_delivery
on all pump rays. No conversion gain or excess noise.

Subtract the average of N independent equal-duration blank frames from
one signal frame. Assume stationary pump leakage, Poisson electrons and
independent read noise σ per frame. For signal rate S and background rate
B including dark current, SNR = S t / √(S t + (1+1/N)(B t+σ²)).
The worst SNR uses the lowest S and largest B. The mean charge ceiling
uses the largest S and B. Intersect both exposure limits with time_range_s.
common_time_s is null if the box cannot certify an exposure.
largest_robust_pump_delivery brackets the largest admissible residual
pump fraction by bisection, holding signal delivery fixed. Null means
even zero residual pump cannot certify the target. Uncovered rays retain
passive bounds. A failed sufficient condition does not establish a failed
physical specimen. The mean limit gives no probabilistic clipping guarantee.

合成例为 1 mW 激发、1 nW 信号、四帧空白均值相减，目标信噪比 20，
平均电荷上限 20000 电子。激发透射上界约 14.75%，信号电子通量下界约
72.29%，但不再抑制激发光时无法保证共同曝光。若信号全部到达同一感光单元，
激发残余传递比例降至 10⁻⁶，曝光约 0.3051–11.2373 μs 可满足这组假设。
可保证的最大残余比例约 6.677×10⁻⁵。实际滤光会同时影响信号，必须重新给出
传递比例及不确定度。扩大共用厚度到 ±1% 时信号未覆盖，不能沿用该结论。

### Shot-noise clipping risk / 满阱概率

Add `"clipping":{"first_clip_e":20000,"max_probability":1e-6,"signal_share":0.8}`
inside exposure. The threshold is the first unusable integer charge in
one well before readout. Allocate 80% of the probability budget to one
signal frame and divide the rest equally among the blanks. A union bound
covers any clipped frame in this one acquisition. Independent Poisson
counts and read noise still underlie the **unclipped** SNR calculation.
No ADC clipping, gain fluctuations, persistence or other pixels are covered.

For k in 1–100000 and per-frame risk in [1e−15,0.25], invert the Poisson
upper tail starting at k. Below mean k, each successive term has a smaller
ratio, so bound omitted terms by a geometric series. Bisect in [0,k]
with a 1e−8 log-probability guard for floating point. This is a numerical
estimate without directed rounding. Apply the tighter of the mean limit
and each inferred cap to both the exposure window and the pump-delivery
search. The risk split is fixed and may be conservative.

平均值 20000 电子时，达到或超过 20000 的概率约为一半。运行上面的
receiver_noise.py 可同时比较原始窗口与四帧空白、一次信号的合成风险预算。
只限制一次采集，重复使用需重新分配。读出噪声进入信噪比，未加入阱内电荷。
脚本另从零电子向上递推，以高精度核对两个上尾概率。

## Secondary blocking filter / 二级滤光

`python examples/blocking_pairs.py envelope.json` uses the same plate,
blank model and detector with a **separate** ideal normally illuminated
filter. The relay operates on the specified discrete rays, preserves their
powers and spectrum, matches both filter ports to index 1.45 and discards
back reflections. Assume lossless dispersion-free pairs of indices
1.45 × 1.04 and 1.45, each layer a quarter wave at 532 nm. Only a common
secondary thickness multiplier f ∈ [0.999,1.001] varies. This is a synthetic
system bound. Neither manufacturability of hundreds of layers nor relay
throughput, angular acceptance and suppression of ghosts has been validated.

For ratio r, a=(r+1/r)/2, δ=π f 532/(2λ) with λ in nm, x=1−(1+a)sin²δ,
the power through N repeated pairs satisfies

    1/T = 1 + (a²−1) sin²δ U_{N−1}(x)².

The determinant-one pair has half trace x. Its off-diagonal coupling
scales by the Chebyshev factor U, and one pair between the low-index
ports reduces in power to one high-index film. In the pump stop band
x < −1, |U| = sinh(Ng)/sinh(g), g=acosh(−x). This is increasing in g
by pairing the terms of the geometric sum. Use the smaller endpoint
sin²δ for a uniform bound. Compare the polynomial recurrence with the
general film solver at multiple wavelengths and both scale endpoints.

On the signal branch |x|<1, |U|² ≤ 1/(1−x²). Thus 1−T ≤
min(1, (a−1)/((a+1)cos²δ)). Bound each 0.25 nm panel at the shortest
wavelength and largest scale. Integrate the nonnegative cubic electron
weight exactly between all breakpoints. The two devices share wavelength,
so multiply the pump ceilings and use T₁T₂ ≥ T₁−(1−T₂) on signal.
No independence of spectral transmission is assumed.

解析上界给出信号损失不超过未滤波电子数的 1.549%，合成信号下界约
70.739%。128 对时区间不足以确认共同曝光。144 对时二级激发透射上界
约 5.128×10⁻⁵，曝光约 1.736–2.584 μs；160 对时约 0.698–5.881 μs。
仅比较这三个候选，不推断最少层数。独立膜厚误差、斜入射、真实色散、
散射损耗和背反回耦均可能改变结论。

## Calibration and angular support / 转台工作区间

Run `python examples/stage_receiver.py envelope.json`. Use the same
calibrated stage for the synthetic reference and receiver. See the
[reversal model](feasible.md). A ray may supply angle_range_deg in place
of angle_deg. No interpolation across gaps. The command grid is 0.01°
from 44 to 45.2°. Require pump T ≤ 0.15 for 532 nm p and a detected
fraction ≥ 0.70 for the fixed signal profile and equal incoherent s,p powers. Unknown polarization can lower the guaranteed signal.
Evaluate each allowed approach separately with a bounded beam half-angle.
For this table the qualifying incidence band in this neighborhood is
44.5–45.5° (both adjacent bins qualify). Erode both ends by the half-angle and subtract each possible
stage shift, then intersect over approaches. This independently checks
the tick search. A missing certificate can result from a loose table.

信号按非相干 s、p 等功率合成，不适用于偏振未知的保证。合成校准盒给出正向修正约 [0.12422,0.17578]°，反向约
[0.42422,0.47578]°。光束半角 0.05°，两个方向都要成立时，
编码器 44.43–44.97° 共 55 个格点满足表中界限。半角增至 0.08° 后保留 44.46–44.94°。增至 0.33°
则没有可证格点，若规定仅正向到达，可保留 44.71–44.99°。
按每条光线最坏情形，不假设角分布。这里只检验导出表的范围，
无法据此判定表外器件失效。

### Bounded polarization split / 偏振比例区间

In place of polarization, give p_fraction=[lo,hi] for the p component
of incident power in the local basis. Both polarizations must have the
specified spectral profile. Apply the linear mixture at the two endpoint
splits and retain the outer bounds. Any missing required component makes
the whole ray uncovered. The endpoints [0,1] reproduce unknown polarization.
This assumes a diagonal intensity response with no downstream analyzer.

45.2° 单一实际入射角，固定合成探测谱，等功率下界 0.728888，
未知偏振下界 0.553011。若 p 功率占比在 0.5±δ，则最坏下界是
(1−2δ)×0.728888 + 2δ×0.553011。δ=0.08 可证下界超过 0.70，
δ=0.09 则不够。两偏振须共用既定谱形，不能由全带平均偏振占比
推断随波长变化的偏振分布。

### Same coating footprint / 同片同位置

Set common_signal_footprint=true only if all signal rays share the
same layer departures over the illuminated area. The table carries
dimensionless signed layer_coefficients C from the [affine calculation](bandbound.md),
front first, then a zero for a finite substrate, then the rear coating.
For normalized errors |uᵢ|≤1, each ray lower bound L may be increased
by Σ(|Cᵢ|−Cᵢ uᵢ). Combine C with incident power fractions before minimizing.
The reader reports the extra channel_gain and number of supported_rows.
Only explicit s,p rays with one matching bound valid throughout the
ray's angular range contribute. Other rays retain their independent
bounds. Older tables without coefficients yield no improvement.
Keep coefficients attached to the exact stack, scale and radius ranges
and detector response used for their calculation.

默认不假设各光线照射同一位置。声明同一工艺误差后，独立读取器才使用
各信号角区间的有符号系数。stage_receiver.py 另用合成数据核对公式。
两路等功率的下界同为 0.60，系数分别为 +0.07 和 −0.05，独立时只能
保证 0.60，共享同层误差时可保证约 0.65。移出覆盖角的功率保持未知。
不能将同批次或同一片不同位置自动当成相同误差。

### Aggregate spectral split / 只知道全带加权偏振比例

For a signal ray, replace polarization with p_measure_fraction=[lo,hi]
to constrain only the fraction of the **unfiltered photoelectron rate**
in p. This permits spectral redistribution within a fixed total spectrum.
The reader requires one covering angular cell. It never attributes the
same aggregate fraction to every subrange. A table without signal_split
gives an uncovered ray. Compare [constant and variable allocations](bandbound.md).

For integrated fraction f and transmission Y, store bounds on Y−mf for
33 multipliers m spaced by 1/16 in [−1,1]. On each spectral panel take
the cheaper of the s lower bound and p lower bound minus m. For the
upper bound take the larger of the two upper costs. Average with the
unfiltered weights. The reader adds the worst allowed mf and intersects
those inequalities. A continuous optimum occurs at a marginal p−s cost
or zero by fractional allocation. The dual changes by at most the change
in m since both fractions lie in [0,1]. Rounding m to the nearest grid
point therefore costs at most 1/32 in absolute fraction, in addition to
the optical enclosure. The exporter checks against direct allocation.

p_fraction 要求两偏振光谱形状相同。p_measure_fraction 只约束无膜
参考电子率中的 p 占比，允许逐波长重分配。每个角区间保存 33 组
[m,下界,上界]，限制 Y−mf。压缩只会放宽范围。若整个角支持无法
由同一组数据覆盖，保持未覆盖。不能把宽带光功率比例直接当成电子率比例。

## Coherent return between filters / 两片滤光器之间的相干回光

Run `python examples/relay_return.py envelope.json` on the same exported
example. Replace the matched, single-pass relay of blocking_pairs by an
ideal matched directional element transmitting unity forward and at
most ρ in **amplitude** backward. This can represent an idealized
isolating path with unused ports terminated. Assume steady state, one
return mode per ray and polarization, no conversion or inter-ray
coupling. Retain the signal plate phase ensemble as an average over
static coherent realizations. Allow arbitrary loop phase for each.
Dynamic modulation during a round trip is outside this model.

For lossless plates of power transmissions x,y, sum returned fields.
The largest transmission is xy/(1−ρ√((1−x)(1−y)))². Assign the
smaller pump ceiling to y. At fixed y the derivative in x changes sign
at x=1−ρ²(1−y). Clip that point to the larger ceiling. The optimum
increases weakly with y since the chosen x is at least y, and the
derivative in y stays nonnegative up to 1−ρ²(1−x). Check both signs
of the loop with explicit two-port matrices. With unrestricted return,
matching the two transmissions gives unity on resonance even if both
are small. These witnesses satisfy the power boxes alone. The fixed
coatings may have no such matching point or phase.

For the signal, use (1+u)⁻² ≥ 1−2u for u=ρ√((1−x)(1−y)).
Under the normalized unfiltered electron measure E, E[x]≥L and
E[1−y]≤D from the single-pass calculation. Cauchy-Schwarz gives
a lower bound L−D−2ρ√((1−L)D). Upper bound by passivity. The exposure
uses the one-acquisition clipping budget above. No claim of a tight bound.

合成算例使用 144、160 对二级膜。ρ 是反向场幅度上限，正向取一，
不能直接代入双向衰减器的功率透射率。回光未受限时，功率区间允许
两片透射匹配且相位共振，无法保证共同曝光。实际膜系要另核对反向
复振幅、光路损耗和相位。此处未验证真实隔离器或实物滤光器。

### Fixed recipe and relay phase / 固定配方的危险相位区间

Run `python examples/relay_phase.py envelope.json`. Rebuild the 36-layer
plate from the exported stack, applying 1.01 to both coatings, zero
individual offsets and no scaling to the 1 mm substrate. Use coherent
532 nm light at 46° from air and 160 unscaled secondary pairs at normal
incidence between index 1.45 ports. An **ideal** reciprocal matched relay
maps those specific power-normalized modes with no polarization mixing.
Phase φ covers the relay round trip from the last plate interface to
the first blocker interface and back. It excludes coating phases.
Use a separate illustrative pump ceiling of 1e−5 on the combined power
transmission.

Let g exp(−iφ₀) be the product of plate rear and blocker front reflection
amplitudes. For single-pass power P, the response is
P/[(1−g)²+4g sin²((φ−φ₀)/2)]. Solve for the open interval exceeding
the ceiling about φ₀ modulo 2π. At a ceiling equal to the minimum,
only the antiresonance passes. For uniform static phases the average
is P/(1−g²), by summing powers of the round trips. This phase measure
does not imply that any given apparatus samples phases uniformly.
Verify both crossing phases, interior, exterior and extrema by cascading
the two optical scattering matrices with an explicit relay.

两偏振的单程泄漏都低于 10⁻⁵，但共振峰均超过该值。均匀相位平均时
s 低于限值，p 仍超限。返回的 failing_fraction 是一周内超限相位
所占比例。给定相位时应直接比较具体区间。此处只检查固定配方的一个
单色角点，未包含光谱带宽、装调漂移或回光失配。

### Finite coherent pulses / 有限相干脉冲与余辉

Run `python examples/cavity_pulse.py envelope.json` and send a printed
packet object to `python -m os_photonics.cavity`. Python exposes
`os_photonics.cavity.simulate(**packet)`. Supply two power transmissions
x,y and a round-trip delay τ in seconds. Each segment has an integer
number of round trips and a complex drive [real,imag] in √(W/m).
The source starts with no circulating field. Assume two lossless
frequency-independent mirrors, matched bidirectional propagation
and a fixed round-trip detuning δ from resonance. Mirror phases are
absorbed into δ and port references.

For each tick, incident amplitude v and returning b give forward
f=√x v+√(1−x)b, reflection −√(1−x)v+√x b, transmitted power y|f|²
and next return exp(iδ)√(1−y)f. Reflection uses the entrance clock.
Each transmitted segment arrives τ/2 later. return_J_m accounts for
the next returning packet after that transmission, so these are
retarded flux balances. It is not an instantaneous internal energy
sample at a common laboratory time. Once the drive stops the next
packet escapes in ratios x to (1−x)y, summed to infinite time.

For constant drive, propagate the affine return map by binary doubling
and sum quadratic output powers under composition. Cost per segment
grows logarithmically with ticks. Cancellation can compromise very dark
channels. Inspect absolute balance errors against the energy scale.
Compare a phase-changing drive against direct stepping and a one-tick
pulse including its tail against the incoherent geometric sum.

合成例将上述 532 nm 的两个透射率固定，在各自共振处设往返 1 ns、
驱动 1000 个往返。输出 gated 和 late 都相对入射总能量。前者从透射
首达时刻起积分 1 μs，后者覆盖其后全部衰减。两偏振分别调谐。忽略
膜系内部时延、色散、开关边沿的带宽及散射，不能当作真实短脉冲的
宽带计算。

### Where the frozen mirrors fail / 固定镜面系数的误差

Run `python examples/relay_dispersion.py envelope.json`. Tune the same
ideal relay separately for each polarization at 532 nm. Increase its
round-trip phase by 2π Δf × 1 ns at frequency offset Δf. Recompute
both coating scattering matrices with fixed incidence angles. Let G
be the product of both internal reflection amplitudes. Seek a root of
2π(Δf × 1 ns − 1)+arg[G(Δf)/G(0)] on 980–1000 MHz, assuming no branch
crossing there. This identifies a phase resonance, without a claim of
uniqueness or exact maximum power. Test direct complex feedback against
the cascaded S matrix and power conservation.

Estimate the extra delay from central phase differences at ±100 and
±50 MHz. Compare the frozen spacing and first-order estimate with the
root, then sample at ±0.9 and ±1.1 times the local half-width estimate
(1−|G|)/(2π√|G| × total delay). These independent samples test whether
the estimated width is locally useful.

合成 s 光在邻近共振处对频差十分敏感。只按往返 1 ns 估计会得到
1000 MHz，加入中心反射相位斜率后约 990.382 MHz，重新求场得到
约 990.487 MHz。两者相差约 104 kHz，远大于约 1.24 kHz 的局部半宽。
因而间距误差虽小，也不能据此预测窄线峰值。固定角度和输入参考面，
未包含横向走离、光束发散和真实中继色散。

### One measured fringe moment / 仅有一阶相干信息

Run `python examples/cavity_moment.py envelope.json`. Replay a printed
packet with `python -m os_photonics.cavity_moment`, or call
`os_photonics.cavity_moment.bound(**packet)`. Use power_T=[x,y] for the
two lossless mirrors (each at least 1e−15). For W=exp(iδ), mean_phasor
is the real and imaginary parts of m=E W. The optional radius bounds
its complex error by a disk contained in the unit disk. This describes
static detunings relative to resonance with fixed mirror properties and
incident energy weights. Each member has reached steady state. It excludes
phase diffusion during buildup, variable illumination unaccounted for
in the weights, and wavelength changes that change the mirror coefficients.

Set P=xy, g=√((1−x)(1−y)), D=1+g²−2g Re m. The sharp range for
E[P/|1−g W|²] given m is

    P/D  to  P/D × [1 + 4g²(1−|m|²)/(1−g²)²].

For the lower bound apply Jensen to the reciprocal denominator.
For the upper bound put U=(W−g)/(1−g W) and v=E U. Then |U|=1.
Using U−gWU=W−g, Cauchy-Schwarz on the centered variables gives

    |(1−g m)v−(m−g)|² ≤ g²(1−|m|²)(1−|v|²).

Complete the square in v and take the rightmost real part, since
E[1/|1−g W|²]=(1+g²+2g Re v)/(1−g²)². Equality is attainable.
Intersect the unit circle with a line through m. Use direction i for
the minimum and 1+g²−2gm for the maximum. Assign the two probabilities
by linear interpolation at m. Direct substitution gives the endpoints.
The output includes these phases in radians and weights.

For disk uncertainty, minimize at the left edge. For a trial upper
response h, multiply by positive D. The resulting quadratic in m is
concave. Project its unconstrained maximizer onto the disk and bisect
h. Results are numerical estimates without directed rounding. Use
the example's direct phase sums to audit the reported witnesses.

平均相量为零时，同权的 ±π/2 和同权的 0、π 都满足观测。
前者给最小值，后者给最大值。均匀相位只是其中一种分布，不能用
一次零对比度观测确定多次回光的平均泄漏。示例还用复数误差圆周
上的 64 个固定均值、无反射和确定相位的极限核对结果。
