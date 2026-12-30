# Pulses through a film stack / 膜系相干脉冲

```python
from os_photonics import solve
case = {
  "task": "pulse",
  "stack": {
    "substrate_n": 1,
    "polarization": "s",
    "angle_deg": 0,
    "layers": [
      {
        "n": 1,
        "thickness_nm": 2997.92458
      }
    ]
  },
  "omega0_rad_fs": 3,
  "domega_rad_fs": 0.15707963267948966,
  "amplitudes": [
    [
      1e-8,
      0
    ],
    [
      1e-8,
      0
    ],
    [
      1e-8,
      0
    ],
    [
      1e-8,
      0
    ]
  ]
}
out = solve(case)["result"]
print(out["transmitted"]["peak_time_fs"])  # 10
```

## Sampling and units

Use a single front-incident coherent polarization with fixed external incidence angle.
Supply a [filmports](filmports.md) stack without illumination or wavelength.
Both exterior ports must propagate at every frequency. Each bin uses its own
material indices, rear angle and complex power-normalized scattering coefficients
`r,t` in the fixed tangential basis. The incident and reflected references are
z=0 and the transmitted reference is the last interface. Compare at x=0.
At oblique incidence phase follows kz times thickness, so this delay differs
from the flight time along a laterally displaced ray. No transverse beam model
or longitudinal field reconstruction is included.

For N=2…2048, m=floor(N/2), use positive ω[k]=ω₀+(k−m)Δω in rad/fs.
The solver uses vacuum wavelength 2π×299.792458/ω in nm. Input `amplitudes`
are complex [real,imaginary] energy coefficients in √(J/m) per invariant width.
For a density in (J/m)/(rad/fs), use magnitude √(density × Δω) with a supplied
coherent phase. Intensity alone leaves phase unknown. Convert any wavelength
density with its Jacobian before gridding.

For each incident or outgoing spectrum a, the complex `envelope` in √(W/m) is
Σ a[k] exp(−i(k−m)Δω t) / √T_seconds. The suppressed carrier is exp(−iω₀t).
T=2π/Δω fs and t[j]=(j−m)T/N fs. Squared modulus is modal power per width.
Energy per period is Σ|a[k]|² in J/m. `parseval_error_J_m` subtracts this from
the time integral. `layer_J_m` sums spectral losses weighted by incident energy.
`balance_error_J_m` is incident minus both outputs and all layer losses.
For dispersive ports the modal envelope need not reproduce instantaneous local flux.

The example is a synthetic 10 fs vacuum delay on a 40 fs period.
A 50 fs delay produces the same powers but changes carrier phase.
`peak_time_fs` uses the first sampled maximum or null for zero power.
`boundary_energy_fraction` uses the first and last samples together.
Even a small boundary fraction cannot exclude wrapped echoes. Reduce Δω
at fixed bandwidth to enlarge the period. Extend the grid with zero coefficients
at fixed Δω to interpolate time samples. Check convergence by resolving resonances
and extending physical bandwidth where real spectral content was truncated.

## 采样与单位

单一相干 s 或 p 偏振从前侧以固定外角入射。stack 使用 filmports 的参数，省略激励和波长。
所有频点两端均须透明可传播。逐频求材料折射率、后侧角度及切向基功率归一复系数。
入射和反射取 z=0，透射取最后界面，均在 x=0 比较。斜入射相位按法向波矢乘厚度计算，
与沿偏移光线的飞行时间有别。未模拟横向光斑。色散端口的模态功率不一定等于局域瞬时能流。

频率为正且等间隔，中心下标从零起为 floor(N/2)，单位 rad/fs。复系数按实部、虚部排列，
单位 √(J/m)，按不变方向单位宽度计。若给定角频率能量谱密度，幅值取密度乘频率步长后
开方，相位须另给。波长谱密度先换算雅可比。按上式负号合成复包络，去掉载波，
模平方为 W/m。时域积分减频域模平方和给出 Parseval 误差。层吸收按各频点入射能量加权，
总平衡误差为入射减两侧出射再减各层吸收，单位均为 J/m。

合成真空例的周期为 40 fs，10 fs 与 50 fs 延时有相同功率和不同的载波相位。
峰值时间取首个最大采样点，暗通道为 null。首尾两个采样点的能量占比较小也不能排除回绕。
固定带宽减小频率步长可延长周期。固定步长在频域两端补零只能加密时间采样。
还应检查窄共振是否充分分辨，若截断了有效谱则需拓宽物理带宽。

## Continuous-envelope time moment / 连续包络的时间一阶矩

For samples of a differentiable spectrum, supply spectral_moment with
source and incident_gd_fs. The latter is one real phase derivative
dφ_in/dω in fs per bin. Give zeros only for a known constant phase.
These slopes cannot be inferred uniquely from sampled phases. The caller
is responsible for consistency. The optional amplitude_floor applies
to the film's tangential electric amplitudes as in [delay](delay.md).

With negligible edge terms, Parseval's identity for exp(−iωt) weights
the phase derivative by spectral energy. A real positive port normalization
does not change phase. The returned centroid uses quadrature over supplied
bins, independent of the periodic time synthesis. Input time input_fs
is averaged with incident energies. For each port use outgoing bin
energies for **both** terms in

    centroid_fs = filtered_input_fs + propagation_fs
    shift_fs = reshaping_fs + propagation_fs

Here propagation_fs averages local analytic film delay. reshaping_fs
is filtered_input_fs minus input_fs. No energy gives dark. Missing local
derivatives on any positive-energy bin give unresolved with bin indices.
This estimates a continuous first moment, not a peak or a causality test.
A finite comb alone need not have such a moment. outside_period checks
only the mean against the centered synthesis interval. It cannot exclude
wrapped tails. Check spectral quadrature and bandwidth separately.

安装测试中的合成高斯脉冲以 3 rad/fs 为中心，频偏 x，振幅正比于
exp(−(x/0.075)²/4 + i C x²/2)，C=2400 fs²。给出入射相位导数
C x。空气中 350 nm 厚、折射率 3.5 的无损层在正入射下给出
传播项 6.264 fs，光谱重加权项 38.096 fs，透射质心 44.360 fs。
反转啁啾时重加权项反号，传播项保持不变。固定 1.2 rad/fs 带宽，
32 点时周期包络直接积分给出 −15.233 fs，即使质心位于时间窗内，
尾部仍可能回绕。512 点时直接积分与频域质心相差小于 10⁻⁶ fs。
没有把合成相位或光谱当作测量结果。

### RMS duration / 均方根脉宽

Additionally supply spectral_moment.incident_log_amplitude_slope_fs,
one d ln|a|/dω in fs per incident bin. For the Gaussian above use
−x/(2×0.075²). These are amplitude slopes, half the corresponding
log-intensity slopes. Require finite-energy smooth spectra with finite
second moment in time and negligible edge terms. A hard spectral cutoff
can invalidate the second moment. At a sampled zero the derivative of
the field can contribute even though the bin has no energy. In that
case duration is unresolved. A dark channel has no duration.

The squared RMS width about the centroid is the output-energy-weighted
mean of squared log-amplitude slope plus the variance of total phase
slope, by Parseval applied to the first spectral derivative. In the
output duration these are amplitude_fs2 and phase_fs2. The quantity
tail_estimate_cap applies Chebyshev's inequality using the distance
from the centroid to the nearer centered period edge. It is a bound
only for exact moments. The returned quadrature estimate does not
account for bandwidth truncation or sampling errors.

正啁啾示例的均方根脉宽约 164.82 fs，超过 32 点时的半周期。
512 点时，时域功率积分与频域二阶矩的宽度相差小于 10⁻⁶ fs。
对高斯入射、匹配真空间隔，另以解析方差
1/(4σ²)+C²σ² 核对，σ 是光谱强度的角频率标准差。

### Rectangular gates / 矩形快门

Both pulse and polarpulse accept gates_fs, up to 256 [start,end] pairs
inside the centered period. Each output channel returns gates in input
order. The energies in J/m integrate the periodic power envelope, with
no carrier-resolved or material detector dynamics. Overlapping gates are
separate readings. For polarpulse, stokes_J_m integrates all four Stokes
components in its native convention. incoherent_J_m keeps only the
frequency diagonal for comparison.

For each positive difference d of bin indices, sum products of the form
a[k+d] conj(b[k]). Multiply by the window fraction f of a period and
sinc(πdf) exp(−i d Δω t_mid), with sinc(x)=sin(x)/x. Include the reverse
lags and the diagonal. This retains beats up through N−1 even if they
alias on the N-point power grid. Costs are quadratic in bins then linear
per gate. Very dark gates can lose relative precision by cancellation.
Inspect status for cancellation_limited or numerical_failure. These
checks cannot exclude time wrapping in a sampled continuous spectrum.

```python
from math import pi
from os_photonics import solve
case = dict(task="pulse", stack=dict(substrate_n=1,polarization="s"),
            omega0_rad_fs=3, domega_rad_fs=pi/20,
            amplitudes=[[1,0],[0,0],[1,0]], gates_fs=[[-5,5],[5,15]])
print(solve(case)["result"]["transmitted"]["gates"])
```

40 fs 周期内两条等能谱线相隔两个频格。两个等时长快门分别收到
0.5+1/π 和 0.5−1/π J/m，丢弃相干项会得到相同的 0.5 J/m。
若低频为 x、高频为 y 偏振，0–10 fs 的积分 V 为 +1/π J/m，
对调偏振则反号。整周期积分 V 为零。示例能量为归一化合成值。

### Translated angular mode / 平移后的角谱接收模式

```python
from os_photonics import solve
from math import pi, sqrt
q = dict(task="pulse", stack=dict(substrate_n=1,polarization="s",angle_deg=60,
         layers=[dict(n=1,thickness_nm=2997.92458)]), omega0_rad_fs=3,
         domega_rad_fs=pi/40, amplitudes=[[1e-8,0]]*16, gates_fs=[[17.5,22.5]],
         fan=dict(source="synthetic",x_nm=2997.92458*sqrt(3),
                  rays=[dict(angle_deg=60,weight=3),dict(angle_deg=0,weight=1)]))
r = solve(q)["result"]
print(r["transmitted"]["peak_time_fs"],r["fan"]["received"]["peak_time_fs"])
print(r["fan"]["received"]["gates"],r["fan"]["orthogonal_J_m"])
```

The ordinary output still refers to the single stack angle at x=0.
The separate fan result describes the **same incident pulse energy**
distributed coherently over distinct, mutually orthogonal power ports.
Do not add the two results. Supply positive relative power weights and
signed external angles fixed across frequency (or fixed transverse wave numbers below). For each frequency,
project onto a copy of the input angular mode at the exit translated
by x_nm along the interface. The resulting multiplier is the weighted
mean of t exp(i kx x), using each direction's power-normalized
transmission and conserved tangential wave number. The positive sign
is for exp(−iωt). A single angular channel has an arbitrary phase origin,
so x specifies the receiver's spectral phase reference as well as position.

Fan energies refer to the full period. Orthogonal transmitted energy
is the weighted variance of the complex multipliers times input bin
energy, summed over bins. Report it separately from reflection and
layer heating. Gates and envelope times apply to the projected channel.
Any top-level spectral moment still applies only to the single stack angle.
Limit the fan to 64 directions and 16384 bin × direction × layer products
(count an empty stack as one layer). This is a discrete mode contract.
No continuous angular convergence, finite-aperture propagation, detector
dynamics or suppression of periodic wraparound is implied.

Here d/c = 10 fs. The 60° plane wave has d cos(60°)/c = 5 fs phase
delay at fixed x. Moving the reference to x = d tan(60°) adds 15 fs.
The normal channel still arrives at 10 fs. Their separation is two
time bins, so equal spectral amplitudes make the delayed combs
orthogonal over one period. The receiver takes (3/4)²+(1/4)² = 5/8
of the energy. Its gate receives approximately 7.002e−16 J/m.

上述离散方向视为正交功率端口，接收模式与入射角谱匹配，在出射面沿 x 平移。
各方向先乘横向相位再相干相加。顶层保留固定 x 的单角度对照，两组结果不能相加。
真空例中主峰由 5 fs 移到 20 fs，正入射分量在 10 fs 到达。未被接收的
3/8 能量仍在透射侧。合成例未模拟有限孔径和真实探测器。

### Fixed transverse wave number / 固定横向波数

```python
# Reuse q from the translated mode example
q["stack"] = dict(substrate_n=1,polarization="s")
q["fan"] = dict(source="synthetic ±1", x_nm=250,
                rays=[dict(kx_rad_um=j*2*pi,weight=1) for j in (-1,1)])
print(solve(q)["result"]["fan"]["status"])
```

Each direction takes exactly one of angle_deg or kx_rad_um. In the
latter case sin(angle) = kx λ/(2π n_inc) with vacuum wavelength in µm.
Both ports must propagate. Angles closer than 1e−10 degrees in any bin
are rejected as unresolved duplicates. There is no cutoff extrapolation.

These imposed modes have the directions of opposite first orders of a
1 µm period at normal incidence in vacuum. Their powers are prescribed,
with no grating efficiency calculation. At x = 250 nm the translation
phases are ±π/2 throughout the spectrum. The matched output vanishes.
At 251 nm the fraction is sin²(2π/1000). If the center-frequency angles
are incorrectly used in every bin, the nominal null leaks **3.55665%**
of incident energy for this uniform comb.

Fan status dark_or_unresolved flags received energies at most 1e−24
of total transmitted energy. Treat peak times and gate readings there
as unresolved. The threshold is a numerical warning only. Larger results
can also be sensitive to phase and angular errors.

固定横向波数时，每个频点按入射介质色散换算方向。两束合成一级光在四分之一周期
位置相消。冻结为中心频点方向会误报约 3.56% 的能量。暗端的峰值时间和快门
读数不具备可解释的精度。这里没有计算光栅本身的效率。

### Computed TE first orders / 使用光栅复振幅

Run `python benchmarks/grating_pulse.py` with the installed package.
The benchmark now obtains the exit-face complex fields from the
[TE grating](grating.md). The ridge has constant synthetic index
1.5 + 0.02i over eight bins, period 1000 nm, thickness 140 nm, fill 0.4.
Use 1e−15 J/m per coherent bin per cell in the invariant-y convention.
Normalize each transmitted Ey by multiplying by √Re(q_back) for unit
incident admittance. Sum the ±1 amplitudes with factors
exp(i 2π m x/P)/√2 and synthesize through an identity stack for
the −5 to +5 fs gate. Other orders are excluded from the mode.

Shifting the grating by +30 nm multiplies each amplitude by
exp(−i 2π m 30/P). The null moves from 250 to 280 nm. At 250 nm both
the full-period and gated energies must now equal sin²(0.06π) times
their centered bright counterparts. This checks the phase origin and
the sign of translation independently of absolute diffraction efficiency.

| Harmonics per side | Slices | ±1 fraction | Absorbed | At 250 nm | In gate |
|---:|---:|---:|---:|---:|---:|
|2|12|0.091871|0.019994|0.003226|0.002483|
|3|12|0.090957|0.020184|0.003194|0.002459|
|3|24|0.090559|0.020093|0.003180|0.002448|
|4|24|0.090531|0.020245|0.003179|0.002448|

All columns use incident energy over the entire period as denominator.
Conservation at roundoff does not settle the remaining mesh sensitivity.
The periodic coherent receiver is prescribed. No finite illumination or
time-resolved heat density is inferred.

这里直接使用光栅出射面的复振幅，保留两级之间和谱线之间的相位。
光栅向正方向移动 30 nm，暗端也同向移动。表中快门、接收、吸收与两级总量
都除以整周期入射能量。能量守恒虽好，厚度切片和谐波加密仍会改变结果。

### Order delay and shutter position / 级间延迟与接收位置

The same benchmark uses `os_photonics.order_gates.gates`. Supply two
complex arrays plus and minus in √(J/m), at the grating exit, for the
same TE polarization and normal incidence. They are already
power-normalized. Use the pulse frequency layout above and choose a
positive delay_fs to retard +1. This retains exp(i ω delay), including
the carrier. No grating, path dispersion or time interpolation is
inferred from intensities. Use data only over the centered comb period.

The two incident components of polarpulse serve as mathematical order
slots. Integrate I = |p|²+|m|² and U+iV = 2p conj(m) in the chosen
gate after applying the delay. At position x the even combiner energy
is (I + U cos φ − V sin φ)/2 with φ = 4π x/P. The odd output gets
the remainder. Use `complementary(packet,index,x_nm)` to read both.
Minimum positions repeat every P/2. Flat beats do not resolve a
position. Treat cancellation-limited minima as numerical nulls.

For a 10 fs differential delay the H=4 conical calculation gives
minimum positions 289.628 nm over the period, 370.421 nm in −5…5 fs,
and 398.522 nm in 5…15 fs. Using the full-period setting for the
early shutter raises the collected fraction from about 0.01730 to
0.01804. The TE slice solver differs in position by up to 0.169 nm
at 24 slices and 0.043 nm at 48, at the same Fourier cutoff.
The methods share the lateral truncation. The difference tests axial
discretization only. Input is a periodic comb, not an isolated pulse.

两级使用同一种偏振，以双通道积分复用快门算子。+1 级延迟 10 fs 后，
整周期最暗位置与两个短快门的最暗位置不同。位置以半个光栅周期为模，
无干涉调制时无法定位。固定谐波阶数下的两种方法对照仅检查厚度离散影响。

### One position for several shutters / 多个快门共用接收位置

`positions(packet, limits_J_m, tolerance_nm=0.)` in order_gates takes
a mapping of zero-based gate indices to upper energy limits for the even
port. It returns the common allowed settings modulo half the grating
period. The interval endpoints 0 and P/2 describe the same position.
The energy has the form a − r cos(4π(x−x_min)/P). Shrink each allowed
arc by the absolute placement tolerance at both ends **before**
splitting it at zero. No shrinking is needed when the full circle passes.
A near-flat gate can leave the result unresolved. Treat decisions near
machine precision or cancellation as requiring further checks.

For the early and late shutters above set limits to 0.01735 and
0.01575 times the full incident 8e−15 J/m. These are synthetic thresholds
chosen to expose discretization sensitivity.

| H=4 model | Nominal common x in nm | With ±2.5 nm error |
|---|---:|---:|
| TE, 24 slices | none | none |
| TE, 48 slices | 385.75…390.28 | none |
| Conical | 385.13…391.50 | 387.63…389.00 |

Thus even the fine slice and conical methods disagree about the placement
allowance. Treat that physical decision as unresolved. The arc calculation
only covers placement, conditional on the packet. It excludes errors in
timing, spectral weights, fabrication and numerical approximation.

两个快门分别设置入射总能量 1.735% 与 1.575% 的上限。允许定位误差 ±2.5 nm 时，
48 切片与无厚度切片模型仍给出不同判断。区间只在各自离散模型内成立，
不能据此选定真实位置。跨越周期零点时先按定位误差收缩圆弧再拆分。

### Continuous trigger offset / 连续快门钟差

Use order_gates.clock_positions with the same two spectra, gates_fs,
a list limits_J_m aligned to those gates, tolerance_nm, offset_fs=[lo,hi]
and panels. All shifted windows must fit inside the centered period.
The setting must satisfy **every** gate at **every** common offset.
The outer settings pass a grid of trigger offsets. For inner settings
reduce each upper limit by a uniform interpolation allowance before
intersecting the periodic arcs.

Let S be the sum over bins of (|plus|+|minus|)/√2, B the maximum angular
frequency difference and T the comb period in fs. Each intensity derivative
is bounded by B S²/T using the beat frequencies. A window energy has second
derivative equal to a difference of two intensity derivatives. The error
of linear interpolation on spacing h is therefore at most
(2 B S²/T) h²/8 J/m. This covers any receiver position in the discrete
comb model in exact arithmetic. An empty inner set alone is inconclusive.

With the preceding ±2.5 nm placement allowance, 96 TE slices at H=4 admit
a setting for ±0.001 fs offsets but none for ±0.004 fs. The H=4 conical
calculation also excludes the wider range. Increasing the conical cutoff
to H=6 restores an inner interval of roughly 388.08…388.73 nm for
±0.004 fs. Eight panels give an interpolation allowance below 1.3e−9 of
the incident energy, falling fourfold at sixteen. **The decision still
depends on the lateral truncation.** The offsets are synthetic sensitivity
probes, with no claim about achievable timing or placement.

全部快门共用一个时间偏移，要求在整个偏移范围内同时满足上限。外集只检查节点，
内集还扣除节点间线性插值余量。外集为空才能据此排除，内集非空才有可用位置。
横向谐波数改变会翻转判断，不能由时间插值误差小推断光场误差小。

### Spectral uncertainty in placement / 谱线误差对位置选择的影响

Optional spectral_error contains source, plus and minus. Each array gives
one absolute complex-amplitude radius per input bin, in √(J/m), already
including illumination. The disks allow zero perturbation. The nodal
outer test therefore uses nominal spectra. For the sufficient inner test,
set r[k] = (plus[k]+minus[k])/√2 for these radii. In a gate of duration
D the perturbation norm is bounded by both ‖r‖₂ (whole-period Parseval)
and √(D/T) Σ r[k] (peak amplitude). Call the smaller value ρ. To guarantee
an energy limit L, require the nominal energy below (√L−ρ)² over the
clock interval, including interpolation allowance. A negative √L−ρ
leaves no sufficient test. The reported gate_error_sqrt_J_m contains ρ
for each window. An empty inner interval does not demonstrate failure.

In the H=6 example, take the per-bin absolute H=4 to H=6 differences
as a sensitivity scenario. The normalized norm allowance is about
5.82e−5 relative to √(8e−15 J/m). The inner interval disappears while
the outer stays nonempty. The changes between two truncations do not
bound the error of either one against a continuous field.

输入两级各频点的绝对复振幅误差半径。先按整周期能量和快门内峰值分别估计
误差场的范数，再取较小值收紧能量上限。示例把两种离散结果之差作为假设，
并未用它证明真实误差上界。内集为空且外集非空时仍无法判断。
