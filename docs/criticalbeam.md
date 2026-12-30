# Finite reflection near total internal reflection / 临界角附近的有限光束

```python
from os_photonics import solve
q = solve({"task":"examples"})["criticalbeam"]
for pol in ("s","p"):
    r = solve(dict(q,stack=dict(q["stack"], polarization=pol),
                   distance_nm=100000))["result"]
    print(pol,r["status"],r["R"],r["shift_nm"],r["centroid_nm"])
```

Use a [film](film.md) stack at one vacuum wavelength, signed angle_deg
and one polarization. Transparent incident and exit media require
n_inc > n_sub. Use the incident face as z=0, reflected beam in z<0,
positive distance_nm = −z, and positive x toward positive incident kx.
Use exp(−iωt). All lengths are nm. The source field is invariant in y.
The incident **power wave** at the surface has flat angular phase and
Gaussian envelope exp(−x²/w²), w = waist_nm. For a broad angular spread
this normalization differs from imposing the same Gaussian on Ex or Ey.

The integration variable p = kx/k₀ has power weight W with center
n_inc sin θ and standard deviation 1/(k₀w). Renormalize within ±8
standard deviations. Use the spectral centroid convention, with the
tails assumed negligibly tapered. The incidence support must propagate
and cannot cross a lossless internal cutoff. Split at both possible
substrate critical points. Use a square-root coordinate on each side,
including the exact [critical exit](film.md) at the endpoint.

For complex tangential reflection r, R is the power-weighted mean
of |r|². The reflected normal-flux centroid at the entrance is

    shift_nm = −∫ W Im(conj(r) dr) / (k₀ ∫ W |r|² dp).

This is the first spatial moment for a real incident power-wave
envelope, without dividing by r at Brewster zeros. The derivative of
the real exterior admittance gives no phase contribution. At distance
L add L times the reflected-power weighted mean of p/√(n_inc²−p²).
centroid_nm includes that geometric propagation. above_critical is
the incident weight beyond cutoff, even for absorbing coatings.

Use even panels per segment (8…1024, default 64), then double.
Integrate complex quadratic interpolation and power with Simpson's
rule. status sampled means both centroid changes are within
position_atol_nm (default 0.1) and power changes within power_atol
(default 1e−6). These differences cannot exclude missed narrow fringes
or phase aliasing. A near-dark reflection can make position unreliable.
There is no finite detector, back face or material uncertainty model.

At 600 nm, 1.5 to 1, w=30000 nm and the exact central critical angle,
half the incident power is above critical. The bare s and p
reflectances are 0.897512 and 0.801606. The respective Goos–Hänchen
shifts are 2056.42 and 5130.14 nm. A single central plane wave would
give unit reflectance and a singular phase slope. Run
`node tests/criticalbeam.cjs` for independent Fresnel derivative
integrals, sign reversal and a coated energy check.

按入射面的功率归一化高斯角谱积分，宽度 w 为振幅降至 1/e 的半径。
反射光在负 z 侧，距离取正。shift_nm 是入射面处法向能流质心的横向位移，
centroid_nm 还包括传播几何项。超过临界角的入射功率占比与镀膜反射率应分开。
算例中中心方向恰在临界角，单条光线的相位导数发散，有限光束的位移仍然有限。
采样加密检验无法排除未采到的窄共振。输入只支持半无限透明基底。

### Phase alias control / 厚层相位混叠

A leading transparent spacer matching the incident index contributes
a pure round-trip phase. Remove all such layers analytically and
restore 2 × spacer_nm × slope to the remaining interface_shift_nm.
Thus shift_nm refers to the original face. For the remaining layers
phase_step_rad bounds a single bulk round trip variation on one fine
step by summing 2 k₀ d max|p| / min|q| times that step. Above π/2
flag unresolved. This condition cannot rule out sharp resonant feedback.

At 48°, w = 3 mm, 600 nm, n_inc = 1.5, n_sub = 1, use an incident-index
spacer of thickness 8π w / tan(48°). One round trip changes phase by
almost 2π per fine step for 64 initial panels. Both grids can return
about 431 nm without the geometric correction. The full entrance
shift is about 150.797 mm including 430.649 nm at the reflecting
interface. Changing the spacer index to 1.5001 requires resolving the
actual interference again.

入口折射率完全匹配时，先移除均匀段再按反射能流加权的传播斜率恢复往返位移。
两级网格可能同时漏掉整周期。对其余层检查每步单次往返相位变化，超过 π/2
时标为未解决。这项检查仍不能排除高精细度共振。

### Hidden reflection turns / 采样间的相位绕转

On each fine step enclose the numerator and denominator of complex
reflection in separate disks. The real and imaginary parts of the
outgoing longitudinal root vary monotonically in p². Center its disk
at the midpoint in p² and take the larger endpoint distance. Use
s admittance or p impedance and bound propagation by its derivative
at the least attenuation. Propagate homogeneous numerator and
denominator without dividing by internal evanescent reflections.
Only divide at the entrance. If the two disk half-angles sum to less
than π/4, no full turn can hide on that step in exact arithmetic.

unresolved_p records intervals without this check, including possible
Brewster zeros and poorly bounded denominators. Any such interval
prevents sampled status. Disk propagation can overestimate uncertainty.
These checks use ordinary floating point and do not bound the centroid
quadrature error.

In tests/criticalbeam.cjs a 2 µm low-index gap couples to a symmetric
328.944 nm guiding film. The isolated-guide phase condition falls
between rays. Coarse and fine centroid estimates agree within 0.001 nm
and the bulk phase step is below 0.05 rad, yet doubling panels again
changes the estimate by over 90 nm. The enclosing disk flags the
interval containing the guide condition.

逐段包围复反射系数，若无法排除两点间绕转则给出对应横向波数区间。
可能的布儒斯特零点也会被保守标记。该检查仅用于防止漏掉相位整圈，
没有给出质心求积的严格误差上界。

### Adaptive total-reflection shift / 全反射相位积分

```python
from os_photonics import solve
q = solve({"task":"examples"})["criticalbeam"]
guide = dict(q["stack"],angle_deg=48,layers=[
    dict(n=1,thickness_nm=2000),dict(n=1.6,thickness_nm=328.9436791166706)])
r = solve(dict(q,stack=guide,turn_budget=512))["result"]
print(r["status"], r["winding"])
```

Set turn_budget (16…4096 interval visits) only for transparent films
with the **entire** retained spectrum in total internal reflection.
Then |r|=1, and the interface shift is the Gaussian-weighted negative
phase derivative divided by k₀. Split at the Gaussian center so the
weight W is monotone on every interval. Require a phase disk on each
subinterval. Write φ relative to its local center, with |φ| ≤ δ.
Integration by parts gives

    −∫ W dφ = W(left)φ(left) − W(right)φ(right) + ∫ φ dW.

The last term is bounded in magnitude by δ times the endpoint weight
difference in absolute value. Bisect the largest such contribution
after resolving all turns. Use the truncated Gaussian normalization.
The interval is for interface_shift_nm only, before adding entrance
spacer and geometric propagation. The ordinary sampled result keeps
its own status. A depleted budget or inconsistent endpoint phase
returns unresolved. Range arithmetic assumes exact field operations.
A small phase padding is included but floating-point roundoff near
a pole is not rigorously enclosed. Check signed reversal and refine.

In this example the ordinary grid misses nearly one turn. The adaptive
phase drop divided by 2π is about 1.036746, compared with 0.036746
for the bare substrate. At 512 visits the interface shift interval is
74.44–76.53 µm. A 32-visit budget cannot resolve the resonance.

该选项要求所有膜层透明，截取的全部角谱都在全反射区。对每段相位分部积分，
先拆开可能漏圈的区间，再加密权重误差最大的区间。输出界面位移范围与普通网格
状态分别保留，不含入口匹配段的几何位移。近极点的舍入误差未严格包围。

### Centroid versus matched receiver / 质心与模式接收

```python
r = solve(dict(q,stack=guide,turn_budget=1024,receivers_nm=[430,75000]))["result"]
print(r["winding"]["receivers"])
```

At the entrance face compare receivers matched to the incoming angular
power wave and translated in x. The amplitude is the W-weighted average
of r exp(i k₀(p−p₀)x), with the central carrier phase removed. Use at
most 32 offsets, transparent all-TIR support and no entrance spacer.
Each setting is a separate projection. Overlapping modes cannot be
counted as independent outputs.

On each phase segment add the translation phase at its center and
extend the phase half-width by k₀ |x| times half its length. The
largest chord from the center phasor bounds the amplitude variation.
For the Gaussian mass midpoint rule, bound the absolute second
derivative by the smaller of 1 and (1+max u²) exp(−min u²/2) divided
by σ², where u=(p−p₀)/σ. Add the resulting absolute errors before
converting the complex disk to a power interval. The adaptive grid
is selected for the phase moment. Very large receiver offsets can
produce uninformative power bounds.

At 1024 visits the 430 nm setting collects at least 90% of incident
power, while 75000 nm collects below 1.2%, conditional on the same
discrete optical model and arithmetic limits as the phase calculation.
The large first moment alone gives poor guidance on where to position
a matched receiver. These two probes do not locate the global maximum.
No detector hardware or finite aperture is assumed.

入射面平移同一种高斯功率模式，分别计算复振幅与接收功率上下限。两个位置
对应独立设置，模式相互重叠时不能把功率相加。大质心位移不等于有效接收位置，
比较两个位置也不能证明全局最优。

### Excluding other receiver locations / 连续位置排除

The lower power estimate also uses a scalar projection onto the
estimated mean phasor. Bound the cosine on each local phase arc,
subtract the Gaussian mass integration allowance, and square only a
positive summed lower bound. The complex disk estimate is retained.

For each probe collecting at least fraction L, competitive_nm contains
**every** position of the same translated Gaussian family capable of
collecting L or more. A null interval field means no finite restriction
was obtained. For any two normalized receiving modes meeting that
threshold, project them onto the common normalized reflected field.
The parallel contributions to their mutual overlap have magnitude at
least L. The orthogonal contributions have magnitude at most 1−L.
Hence the magnitude of their mutual overlap is at least 2L−1.

For separation d the full Gaussian mutual overlap has magnitude
exp(−d²/(2w²)). Removing the two tails at ±8σ and normalizing changes
the overlap by at most twice the missing probability, below 3e−15.
Allow 4e−15 here for that truncation. The model assumes ideal power
waves at the specified plane. No tilt or waist optimization is included.

At 1024 visits the 430 nm probe gives L ≈ 0.98531. All matching or
better positions lie between roughly −6.90 and +7.76 µm. The interval
is necessary only. It does not assert that every point performs well.

两个归一化接收模式若从同一单位场接收的功率占比均至少为 L，它们的重叠模长
至少为 2L−1。由平移高斯模式的重叠可排除太远的位置，无需把位置离散成候选点。
区间只给出必要条件，不能证明其中每一点可用，也不包含倾角或腰斑变化。
