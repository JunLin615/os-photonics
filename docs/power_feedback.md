# Power-only data with coherent feedback / 仅有正向功率数据时的相干反馈

```python
from os_photonics import solve
from os_photonics.power_feedback import bound

point = dict(wavelength_nm=532,angle_deg=45,polarization="s")
record = dict(source="synthetic port powers",kind="synthetic",passive_bounds=True,
              rows=[dict(point,R=.04,abs_error_R=0,T=.5,abs_error_T=.3)])
out = bound(record,**point,rear_R=.64,source="synthetic lossless mirror")
print(out["transmission"])
for key in ("minimum","maximum"):
    q = dict(task="ports",wavelength_nm=532,basis="s",sections=out[key]["sections"])
    right = solve(q)["result"]["outgoing"][1]
    print(abs(complex(*right))**2)
```

Use a calibrated [bounded point spectrum](spectra.md). Select a
single exact wavelength, signed angle and s or p. Repeats intersect.
Only the selected rows enter the bound. Other polarizations including
unpolarized observations are ignored and counted as unused. Missing
R or T spans the passive range. No selected record gives uncovered.
Include any calibration uncertainty in the supplied absolute errors.
Endpoint matrices are mathematical witnesses for this single condition.
They are unsuitable for predicting phase or interpolating a spectrum.

**Required optical assumptions.** The recorded R,T refer to powers
in a single selected mode per side. The sample is passive and reciprocal
with power-normalized waves. Only that rear mode returns, with a
lossless second coupler of reflectance rear_R. All other channels are
terminated. Assume coherent steady illumination, a matched gap and no
near-field coupling. A hemispherical power measurement or a biased
nonreciprocal sample does not establish these hypotheses.

Choose port phases so the first column is (√R,√T). Reciprocity fixes
the other transmission. Passivity requires I−S†S positive semidefinite.
Completing the square for the unknown back reflection b gives

    |(1−R)b + √R T| ≤ 1−R−T.

For R<1 the largest |b| is d=1−T/(1+√R). For R=1 the transmission
vanishes. The unknown loop phase allows both feedback signs. With
u=√rear_R, extrema at fixed R,T are (1−u²)T/(1±u d)².
Both outer bounds use the largest allowed R for each T. The minimum
uses the smallest T. The maximum can be internal. Where R is fixed
check T=(1−u)(1+√R)/u. Where R=1−T check T=1−u². Also check endpoints
and the junction. Very nearly closed rear couplers return unresolved.

The example permits **0.02592 to 0.675** transmitted fraction.
Its maximum occurs at T=0.30 with back reflectance 0.5625 although
the front reflectance is 0.04. Reciprocity alone cannot equate these
two reflectances. An independent [ports](ports.md) cascade checks
both endpoints and a lossless matched etalon checks unity.

只对选定波长、有符号入射角和单个 s 或 p 模式成立。要求无源、互易、
稳态相干，回程仅有一个匹配通道。仪器若只给半球总功率，不能直接套用。
无源约束给出背向反射的可行圆盘。示例中即使正面反射率固定为 0.04，
背面也能达到 0.5625。返回两个可行散射矩阵，用于复算功率极值，
不能据此认定实际器件的反射相位。

## Finite round-trip coherence / 有限回程相干性

Set `coherence=mu` in bound. The default is 1. As in
[backside](backside.md), one common random round-trip phase has Fourier
moments μ^|j|, 0≤μ≤1. This is a particular phase distribution.
Each realization is steady. At unknown mean phase the two extrema
for fixed d=|b|, v=u d are

    (1−u²) T / (1−v²) × (1±μv)/(1∓μv).

For the upper sign use maximal d. The two T branches above are
linear and quadratic in d respectively. Evaluate rational stationary
points by partitioning the derivative numerator at its own derivative
roots and bisecting sign changes. For the lower sign, decreasing T
expands the feasible d interval while reducing the prefactor. At
minimum T, the smallest magnitude is max(0,T/(1−√Rmin)−1) for
Rmin<1. The derivative sign is that of
v(1−μ²v²)−μ(1−v²), increasing on the physical interval.
Thus the minimum can occur strictly inside the disk. All searches
use floating-point arithmetic. Nearly closed mirrors are excluded.

At μ=0.3 the example gives [0.066017,0.363969] with minimum at
|b|≈0.34832. At μ=0.9 the maximum occurs near T=0.38265.
The returned sections represent the central phase. To reproduce the
average, multiply the loop amplitude by a common unit phasor z and
average powers on the circle with weight (1−μ²)/|1−μz|² for μ<1.
The installed test uses 512 angles and also checks passivity.

设定回程相位的各阶矩为 μ 的对应次幂。部分相干时，最小透射功率
可能出现在可行圆盘内部。返回的端口矩阵对应中心相位，需要再按指定
相位分布平均功率。单独测得一阶相干度无法确定更高阶矩。

## When only the first moment is known / 只知道一阶相干度

Use `bound(record, coherence=0., phase_model="first_moment", **limits)`
where limits contains the point, rear_R and source from the first
example. Allow any distribution of a single steady round-trip phasor
with |E z|=μ. The unknown optical phase includes arbitrary rotation
of the distribution. This model does not cover changes during a
round trip or independent random phase at each bounce.

For x = cosine of total loop phase the response divided by
(1−u²)T is f(x)=1/(1−2vx+v²). It is increasing and convex.
Since −μ ≤ E x ≤ μ, Jensen gives f(−μ) as a lower bound.
The chord between x=±1 gives the upper bound
(1+μ)f(1)/2 + (1−μ)f(−1)/2. Both are attainable with two phases.
Both use maximal rear magnitude. Optimize the two rational upper
branches as before. Each endpoint includes phase_atoms rows
[probability, real part, imaginary part] relative to the returned
port matrices, with weighted phasor sum μ.

For μ=0 the phase-uniform model gave [0.072,0.310048].
With only the first moment, the sharp range is [0.049846,0.361429].
Opposite real phases and opposite imaginary phases both average to
zero, yet have second moments +1 and −1. Higher round trips retain
that difference. At μ=1 the interval reduces to the coherent case.

同为零一阶相干度，等概率的 ±1 与 ±i 回程相位具有相反的二阶矩。
只有假定均匀相位时才能直接使用完全非相干的功率求和。仅指定一阶矩时，
用凸函数下界和端点弦上界，并输出各自可实现的两点相位分布。

## Exact complex moments with known ports / 已知端口与复相干矩

When both complex port matrices are known, use the installed Python
function below. It accepts up to twelve consecutive exact complex
moments of one stationary round-trip phasor z. It does not fit noise
or treat each pass as an independent draw.

```python
from os_photonics.phase_moments import transmission
def mirror(r):
    return dict(source="synthetic",S=[[[r,0],[.6,0]],[[.6,0],[-r,0]]])
args = dict(basis="s",wavelength_nm=532,source="synthetic phase law",
            sections=[mirror(-.8),mirror(.8)])
for moments in ([[0,0]], [[0,0],[1,0]], [[0,0],[-1,0]]):
    print(transmission(**args,moments=moments)["transmission"])
```

For loop coefficient w = S₁₂₂ S₂₁₁ (rear reflection of the first
section times front reflection of the second), define
F(w)=E[(1+wz)/(1−wz)]. Its real part is the mean intensity enhancement
times 1−|w|². The constant term is one and the j-th Taylor coefficient
is twice E[zʲ]. A positive-real analytic F with F(0)=1 represents such
a probability distribution by the Herglotz representation. The map
S=(F−1)/(w(F+1)) takes values in the unit disk by Schwarz's lemma.
Remove each known constant g by replacing S with
(S−g)/(w(1−conj(g)S)). A unit g forces a constant remainder.
Larger magnitudes contradict passivity of the moment sequence.

The unknown final function can take any disk value at the requested
w, as witnessed by a constant. Compose the inverse fractional maps.
For (a x+b)/(c x+d) the image has center
(b conj(d)−a conj(c))/(|d|²−|c|²) and radius
|ad−bc|/(|d|²−|c|²). Project on the real axis and multiply by the
single pass fraction divided by 1−|w|². This yields sharp bounds
conditional on the model and arithmetic. Near-singular series and
high feedback may be unresolved. Singular consistency is checked to
10⁻¹⁰ in the transformed coefficients.

The first moment zero allows [0.091941,0.524093]. A second moment
of +1 fixes the upper endpoint, −1 the lower. The test also uses a
three-phase distribution withheld from the calculation.

已知两片器件的复散射矩阵时，可按阶输入同一个回程相位的复矩。
零一阶矩仍允许很宽的透射区间，二阶矩为 +1 与 −1 时分别恢复上下端点。
不相容的矩序列会报错，接近奇异的情况可能未定。此方法不含测量误差。

## A moving gap under one shutter / 有限曝光下的运动间隙

```python
from os_photonics import solve
from os_photonics.phase_moments import shutter
def mirror(r):
    return dict(source="synthetic",S=[[[r,0],[.6,0]],[[.6,0],[-r,0]]])
q = solve({"task":"examples"})["piston"]
out = shutter(q,sections=[mirror(-.8),mirror(.8)],basis="s")
print(out["reference"]["expected_e"], out["transmitted_fraction"])
print(out["moment_bounds"]["transmission"])
```

Reuse the signed [piston history](piston.md) for a separate pair
of mirrors at normal incidence. The reference interferometer phase
and its electron rate apply only to its complementary readings.
The supplied port phases include the entire gap at zero displacement.
Positive motion increases the round trip by twice the displacement.
Use a rectangular synchronized shutter and a prescribed linear
interpolant. Motion must be slow compared with cavity storage time.
This model excludes transient storage, Doppler changes and loading.

Clip each linear segment. Integrate each harmonic by a centered sinc
and check the first against piston. Separately, integrate the Airy
intensity using the continuous change in argument of the circle map
(z−r)/(1−r z) for r=|w| and z carrying the total phase. Its angular
derivative is (1−r²)/|1−rz|². Count complete turns before evaluating
the remaining arc with atan2. A stationary segment uses direct power.
The full 633 nm triangle has equal complementary counts and cavity
transmission 0.2195122. A clipped 2.6-turn ramp centered at 0.17 rad
gives 0.24469655 against independent midpoint integration. If the
moment inversion is ill-conditioned its status can differ from
the directly integrated result.

同一段带符号位移可用于参考干涉仪和独立的双镜腔。参考臂相位与计数率
只作用于互补读数。双镜腔要求运动相对储能时间足够缓慢。截取曝光区间后
逐段计算完整周数及余下相位弧，避免把平均相位代入腔透射公式。

## When storage matters / 腔内储能与因果延迟

```python
from math import pi
from os_photonics.delayed_cavity import evolve
def mirror(r):
    return dict(source="synthetic",S=[[[r,0],[.6,0]],[[.6,0],[-r,0]]])
dt = 1e-10
response = evolve(clock="synthetic slots",source="synthetic",
                  sections=[mirror(-.8),mirror(.8)],basis="s",wavelength_nm=633,
                  one_way_s=dt,incident=[[1,0]]*96,phase_rad=[0.]+[pi]*95,
                  initial="equilibrium",window_s=[dt,3*dt])
print(response["window_transmitted_J_m"]/(2*dt),response["balance_J_m"])
```

This separate discrete delay model accepts two memoryless passive
sections and a phase screen immediately before the rear section.
Each slot lasts one **one-way** group delay. The port phases include
the carrier phase of the reference gap. The specified screen phase
is round trip in radians, applied half on each crossing. The
left incident envelope uses [real, imaginary] in √(W/m) of invariant
width and no drive enters from the right. At slot i, incoming gap
waves x and y reach the rear and front sections respectively.
If the front has forward transmission t and internal reflection b
and the rear has reflection r, the next arrivals are

    x' = t incident + b y
    y' = r exp(i phase) x.

Start empty or use an infinite constant prehistory of the first
drive and phase. The storage at slot boundaries is dt (|x|²+|y|²).
The full energy ledger retains the initial and final values, both
external outputs and each section's signed missing energy.
Missing port power need not be absorption. Only the transmitted
exposure is clipped to window_s, with exact partial slot widths.

After the π step, the first two transmitted slots still carry 1 W/m.
The new steady value is (0.36/1.64)² ≈ 0.04819 W/m. The independent
single-slot pulse control gives output only on odd slots, with powers
0.36² × 0.64^(i−1) W/m. The slot model assumes narrowband envelopes
and prescribed phase modulation. It does not compute moving boundaries,
work exchanged with a modulator, dispersion or subslot transients.

每槽为单程群延迟。后端相位屏每次穿越施加给定相位的一半。
充分建立的初始场和末端剩余储能都进入总能量账。相位跳变后最初两个
时槽仍有 1 W/m 透射，随后趋近 0.04819 W/m。模型为指定相位调制的
离散包络模型，不代表真实运动镜的瞬时电磁边界条件。

### Continuous phase ramps / 连续相位斜坡

Use the same mirrors with `os_photonics.delayed_cavity.ramp`.

```python
from os_photonics import solve
from os_photonics.delayed_cavity import ramp
def mirror(r):
    return dict(source="synthetic",S=[[[r,0],[.6,0]],[[.6,0],[-r,0]]])
D = 2.**-30
q = solve({"task":"examples"})["piston"]
q.update(history_s_nm=[[0.,0.],[D,158.25],[64*D,158.25]],window_s=[D,2*D])
print(ramp(q,sections=[mirror(-.8),mirror(.8)],basis="s",round_trip_s=D))
```

Use constant illumination and constant initial phase before the
first timestamp. The displacement is an equivalent phase screen
at the rear. With round-trip time D, loop coefficient q and the
direct transmission factored out, the field incident on the rear
screen is F(t)=1+q exp(iφ(t−D)) F(t−D). Rear transmission adds a
common phase to all paths at the same time, which drops out of
the power. Use the rear screen's clock for the shutter.

Split at all retained delayed phase knots. Each path then has linear
phase. Integrate every conjugate pair using a sinc. Terminate in the
known equilibrium when the earliest time is reached. Otherwise,
after K paths the omitted field is bounded by |q|ᴷ/(1−|q|). Apply
Cauchy–Schwarz to bound missing intensity against the computed RMS.
The interval covers path truncation conditional on floating point
accuracy, ideal prescribed phase, delay and interpolation.

In the example the screen completes a half-turn during [0,D]. During
[D,2D] the transmitted amplitude up to common phase is 0.36 plus
a rotating term of modulus 0.64. Its mean power is 0.5392 while
the frozen calculation gives 0.04819. The test also checks a shutter
cutting eight successive returns against a geometric formula.

相位屏从 0 匀速走到 π 后，下一往返周期仍包含旧场。按延迟后的
时间节点切开快门，在每个小段积分所有保留路径的相干交叉项。
给定初始平衡场，路径不足时用几何级数控制截断，误差不含器件色散、
真实机械运动或插值偏差。
