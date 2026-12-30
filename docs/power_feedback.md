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
