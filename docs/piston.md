# Moving mirror exposure / 运动镜面干涉曝光

```python
from os_photonics import solve
q = solve({"task":"examples"})["piston"]
print(solve(q)["result"])
```

Equal coherent arms, normal reflection from a spatially uniform piston,
constant sum rate in photoelectrons per second. The reference phase is
fixed. time in seconds and displacement in nm are paired in history_s_nm.
Identify source, clock, and frame including the zero plane. Positive z
is away from the source. A reflection adds 2z to path length. For
exp(−iωt), integrate exp(i 4πz/λ) over the rectangular window_s. The
mean is C, reported as coherence [real,imaginary]. theta_rad adds to the
signal phase. The complementary fractions are (1 ± Re(exp(iθ) C))/2.
expected_e are both unrounded expected readings before subtraction.
No random draws, saturation, dead time or background are included.

Clip every linear segment to the shutter, then multiply its duration by
exp(iφmid) sinc(Δφ/2), sinc(x)=sin(x)/x. The zero limit is one.
An uncovered window or missing linear motion model is unresolved.
Only the declared interpolant is integrated. No temporal aliasing bound
can be inferred from the samples alone. Use local time and displacement
origins to avoid precision loss.

在合成例中，633 nm，曝光 0 至 1 s。三角波范围 ±158.25 nm。
功率和固定为每秒一百万电子。两臂相位差随时间变化，两输出期望
读数各 500000。若先平均位移，错误预测正端占比为 1。
同样零均值、位移 RMS 91.36568 nm 的正弦波峰值为 λ/√24，
C 为 J₀(π√(2/3)) 约 −0.0802061，正端仅 0.459897。
只保留可见度绝对值会把正负端互换。运行
`node tests/piston.cjs` 对照独立级数、移位快门和运动反号。

## Signed surface replay / 固定双仓复算

Use [the pinned workflow](../.github/workflows/piston.yml) or install
Photonics 3aac7b3ffec384a7bef7b9305e15917bb015d257 and Physics
45e0f5c45d98f3532a4e210b25d0e8211c7d7a11 in one Python environment
with Node 18+. Run the current
`python benchmarks/piston.py /path/to/physics-pin` offline. The JSON
includes both expected counts. Synthetic sine refinement uses SciPy J₀.

Use the signed Q1 nodes in Physics studies/area_history.json, times
[0,1,3] ms from the synthetic trigger, metres converted to nm, positive
away by our explicit mapping. At each surface point integrate over
time first, then sum complementary intensities over detector area.
This assumes local interference with a matched uniform reference, no
diffraction or coherent collection into a single mode. The sensor
weights integrate to one. Use the full grid on x=0–20 mm and y=0–10 mm.
The y direction is constant. For u=x/(20 mm), z=u v(t), v=[0,6,−6] nm.
Compare 4 and 12 Gauss points with the independent moments of u and v
through order 14 (|φ|<0.12 rad). Compare mean displacement separately
to the Physics sensor. Do not use the sensor mean as an optical field.

两窗取 θ=π/2。均匀权重 [1,3] ms，C 约 0.9992121，互补期望各
1000 电子。以 2u 加权的 [0.5,2] ms，平均位移 7/3 nm，C 约
0.99852284+0.04628517i，互补期望约 715.286 和 784.714 电子。
两窗的参考平面固定。只检验声明的线性运动和面积积分，不能恢复
未采样运动。没有从均值或 RMS 反演时序。

## Unknown motion with a curvature bound / 有界加速度

```python
q.update(interpolation="bounded_acceleration", history_s_nm=[[0,0],[1,0]],
         theta_rad=1.5707963267948966,
         motion_bound=dict(source="synthetic", acceleration_nm_s2=12, sample_error_nm=0))
print(solve(q)["result"]["expected_e"])
```

If every true endpoint is within ε nm and the absolute second derivative
on each open interval [a,b] is at most A nm/s², the deviation from
the reported chord is at most ε + A(t−a)(b−t)/2. This follows from
the remainder for linear interpolation and convex endpoint weights.
Multiply by 4π/λ to bound the phasor error. Average this quadratic
exactly on each clipped segment, cap at two, and weight by duration.
coherence_radius is a disk radius about nominal.coherence. Its projection
onto either output changes the fraction by at most half that radius.
Bounds assume exact times and rate and exclude noise and floating-point
error. Velocity may jump at knots. No limit on instantaneous velocity
or on the acceleration within unsampled intervals can be deduced from
the readings alone.

两个零位移端点并不能确定曝光读数。示例允许 12 nm/s² 时，
正端期望在约 [490074,509926] 电子。取前四分之一秒，复相干
误差半径缩为原来的 5/8。若加速度约束太松，区间可覆盖任意分光。
nominal 下均值、RMS 和读数仅对应连线。未给出独立上界时返回
unresolved，不能把连线当成真实运动。

## Relative shutter clock / 快门时钟偏移

Supply clock_offset with source and range_s=[low,high] including zero.
Positive offset means **later** on the history clock. Both shutter
edges move together. Duration, reference phase and rate remain fixed.
Coverage must include the whole shifted support. This does not model
clock drift, timing jitter inside one exposure or independent sample
timestamp errors.

For nominal piecewise-linear motion, split the offset axis where either
edge crosses a history knot. By differentiating a moving integral, the
derivative of its real fringe signal is proportional to the difference
of the endpoint cosines. Test both signs of the equation
φ(end) ± φ(start) = 2πm including theta in each phase. These equations
are affine on every piece. Identical endpoint cosines give a flat
piece. Evaluate endpoints and interior stationary points by exact
segment integration. extrema_s are offsets for the minimum and maximum
of the **positive** port in linear_fraction, before motion uncertainty.
The negative port has reversed ordering. nominal reports zero offset.
Expected count ranges are marginal, with a fixed complementary sum.

For bounded acceleration, widen the extrema by half motion_radius using
the largest sample error plus A Δt²/8 over intersecting motion segments,
converted to phasor error and capped at two. This conservative estimate
can be looser than the fixed-clock clipped integral. clock_budget signals
that offset candidates times history length exceed the direct sweep
budget of four million. No floating-point guarantee is provided.

```python
from os_photonics import solve
q = solve(dict(task="examples"))["piston"]
q.update(window_s=[.125,.375], history_s_nm=[[0,0],[1,316.5]],
         clock_offset=dict(source="synthetic alignment",range_s=[-.125,.625]))
print(solve(q)["result"]["fractions"])
```

633 nm 匀速反射镜的相位为 2πt。曝光窗整体移动时，两个偏移端点
的正端份额均为 0.5+1/π，内部偏移 +0.25 s 却降到 0.5−√2/π。
仅比较偏移端点会漏判。负端与正端互补，不能把两个上界同时使用。
若时钟范围超出运动历史，返回 clock_coverage，避免外推。

## Synchronized intensity gate / 同步透过率

```python
from math import pi
from os_photonics import solve
q = solve({"task":"examples"})["piston"]
q.update(theta_rad=pi/2,gate=dict(source="synthetic",interpolation="linear",transmission=[0,1,0]))
print(solve(q)["result"])
```

Optional gate.transmission gives nonnegative **power** transmission
up to one at every history timestamp. Linearly interpolate on the
same clock, multiply both arms equally, and clip to the window.
rate_e_s is the total at full transmission. effective_s integrates
transmission in seconds. total_e is rate_e_s times effective_s.
The coherence and displacement moments now weight by detected counts.
No exposure returns unresolved. The clock_offset search assumes
a rectangular window, so it cannot be combined with gate.
Motion bounds can be used when gate calibration is exact.

For a clipped interval of duration D write phase m+h u and gate
g+s u on −1≤u≤1. The complex integral is

    D exp(i m) [g sinc(h) + i s (sinc(h)−cos(h))/h].

Evaluate the odd term by series near zero. For a motion curvature bound,
the linear gate times the interpolation error envelope is cubic so
Simpson integration stays exact before conversion to a coherence disk.

同一 633 nm 三角运动，全开时 C=0，三角透过率下 C=i/π。
位移均方根仍为 91.36568 nm，但加权均值变为 52.75 nm。
有效曝光 0.5 s，θ=π/2 时互补期望电子数 170422.528、329577.472。
合计 500000，未包含暗计数或探测器非线性。不能用平均透过率
乘原有两个端口的读数来代替同步积分。

### Calibration intervals / 快门标定区间

Optionally set gate.bounds to one inclusive [low,high] pair in [0,1]
containing each nominal transmission. The shutter samples vary
independently within their bounds, but the same sample contributes
to both neighboring segments. The result is outer_only. Refer to
nominal for displacement statistics. A gate which may block the
entire exposure gives possible_dark_gate, with no normalized result.

Integrate one linear hat function per knot using both clipped
segments. The total and individual port counts have nonnegative
coefficients, so take the low or high weights together. Each scalar
normalized moment is a ratio of weighted sums. Its maximum uses
upper weights above the optimal mean and lower weights below it.
Sort descending and check each prefix, and reverse for the minimum.
Apply motion bounds per hat before this optimization. Independent
bounds on real and imaginary parts form coherence_box. Its corners
need not be simultaneously attainable. Floating point padding is
not directed rounding.

在上例取 bounds=[[0,0.05],[0.95,1],[0,0.05]]。总电子数
[475000,525000]，相干量虚部 [0.9/π,1/π]。用非对称裁剪
例的八个角点独立核对各端口计数、归一读数和相干量区间。
