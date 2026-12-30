# Omitted orders in a graded sphere / 渐变球多极尾项

Add force_tail=true to a [radialsphere](radialsphere.md) request.
Use the same vacuum, exp(−iωt), common lab polarization and origin.
For the +0.001 index ramp run

```python
from os_photonics import solve
q = dict(task="radialsphere", source="synthetic", wavelength_nm=532,
         layers=[dict(outer_nm=71.04,n=[1.49946875,.01]),
                 dict(outer_nm=142.08,n=[1.49946875,.01],outer_n=[1.50046875,.01])],
         counter=dict(amplitude=[0,1]), force_irradiance_W_m2=1000,
         steps=256, max_order=8, force_tail=True)
print(solve(q)["result"]["standing"]["truncation"])
```

A bounded result assumes **exact retained orders in real arithmetic**.
It excludes radial steps, starting-series error, floating point,
input tolerances and departures from spherical symmetry. Inspect
status before using any bound. An unresolved result gives a reason
for failure of this sufficient test. Even a bounded result may leave
sign unresolved if the force interval includes zero.

## Interior energy / 内场能量

Write l=L+1 for the first omitted order, j≥l, x=kR and p=ε or 1 for
electric or magnetic polarization respectively. At R set u=y(R) and
v=R y′(R)/p(R), using the inside limit. Multiply the radial equation
by the conjugate of the regular solution. Integration by parts gives

    conj(u) v / R = ∫ [ |y′|²/p + (j(j+1)/r² − ε k²)|y|²/p ] dr.

The origin contributes zero. Interface terms cancel because y and
y′/p are continuous. For a shell ending at b let M be the larger
squared index magnitude at its endpoints and e the squared minimum
real index minus the squared maximum imaginary index. The linear
ramp implies Re ε ≤ M and, for e>0, Re(1/ε) ≥ e/M². Require on every
shell

    l(l+1) e > (kb)² M²,    l(l+1) > (kb)² M.

Then Re(conj(u)v)≥0 and |v+j u| ≥ (|v|+j|u|)/√2. This works even
when u is small. No division by the radial field is needed.

## Exterior series / 外部级数

Use the vacuum Riccati functions ψ=x j_j(x), χ=−x y_j(x). Normalize
both residuals v f−u x f′ by (|v|+j|u|)(2j−1)!! x^(−j).
For the irregular series let h=x²/(2l)<1, D=1/(1−h).
As in [the homogeneous tail](mie.md), successive term magnitudes
relative to the leading power have ratios at most h. Differentiating
a term of relative order 2a costs at most 1+2a/l in the derivative
normalized to its leading coefficient. Thus the normalized irregular
residual has magnitude at least

    B = 1/√2 − (D + 2hD²/l − 1).

For the regular series use t=x²/[2(2l+3)], giving exponential
majorants exp(t) and exp(t)(1+2t/(l+1)). At the first omitted order
the normalized regular residual is bounded by

    A = x^(2l+1) (1+1/l) exp(t)(1+2t/(l+1)) / [(2l−1)!! (2l+1)!!].

Require B>A. Each scattering coefficient is bounded by C g^(j−l)
with C=A/(B−A) and g=x²/[(2l+1)(2l+3)] from consecutive leading
powers. Read coefficient and decay. The (2j+1)-weighted series ratio
is bounded by q=x²/(2l+1)².

Let d=1+|counter amplitude|. The angular factors π_j and τ_j have
magnitudes ≤j(j+1) by the polynomial and trigonometric derivative
bounds for P_j and P_j(cos θ) respectively. Hence amplitude bounds
either omitted standing S1 or S2 by 2d(2l+1)C/(1−q) at every angle.
For extinction, scattered area, recoil and axial force use the
[homogeneous summation](mie.md) with this C and g. The sum of the
absolute extinction and scattering errors bounds absorption_nm2.
For common circular illumination spin_torque_Nm multiplies that
area by forward irradiance times 1e−18/ω, where ω=ck in SI units.

## Fixed checks / 固定检查

Run `node tests/radial_tail.cjs`. The
[synthetic comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223164485)
checks both gradient signs and a discontinuous profile against L=16
at the same 256 steps. It allows rounding for differences of output
sums. The larger error bounds of the two gradient signs are rounded
up below.

| L | Force bound (N) | Circular torque bound (N m) | Force sign for −.001 / +.001 |
|---|---:|---:|---|
| 4 | 7.945e−21 | 4.959e−28 | unresolved / unresolved |
| 6 | 7.128e−25 | 4.612e−32 | positive / negative |
| 8 | 6.190e−29 | 4.108e−36 | positive / negative |

径向方程分部积分后，若各层同时满足上述两个不等式，遗漏阶的边界
量满足实部非负条件。再对真空正则和不规则级数分别估计，可得到复
振幅、消光、散射、反冲、吸收、合力与圆偏振力矩的绝对截断误差界。
先检查 status，再看 sign。有限尾界仍可能跨零。六阶时合力尾界低于
3e−22 N，力矩尾界仍高于 1e−32 N m，八阶两者均低于预算。前提为
保留项精确且按实算术计算，不包括径向步进、起始级数、舍入、材料
误差和非球形几何。这里的符号判别不能替代完整误差分析。

## Enclosing the retained orders / 保留阶区间传播

For a separate computation that includes radial integration and
rounding, install the optional `python-flint` dependency (tested with
0.9.0). Use integer inputs and **decimal strings**, including both
components of complex pairs. Use one thread because the precision
context is global.

```python
from os_photonics.radial_enclosure import enclose

out = enclose(radius_nm="142.08", wavelength_nm=532, irradiance_W_m2=1000,
              core=("1.49946875",".01"), edge=("1.50046875",".01"),
              counter=(0,1))
print(out["force_N"], out["force_N"].rad(), out["spin_torque_Nm"])
```

The isotropic nonmagnetic sphere has a constant core to R/2, then a
continuous linear index ramp to R in vacuum. The common lab circular
state is (x+i y)/√2 for both waves with exp(−iωt). Forward irradiance
normalizes the complex reverse amplitude at the sphere centre. The
axial force also applies to a common linear polarization. The output
includes driven electric and magnetic coefficient balls in increasing
order and the angular amplitude tail bound. Use the Arb comparisons
against zero for signs. Printed decimals may include extra rounding
width. A wide interval gives no conclusive sign. Failed sufficient
conditions or nonfinite arithmetic raise ArithmeticError.

### Taylor steps

Let t=r/R and v=y′/[(l+1)p] where the derivative uses t. Start exactly
at t=1/2 from the regular core Riccati solution evaluated with ball
arithmetic. On a shell step put t=t₀+h z. Expand in z about zero.

    dy/dz = h(l+1)p v
    t² p dv/dz = h [l−x² t² ε/(l+1)] y

The polynomial factors give coefficient recurrences by convolution.
On |z|≤4 use |t|≥t₀−4h and lower and upper bounds |n₀|∓4h |dn/dt|
for the index magnitude. Require strictly positive lower bounds.
The state matrix is analytic there. For ε_max an upper bound on |ε|
and p_min, p_max bounds on |p|, take the infinity norm majorant

    M = h max((l+1)p_max, [l/(t₀−4h)² + x² ε_max/(l+1)] / p_min).

Integration along radial segments in the z disk bounds each solution
component by ||state(0)||∞ exp(4M). Cauchy's coefficient estimate then
bounds the discarded terms at z=1 after degree D by

    ||state(0)||∞ exp(4M) / (3 × 4^D).

Widen both real and imaginary parts at each step. The complex disk
continues the shell polynomial analytically even beyond the physical
shell. Match at R, sum the retained force and absorption and add
the above multipole errors in ball arithmetic. The recoil bound uses
the upper endpoint of the nonnegative scattering area. The retained
coefficient calculation here is independent of the JS stepper.

### Checks

Run `python -I tests/radial_enclosure.py` for the uniform sphere
against cylindrical Bessel functions, vacuum and lossless symmetry
limits and unsupported inputs. Run `python -I benchmarks/radial_enclosure.py`
for the [fixed study](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223232922).
At (order, steps, degree, bits) = (8,16,56,192) the two gradient
cases give force radii below 6.190e−29 N and torque radii below
4.109e−36 N m. The (10,20,64,224) enclosures overlap each of these.
Rounded outward for display, the finer force intervals in N are

    d=−.001    [ 2.3749457835,  2.3749457837] × 10⁻²²
    d=+.001    [−1.6444083836, −1.6444083834] × 10⁻²².

These enclose the specified mathematical model only. No radius,
material, shape, calibration or discretized voxel uncertainty is
included.

可选 python-flint 路径适用于内半径一半为恒定核、外壳折射率从核值
线性连续变化到边缘值的真空球。指定十进制字符串或整数，避免先转
二进制浮点数。按单线程运行。从核边界正则精确解起步，逐段用复圆盘
上的解析延拓、矩阵范数与柯西估计包住泰勒余项。球算术包含舍入，
最后加入多极尾界。上述两种精度的区间相交，两梯度的力方向确定。
此结论只限给定连续模型，不包括材料、半径、实物外形或体素误差。

### Slit and gain / 狭缝与增益

Use the unmodified enclose result for an independent angular replay

```python
from os_photonics.radial_enclosure import slit
rows = slit(out, angles_deg=[90,45,135], half_deg=".5", offset_deg=0, gain=(1,0))
```

Each row is a pair of complex balls S1,S2. Offset is added to each
polar angle in degrees, gain multiplies both channels. The mean uses
uniform electric weight in angle. For the retained terms, form π_l
and τ_l directly in a cosine basis via
2 cos θ cos(mθ)=cos((m+1)θ)+cos((m−1)θ). Integrate each term by
multiplying by sin(mh)/(mh) with h the half width in radians and
the zero-argument factor defined as one. A uniform average cannot
increase the maximum magnitude of the omitted series. Widen both
components by amplitude_tail before multiplying by the gain.

Run `python -I tests/slit_enclosure.py` for the first two analytic
orders. Run `python -I benchmarks/slit_enclosure.py` for the
[fixed witnesses](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223315780).
The original boundary gain fails at 45° in S1 with error
0.0001000000044 ± 2.79e−14, strictly above 0.0001. The averaged gain
at the same −0.0025° offset passes 6/6. Reading radial_prediction.json
as exact decimals gives 10/10 at 532 nm and 2/10 at 488 nm.
Both force differences pass 3e−22 N. No threshold was adjusted.

Run `python -I benchmarks/force_witness_balls.py` for the
[installed force witness](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223341236).
The script reads the decimal output of
`python -I -m os_photonics --python-example slit_force` and checks
the two concrete profiles at order 10, 20 steps, degree 64 and
224 bits. The 22 calibration groups are free across groups, with
one offset and one gain for both channels within each group. No
additional drift or observation shifts are applied. Both models fit
all 44 synthetic readings. Including the original margins, maximum
amplitude residuals are below 1.000001e−7 and 5.988832e−5.
For the +i reverse beam the graded force is
−1.6444083835e−22 ± 7.38e−33 N, the uniform force
+9.99028353e−24 ± 5.06e−33 N. The latter's force residual including
margin is below 1.744313e−22 N. This demonstrates ambiguity even
after enclosing numerical errors for these fixed models. A common
calibration across all groups would be a different experiment.

直接在余弦基中递推并按极角积分复振幅，不依赖狭缝插值或数值寻优。
原边界复增益的 45° S1 严格超限，平均增益仍通过 6/6。冻结数据的
488 nm 振幅仅 2/10 通过。安装示例的 22 组各自允许不同增益和指向，
组内两通道共用。两个具体球的 44 个合成读数均通过，+i 轴向力严格
异号，且与合成力观测都相容。结论不外推到共用标定或实测。

### Continuous radius intervals / 连续半径区间

Set radius_error_nm in enclose to a nonnegative decimal string
or integer to cover all radii within that distance of radius_nm.
The core boundary stays at half radius. All other input parameters
are fixed. Interval dependencies can give a wide result, especially
near a force cancellation. Split the radius range into covering
subintervals and use their union. A zero-crossing interval alone
cannot establish a sign change.

With positive width the regular core and exterior solutions start
from the power series

    ψ_l(z) = z^(l+1)/(2l+1)!! × Σ T_m,
    T₀ = 1,   T_m/T_(m−1) = −z² / [2m(2l+2m+1)].

Sum through m=40. Use a uniform magnitude ratio bound for m≥41,
requiring it below one, and add the resulting geometric tail. This
avoids the loss of high orders from subtracting nearly equal
intervals in upward recurrence. Irregular waves still use recurrence.

Run `python -I benchmarks/force_witness_balls.py --radius` with
the installed synthetic witness. The
[fixed study](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223405827)
allows independent ±0.0001 nm around each radius, in 32 equal
closed subintervals per model.
The graded force stays in [−1.699, −1.590] ×10⁻²² N and the uniform
force in [4.582, 15.399] ×10⁻²⁴ N. Maximum amplitude residuals including
margins are below 1.161e−5 and 7.043e−5. Both force residuals including
margins stay below 1.799e−22 N. All gains and offsets remain fixed.

指定 radius_error_nm 后覆盖连续半径区间，核半径保持外半径的一半。
高阶正则波用幂级数和几何尾界计算。安装见证的两球半径各自独立变化
±0.0001 nm，分别用 32 段覆盖。原增益、指向和折射率固定，合成力
与全部振幅仍相容，且两球轴向力异号。该范围未代表实际半径公差。

## Uniform-family conditional force / 均匀球族条件力界

This [independent replay](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223405827)
uses the installed slit_direction example at 90° with common pointing,
one gain per group and ±i reverse amplitudes. No force measurement is
used. The weights were selected retrospectively. Input decimals are
held fixed. With python-flint 0.9.0 run

```python
import json, subprocess, sys
from decimal import Decimal
from os_photonics.conditional_force import upper
raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics",
                               "--python-example", "slit_direction"])
case = json.loads(raw, parse_float=Decimal)
print(upper(**case, multiplier_N="7.851853078648877e-19"))
```

Alternatively pipe the example JSON with a top-level multiplier_N into
`python -m os_photonics.conditional_force`. Use a single thread and a
FLINT series cap of at least three. The method requires positive slit
half width and a positive common offset limit, free gain groups,
passive index disk, and analytic ratio conditions below. Unresolved
arithmetic or unsupported inputs raise exceptions. Independent
differential angle and relative gain budgets and observation_error
must be supplied, even if zero.

### Independent multipoles

Use ψ_l = z j_l(z) and the ratios R_l = ψ_l/ψ_(l−1). Compute

    R_l = z / (2l+1 − z R_(l+1)).

Here z is either the exterior size or the product with the index.
Every Taylor calculation uses a real line parameter t through the
chosen domain point. Require the sum of absolute coefficients of z(t)
to be below 4, so |z|<4 even on the complex unit disk. For l=31,32
the normalized regular series differs from one by at most
exp(8/65)−1. Thus

    |R_32| ≤ (4/65) exp(8/65) / (2−exp(8/65)) < 1/8.

Cauchy's estimate bounds all three initial Taylor coefficients by 1/8.
Use complex boxes covering this disk to start the descent. Reconstruct
regular exterior waves by multiplying the ratios from sin(x), use
upward recurrence for χ and match the interior logarithmic derivative.
Use ball series through degree two for all retained-order operations.
Conjugation acts coefficientwise along the real path. The omitted
orders use the energy and exterior bounds above over the whole family.

### Bounding the projected objective

Normalize weights so Σ|w|=1. Let y_i be nominal data, S_i the retained
slit amplitudes with common pointing and unit gain. For a nonnegative
multiplier λ enclose the single real objective

    J = F_retained + λ Re Σ w_i (S_i − y_i).

A compatible force is at most J plus the force tail and λ times the
receiver allowances. Keep the radius, two index coordinates and
common pointing as four real variables scaled by their budgets.
For J at the centre and gradient g, bound the linear change by
|g₁| + hypot(g₂,g₃) + |g₄|, using the complex disk. For the second
derivatives enlarge that disk to a square. The interval Taylor
coefficient Q(v) bounds vᵀ Hess(J) v / 2 everywhere in the box.
Use the sum of absolute bounds for Q(e_i) and, for each i<j,
Q(e_i+e_j)−Q(e_i)−Q(e_j). This bounds the Taylor remainder on every
segment from the centre. Differentiating the combined objective
retains cancellations between force and projected observations.

Charge the group gain radius against each grouped weighted amplitude
at the centre plus its maximum first-order change from derivative
intervals covering the domain. For differential pointing use each
weighted field's derivative over the enlarged angular interval.
For differential gain use the full field magnitude including angle
drift and tail. Multiply these latter allowances and the field tail
by the maximum group gain modulus. Add the original residual limit,
observation allowance and numerical margin. All error charges enter
with a positive sign.

Run `python -I tests/conditional_force.py` for independent cylindrical
Bessel values and finite-difference checks of both Taylor orders.
Run `python -I benchmarks/conditional_force.py` for the fixed study.
The zero multiplier gives an upper bound of 3.265e−22 N. With the
specified multiplier the upper bound is below **−1.6596e−23 N**.
This is conditional on compatibility within this uniform sphere family.
It establishes neither existence nor a bound for other index profiles.
The [free-pointing witness](#slit-and-gain--狭缝与增益) uses different
calibration constraints.

90° 的四个合成读数采用原先事后选出的权重和同一指向约束，组间
增益可独立变化。用正则球函数比值向下递推和二阶球级数，直接约束
轴力与加权振幅残差之和。在中心点保留折射率圆盘约束，二阶余项用
外接方盒。计入指向差、增益差、观测误差、原裕量和遗漏阶之后，给定
非负乘子使条件力上界严格为负。未证明存在相容候选，不能推广至任意
渐变球或独立指向标定。

### Feasibility and phase bias / 存在性与相位偏差

Run `python -I benchmarks/phase_enclosure.py` with python-flint for
the [frozen follow-up](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223577082).
The four 90° readings admit the earlier nominal candidate from
benchmarks/slit_phase.py at zero phase bias. Its radius is
142.08445018053038 nm, its index is 1.5001382265279166 + 0.010026499672646544i,
and both gain groups share one offset. The maximum residual including
the margin is below 3.27044e−7. The +i force is
−1.0239817829e−22 ± 3.85e−33 N. Thus the conditional bound applies
to a nonempty synthetic family.

Optional common_phase_deg in conditional_force.upper is a nonnegative
angle up to 90°. Apply the same reverse-beam factor exp(iδ) to every
counter, including the force trial, with |δ| within the given limit.
At positive width add a fifth scaled real variable to the objective.
Include the absolute linear coefficient and all new diagonal and
mixed Taylor terms, including the phase derivative of grouped gains'
response. Unit modulus leaves the omission bounds unchanged.
At widths 0°, 0.001°, 0.01°, 0.1° the respective force upper bounds
rounded up are −1.6596, −1.5922, −1.2647, +2.0542 ×10⁻²³ N.
The final result leaves direction unresolved. There is no claim of
a positive-force witness at that width.

冻结的均匀球候选在零反向相位误差时通过原四路振幅约束，证明条件
界的相容集合非空。将反向波共用相位偏移加入受限变量，按同一组权重
和乘子计算。允许 ±0.01° 时上界仍负，±0.1° 时此界无法判向。正的
上界不等于存在正力见证。

### Shared amplitude imbalance / 共用振幅失配

Use common_amplitude_error=A with 0≤A<1 to multiply every reverse
amplitude, including the force drive, by a shared (1+a) with |a|≤A.
This parameter is a **field** tolerance. Include its signed derivative
and Taylor products in the same objective as the phase bias. For the
omitted multipoles use the largest reverse magnitude 1+A. In
`tests/conditional_force.py` the force coefficients are checked
against the forward-only force F₀ and quadrature force Fq. The first
coefficient in a is Fq−2F₀ and the second is −F₀ at zero phase error.

Run `python -I benchmarks/imbalance_enclosure.py` for the
[fixed replay](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223629661).
With A=1e−5 the conditional upper bounds are below −1.4182e−23 N
at zero phase error and −1.0231e−23 N at ±0.01°. For A=1e−4 and
1e−3 both phase budgets leave this projection unresolved.

With a fixed a=−1e−4 the previous positive proposal's maximum
amplitude residual is 0.0001064531353 ± 4.89e−14. It still fails.
At a=−1e−3 the second proposal has maximum residual
6.33825891e−5 ± 4.16e−14 before the 1e−7 margin. Its force is
4.787544060e−23 ± 7.48e−33 N. Together with the negative candidate
at a=0 this proves ambiguity over the latter allowance. This does
not determine the minimum imbalance for a sign change.

共用反向电场幅度误差同时进入力与读数，遗漏阶按允许的最大幅度估计。
1e−5 时两种相位预算都能判负。原先 −1e−4 的正力候选仍超限，而
−1e−3 的候选满足四路振幅约束且力严格为正。结合零偏移时的负力
候选，后一范围内确有异号解。没有得出最小失配值。

### Weight design / 权重设计

Use `os_photonics.force_projection.propose` with the same study,
counter, irradiance and common amplitude and phase limits. It requires
NumPy, SciPy and python-flint. This is a **post hoc** design tool.
It returns complex weights in input order and a nonnegative multiplier
for conditional_force.upper. Recompute the full bound before making
a sign decision.

Use the unnormalized product of the multiplier and the complex weights
as optimization variables. Scale force by 1e−22 N and amplitude by
1e−4 for conditioning. The linearized support costs are absolute values
for real intervals and moduli for complex disks. Each modulus is
approximated by the largest real projection on a regular polygon
(default 64 directions). Bound each projection by an auxiliary linear
program variable. Minimize the sum of the resulting costs plus the
signed centre. This approximation misses curvature, omitted modes and
higher order gain products. It proposes weights only. Normalize them
by the sum of their magnitudes and recover the multiplier from this
sum. Different optimizers may choose different weights.

Run `python -I benchmarks/directional_design.py --propose` for the
[registered design](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223683874)
at amplitude width 1e−4 and phase width 0.01°. Without --propose the
script replays [fixed weights](https://github.com/JunLin615/os-photonics/commit/90f708a)
with full numerical enclosures. At amplitude width 5e−5 the conditional
upper force is below −6.126e−24 N for zero phase bias and below
−5.710e−24 N for ±0.01°. At the design width the upper limits are
+4.192e−24 and +4.608e−24 N (rounded up). Direction stays unresolved
there and at 2e−4 and 1e−3. The earlier four weights are unchanged.

事后用线性规划选择新权重与乘子，圆盘用 64 个方向近似。该近似只生成
候选，必须再用完整区间传播核验。冻结权重在振幅相对容差 5e−5 时
两组相位预算下均判负，设计点 1e−4 与更宽容差仍未决。未替换原记录。

The ball proofs above use a uniform slit. Conditional force and
weight design reject nonzero slit_slope or slope_error and unknown
study or reading fields. A shared_slope flag has no effect at zero
slope and zero slope uncertainty. Recheck the physical receiver
model before applying a sign result.

上述球算术证明限于均匀狭缝。非零斜率或其不确定度不能沿用原证明，
条件力与权重设计入口均拒绝此类输入。斜率和误差均为零时，共享标记
不影响结论。

### Testing concrete calibration disks / 具体校准误差盘

Use os_photonics.receiver_witness.replay with the shared-pointing
study loaded using json.loads(..., parse_float=str), nominal counter
and irradiance, plus a specific uniform radius, index n, group gains,
offset_deg, differential_offsets_deg in reading order, amplitude_change
and common_amplitude_error. Use decimal strings or integers for all
numeric inputs. The model assumes a uniform slit, quadrature ±i with a
real common imbalance and zero phase bias.
Both slit_phase_rad and phase_error_rad must be absent or zero here.
候选回放只支持平相位狭缝，狭缝相位斜坡及其误差必须省略或为零。

Let P_i be the prediction including the group gain and both angular
offsets. The independent relative gain disk of radius d_i becomes
a disk of radius d_i |P_i|. Together with an independent observation
disk of radius o_i, these changes can absorb up to d_i |P_i|+o_i
of residual in any direction. Thus slack for this specific candidate
is error−margin+o_i+d_i |P_i|−|P_i−y_i|. All lower endpoints must
be nonnegative for compatibility. A negative upper endpoint excludes
this candidate. If neither condition holds the result is unresolved.
Exclusion does not extend to other choices of the offsets or gains.

Run `python -I benchmarks/receiver_proposal.py` with SciPy to generate
local proposals and `python -I benchmarks/receiver_witness.py` with
python-flint to check the stored decimals. The
[post hoc search](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223736107)
fixes a=−0.0001. The optimizer uses an extra 1e−9 amplitude reserve.
The original budgets are used in the replay. Without observation
or differential errors the compatible proposed force is
−3.75826201e−24 ± 3.55e−33 N. With the allowed errors the compatible
proposal gives −1.48473340e−24 ± 5.15e−33 N. Neither is a positive
witness. A local optimum cannot rule one out.

固定反向电场振幅偏移 −0.0001，单独逐路指向误差显式给出。独立相对
增益盘和观测误差盘的半径相加可严格消去这两项。两种误差预算下的
局部候选均满足振幅限制，但力均负，未找到正力见证。该判别只对
指定候选有效，搜索未找到不能证明不存在。

### Inverse gains and the common pointing constraint

For the installed uniform-slit `slit_direction` example run
`python -I benchmarks/inverse_force.py`. The optional `--propose` step generates
256-direction LP weights. The interval replay uses the saved weights directly.
This post-hoc synthetic comparison keeps all four observations, the gain disks,
the original pointing allowance and the strict −10⁻²⁸ N goal.

`inverse_force.bound` orders S1,S2 at +i and then S1,S2 at −i. Divide
the measurement equation by each group gain g, with |g−1| ≤ G < 1.
For weights normalized by their absolute sum, the receiver charge due
to the three additive tolerances and common gain becomes
`(error + margin + observation_error + G Σ_groups |Σ_group w y|)/(1−G)`
for observations y. Independent gain, differential pointing and omitted
amplitude still cost their full bounds. The contrast
`(y₂,−y₁,−y₄,y₃)` cancels the observed sum within each pair. Integrate
its derivative from the center to any compatible parameter vector.
The complex interval for the pointing derivative encloses that **average**.
Divide the receiver charge, center magnitude and other derivative bounds
summed together by the interval's distance from zero. This gives a
necessary limit on normalized common pointing. Keep the original allowance
if the interval contains zero. Round any tighter limit outwards in 10⁻⁹° steps.

Enclose mixed quadratic terms by polarizing the ± directional coefficients.
On the index disk, charge the larger diagonal magnitude, half the mixed
magnitude and a Euclidean norm for each coupling to an external coordinate.
At common reverse amplitude error 10⁻⁴, the limits for phase 0 and ±0.01°
are 0.009796156° and 0.012703361°. The force upper bounds are approximately
−3.059 × 10⁻²⁵ N and +3.431 × 10⁻²⁵ N. Only the first establishes conditional
negative force. Both prior direct projections with these weights remain
unresolved. The compatible negative candidate in `tests/inverse_force.py`
checks nonemptiness. Nonuniform slits remain outside this proof.

### 逆增益与共用指向约束

安装后运行 `python -I benchmarks/inverse_force.py`。可用 `--propose` 重新生成
256 方向线性规划权重。区间复算直接读取已保存的权重。这项事后合成比较保留原四条
读数、增益圆盘、指向范围以及低于 −10⁻²⁸ N 的判据。

将各组读数方程除以组增益，按上式计入加性误差和增益偏差，另计差分增益、差分
指向及截断尾项。按 +i、−i 两组各自 S1、S2 排列，用上述四项权重消去各组的
观测和。从中心到相容参数沿直线积分，共用指向的复导数区间包含路径平均值。
将接收误差、中心模和其余导数上界之和除以该区间到零的距离，即得归一化指向的
必要上界。若区间含零则保留原范围，收紧时以 10⁻⁹° 为单位向外取整。
用正负方向二阶系数之差包络混合项，折射率两分量共用圆盘预算。

反向光共用振幅误差 10⁻⁴ 时，相位固定与允许 ±0.01° 两种情形的指向上限分别为
0.009796156° 和 0.012703361°，力上界约为 −3.059 × 10⁻²⁵ N 和 +3.431 × 10⁻²⁵ N。
仅前者能确定相容模型内的负方向。原直接投影两项仍未决。测试用已相容负力候选
核对非空性。本证明只适用于均匀狭缝。

### Restricting the index disk for near-zero force

Pass `patch_level_N="-2e-28"` to `inverse_force.bound` as in the updated
benchmark. Denote the full upper bound by H and the chosen level by T.
Write u for the two normalized index coordinates and g for their linear
gradient in the projected objective. All other terms have already been
bounded independently. For any compatible force F ≥ T,

    ||g|| (1 − u·d) ≤ H − T,    d = g / ||g||,
    ||u − d||² ≤ 2 (1 − u·d).

If the resulting radius is below one and positive, expand about d on this
smaller disk. The translated linear support for the new gradient h in
original coordinates is still bounded by ||h|| − h·d. Keep the full-disk
receiver and tail charges. A local upper bound B gives a global bound
min(H, max(T, B)). If no restriction applies the original H remains valid.

For the same ±0.01° case the original H ≈ +3.431 × 10⁻²⁵ N is unresolved.
The necessary patch radius is about 0.1105744. The quadratic allowance
falls from 1.010 × 10⁻²⁴ N to 3.110 × 10⁻²⁵ N. The local B ≈ −1.798 × 10⁻²⁵ N
only applies inside that patch. The full compatible family satisfies the
original strict −10⁻²⁸ N test with global upper bound T (outward rounded).
This is a post-hoc synthetic bound under the same assumptions.

### 接近零力时的折射率圆盘约束

按更新的复算脚本给 `inverse_force.bound` 传入 `patch_level_N="-2e-28"`。
以 H 表示原上界、T 表示所选分界，u 为归一化折射率，g 为投影目标对 u 的
一阶梯度。其余项已分别计入上界，故任何 F ≥ T 的相容点都满足上面两式。
所得半径介于零和一之间时，以单位梯度方向 d 为新中心重新展开。一次项沿用
原圆盘平移后的支撑上界，接收误差和尾项仍按全域计入。局部上界 B 与区外
的 T 合并后取 min(H, max(T, B))。

同一 ±0.01° 合成算例中，原上界约 +3.431 × 10⁻²⁵ N，仍不能定号。必要子区
半径约 0.1105744，二次项预算由 1.010 × 10⁻²⁴ N 降到 3.110 × 10⁻²⁵ N。
局部上界约 −1.798 × 10⁻²⁵ N 仅适用于子区内，全体相容点采用向外舍入的 T，
通过原先严格低于 −10⁻²⁸ N 的判据。此为同一模型下的事后合成复核。

### Shared real slope across a flat-phase slit

Run `python -I benchmarks/linear_force.py` with the installed package.
`inverse_force.bound_linear` uses the same parameters as `bound` and permits
a shared nonnegative electric field weight 1 + βx on −1 ≤ x ≤ 1 with
β = `slit_slope` ± `slope_error`. For slit half width a and angular harmonic m,
the cosine average about θ is

    cos(mθ) sinc(ma) + β sin(mθ) sinc′(ma),    sinc(h) = sin(h)/h.

Angles here are radians. For δβ relative to the slope center, express
physical pointing t as p − δβ a/3. Widen the initial p range accordingly,
then apply the paired determinant test to p. The exact cosine average
keeps the slope dependence after this change of variables. The reported
`effective_limit_deg` bounds p. Independent slopes and slit phase ramps
are outside this model. The common counter-beam phase error remains separate.

Using the same data and weights at β = 0 ± 0.01, reverse amplitude uncertainty
10⁻⁴ and counter phase uncertainty 0.01°, the effective limit is 0.012719318°.
The full projection +4.675 × 10⁻²⁵ N is unresolved. Restricting the index disk
as above gives local −1.321 × 10⁻²⁵ N and global −2 × 10⁻²⁸ N (outward rounded).
The compatible witness at zero slope remains in this family. Independent
24-node integration at both slope endpoints differs by less than 6 × 10⁻¹⁶
at the nominal homogeneous sphere. This comparison is synthetic.

### 平相位狭缝内的共用实斜率

运行 `python -I benchmarks/linear_force.py`。入口 `inverse_force.bound_linear`
按上式对非负电场权重 1 + βx 取平均，斜率为 `slit_slope` ± `slope_error`。
以 a 表示半宽，δβ 表示斜率相对中心值的偏差。将实际指向 t 写成
p − δβ a/3，先扩大 p 的初始范围再用成对读数约束。余弦平均仍保留完整斜率
依赖。`effective_limit_deg` 约束的是 p。本入口拒绝分通道独立斜率和狭缝相位
斜坡，另计反向光的共用相位误差。

沿用原合成数据与权重，β = 0 ± 0.01、反向光振幅误差 10⁻⁴、相位误差 0.01° 时，
有效指向上限为 0.012719318°。全圆盘投影约 +4.675 × 10⁻²⁵ N，仍未决。限制折射率
子区后局部上界约 −1.321 × 10⁻²⁵ N，全局上界为向外舍入的 −2 × 10⁻²⁸ N。
零斜率相容候选仍在该族内。标称均匀球的两端斜率与独立 24 点积分均相差不到
6 × 10⁻¹⁶。

## Force under radius and spectral uncertainty / 半径和波长不确定性

Use `os_photonics.radial_band.force_band` with python-flint, the
same decimal conventions as enclose, and one thread. Pass positive
radius_nm and wavelength_nm and nonnegative half widths radius_half_nm,
wavelength_half_nm, all in nm. Hold the indices, relative counter
amplitude at the center, forward irradiance and ramp shape fixed.
This assumes nondispersive material, including loss.

With center wavelength λ₀ compute the equivalent radius Rλ₀/λ.
The displacement from the nominal radius R₀ is bounded by
(λ₀ ΔR + R₀ Δλ)/(λ₀−Δλ) = h. At fixed size parameter the force
scales as λ². After bounding the whole equivalent interval multiply
by the range of (λ/λ₀)². The returned force_N includes that factor.
The three diagnostics ending in _N use the nominal wavelength.

Choose a complex radius disk of radius d=disk_nm with h<d<R₀. Enclose
the finite multipoles over its containing square. Interval divisions
must resolve all matching denominators. To continue a conjugate
factor f* off the real axis use conj(f(conj(r))). The disk is symmetric
so the same modulus bound applies. Bound the modulus of the continued
real part by the same triangle bound, summing extinction, adjacent
orders and electric/magnetic cross terms in absolute value. For disk
bound M and N=count Chebyshev roots the contour remainder is at most

    M d/(d−h) (h/(d−h))^N / 2^(N−1).

This uses the nodal product bound h^N / 2^(N−1) on the real interval
and the lower bound (d−h)^N on the circle. Sum the absolute nonconstant
Chebyshev coefficients for the variation. Add the earlier omitted-order
bound over the real interval only, using a disk majorant for retained
scattering. A wide result can remain inconclusive.

Run `python -I tests/radial_band.py` and
`python -I benchmarks/isopower_band.py` on the
[fixed cases](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231183582).
The two [equal-power pairs](coatedsphere.md#equal-heating-and-opposite-force--等吸热与反向力)
retain opposite force signs throughout 532±0.0007 nm at R=142.08 nm.
At ±0.001 nm the continuous enclosure includes zero and separate
point checks show the same sign for the two models at each endpoint.
These point controls disprove a guarantee over all spectra. Integrate
with nonnegative normalized incoherent weights only. This check covers
force, with no broadband power or angular agreement claim.

把半径与波长变化折算到标称波长下的等效半径，复圆盘只用于有限阶
插值余项，实区间另计高阶尾项。两对合成模型在半宽 0.0007 nm 内
保持反号，半宽 0.001 nm 两端各自同号。结论要求固定折射率、
相对相位和功率归一，不能直接用于色散材料或相干拍频。

留出波长半宽 0.0005 nm 与半径半宽 0.00005 nm 独立变化时，
6、8 节点均确认两对全域反号。

### Known power centroid / 已知功率谱重心

At fixed radius and positive wavelength half width, set centroid_half_nm
to a nonnegative bound on |E[λ]−λ₀| for a normalized incoherent
**power** distribution supported inside the band. Read centroid_N.
centered_N is the special case of zero mean offset. force_N still
ignores the centroid. Do not apply this to wavelength-dependent
indices or relative phases.

Write u=λ/λ₀−1 and let c₀,c₁ be the first two Chebyshev coefficients
of the pressure area at the equivalent radius. Their contribution
after wavelength scaling is exactly

    c₀ + (2c₀ − c₁R₀/h)u + (c₀ − c₁R₀/h)u².

Use the supplied first moment bound and 0 ≤ E[u²] ≤ (Δλ/λ₀)².
Enclose all higher terms, interpolation error and tails using the
largest wavelength scale. Only the spectral average is constrained.

Run `python -I benchmarks/isopower_centroid.py`. For the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231241152)
the two pairs at 532 nm both retain opposite **average** signs with
centroid uncertainty ±0.0002 nm at support half widths 0.001, 0.01,
0.05 nm. The support-only result resolves none. Both 8 and 12 nodes
agree. Check balanced endpoint lines and the center line separately.

固定半径，用功率谱的一阶矩限制恢复平均力反号。三档带宽的两对合成
模型均通过，逐波长反号仍无保证。重心需独立标定，光子计数不能直接
充当功率权重。

### Phase variation across the spectrum / 频谱内相位变化

For the same passive spherical object, mirror the beam axis to
exchange two incident amplitudes U,V. The axial force changes sign.
Their common lab polarization stays fixed. The time-averaged stress
is a real Hermitian quadratic in U,V. Antisymmetry leaves only
|U|²−|V|² and Im(U*V), with real coefficients. Thus for U=1 and
V=i exp(iδ), F(δ)=cos(δ) F(0). Here F(0) denotes **zero phase error**
with both beams on.

Pass the force_N and centroid_N balls from a counter=(0,1) study
as support_N and average_N to radial_band.phase_bounds, with a
nonnegative error_rad. A common unknown phase multiplies the average
by one cosine interval. For wavelength-dependent errors, enclose
the cosine by m±r. The average is in m average_N ± r max|support_N|.
This keeps the first moment cancellation only in the central term.
It does not require independent phases at different wavelengths.

Run `python -I tests/phase_band.py` and `python benchmarks/phase_band.py`
for the [fixed experiment](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231375122).
The benchmark checks the phase law separately at 532 nm by finite
surface integration and angular quadrature for the same 256 layers.

All 36 monochromatic phase checks pass within 1e−28 N.
At centroid uncertainty 0.0002 nm a common phase preserves opposite
mean force signs in 24/24 trials. With arbitrary spectral variation
only 18/24 are certified. For each remaining case, shifting just one
of two equally weighted endpoint lines gives a same-sign witness.
These occur at half width 0.01 nm and error 0.6 rad, and half width
0.05 nm and errors 0.3 or 0.6 rad, for both pairs.

等振幅下公共相位误差只给平均力乘余弦因子。若各波长误差不同，
任意谱形的平均力反号保证从 24 项降到 18 项。余下六项都有端点
等功率双线的反例。只有相位变化，仍未考虑色散和振幅误差。
