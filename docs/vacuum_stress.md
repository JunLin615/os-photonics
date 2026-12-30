# Finite-surface momentum check / 有限包围面动量检查

Install NumPy with OS Photonics. From an installed checkout run
`python benchmarks/surface_force.py` (the benchmark also imports
SciPy). For the independent field reconstruction alone use

```python
from os_photonics import solve
from os_photonics.vacuum_stress import integrate

q = solve({"task":"examples"})["radialsphere"]
r = solve(q)["result"]
for nodes in (16,24,40):
    print(integrate(source=q["source"], wavelength_nm=q["wavelength_nm"],
                    irradiance_W_m2=q["force_irradiance_W_m2"],
                    object_nm=r["radius_nm"], surface_nm=1.6*r["radius_nm"],
                    counter=q["counter"]["amplitude"], terms=r["terms"], nodes=nodes))
```

Use vacuum, exp(−iωt), a unit real polarization transverse to a unit
direction (default x and +z), and by default the same lab polarization on the
opposite beam. counter is its complex [real,imaginary] amplitude at
the origin, [0,0] for one beam. Normalize to forward irradiance.
All lengths are nm. Supply one of

* terms from a sphere centered at the origin, 1–32 consecutive orders
  of single-beam a,b. The routine drives them with both waves.
* moments from a converged voxeliter calculation with exactly the
  same origin, waves and material. Each moment_nm3 is already driven.

Use an enclosing vacuum sphere of radius surface_nm centered on the
origin, strictly larger than the supplied object bounding radius
object_nm. Verify the geometry and source normalization separately.
Return force_N, its projection longitudinal_N, torque_Nm about the
origin and absorption_nm2 from net inward flux. These totals cannot
be assigned as traction or heat density on the object.

Integrate on nodes Gauss points in polar cosine and 2×nodes uniform
azimuths. For spherical modes use the beam frame, outgoing Hankel
waves and their tangential derivatives. Magnetic field follows by
duality, exchanging a and b, rotating polarization by 90° and reversing
the backward-wave sign. For dipoles use the lab frame and full
near fields. For p in nm³, distance r, unit separation u and q=kr,
the normalized magnetic contribution is

    exp(iq) (q²+iq) (u × p) / r³.

Measure H in electric units by multiplying by vacuum impedance.
For surface normal n, sum Re[F(F*·n)]−n|F|²/2 for E and H. Multiply
by forward irradiance divided by c. Integrate r × traction for
torque and Re(E × H*)·n for normalized power. Remove pure incident
terms algebraically. Check both surface radius and angular resolution.
High orders near a source and cancellation at large radius can cost
precision. No automatic error certificate.

[Fixed test](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222246225).
At 1.6R and 2.2R the two lossy profiles of opposite gradient pass
the 1e−27 N vector and .001 nm² absorption checks at all three
resolutions. The six-cell sphere fails at 1.6R and 16 polar nodes,
with axial and diagonal illumination giving vector discrepancies
3.20e−26 and 4.76e−26 N. The diagonal absorption discrepancy is
.00316 nm². Both pass at 24 and 40 nodes and at all tested resolutions
for 2.2R. A separate displaced dipole checks torque and optical work.

双束以原点为共同相位参考，真空中使用同一实验室线偏振。输入单束
球多极系数或已经受双束驱动的体素偶极矩。半径用 nm，力矩相对原点。
例程独立重建包围面电磁场，去掉纯入射项后积分应力及坡印廷通量。
模型仍共用原系数或偶极矩。1.6R 的 16 点体素对照未通过，增加角度
节点后复现原力，包括等价旋转反号。因此没有验证空间收敛。包围面
积分不提供真实物体上的载荷分布。

## Spin transfer / 自旋与散射力矩

For a common lab polarization, pass jones as two complex pairs of
unit combined norm. The first axis is polarization, the second is
direction × polarization. Both beams use this same basis. For the
sphere rotate the scattered x solution by a quarter turn, rotating
the observation point back as well. For dipoles solve for the selected
incident polarization first. Changing jones alone leaves the supplied
dipole moments unchanged and gives an inconsistent flux.

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/spin_stress.py` with NumPy.
The [fixed test](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222325235)
compares stress torque at 2.2R with s P_abs/ω, using each solver's
own absorbed power. Here s is +1 for (x+i y)/√2, −1 for (x−i y)/√2,
even for the reverse beam. Both 24 and 40 polar nodes give the same
pass counts at 1e−32 N m tolerance. All four continuous sphere cases
pass. All 24 voxel cases fail this continuous-symmetry test. For +1
and the six-cell lossless sphere the grid gives 2.095e−31 N m on axis
and 3.828e−31 N m on the body diagonal. At eight cells these are
7.922e−32 and 1.472e−31 N m. Reversing spin reverses torque.

For an independent check, call azimuthal_recoil with moments, wavelength_nm,
irradiance_W_m2, spin, direction, nodes and an odd number of azimuths.
Supply plane-wave excitation through the origin with the same lab
circular component on both sides. The far field in the rotating polar
and azimuthal basis transforms under axial rotation by an argument
shift. Each Fourier mode exp(i m φ) therefore carries m units of
**total** axial angular momentum per photon. Write P_m for its power
from scattering_nm2 times forward irradiance and 1e−18. Since the
incident field has index s, extinction removes s units per photon.
Energy balance gives

    torque = [s P_abs + Σ (s−m) P_m] / ω.

The sum divided by ω is excess_torque_Nm. For the six-cell absorbing
case and s=+1, the dominant other mode on axis is −3 (0.18420 nm²),
on the diagonal −2 (0.45199 nm²). Fourfold and threefold rotations
allow these channels. Repeat with more azimuths to check aliasing.
The test compares 25 and 41 azimuths and uses 16 polar nodes.

圆偏振沿正反两束共用实验室坐标，正负自旋分别测试。连续球只有吸收
带来的轴向力矩，离散球还能将功率转到其他方位阶数。无吸收时体素
模型也得到非零力矩。远场傅里叶分解与近场应力积分使用同一组偶极矩，
可交叉检查角动量通量，不能证明体素球具有连续旋转对称性。方位采样
不足可能将高阶折叠到低阶。

## Graded sphere and angular power / 渐变球和角模功率

With the installed package, Node, NumPy and SciPy run

    python -I tests/cylindrical_recoil.py
    OPENBLAS_NUM_THREADS=1 python benchmarks/graded_spin.py

The [fixed comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222613385)
uses the [half-core index ramp](radialsphere.md) at d=±0.001, R=142.08 nm,
λ=532 nm, vacuum and exp(−iωt). The forward wave has 1000 W/m², the
reverse wave has relative amplitude i at the centre and both have
s=+1 in the same beam frame. By axial symmetry the two orthogonal
linear polarizations have equal absorption and no cross term. Thus
the independent SciPy radial solution and Legendre intensity integral
for linear polarization give the circular reference torque P_abs/ω.
Orders 12 and 16 and the JS integrated local loss agree within
6.1e−39 N m. This comparison does not bound the radial truncation.

Use os_photonics.cylindrical_recoil.amplitudes with moments from
voxeliter, unit direction, wavelength_nm, Gauss nodes and positive
integer cutoff M. It returns orders −M…M, polar cosines, weights
including 2π, and tangent amplitudes F in nm. For each dipole of
cylindrical coordinates (r,α,z) use Cartesian phase coefficient

    B_m = exp(−ik z cos θ − im(α+π/2)) J_m(k r sin θ).

Project k² times the dipole vector using B_(m−1) and B_(m+1)
for rotating transverse axes and B_m for z. The integrated cross
sections in nm² are weights @ (abs(F)**2).sum(axis=2). Increase M
and nodes separately. No periodic folding occurs here, but omitted
orders still carry power. The single-dipole test checks phases on
axis and integrated power and angular momentum off axis.

Sixth-moment sites sample the local index without optional homogeneous
field corrections. For 6, 7 and 8 cells across, both gradients and
both orientations, all three errors strictly decrease on each step.
Zero of 12 pass each absolute limit (1e−32 N m for torque against
either the continuum or the voxel heat, 1e−17 W for other modes).
For d=+0.001 the observations are

| Direction | Cells | Stress minus continuum (N m) | Stress minus voxel heat/ω (N m) | Other power (W) |
|---|---:|---:|---:|---:|
| axis | 6 | −5.293e−29 | 1.308e−31 | 1.157e−16 |
| axis | 7 | −4.315e−29 | 7.687e−32 | 6.804e−17 |
| axis | 8 | −3.465e−29 | 5.108e−32 | 4.522e−17 |
| diagonal | 6 | −9.745e−29 | 4.392e−30 | 5.187e−15 |
| diagonal | 7 | −7.726e−29 | 2.329e−30 | 2.750e−15 |
| diagonal | 8 | −6.212e−29 | 1.409e−30 | 1.665e−15 |

The 20-node Bessel expansion through |m|=20 differs from the 16×41
FFT by ≤3.37e−25 W in summed absolute differences. Using voxel heat
and the modal recoil gives the 40-node stress torque at 2.2R within
2e−36 N m. All three use the same dipoles. The larger continuum
error mainly reflects the absorption deficit. Three grids cannot
establish asymptotic convergence.

上表用同一实验室圆偏振，沿晶格轴和体对角照射，反向波在球心的振幅
比为 i。独立径向解用球对称性从吸收求参考力矩。对两个梯度、两个
方向和三种网格，连续参考差、自身吸收对应的力矩差和非目标功率均
逐级下降，但三个判据分别为 0/12 通过。主要误差来自吸收偏低。
柱贝塞尔展开逐阶求复振幅，权重已经包含方位角积分，截断仍可能漏掉
高阶功率。它与傅里叶采样和表面应力使用同一离散场，不能给出空间
误差界。上述结果都是合成数值对照。

### Replace the field on fixed sites / 固定格点后替换内场

With SciPy run `python -I tests/graded_interior.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/graded_projection.py`.
The installed Python function returns complex Cartesian E inside a
vacuum-hosted nonmagnetic sphere, in units of incident E. For example

```python
from os_photonics.graded_interior import electric
E = electric(points_nm=[[0,0,0],[0,0,100]], wavelength_nm=532,
             radius_nm=142.08, core=1.7+.02j, edge=1.3+.06j,
             jones=(.6,.8j), counter=-.3+.4j)
```

Use exp(−iωt), forward +z, reverse −z, a common lab unit Jones pair
and reverse amplitude at the origin. The complex index stays at core
through R/2 and then varies linearly to edge at R (inside limit).
Use 1≤Re(n)≤2, 0≤Im(n)≤0.2, 0.5≤kR≤3 and order 1–16. Check order
changes. The fixed DOP853 tolerance is 2e−12. For t=r/R match
(y, y′/p) to the exterior Riccati waves as in the
[radial equations](radialsphere.md), now with derivatives in t.
With x=kR the radial and tangent electric factors are y/(ε x²t²)
and y′/(ε x²t). The magnetic channel contributes y/(xt).
The test integrates the resulting polarization current in the two
axial directions and compares complex amplitudes to the JS solver.

For the [fixed sites](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222680822)
the uniform limit agrees with the Mie field within 2.24e−15 and
integrated graded loss agrees with exterior absorption within
1.1e−11 nm². This latter check shares the SciPy radial equations.
Sample the continuous field at the voxel sites and use the same
volumes V to evaluate heat and project moments V(ε−1)E/(4π).
For d=+0.001 on the six-cell diagonal the sampled heat divided by ω
exceeds the reference by 2.611e−31 N m. Substituting the solved field
adds −1.021e−28 N m. Sampled heat alone passes 0/12. Other-mode
power from projection alone passes 12/12. In this diagonal example

    sampled + interference + squared field change
    4.387e−19 + 2.079e−17 + 5.165e−15 W ≈ 5.187e−15 W.

The interference is negative on axis. The sampled moments need not
satisfy the discrete equations or energy balance. This split isolates
quadrature and projection at the chosen sites, while the field change
still includes the effect of discretized geometry on interaction.

上述函数以球心为相位原点，入射场沿 +z，反向波共用实验室琼斯向量。
球内半径一半以内折射率恒定，其后线性过渡到表面内侧。以同一组格点
和体积取样连续场，单看热功率除以角频率的误差已是 0/12 通过，非目标
模功率却有 12/12 通过。改用离散求解场后，非目标功率还含正负均可能
的干涉项。连续场取样不必满足离散能量守恒。这里分离了取样投影误差，
格点几何通过相互作用影响内场的部分仍包含在场变化中。

## Breaking axial symmetry / 打破轴对称性

For a continuous radial base index use the
[reciprocal gradient](voxeliter.md#reciprocal-sensitivity--互易场灵敏度)
to predict the onset of angular scattering. With the installed package
and SciPy run

```python
import numpy as np
from os_photonics.graded_sidebands import derivative
m, mu, w, F = derivative(radius_nm=142.08, wavelength_nm=532,
    core=1.5+.01j, edge=1.5+.01j, counter=1j, spin=1, harmonics=[1,4],
    radial=8, polar=10, azimuth=19, outgoing=12)
P = 1e-15*(w @ np.sum(abs(F)**2, axis=2))
print(m, P)  # 0, 2, -3, 5 and power coefficients at 1000 W/m²
```

Each positive integer j in harmonics (1–32) is a separate synthetic
index perturbation d Re[((x+i y)/R)^j]. The incident laboratory Jones
pair is (1,i s)/√2 with s=spin for both beams. In the rotating tangent
basis the base field transforms with exp(i s φ). The two index terms
transform with exp(±i j φ), so the two first derivatives have orders
m=s−j and s+j. Integrate their complex sources separately with the
receiver at zero azimuth. F contains dF/dd in nm (polar node, channel,
tangent component), referenced to lab +x. The quadrature weights w
include 2π. Increase angular counts with j and check convergence.
P represents the leading coefficient of power in W, to multiply by
d². The corresponding recoil coefficient is Σ(s−m)P_m/ω, excluding
any change in heat torque.

Run `python -I tests/graded_sidebands.py` for an analytic Born check
with both spins in vacuum. Run
`OPENBLAS_NUM_THREADS=1 python benchmarks/graded_sidebands.py` for
the [fixed trial](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222873686).
The continuum power coefficients change by less than 3.1e−6 relative
on refinement. Against those values the 6, 7 and 8 cell corrected
differences pass the 5% test in 6/6 channels for j=1 and **2/6** for
j=4 (both at eight cells). Recoil coefficients are positive throughout.

All twelve direct power comparisons at d=±0.001 pass the 1e−17 W
absolute test. Yet for j=4 at six cells the continuous quadratic term
is only 1.123e−20 W. The unperturbed grid contributes 5.038e−20 W.
Interference with the central field difference contributes ∓3.050e−20 W.
Total power at positive and negative d is 2.930 and 9.030 in the same
units. The residual after subtracting the three terms includes higher
orders and discretization. The derivative does not establish a bound
for the finite perturbation.

圆偏振入射下，连续球的横向 j 阶折射率扰动一阶只激发 s±j 两个角模。
输出为复场导数，换算功率时需乘扰动幅度的平方。上例一次项通过 6/6，
四次项仅通过 2/6。六格时四次项与方格背景同阶，改变扰动符号会改变
干涉项符号。即使总功率的绝对容差全部通过，也可能无法分辨微弱信号。
本比较限于合成扰动，未独立求解有限扰动的全部高阶项。

### Transverse force / 横向力

Use os_photonics.cylindrical_recoil.first_moment(m, mu, weights, A, B)
for the vector integral of n Re(A* · B) over outgoing directions n.
Use a common azimuthal frame. Pass integer orders without duplicates
and two tangent fields in nm on the same grid, with zero padding for
missing orders. The weights include 2π. The output unit is nm².
For A=B the z component uses only equal orders. The x+i y component
integrates sin θ exp(iφ), giving the sum of conj(A_m) · A_(m−1)
weighted by sin θ. The mixed expression averages the two assignments
of A and B in this sum. For A the base field and B its change,
double this mixed result for the linearized scattered moment.

Both incident plane waves propagate along z or −z. Hence transverse
force is minus the scattered transverse moment times forward
irradiance and 1e−18/c. Axial force also requires signed extinction.
Use the same azimuthal origin as the desired force frame. For the
+z cylindrical dipole expansion above multiply each amplitude by i^m
to change from −y to the lab +x azimuthal origin.

Run `python -I tests/modal_moment.py` for direct angular integration
of sparse complex fields. Run
`OPENBLAS_NUM_THREADS=1 python benchmarks/transverse_force.py`
for the [fixed comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223048650).

For the synthetic x/R index tilt, R=142.08 nm, n=1.5+.01i at the
centre, λ=532 nm and reverse amplitude i, the continuous first-order
prediction at d=.001 is (−6.308, s 18.364) ×10⁻²⁴ N. This uses the
SciPy radial reference and adjacent angular derivatives at 1000 W/m².
Refinement changes the vector by less than 2.5e−34 N. Compare half
the difference of the two corrected grid forces at ±.001. The two
spins, two transverse components and three grids give 12/12 correct
signs and 12/12 within both 5% and 3e−22 N. The x error falls from
1.91% to 0.93% and the y error from 0.254% to 0.042%. The same
dipoles give pair and modal recoil within 3.6e−34 N. The odd
difference removes an even background. It cannot validate the
absolute force on a single object or the near-zero axial sign.

一阶横向反冲来自相邻方位阶的干涉。对横向 x/R 折射率扰动，连续参考
的 y 分量随自旋反号，x 分量不变。两种自旋、三种网格、两个横向分量
取正负扰动的半差后均在 5% 以内。半差消除了偶对称背景，不能据此
认定单个样品的总力准确，也未解决近零轴向力反号。

### Oblique roll demodulation / 斜向旋转读出

For fixed circular illumination, rotate a transverse index gradient
about the beam by α, positive in the right-hand sense. Keep both
force components in the same transverse frame. Call the NumPy
function os_photonics.transverse_roll.fit with angles roll_deg,
matching N×2 arrays force_xy_N and error_xy_N and optional predict_deg.
It fits

    Fx + i Fy = C0 + C+ exp(iα) + C− exp(−iα)

by equal-weight least squares. Read coefficients_N as real and imaginary
columns in order 0, +1, −1. The +1 term rotates with the gradient.
The constant term includes any fixed offset. The −1 term allows a
general linear map of the imposed tilt. Neither term identifies
a unique physical cause. At least three independent angles are needed.
Inspect condition and residual_N. Uniform four-angle sampling cannot
distinguish +1 from −3. Use additional withheld angles.

Independent symmetric error limits for each input axis propagate to
coefficient_error_N and prediction_error_N via the linear maps from
the original readings. For an output component sum each absolute
real matrix entry times its input limit. These are marginal radii.
They exclude model error and angular misregistration. Add the held
reading error separately for comparison. Run
`python -I tests/transverse_roll.py` for an irregular angle example
and all 256 corners of an eight-coordinate uncertainty box.

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/oblique_roll.py` for
the [fixed synthetic study](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223104285).
Use the preceding s=+1 tilt with the beam along (1,2,3)/√14,
x=(2,−1,0)/√5 and y=z×x. Fit rolls 0°, 90°, 180° and 270°.
All signs agree with the continuous linear prediction. The single
0° reading passes 0/6 components at 5% relative tolerance. Both the
0°/180° half-difference and the +1 coefficient pass 6/6. At six cells
the single-frame x error is 89.6%, compared to 1.51% and 1.37%
respectively. With 1e−25 N error per axis per frame the +1 bounds
remain within 5%. Each 45° prediction residual is within 1e−24 N
including the propagated and held reading errors. This does not test
the accuracy of the fitted constant term against the continuum.

沿 (1,2,3) 斜向照明，保持坐标轴固定，只旋转样品内折射率梯度。
常量项可吸收固定偏差，正反向一阶项表示梯度的线性响应。单帧 0°
在 5% 相对限值下 0/6 通过，半差和同向项均为 6/6。加入每轴每帧
1e−25 N 读数误差后同向项仍通过，45° 留出残差也都在 1e−24 N 内。
四角采样存在更高阶混叠，误差盒未包括角度误差与模型偏差。不能从
留出结果推断固定偏差本身足够小。

For the continuous reference see [graded multipole tails](radial_tail.md).
连续参考另见[渐变球多极尾界](radial_tail.md)。

## Independent reverse polarization / 反向波独立偏振

Pass counter_jones as two normalized complex components in the **forward**
laboratory basis. For x incident and reverse i y, set counter=[0,1] and
counter_jones=[[0,0],[1,0]]. Omitting counter_jones reuses jones.
Regenerate any supplied dipoles with the full coherent drive.

Run `python -I benchmarks/counter_stress.py` with NumPy and SciPy.
For each lab circular channel s = ±1 the reverse to forward ratio is
i(U−isV) for a reverse state (U,V). Each gets half the forward irradiance.
Add powers and forces, but weight each absorbed power by s/ω for torque.
This uses axial symmetry and an independent radial ODE reference.
The other route integrates stress on 1.4R and 2.2R with orders 12 and
16, 20 and 28 polar nodes and extrapolated 64/128/256 midpoint layers.

在同一实验室横向基中指定反向偏振，反向传播时不翻转第二基矢。
对 532 nm、半径 142.08 nm 和 491、603 nm、半径 151 nm 的合成径向球，
各取正负梯度及四种反向态。24/24 同时满足力、力矩和净功率的预登记
门槛，含对称零值的绝对检查。六组正交线偏振中将反向 y 改为 −y，
净功率相同，轴向力为零，力矩反号，绝对值约 4.18e−28 至 1.18e−27 N m。
忽略相干项会漏掉该效应。结论限于这些连续球，既有体素绝对力矩
0/24 不变。
