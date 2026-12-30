# Axial flux and spatial substitutions / 轴向通量与空间替换

Install with Node 18+, NumPy and SciPy. From the matching checkout run

```sh
python -m pip install --no-build-isolation .
python -I tests/cylindrical_recoil.py
OPENBLAS_NUM_THREADS=1 python benchmarks/graded_spatial.py > spatial.jsonl
```

[Fixed synthetic comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8224283298).
Each line gives the beam axis, grid diameter, index gradient, reference,
12→16 reference shift and four rows. In keys order the units are N, N m,
W inward and W scattered outside m=+1. Residual means row minus continuum.
The radial Maxwell ODE and polynomial angular integration are independent
of the voxel solve. Circular excitation of a radial body has only m=+1,
so its torque is absorbed watts divided by angular frequency. This identity
cannot be assumed for a lattice.

* sampled uses the radial internal solution at sixth-moment sites with
  independent sphere intersection volumes from nested adaptive quadrature.
  Its increment includes site placement, index sampling and spatial integration.
* engine_fill changes just volumes at those sites. The largest sum of absolute
  volume differences was 0.060 nm³ rounded. This does not test displacement
  of sites or interaction geometry.
* raw and corrected each branch from engine_fill. They replace the field
  with the voxel result, without and with all four polynomial corrections.
  Increments are signed differences including interference. They depend on
  substitution order.

Use os_photonics.cylindrical_recoil.circular_flux with complex counter,
unit direction and transverse vectors, spin ±1 and the voxel moments list.
Use vacuum, exp(−iωt), common laboratory polarization and the forward
irradiance. The reverse amplitude is referenced to the origin. Subtract the
scattered axial first moment from the difference of the two extinguished
powers and divide by c. Subtract ΣmPₘ from spin times total extinction and
divide by ω for torque. mode_W in the benchmark runs from −20 through 20.
Inspect the 12→20 angular shift before interpreting the residual. Net inward
power and local heat_W can differ for substituted fields.

| Cases | Row | Force cap | Torque cap | Net cap | Other cap | Force sign | Joint |
|---|---|---|---|---|---|---|---|
| 12 axial and diagonal | sampled |10|0|0|12|10|0|
| 12 | engine_fill |10|0|0|12|10|0|
| 12 | raw |0|0|0|0|6|0|
| 12 | corrected |6|0|0|12|7|0|
| 6 held [123] | sampled |6|1|1|6|6|0|
| 6 | engine_fill |6|1|1|6|6|0|
| 6 | raw |0|0|0|0|3|0|
| 6 | corrected |4|1|1|6|4|0|

All shifts resolved. Absolute caps are 3e−22, 1e−32, 3e−17 and 1e−17 in
keys order. Joint also requires 5% on nonzero targets and matching signs
(+1 match, −1 opposite, 0 unresolved). None passed jointly. Changing fills
alone moved torque at most 1.14e−35 N m. Even exact field samples missed
the torque cap on 17/18. Improving volume fractions alone looks insufficient.

合成渐变球在真空 532 nm、正向 1000 W/m²、反向中心振幅 +i 下计算。
每行依次列出独立连续参考、固定格点上的内场采样、只替换交叠体积的结果、
未修正及四项修正体素解。后两项增量均相对 engine_fill。角模功率按 −20
至 20 排列。外部通量吸收与体热分别保留，替换场可能不自洽。交叠体积
差对力矩的影响远小于格点采样误差。留出方向六例中修正后仅一例力矩达标，
四例力方向正确，联合判据无一通过。历史体素自旋力矩 0/24、等价旋转和
六七格反号、独立的 488 nm 振幅 2/10 均保留。没有新增实测验证。

## Integrating reconstructed densities / 连续密度积分

Run `python -I tests/ball_spectrum.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/graded_spectrum.py` after installation.
[Prospective protocol](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8224363210).
Use `os_photonics.ball_spectrum.spectrum` with N×3 interior points in nm,
radius in nm, N positive weights, N×B complex densities, M×3 wavevectors
in radians/nm and total degree 0–10. Returns M×B integrals and the weighted
design condition number. The sphere is centered at zero. The polynomial
fit is global. Check sensitivity to degree and sampling before using it
across jumps. The implementation rejects deficient rank or condition above
1e8. This numerical guard supplies no error bound.

For u = r/R, q = kR, the unit ball transform is 4π j₁(|q|)/|q|.
Apply i∂/∂q for each factor of u. Each unpaired derivative brings down
−i q and advances the spherical Bessel ratio jₙ(t)/tⁿ to order n+1.
Same-axis pairs differentiate a q factor. Multiply by R³ to integrate
the fitted physical density. The test checks all monomials through degree
six by independent product quadrature. The benchmark fits (ε−1)E/(4π),
projects transverse radiation and uses azimuthal FFTs. Local heat retains
the original site rule. Check net_minus_heat_W for inconsistency.

On corrected voxel fields the primary sixth-degree model recovered force
signs on 18/18 previous and 6/6 new [2,−3,1] cases. All 24 met the force
and non-target absolute caps. No torque, inward power or joint pass.
Peak torque error was 9.54e−30 N m. Degree four got 14/18 and 5/6 signs,
also zero torque passes. All angular comparisons resolved. With continuous
field samples, degree six still failed every torque cap. The signs alone
do not establish transfer accuracy.

用体积加权拟合球内极化密度，解析积分各单项式的傅里叶变换，再以角向
离散变换计算通量。要求波矢单位为弧度每纳米，返回积分单位为密度乘立方
纳米及加权矩阵条件数。六次拟合在原 18 例及新留出 6 例均恢复力方向，
但修正内场或连续内场采样的力矩均为 0/24，不能据此判定整体精度。

## Subtracting a uniform sphere / 均匀球差分

Run `python -I tests/ball_contrast.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/graded_contrast.py`.
[Protocol](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8224433687).
The baseline index is 1.5+0.01i at the same radius, polarization and beam
phase. Use os_photonics.ball_contrast.contrast for the Fourier integral of

    [(ε−1)E − (ε₀−1)E₀] / (4π)

with both ε values relative to vacuum. Pass a complex permittivity and
a complex electric triple per site per state. Coordinates are in nm, volumes
in nm³, wavevectors in rad/nm. The default is a direct weighted sum.
With degree=6 the difference density is reconstructed on the full sphere.
Multiply the result by k², project transverse to each outgoing direction and
add the homogeneous Mie amplitude **before** taking squared moduli.
For spin +1 its θ,φ components are i exp(iφ) (S2,i S1)/(k√2).
The installed test checks complex components against a separate volume
integral on two meridians. Extinction is linear. For local heat add the
difference of the two site sums to baseline Mie absorption. Neither step
forces inward flux to equal local heat.

This estimator assumes matched sites and a known uniform reference.
Interpolation and solve errors can cancel. A better net force does not
establish improved internal fields. The sampled rows use continuous fields
in both states and still approximate the volume integral by sites.

On 24 previous cases and six held gradients the direct corrected estimate
passed all force signs and non-target caps. Torque passed 18/24 and 4/6.
Inward power and joint passed 16/24 and 4/6. All ten joint misses were
six-cell grids. Both the direct continuum samples and degree-six corrected
estimate missed every torque cap. The [2,−3,1] axis is a signed permutation
of [1,2,3] on this cubic grid. It tests symmetry, with limited independent
orientation information. The larger held gradient is a separate change.

同一批格点分别求均匀和渐变球，先计算复极化密度差的傅里叶积分，
投影至横向后加回均匀球米氏复振幅，再计算辐射通量。直接体积求和
配合修正内场在原 24 例和新梯度 6 例中分别联合通过 16 和 4 例。
全部十例联合失败都在六格。连续内场取样后直接差分仍为力矩 0/30，
说明离散误差可能相消。两组斜向互为立方格符号置换，方向独立性有限。

## Effective site permittivities / 等效格点介电常数

Run `python -I tests/profile_projection.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/graded_material.py`.
[Predeclared nonlinear comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8224510464).
The passive_sites function in os_photonics.profile_projection takes
complex indices at solver sites and quadrature points. It matches polynomial
moments of relative permittivity minus host permittivity while minimizing
the volume-weighted squared change from the site samples. It rejects
effective roots with negative imaginary or nonpositive real parts.
real_extrapolation measures distance outside the real range of supplied
quadrature indices. The benchmark uses the full analytic range for
real_excess. Treat these as numerical coefficients only.

Each original, degree-four or degree-six case reruns the nonlinear solve
under the same matched background. The sampled control holds the actual
continuous field fixed even when changing site permittivities. It is a
substitution diagnostic with no energy balance guarantee. Never use the
resulting effective material values as a recovered physical recipe.

Corrected joint passes on 18 existing and 12 held [125] cases were
12 and 8 without projection, 14 and 6 at degree four, 3 and 2 at degree
six. All six held |d|=.002 cases failed degree four. At degree six the
maximum real overshoot was 0.04616 despite all roots being passive.
No fourth-degree overshoot occurred. The largest quadrature shift in
effective permittivity was below 3.2e−14. The primary model gained no
joint passes overall. Its fixed-field control passed 0/30 jointly.

用介电常数相对均匀背景的体积矩确定等效折射率，重新求解非线性响应。
四次矩在原方向从 12/18 增至 14/18，留出方向从 8/12 降至 6/12，
梯度绝对值 .002 的六例全部失败。六次矩的实部最多越界 0.04616，
即使保持被动也不能把数值参数当作实际配方。

## Translation and nonzero sidebands / 横移与非零角模

After installation run `python -I tests/modal_translation.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/graded_offset.py`.
[Fixed settings](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8224554953).
The same transverse displacement applies to the particle and grid. The
illumination origin stays fixed. Both waves are uniform transversely, so
multiply the full scattered field by exp(−ik s·offset) in direction s.
Extinction at the two poles is unchanged. In the continuum the force is
axial, giving no extra axial lever torque.

For a single initial harmonic h, the Jacobi–Anger expansion gives a
fraction J_(m−h)(k |offset| sin θ)² of each polar ring in mode m.
Call os_photonics.modal_translation.translated_power with incident_order=h,
distinct integer orders, wavelength_nm, transverse pair offset_nm,
polar_cosines and ring_power_W including both quadrature weights.
Orders outside the list are omitted. Multiple coherent initial modes
need complex interference terms. Adding shifted powers would lose them.

The independent radial solution supplies the ring powers. Both the R/2
and held (0.6R,0.8R) shifts resolved on both orientations, gradients and
all grids. For each shift the matched estimate passed 12/12 force,
10/12 torque and 8/12 inward power absolute caps. Both voxel and matched
predictions failed every summed non-target and modal L1 absolute cap,
so joint passes were zero. Peak matched modal L1 was 2.99e−15 W rounded
up. This is an origin effect on a symmetric body, without angular index
variation.

整体横移后，轴向力和轴向力矩的连续参考不变，非目标角模功率则不再为零。
对单一初始角模用贝塞尔函数平方独立分配各极角环的功率。多个相干初始模态
需要保留复数干涉。两组位移下，原体素和均匀背景差分的非目标总功率误差
及逐模绝对误差和均为 0/12 达标，不能从轴向力表现推断角谱精度。

## Replacing the first variation / 一阶响应替换

Run `python -I tests/radial_slopes.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/graded_tangent.py`.
[Prospective comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8224641279).
Use os_photonics.graded_sensitivity.radial_slopes to evaluate complex
standing S1 and S2 derivatives for n(r)=host+d g(r/R) at zero d. Supply
the vectorized function g as index_profile. The optional SciPy calculation
uses the unconjugated product of forward and reciprocal interior fields
in the uniform host, weighted by 2 host g. This assumes a known profile,
isotropic material and a fixed spherical boundary. For a constant complex
profile the installed test compares both slopes including the poles with
a separate homogeneous Mie central difference.

The linear row shifts the uniform Mie **amplitudes** and extinction by the
continuous slope times d. The remainder row also adds the weighted radiation
from P(d)−P(0)−d[P(h)−P(−h)]/(2h) using corrected voxel dipoles.
Compute power after superposition. The heat_W field is null because these
hybrid far fields specify no corresponding local dissipation law. Inspect
step and step_l1_W for h=0.0001 versus 0.00005 and mode_shift_W for angular
sensitivity. This calculation does not correct the solved interior field.

All shifts resolved. The amplitude-only linear estimate missed the modal
L1 cap for all 24 original and 12 held cases. With the remainder, joint
passes were 24/24 and 10/12. Both misses were six-cell [125] at d=−.003,
with 1.00573e−17 and 1.00531e−17 W modal L1 against 1e−17 W.
No threshold was changed. The known radial profile and uniform reference
are essential. No inference follows for arbitrary angular perturbations.

先用均匀背景的正反向内场积分得到连续振幅导数，再选择是否加回体素
非线性余项。原 24 例和留出 12 例只用一阶振幅时逐模误差和全部超限。
加回余项后联合通过 24/24 和 10/12。六格、[125]、梯度 −.003 在两组
位移下仍超限。该结果依赖已知径向扰动，未校正局部内场和热分布。

## Angular remainder errors / 角向余项分解

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/shell_remainder.py`
with the [vector shell](vector_shell.md) dependencies.
[Protocol](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8225639630).
Each synthetic row uses the same uniform background and reciprocal
linear term in two remainder predictions. Replace the internal fields
at all six perturbations and zero by the continuous solution on the same
sites. The difference from the full continuous result is labelled
integration. It includes spatial sampling and the checked derivative
and numerical errors. The change back to voxel fields is labelled field.
Signed increments sum before taking absolute values. The two contributions
are conditional on this substitution order. mode_delta_W indexes m=−20…20.
Check both budgets even if the sum passes.

| Ramp power, j | Raw | Matched | Linear | Sampled remainder | Voxel remainder | Integration alone | Field alone |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1, 3 | 0 | 4 | 12 | 12 | 6 | 12 | 4 |
| 2, 3 | 0 | 6 | 12 | 12 | 12 | 12 | 12 |
| 2, 2 held | 0 | 6 | 12 | 12 | 12 | 12 | 12 |

Each denominator is 12. For the original ramp, seven cells on [001]
give +0.445 and −10.218 in units of 1e−18 W for m=1 at both signs.
The combined modal L1 passes 1e−17 W while field alone misses. The held
case instead shows a larger peak integrated error than field error
(2.121 versus 0.975 in the same units, rounded up). The pure linear
control meets these particular criteria without a nonlinear correction.

每组 12 例。先把连续内场放到同一组体素位置计算余项，再换回体素内场，
分别记录积分与换场的有符号增量。原斜坡七格 [001] 两个符号都因相消使
总误差达标，换场项自身超限。留出二次斜坡 j=2 的积分误差峰值反而更大。
本组纯线性均通过，不能推至其他剖面。原始体素全部失败。

## Which field term moves the power? / 哪个场项改变功率

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/shell_terms.py` for the
[registered substitutions](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8225819163).
At each fixed cell write n=N+d g, D=E(d)−E(0). After removing the
constant and linear terms in (n²−1)E, split the remainder using

    (N²−1) D       (n²−N²) D       (d g)² E(0)

Subtract the central difference times d **within each column**. This
also removes the finite-step leakage of higher odd powers in the middle
column. Compare with the original moments and, after replacing all
fields, the sampled modal powers. Each step replaces the next column
by its continuous-field value. mixed_only replaces only the middle one.
The outputs include signed increments relative to the preceding stage.

All 36 synthetic rows resolved and passed after the first replacement,
and also when replacing the middle column alone. For the original j=3
ramp, peak modal L1 changes by column were 3.924, 8.693 and 0.00360
in units of 1e−18 W (rounded up). On six cells [125], the first two
increments in m=1 are both positive. They can jointly exceed the budget
even though each is smaller. For held j=2 on six cells [001] the signs
oppose. These substitutions require reference fields.

依次替换背景介电反差乘场变化、介电变化乘场变化、折射率扰动平方乘
背景场三项，各项单独扣去中心差分。原 j=3 六格 [125] 前两项同号，
各自低于预算但合计可超限。留出 j=2 六格 [001] 前两项反号。
只替换第一项或只替换混合项均 36/36 通过，但依赖完整参考场。

## Correcting a mixed derivative / 修正混合二阶项

[Protocol](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8225857269).
Run `OPENBLAS_NUM_THREADS=1 python benchmarks/shell_mixed.py`.
Replace only the mixed second-order product in the dipole remainder.
With n=N+d g and V the material volume, add

    V 2 N g d² [E′shell(0) − E′voxel(0)] / (4π)

to each moment. The derivative is with respect to d at fixed sites.
Use expansion=1 at both signs of h for shell fields. Full shell fields
at d are used only for scoring. The slope is evaluated on the two
shell grids and with two steps for both methods. mixed_10 requires
the original flux, angular, step and modal limits plus the shell order
check. The reconstructed far field has no associated local heat solve.

| Ramp power, j | Raw | Matched | Linear | Remainder | Mixed | Peak mixed modal L1 (1e−18 W, up) |
|---|---:|---:|---:|---:|---:|---:|
| 1, 3 | 0 | 4 | 12 | 6 | 12 | 3.759 |
| 2, 3 | 0 | 6 | 12 | 12 | 12 | 2.464 |
| 2, 2 | 0 | 6 | 12 | 12 | 12 | 1.745 |
| 1, 1 transfer | 0 | 7 | 0 | 12 | 12 | 0.388 |

Each denominator is 12. The transfer cases were already studied with
other methods. A known spherical reference and differentiable perturbation
are essential. The angular shell correction and full solver share a basis.

只替换介电变化与场变化的二阶乘积。用一阶球壳展开和体素内场的中心
差分导数之差修正偶极矩。完整球壳解只用于比较。每组 12 例，修正后
共 48/48，原始体素仍为 0/48。新增迁移检验 j=1 曾用于其他方法，
并非新实测。依赖已知球形背景和扰动，不能据此推断局部热源精度。

### Radial transfer / 径向迁移

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/radial_mixed.py`.
[Registered study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8225971668).
For a radial profile include the core shift in g, and obtain E′ by
differencing the independent radial ODE field on the same points.
The rows labelled 10 and 12 use those angular orders. The latter checks
their difference. The full radial solution and Bessel translation still
supply the reference.

Raw, matched and linear controls each passed 0/48. Unmodified remainder
passed 34/36 known and 12/12 additional [235] trials. The mixed
replacement passed 36/36 and 12/12. The two original [125] six-cell
d=−.003 failures reproduce at 1.00573 and 1.00531 times 1e−17 W.
Their new modal L1 values are 1.87944e−18 and 1.90875e−18 W rounded up.
The spatial approximation in the base field and the raw torque problem
remain.

径向迁移计入球芯折射率随参数的变化，用独立径向常微分方程内场导数。
原始、均匀匹配和纯线性各 0/48，原余项复现两次超限。混合修正后原
36 例和 [235] 新 12 例均通过，不代表背景内场与原始力矩问题已经解决。

## Complex rotated index profiles / 复折射率角剖面

`os_photonics.shell_profile.perturbation(points, terms)` evaluates the
index slope g on Cartesian points divided by R. Each tuple is (positive
integer j, angle in degrees, complex weight). Multiply the real rotated
harmonic Re[((x+iy)/R)^j exp(−ij angle)] by the complex weight, sum,
then multiply by max(0,2r/R−1). Check passivity of N+d g separately.
For example, on a uniform reference with index N,

```python
from os_photonics.shell_profile import response
m, mu, weights, parts, slope = response(
    terms=[(1, 17, 1), (1, 107, -.8j)], core=1.5+.01j,
    radius_nm=142.08, wavelength_nm=532, counter=1j, spin=1,
    radial=10, polar=12, azimuth=21, outgoing=20)
```

slope contains complex outgoing amplitude derivatives in nm, indexed
by polar node, signed m and tangent polarization. parts has an extra
leading term axis. The phase factor is exp[−i(m−spin) angle], with the
angle converted to radians. Both signed harmonics use the same complex
material weight. Combine fields before computing intensities. Intensities
of derivatives alone are leading coefficients only in unoccupied modes.

Run `python -I tests/shell_profile.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/shell_interference.py`.
[Prospective comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8226122393).
For profile B above, the m=0 and 2 integrated squared derivatives are
23876.95 and 143.75 nm². Summing the separate powers would give
12085.86 and 5893.79 nm². Disjoint signed modes in A and C have no
such cross term in their integrated powers.

每个角项由正阶次、角度与复权重组成。先旋转实谐波，再乘复权重。
同阶分量按复振幅叠加。上例若直接加功率，m=2 的一阶导数模方积分会
从约 144 变成 5894 nm²。该系数并非有限扰动下的实测功率。需另查
介质被动性和数值收敛。

The reciprocal derivative agrees with the first-order shell amplitude
within 5.56e−13 relative L2. For 54 synthetic rows across three profiles
and three orientations the joint counts were raw 0, matched 18, linear
18, remainder 54 and mixed 54. For held C the peak modal L1 increased
from 3.309 to 3.473 in 1e−18 W after mixed replacement (rounded up).
Improvement on the original profile does not guarantee monotone error.

54 例原始 0、匹配与纯线性各 18、余项和混合修正均 54 通过。留出 C
的混合修正反而增大峰值逐模误差，仍在原限内。不能假定修正总能改善。

## Single signed winding / 单向角谐波

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/shell_winding.py`.
[Protocol](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8226204743).
Use (1,17,1) and (1,107,±i). Their sum gives one winding of the
index contrast. The uniform reference preserves m. At order k the
permittivity and reciprocal-permittivity coefficients change m by ±k,
so convolution with all lower fields puts the kth field at m=1±k.
This perturbative argument assumes a convergent series and resolved
angular projections. The carrier is unchanged. Doubling d from .003
to .006 should multiply the first three allowed sideband powers by
4, 16 and 64.

Both grids and both signs satisfy the registered numerical checks,
including power ratios and off-order field norms. Tiny computed forbidden
powers do not resolve physical leakage below numerical precision.
The extra selection test requires forbidden power ≤1e−24 W and carrier
change ≤1e−18 W. Compare independently with the original joint test.

| Prediction | Original joint | Selection |
|---|---:|---:|
| Raw | 0/24 | 0/24 |
| Matched | 11/24 | 0/24 |
| Linear | 24/24 | 24/24 |
| Remainder | 24/24 | 17/24 |
| Mixed | 24/24 | 18/24 |

Linear omits higher allowed orders entirely. Its selection pass says
nothing about the accuracy of these orders. Mixed replacement still
misses five positive and one negative winding rows on the new limits.

单向角谐波使第 k 阶场只向指定方向移动 k 个角模。两档球壳与两种符号
均满足阶次和功率比例检查。原联合通过不保证额外选择定则，混合修正
在正向五例和负向一例仍超限。纯线性通过禁侧检验但完全遗漏更高允许阶。

### 单向谐波的四相循环 / Four-phase single winding

按 #1110 登记 8226394802，运行 `python benchmarks/shell_cycle.py`。
沿 [001]、[125]、[235]，各 6/7/8 格、两符号及 .003/.006 两幅度。
将折射率扰动乘以 1、i、−1、−i，非线性余项对相位和出射方位作双重傅里叶变换，
取 q=2,3,4 对应的 m=1±q。均匀基底和互易一阶另算。
36 例中，原始、匹配、线性、余项、混合修正和循环的联合通过数分别为
0、11、36、36、36、36，选择检验通过数为 0、0、36、23、24、36。
循环前三允许模逐项通过 36、36、16。正向第三模全失，负向 [001] 六格两例也失。

The phase DFT aliases orders four apart. Selection is imposed, so the
forbidden side alone cannot validate this synthetic projection. Compare
each nonzero allowed power to the independent vector shell at 5% relative
error with a 0.5% reference refinement gate. The worst third-mode error
is 21.56% despite passing aggregate budgets. Linear prediction omits both
higher powers altogether.

### Phase-sensitive flux budget / 保留相位的通量误差

`os_photonics.flux_budget.decompose` takes a common signed mode grid
as in `cylindrical_recoil.amplitudes` and an ordered states mapping.
Each value contains a pair of extinction powers (forward, reverse) in W
and a complex tangent field in nm. Keep phase, axes, irradiance and
counter beam fixed. For increments g along the path from base F₀,
the outgoing power density difference contains 2 Re(F₀*·g), |g|² and
2 Re(g*·h) for each distinct pair. Apply −μ/c for axial recoil and
−m/ω for torque, then add linear extinction separately. Only powers
outside the incident spin order count towards other_W.

Run `python benchmarks/flux_budget.py`. The independent ODE solution
uses m=1 with the phase of the cylindrical azimuth origin. Replace it
by the sampled interior with independently integrated cell fills,
then change fills and finally substitute solved moments. The last
increment includes all effects of solving on this grid. Direct terms
depend on this path and cross terms are listed separately.

每档比较 12 与 20 节点，按原轴力、力矩、净功率及旁模门槛复核。
增量依次为连续内场离散取样、体积权重变化、求解场替换。消光项
与复场干涉可抵消，单项大小不能当作可独立修正的误差。

Both raw and corrected controls passed 0/18 jointly. For corrected
torque the largest absolute term was field extinction in 13 rows,
field interference in three and sampling interference in two. The
absolute sum of all terms exceeded the magnitude of their signed sum
by a factor of about 9 to 960. 原始和修正均为 0/18 联合通过，修正力矩
各项绝对值之和有约 89.0% 至 99.90% 被抵消。

### Full vector recoil / 矢量反冲

Run `python benchmarks/graded_recoil.py` for #1110 comment 8229910019.
Use direct volume Fourier integration for all vector components. For
a matched control add the discrete change in polarization to a
separately integrated uniform sphere. The sampled control takes the
change from continuous internal fields on the same sites. Matched
fluxes have no corresponding local heating solution. Transverse
force and torque norms must additionally satisfy the original
absolute caps and shifts for full_pass.

| Method | Force sign | Axial joint | Full |
|---|---|---|---|
| Raw | 9/18 | 0/18 | 0/18 |
| Corrected | 11/18 | 0/18 | 0/18 |
| Matched raw | 18/18 | 5/18 | 3/18 |
| Matched corrected | 18/18 | 12/18 | 8/18 |
| Matched sampled | 18/18 | 0/18 | 0/18 |

The raw and corrected axial readings agree with the cylindrical
calculation within the refinement budgets. Agreement does not
establish physical accuracy. The largest raw transverse torque
component exceeds 6e−28 N m despite the radial continuum symmetry.

均匀球背景单独积分，再叠加体素扰动差。修正匹配法的十二项轴向联合
通过中仅八项同时满足横向要求。用同点连续内场替换扰动差后甚至没有
轴向联合通过项，说明原匹配结果可能依赖误差抵消。原始力矩失败保留。

### Analytic direction integration / 解析方向积分

Run `python benchmarks/pair_recoil.py` after installation with NumPy
and SciPy. `os_photonics.pair_recoil.integrate` takes the same volume
polarization samples as volume_recoil without polar and azimuth.
For ordered source pair i,j use x = k(rᵢ−rⱼ), q = |x|, u = x/q.
The directional mean of the transverse projector times exp(i n·x) is

    A I + B u uᵀ,    A = (2 j₀(q) − j₂(q))/3,    B = j₂(q).

Contract with conjugated polarization i and polarization j. The
negative imaginary unit times the x gradient gives the first moment.
Include both the lever arm of j and rotation of its vector for torque.
At q = 0 the tensor is 2 I / 3 and its gradient vanishes. The blocked
sum uses quadratic time. It avoids angular quadrature for total
momentum and power. Individual modal powers still need another method.

核对 #1110 登记 8229992674。按有序点对求总动量，零距离处取各向同性
极限。方向积分解析化仍有浮点误差，仍采用原离散偶极矩。偏心应力对照、
重复点拆分、横向平移及双自旋检查见 `python -I tests/pair_recoil.py`。
非目标模仍以角积分给出。

All 36 raw and corrected rows agree with the volume Fourier readout
within the registered shifts. Peak absolute component differences
stay below 4.38e−34 N and 6.21e−41 N m. Axial force signs still match
on 9/18 and 11/18. Both joint counts remain zero.

### Sensitivity to prescribed polarization / 给定极化扰动灵敏度

Set axial_gradient=True in pair_recoil.integrate. For a Cartesian
complex volume polarization change D (nm³), the first variation of
axial force in N is

    np.vdot(result["gradient_N_nm3"], D).real

and the quadratic term has magnitude at most
`result["quadratic_N_nm6"] * np.linalg.norm(D)**2`. Extinction is
linear. For the scattered part use |n_z| ≤ 1 and Cauchy–Schwarz on
the sum over sites. The sphere integral of the transverse projector
is (8π/3) I. Thus for N samples the quadratic coefficient is bounded
by irradiance × 10⁻¹⁸ k⁴ N / (6π c), using k in rad/nm.

Run `python benchmarks/force_radius.py` for #1110 comment 8230054010.
Follow the signed adverse gradient and check that candidate using two
far-field grids. The disk is in sample space, without constitutive
or self-consistency constraints. These floating calculations test
sensitivity of a prediction. The true continuum force may already
have the opposite sign at zero perturbation.

扰动范数按所有复体积极化样本一起计算，未限制其能否由实际材料产生。
解析二次余量不含浮点误差。反号见证仅用于检查读出对指定输入的敏感度。

At relative radii 1e−8 and 1e−6 all 36 predictions keep their sign,
including 16 that disagree with the radial reference. At 1e−4,
29 keep their sign and seven have opposite-sign witnesses. At 1e−2
all 36 have witnesses. The weak band is ±1e−28 N throughout.

### Self-consistent material changes / 重新求解材料扰动

Run `python benchmarks/material_sign.py` for #1110 comment 8230084236.
Hold the internal E fixed only to choose a perturbation direction.
Differentiate (n²−1) E V with respect to the real index at each site,
then choose each sign against the predicted axial force. For the
uniform control choose the same sign at all sites from the summed
derivative. Rerun all interactions at the perturbed real indices,
leaving the imaginary parts unchanged.

At steps 1e−6, 1e−4 and 1e−3 the site patterns reverse 0, 7 and 17
of 36 predictions. No uniform pattern reverses a prediction. For all
108 uniform controls the actual change has the opposite sign from
the frozen-field prediction. These directions are search probes.
Absence of reversal along one direction gives no robustness bound.

只改折射率实部并重算相互作用。均匀扰动中，冻结场预测的力增量符号
全部错误。逐点选择符号时，最大一步有 17/36 翻号。该离散材料分布
无需满足球对称约束，不能据此推断实际连续材料的容差。

### Homogeneous force anchor / 均匀球力基值

Run `python benchmarks/anchored_force.py --legacy` (84 JSON rows). Use the radial ODE sphere at zero contrast as a known baseline and add the contrast times the self-consistent lattice slope **at the target**. At the joint sign, 5% and 3e−22 N gate, raw/corrected direct forces pass 0/0 of 18 and 0/8 of 24 held cases. Anchored estimates pass 10/18 and 18/18, then 20/24 and 24/24 on the held [2,−3,1] axis across 488/532/561 nm, ±0.003 and ±0.01, grids 6 and 8. The shared homogeneous baseline limits independence. This does not validate torque, arbitrary profiles or the frozen 488 nm amplitude (still 2/10).

均匀球基值取自同一径向参照族，叠加目标点自洽导数乘以折射率梯度。原组直接力两法均 0/18，锚定后原始与修正分别 10/18、18/18，三波长留出由 0/24、8/24 到 20/24、24/24。只检验此合成径向族的轴向力，不能推及力矩或一般材料。

Run `python benchmarks/anchored_force.py` for the
[independent baseline](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8230470514)
(148 JSON rows). Only the graded reference and its derivative use the
SciPy ODE. The uniform force uses the JS Mie recurrence and multipole
first moment at orders 12 and 16. Both beams share a lab circular
polarization, spin +1, reverse amplitude i at the center, forward
irradiance 1000 W/m² in vacuum. Changing common polarization to linear
leaves the isotropic reference axial force invariant.

The earlier two groups retain their pass counts. On the new [−1,2,2]
axis with transverse [2,1,0], radii 127/159 nm, wavelengths 505/594 nm,
grids 6/8 and d = ±0.006, ±0.025, direct raw/corrected pass 1/32 and
18/32. Uniform alone passes zero. Both anchored estimates pass 29/32,
with different failures. At 159 nm and −0.025 the corrected estimate
misses the absolute cap at 505 nm on grid 6 and the relative cap at
594 nm on both grids. The slope itself passes 20/32 and 28/32.

独立递推基值保留旧组结果，新组两法均为 29/32，但失败项不同。
修正法 159 nm 半径、负梯度 −0.025 下三项同号仍超差。
基值阶数变化不足 4e−34 N，不能代替梯度近似与离散误差检验。
