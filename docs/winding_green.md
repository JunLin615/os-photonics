# A radial Green function for one winding / 单绕数球壳径向格林函数

Use NumPy and SciPy ≥1.15. Run `python -I tests/winding_green.py` after
installation. See [the shell comparison](vector_shell.md) for the
independent boundary collocation calculation.
See [joint contrast and phase bounds](contrast_phase.md) for one shared material parameter. 单个共用材料参数可与相位联合求界。

```python
import numpy as np
from os_photonics.winding_green import solve

result = solve(radius_nm=142.08, wavelength_nm=532, core=1.5+.01j,
               spin=1, counter=1j, winding=-1, order=10,
               radial=24, polar=22, degrees=3, cosines=[-.5, .3],
               delta_index=lambda r, u: .006*(2*r-1)*r*np.sqrt(1-u*u))
print(result["modes"], result["far_nm"][:, 0])
```

Vacuum exterior, exp(−iωt), common lab polarization (x+i spin y)/√2
for both incidence directions along ±z. Unit forward electric amplitude,
complex counter amplitude at the center. In R/2 < radius ≤ R, add
delta_index(r,u) exp(i winding φ) to the constant core index, where
r is radius/R and u is cos θ. Return an array on the broadcast grid.
The solver checks passivity at sampled radii and polar angles for
every azimuth. Check unsampled locations independently.

Term k has signed order spin+k winding. The outgoing θ,φ components
in far_nm[k−1] multiply exp(ik₀ distance)/distance and exp(i m φ).
The internal Cartesian electric_terms[k] includes k=0 and uses the
meridian points_nm. Input size parameter spans 0.5–3, real index
1–2 and imaginary index 0–0.2 as in graded_interior. The code computes
finite coefficients without assessing convergence of their sum.

## Radial integration

For background permittivity ε and index increment g, the source at
order k is 2ng E[k−1]+g² E[k−2] with negative orders zero. Use t=k₀rR.
For each TE or TM pair take a regular solution L and a solution Rₒ
matched to the outgoing vacuum wave at the surface. Decompose the
first-order source vector as L a + Rₒ b using 2 by 2 determinants.
The driven solution is

    −L(t) ∫[t,outer] a(s) ds + Rₒ(t) ∫[inner,t] b(s) ds.

Integrate the interpolating polynomials through radial Gauss nodes.
Restore the local radial term −Pᵣ/ε, including the monopole for m=0.
No azimuthal grid is needed. Large multipole orders can amplify
cancellation in the irregular waves. Check resolution separately.

Run `python benchmarks/winding_green.py` in one BLAS thread. For both
spins, windings ±1, ±2 and index scales .003 and .006, the first three
terms met the 5% complex amplitude and power criteria in all 48 entries.
The largest relative amplitude discrepancy at order 10 was 1.42e−14,
while changing truncations moved a third-order term by 0.13442%.
Sampled internal field relative differences reached 5.76e−11.
The two scales use homogeneity. The numerical paths share spherical
harmonics and physical assumptions.

本算法用均匀球的正则与外向匹配解作变参数积分，独立于边界配点的径向
离散。角向谐波、材料和边界假设相同。48 项仅核对合成有限阶系数。
两法细网接近并不消除截断误差，也没有验证体素、力矩或实测精度。

## Fixed intermediate fields / 固定中间内场

Use `prescribed={1: E1}` to inject a Cartesian meridian array of shape
(radial, polar, 3) for the next source. Its coordinates must match
points_nm, and it must already include the index step raised to its
perturbation order. Only orders 1 through degrees−1 are accepted.
The outgoing coefficient at that order is still computed from earlier
sources. electric_terms records the injected values and prescribed
lists their orders. This substitution breaks consistency between the
injected field and its boundary coefficient.

Run `python benchmarks/green_replay.py` with one BLAS thread. It
reconstructs voxel fields and continuous samples at degree four on
the same sites and compares third-order complex far fields against
the direct shell boundary calculation.

| Prescribed orders | Voxel amplitude / power | Peak amplitude error |
|---|---:|---:|
| 1 and 2 | 22 / 22 | 10.825% |
| 1 | 36 / 36 | 3.249% |
| 2 | 18 / 24 | 10.542% |
| none | 36 / 36 | 0.000215% |

All four continuous-sample substitutions passed 36/36 on both
criteria. Raw, matched, linear and direct voxel counts were
6, 6, 0 and 18 of 36. These counts repeat the same underlying
coefficient at two scales. The no-substitution reference is
independent of voxel orientation and grid.

固定四次重建的体素一阶内场，再用格林函数重算二阶，全部 36 项达到
原复幅与功率门槛。该方法仍使用球对称背景与已知单绕数，不表示原
体素通过。输出的固定场只改变后续源项，不能用来宣称边界一致性。

### Transfer to two new axes / 新轴向及绕数留出

Run `python benchmarks/held_windings.py`. Use [123] and [3,−1,4],
six and eight cells at 532 and 488 nm, signed windings ±1, ±2 and
both perturbation scales. Of 64 cases, four at 532 nm, +2, .003
had reference power near 6.73e−37 W, below the preselected 1e−36 W
floor. They remain unresolved. For the 60 above the floor, the counts
meeting 5% complex amplitude and power limits respectively were

| Source | Amplitude | Power |
|---|---:|---:|
| Raw, matched or linear | 0 | 0 |
| Direct third order | 16 | 16 |
| Prescribe both | 16 | 16 |
| Prescribe E₁ | 48 | 32 |
| Prescribe E₂ | 16 | 20 |
| Green only | 60 | 60 |

With prescribed E₁, winding −2 passed every amplitude check yet failed
all 16 power checks. For +2 every resolved case failed both, with peak
amplitude error 10.03%. The hybrid therefore has limited transfer.

原格点混合方法 36/36 未迁移到双绕数。负二绕数复幅通过不能保证
功率通过。正二绕数有四项低于预定功率下限，另十二项两项均失败。
新 488 nm 工况与冻结径向振幅检验不同，后者仍为 2/10。

## Sparse angular spectra / 稀疏角谱卷积

Call `winding_green.spectrum` with the same illumination and grid,
replacing winding and delta_index by `harmonics={j: function, ...}`.
Each function returns the meridian coefficient of exp(i j φ) on the
full broadcast grid. A radial or axisymmetric term uses j=0. At each
node the sum of absolute nonzero coefficients must fit inside the
imaginary part of the shifted index and below its real part. This
sufficient passivity check can reject physically admissible profiles.

Convolve signed orders before applying the Green function, including
the full square of the index increment. Paths ending at the same m
add coherently. A pair of opposite windings can return to the incident
order at degree two. Each entry in far_terms_nm[k−1] maps a signed
order to its degree-k perturbation. The background scattering is
absent. electric_terms starts at degree zero. Every generated order
must fit the multipole cutoff.

Run `python benchmarks/sparse_green.py`. Among 132 synthetic mode
comparisons, 43 were below the 1e−36 W reference floor. At first
and third order, respectively 27 and 88 of 89 passed both 5% limits.
For windings +1 and −2 with weights .5−.5i and 1+.3i, m=−4 had
2.5054e−36 W but no path through third order. Its first possible
path from m=1 has three −2 steps and one +1.

各阶按有符号角模卷积，材料平方项包含交叉项。输出远场只含扰动，
不含均匀背景。三阶漏掉一项可由四次作用到达的角模。低于预定功率
下限的 43 项仍未决。数值截断与真实可测性须分开判断。

### Select outgoing orders / 指定输出角模

Use `spectrum(..., targets=[-4])` to keep only the requested
outgoing modes. For each degree retain every internal prefix that
can reach any target by the final degree, including paths that move
outside the target range and then return. A required intermediate
mode outside the multipole cutoff raises an error. Print the returned
active lists or call `paths(spin=1, windings=[1,-2], degrees=4,
targets=[-4])` before solving. These lists describe possible orders.
A zero weight or destructive interference may still remove a signal.

Run `python benchmarks/sparse_green.py --selected`. For the same 132
rows, 43 remain weak. All 89 resolved entries passed the amplitude
and power checks at fourth order. The recovered m=−4 entry had
0.04005% amplitude error and +0.00784% power error. Retained complex
terms at multipole cutoff 10 agreed exactly with the unpruned run
in this comparison. The third-order result remains 88/89.

只裁去在给定阶数内无法到达目标的路径。四阶 m=−4 通过不改变三阶
漏模的结论，也未消除低于信号下限的 43 项。未输出的模式不能按零
参与全角功率、力和力矩计算。

## Return to total stress / 回到总应力与能流

Use `os_photonics.green_stress.series` with the same physical inputs
as spectrum, replacing cosines with forward irradiance in W/m² and
omitting targets. The expansion includes the uniform sphere at degree
zero. It matches the regular and exterior outgoing waves to the
analytic incident field at the sphere boundary. Project all sparse
corrections onto orthonormal tangential harmonics before summing.

```python
from os_photonics.green_stress import series, radiation
from os_photonics.vector_shell import surface_stress

data = series(radius_nm=142.08, wavelength_nm=532, core=1.5+.01j,
              spin=1, counter=1j, order=10, radial=24, polar=22,
              degrees=4, irradiance_W_m2=1000,
              harmonics={1: lambda r, u: .003*(2*r-1)*r*(1-u*u)**.5})
out = radiation(expansion=data, degree=4)
load = surface_stress(radiation=out["radiation"], surface_nm=300,
                      polar=24, azimuth=49, energy=True)
print(load, out["m"], out["power_W"])
```

The stress integral returns force in N and torque about the center in
N m. energy=True also integrates inward power in W by subtracting the
incident Poynting flux from the full field flux. This is a check of
the exterior solution and does not localize the heat. The outgoing
powers include interference between perturbation orders at a common m.

包围面必须位于球外。按扰动阶数先叠加复系数，再算各角模功率和总应力。
功率使用入射背景扣除后的向内坡印廷通量，不能用来定位热源。
比较两个包围半径时也需检验角度采样。

Run `python benchmarks/green_stress.py` with one BLAS thread.
For the sixteen synthetic profiles, first, third and fourth order met
the joint caps in 3, 15 and 15 cases. The purely radial profile has
too little noncarrier power for the relative comparison. At fourth
order the maximum force and torque component discrepancies against
direct iteration were 4.57e−31 N and 6.46e−38 N m. Changing both
surface and integration rule from 1.6R (24×49) to 2.2R (28×57)
moved components by at most 2.35e−33 N and 1.91e−40 N m.
三阶与四阶各 15/16，纯径向非载波分母过小未决。整体判据通过仍不能
保证极弱单模复场精度。上节的三阶漏项保留。

## Offline transfer / 离线传递

Use `green_stress.export(expansion=data, source="synthetic",
nominal=1, contrasts=[1,-.5,1.1])` for the preceding example.
The returned [shell-pair-1](vector_shell.md) table can be sent
through JSON to `os_photonics.shell_table.read`. The receiver can
run the standalone shell_table.py file with the Python standard
library. Supply the table, contrast and angle_deg. The listed
contrasts scale every complex index perturbation by contrast/nominal.
Rotation about +z is relative to the original profile. Unlisted
contrasts return uncovered. The caller is responsible for checking
passivity and accuracy at all exported contrasts.

For each outgoing multipole, reconstruct the exterior Riccati-Hankel
state at R. The exporter recomputes the projected incident field
and stores the extinction interference terms and polynomial recoil
coefficients. The reader returns force, torque, inward power,
mode powers and rotated complex multipoles. It does not reconstruct
interior fields. Test with `python -I tests/green_table.py`.

仅在列举的对比度上复用同一波长、半径、偏振、功率与相位基准。
角度为主动旋转量。使用者需记录输入、提交与截断误差，其余对比度
显式返回 uncovered。模型没有推断位置分辨的吸收分布。

Run `python benchmarks/green_table.py`. At (contrast, rotation)
of (1,0°), (−.5,37°) and (1.1,−26°), the joint comparison passed
15/16 at each setting. Pure radial noncarrier power remains unresolved.
The largest full complex field relative error was 2.09e−12. The .9
query was uncovered throughout. 全场相对误差容易被强载波主导，仍需单独
比较弱模。该表仅在合成验证范围内使用。

## Distributed absorption / 体吸收分布

Use `os_photonics.green_heat.sample` with the series inputs and a
uniform azimuth count at least 2 order+1. In the inner half sphere
the regular coefficient is the negative integral of the inward
source over the full shell. Evaluate its regular TE and TM waves
plus the homogeneous solution. In the outer half, sum the Green
responses. Rotate each meridian vector into Cartesian coordinates
and include its signed azimuth phase **before** squaring. With
forward irradiance I, k in rad/nm and unit incident field, the
absorbed power per nm³ is

    I × 1e−18 × k × Im(n²) × |E|².

Use `os_photonics.shell_heat.point_heat(solution, source="synthetic")`
to convert the result to SI. The volume weights are not voxel volumes.
Check quadrature resolution for the target observable, especially
when a thermal boundary cuts the optical domain.

内核由正则波补全，外壳由极化源传播，先计入不同角模间的相干交叉项。
输出总吸收热量率与体积分节点，不含热扩散。全部吸收在当地转热是
联算假设。分层、截断、采样和空间映射误差应分别检验。

Run `python benchmarks/green_heat.py`. All 16 synthetic profiles
met the registered tests at both resolutions. Peak volume-weighted
relative field errors were below 5.72e−13 in the core and 8.54e−13
in the shell. Corresponding relative L1 power differences were below
5.40e−13 and 1.14e−12. The largest discrepancy against integrated
inward flux was 2.38e−22 W. These calculations share volume nodes.
未检验真实热源、网格转移或温度测量。两法共享求积点，误差只反映
给定离散下的数值对照。

## Signed thermal projections / 有符号温升投影

`os_photonics.thermal_modes.project` takes SI point positions and
nonnegative powers, a box origin, side lengths, constant thermal
conductivity and nonnegative integer mode triples. Prescribe the
bath temperature on z-min and insulate all other faces. For coordinates
relative to the lower corner use

    φ = cos(kx x) cos(ky y) sin(kz z)
    k = π (mx/Lx, my/Ly, (mz+1/2)/Lz).

The reported projection in K is the volume mean of temperature
rise times φ. By self-adjointness it equals sum(P φ)/(κ V |k|²).
With shape supplied, use powers at finite-volume centers and replace
each k component in the denominator by 2 sin(k h/2)/h for cell
pitch h. The resulting grid mean uses center values. No heat capacity,
surface resistance or lateral leakage is included.

Run `python -I tests/thermal_modes.py`. For
`python examples/green_thermal_modes.py`, add read-only OS Physics
be4e9b0499e537794ebf275d18ec012352901b27 to PYTHONPATH. The example
checks six projections for each of four synthetic profiles and two
axis choices. Two projections below 1e−12 K are unresolved. All
errors use the original continuous projection magnitude as denominator.

| Cells per side | Mapping | Thermal discretization | Combined | Physics vs discrete formula |
|---|---:|---:|---:|---:|
| 4 | 0 | 0 | 9 | 46 |
| 8 | 9 | 8 | 39 | 46 |
| 12 | 23 | 30 | 45 | 46 |

Counts meeting 1% among 46 resolved entries. Lumping all watts at
the centroid passed only one. At eight cells per side 31 combined
passes failed both individual checks. The finite-volume formula
tests the implementation against its own discretization.

相同总功率和质心不保证温升投影正确。映射误差先在连续热核下比较
原体积分与格点功率，热离散误差再比较格点功率对应的连续解和离散解。
两项相加可抵消。独立矩阵测试核对离散本征值，不代表连续温度精度。

### Redistributing power on the same support

With SciPy and read-only Physics, run
`PYTHONPATH=$PHYSICS python examples/heat_transfer.py` after installation.
In #7 comment 8229155256 the six projections above train a nonnegative
minimum L1 redistribution preserving watts and centroid. The six extra
modes 001, 020, 101, 011, 210 and 111 are held out. Each set has 46
resolved observations of 48 per grid. Counts are mapping, thermal and
combined passes at 1%, with the same continuous denominator.

| Cells | Training baseline | Training matched | Held baseline | Held matched |
|---|---|---|---|---|
| 4 | 0 / 0 / 9 | infeasible | 0 / 0 / 12 | infeasible |
| 8 | 9 / 8 / 39 | 46 / 8 / 8 | 0 / 0 / 17 | 11 / 2 / 0 |
| 12 | 23 / 30 / 45 | 46 / 30 / 30 | 0 / 6 / 31 | 10 / 9 / 12 |

HiGHS reports numerical infeasibility for all eight coarse grids.
Both finer grids admit eight fits each. Maximum fractional L1 changes
are 0.149 and 0.068 (rounded up). Optima may be nonunique, so held
results describe the returned solutions. Physics matches the discrete
formula on every resolved row.

固定三线性映射的正功率支撑，保持总功率、质心与六个训练源矩。
四格均为数值不可行，未给出严格空集证书。八格与十二格训练映射
均达标，但原有误差抵消消失，合成温升通过数下降，八格留出甚至
为零。留出结果与最优解的选择有关，尚无全体最优解的保证。

### Separating the held winding errors / 留出绕数误差分解

Run `python benchmarks/winding_split.py` after installing. For the
same 64 synthetic cases as #1363, let R be the collocation amplitude
and F the frozen first-order prediction. Insert the full Green result
and a hybrid using collocation samples at exactly the voxel sites.
For each successive field difference D, report its norm and
2π × 10⁻¹⁵ Re ⟨F+R,D⟩ in W, using Gauss weights in cosine. Signed
terms sum to the power change. The independent linear plus quadratic
split uses 2 Re ⟨R,F−R⟩ and ‖F−R‖² with the same factor.

The sampled hybrid passes both tests on all 60 resolved rows. At −2
reconstruction dominates 12/16 by either absolute contribution, and
voxel substitution dominates 4/16. The frozen amplitude error is only
3.48–4.33% but the linear term removes 6.70–8.10% of reference power
and the quadratic term restores under 0.19%. At +2 voxel substitution
dominates all 12, with 6.15–10.02% amplitude error. The budget depends
on substitution order. No independent voxel stress or experimental
validation follows.

原冻结一阶复幅与功率仍为 48/60 和 32/60。负二绕数的功率下降主要来自
与参考同向的振幅损失，正二绕数各项均由体素替换误差主导。532 nm、
正二绕数、0.003 的四项仍低于 10⁻³⁶ W，仅给绝对量。旧力矩与跨波长
失败不变。见 #1110 登记 8229376772。

### Held thermal projections over feasible sources / 热源可行集

Install Photonics, set PHYSICS to the checkout of OS Physics
`e336002fc5dfa9262f8a07110fe727767bd56f8b`, and run
`PYTHONPATH=$PHYSICS python examples/heat_set.py`. See #7 registrations
8229377312 and 8229454185. Call `thermal_modes.envelope` with the same
arguments as match, plus observation rows acting on fractions of total
power, optional joint bands and an optional fractional L1 limit.
Each endpoint includes the full source. The example stores nonzero
index and watt pairs in Physics order. Continuous and discrete
temperatures for one mode differ by a positive eigenvalue ratio, so
the same extrema serve both. Residual tolerance on normalized training
constraints is 1e−9. HiGHS results are numerical, without certified
optimality or exclusion.

| Cells | Fractional L1 | Mapping overlaps 1% | Discrete overlaps 1% | Joint discrete witnesses |
|---|---|---|---|---|
| 8 | unrestricted | 46/46 | 38/46 | 0/8 |
| 8 | minimum + 1e−7 | 38/46 | 34/46 | 0/8 |
| 12 | unrestricted | 46/46 | 46/46 | 8/8 |
| 12 | minimum + 1e−7 | 38/46 | 38/46 | 0/8, one unresolved |

Four cells still have no numerical fit. On twelve cells only four of
eight unrestricted joint witnesses survive the full Physics replay at
1% (worst relative error 1.000502%). Searching within 0.99% instead
gives eight replay passes at the unchanged 1% threshold. This uses
the extra projections as constraints, so it cannot replace the
prediction test in #1391. Near-optimal ranges do not prove degeneracy
of the exact optimum.

八格即使解除移动功率限制，仍有八项留出温升的数值区间与预算不交。
十二格同时使用留出约束能构造共同见证，但边界解在独立复算中有四组
越界。近优集内七组数值不可行，一组未决。各向极值可取不同热源，
不代表同一组读数能实现。无法推断一般点温度或实测精度。

### Independent volume readout / 独立体积读出

After installing, run `python benchmarks/volume_recoil.py` for #1110
registration 8229493983. Use `os_photonics.volume_recoil.integrate`
for Cartesian volume samples with positions in nm relative to the
torque origin. Supply (relative permittivity − 1) E dV in nm³ for
unit incident electric amplitude, **without** division by 4π.
The +z wave has polarization (x + i spin y)/√2. The −z wave uses
the same lab vector multiplied by counter at the origin.
Irradiance refers to the forward wave only.

In vacuum with exp(−iωt), project the polarization Fourier transform
transversely and multiply by k²/(4π). Rotate the vector and its
position to compute spin and orbital flux. Subtract scattered momentum
from extinction. The modal axial torque uses an additional azimuth FFT
on tangent components. Refine angular sampling to check aliasing.
Prescribed samples need not describe a passive object.

The four mixed cases pass the existing joint gates. The radial control
remains unresolved for non-target power. Versus Green spherical stress,
the maximum component differences over five cases are below 3.34e−31 N
and 2.63e−38 N m. The readout shares the fourth-order internal field,
not an independent material solve. Two displaced dipoles with both
spin signs separately check all components against finite-radius stress.

用体积极化的傅里叶变换独立求动量，输入不除以 4π。位矢相对力矩
原点，反向光沿用实验室偏振基。四个混合权重组达到原判据，纯径向组
仍未决。该复算与球面法共享内部解，未验证体素场、任意网格或实际样品。

### Weak seventh mode / 弱七阶角模

Run `python benchmarks/weak_winding.py` for #1110 comment 8229541110.
For a single +2 index winding and incident m=1, contrast degree three
selects m=7. Extract that degree before adding the much larger background.
For the 532 nm, 0.003 case, order 10 gives 6.73630e−37 W from collocation
coefficients and Green propagation. Fourier analysis of the summed
field gives 6.73342e−37 W. With no perturbation that FFT still returns
3.77e−43 W. Its nonzero signal is a numerical control, not an error
bound. The Green versus cubic amplitude difference is 1.40e−25 nm or
less, while changing truncation moves the cubic field by 1.39e−14 nm.

连续参考不依赖体素方向和网格。532 nm 弱项在四种体素设置中复用，
不能算四个独立信号。分阶提取仍低于原功率下限。数值可分辨性不说明
实际接收器可检测，未调整原判据。

### Restoring the known radial term / 恢复一阶局域项

Run `python benchmarks/local_winding.py` for #1110 registration
8229611300. In a uniform background the first-order radial electric
field includes −2 δn (E₀ · r̂) r̂ / n from dividing the displacement
by permittivity. Compute E₀ independently with graded_interior,
subtract that term at the sites, fit the remaining field with the
same quartic basis, and restore the term on the Green grid. This
uses the known index profile at both sets of points.

| Inputs | Winding | Original frozen amplitude / power | With restoration |
|---|---|---|---|
| #1363 | −2 | 16 / 0 of 16 | 16 / 16 |
| #1363 | +2 | 0 / 0 of 12 | 0 / 0 |
| New 515 nm | −2 | 4 / 0 of 4 | 4 / 4 |
| New 515 nm | +2 | 0 / 0 of 4 | 0 / 0 |

Four weak rows remain excluded. For the new seven-cell axes [1,3,−2]
and [−2,1,4], the worst restored power error is 3.09% at −2 and
15.70% at +2. Collocation samples pass throughout even without
restoration. This leaves an error in the positive-winding voxel
samples that improving interpolation alone may not address.

从电位移除以介电常数产生的一阶径向项可单独计算。负二绕数的旧组和
新留出都有改善，正二绕数仍全部失败。此法依赖已知连续介质分布和均匀球
背景，不会自动修正体素内场或改变原有力矩结论。

### Checking thermal exclusions / 复核热源排除

For the same Physics pin and inputs as heat_set, run after installation

```sh
PYTHONPATH=$PHYSICS python examples/heat_separator.py > separators.jsonl
python -I examples/check_separator.py < separators.jsonl
```

Each record includes the rounded columns, bands, support indices and
separator. The second command needs only NumPy and Photonics. It checks
the serialized table, without authenticating its origin. For nonnegative
x summing to one, with ‖x−b‖₁ ≤ D, any row weights y and adjustment z give

    y A x ≤ max_j ((y A)_j − z_j) + z b + D max_j |z_j|.

Use z = 0 without a budget. The lower bound from the requested bands
uses the lower endpoint for a positive weight and the upper for a
negative weight. HiGHS proposes weights. `source_separator.verify`
recomputes the gap as a rational number from binary64 inputs. Only a
strictly positive gap proves exclusion. The size depends on scaling.

Under #7 registration 8229625162, allow 1e−9 training error except
exact mass and add 1e−9 to the near-optimal limit. All eight four-cell
training sets are excluded. All eight eight-cell joint sets are excluded
even without a budget. All eight twelve-cell near-optimal joint sets
are excluded, including the previous unresolved row. No separation
was found for unrestricted twelve-cell joint sets.

有理数复核限于输出的浮点列和区间端点。没有证明真实积分误差、未离散
连续支撑、精确光学参数或 Physics 实际舍入后的读数满足相同界。不能将
找不到分离证据当成存在共同见证。

### Cost of fitting the held projections / 留出约束的代价

Use the same Physics pin and run
`PYTHONPATH=$PHYSICS python examples/heat_margin.py` after installation.
For #7 registration 8229800572, `source_margin.bracket` minimizes
the largest relative held error or, given a relative budget, the L1
distance from the deposited fractions. Every active column has
nonnegative mass. Interpret raw as binary64 values normalized by
their exact sum. The upper endpoint is a rational string from this
single witness. A positive lower endpoint has a source_separator
certificate with bands rounded outwards. Training tolerance is 1e−9.
Unresolved returns no assertion about feasibility.

Across eight inputs the fixed-table minimum worst errors fall within
3.0965–3.2588% at eight cells and 0.2582–0.5726% at twelve. Each bracket
is about 1e−6 wide in fractional units. At twelve cells meeting 1%
requires L1 distance in the range 0.22898–0.24847 across inputs
(individual widths at most 0.000101). The displacement counts both
removed and added power. Replay of these near-boundary witnesses in
Physics passes only 2/8, with worst error 1.00128% rounded up.
Minimum-error witnesses pass 8/8 at twelve cells and 0/8 at eight.

归一化后按有理数核验共同热源及各项约束。即使所有有效留出参与优化，
八格最小最大误差仍超过 3%。十二格可以低于 1%，但追求最少移动功率
的边界解有六组在独立数值复算中超限。区间只针对固定表，不能用于
断言实际热传导精度或留出预测成功。

### Numerical temperature offset / 温升数值基准

Run `PYTHONPATH=$PHYSICS python examples/bath_replay.py` on the same
Physics revision and 24 witnesses (#7 comment 8229865440). Constant
conductivity and a single prescribed bath make the exact steady rise
independent of a uniform additive offset. Physics requires a positive
bath and rejects the zero input. One kelvin here is only a numerical
reference, without any prediction about cryogenic materials.

For cubic cells in x-fastest order and the z-min bath,
`thermal_residual.budget` contracts the dimensionless Laplacian L,
returned rise t, supplied power p and observation column v. With N cells,
edge conductance g and dimensionless eigenvalue λ, report in K

    source    = vᵀ p / (g λ N)
    residual  = vᵀ (g L t − p) / (g λ N)
    basis     = vᵀ (λ t − L t) / (λ N)
    reduction = reported − vᵀ t / N.

Integer scaling and rational arithmetic precede final float conversion.
Residual includes assembly, solve, output and prior subtraction errors.
It cannot identify an internal solver operation.

For minimum-movement witnesses at 300 K the largest residual contribution
is 4.38e−16 K rounded up. Basis and reduction terms are each below
1.1e−21 K. Subtracting the zero-load 300 K solution leaves 2/8 passing.
At 1 K the residual contribution stays below 1.54e−18 K and 8/8 pass.
The minimum-error controls still give 0/8 and 8/8 on eight and twelve cells.

仅对常导热和单一恒温边界比较数值基准。零基准被接口拒绝。十二格
最少移动量方案在 300 K 下仍有六组超限，主要误差位于离散方程残差项。
不把改变数值基准后的结果当作原失败已修复，也不外推至温变材料。

### Uniform cell sources / 格内连续热源

Run `PYTHONPATH=$PHYSICS python examples/heat_support.py` for #7
registration 8230479387 and Physics e336002fc5dfa9262f8a07110fe727767bd56f8b.
For a box of full widths d, each separable mode at its center is
multiplied by the product of sin(kᵢ dᵢ/2)/(kᵢ dᵢ/2), with limit one.
Use `thermal_modes.project(..., widths_m=[dx,dy,dz])` for the continuum
or supply one triple per point. power_W is integrated watts per box.
In match and envelope widths apply to receiving centers only. Use
consistent observations when calling envelope. Allow eight length ulps
of face contact roundoff. The discrete operator still takes total cell
powers. Box support may extend outside the optical sphere.

Fit only power, centroid and the six original modes on the deposited
support. The four-cell fits are numerically infeasible. The table gives
1% passes for continuum source / Physics at 300 K. The new modes are
003, 021, 201, 220, 121, 211. Absolute signals ≤1e−12 K or relative
optical shifts above 1e−4 are excluded. No held value enters fitting.

| Cells per side | Source | Training /46 | Old held /46 | New held /48 |
|---|---|---|---|---|
| 8 | point | 46 / 8 | 11 / 0 | 8 / 4 |
| 8 | uniform | 46 / 8 | 5 / 4 | 8 / 1 |
| 12 | point | 46 / 30 | 10 / 12 | 9 / 16 |
| 12 | uniform | 46 / 24 | 11 / 8 | 8 / 3 |

The signed errors map, smear, operator and solve sum to the discrepancy
at 300 K. They cover redistribution, replacing boxes by centers, changing
the Laplacian and numerical replay. Offset separately compares the 300 K
and 1 K solves. Both solves and the analytic discrete projection give the
same pass counts. HiGHS may choose different tied L1 minima. Each row
includes the nonzero powers to identify the actual witness.

合成算例在正沉积格内拟合常密度热源，允许支撑超出球面。八格在连续热核
下训练全过，离散热核下新留出仅过一项。改变温度数值基准没有改变通过
数。仅检验一种分片常密度及一次最小移动量求解，不能排除其他连续分布，
也不能把非唯一解的选择当成物理预测。

### Slab averages and truncation / 分层平均与热核截断

After installation run `PYTHONPATH=$PHYSICS python examples/heat_slab.py`
with the heat_support pin and inputs. Registration 8230557932 uses three
slabs at fractional depths [.30,.44], [.43,.57], [.56,.70] and first
minus third. All pass the optical refinement check. None enters fitting.

`os_photonics.thermal_slab.observe` averages over the whole cross section
of area A. With conductivity k, integration of the insulated side flux
gives the 1D Green function min(z,s)/(k A), where z is receiver and s is
source depth above the bath. Integrate over both extents. A point load
is permitted. The formula cannot recover a local hot spot.

For height H and total power P the sine series in normalized depths has
prefactor 2 P H/(k A) and denominator q² with q = π(j+1/2). A receiver
of fractional width d contributes at most 2/(q d) in absolute value.
The sum of (j+1/2)⁻³ from j=N is bounded by the integral of x⁻³ from N
by convexity. Thus the absolute tail is bounded by
2 P H/(k A π³ d N²) K. Add both bounds for the difference. This covers
series truncation only. No observed absolute discrepancy exceeded the
bound. Worst 4, 16, 64 term discrepancies relative to the optical
reference were below 3.30%, 0.108%, 0.00538% respectively.

Independent discrete replay applies min(z,s) to the cell centers and
averages piecewise constant temperatures with fractional slab overlap.
The largest discrepancy from 3D Physics at 300 K was below 2.89e−15 K.
Each matched configuration passed all 24 individual slab means in the
direct continuum and discrete evaluations. Difference passes at 1% were

| Cells | Source | Continuum | Four terms | Physics at 300 K and 1 K |
|---|---|---|---|---|
| 8 | point | 4/8 | 0/8 | 4/8 |
| 8 | uniform | 4/8 | 0/8 | 0/8 |
| 12 | point | 8/8 | 0/8 | 8/8 |
| 12 | uniform | 8/8 | 0/8 | 8/8 |

独立整截面观测显示各层均值达标时层差仍可能失准。四项正弦展开使所有
层差失败，十六和六十四项的层差通过数与解析积分相同。尾界只含模式截断，
没有覆盖浮点、光源、横向非均匀边界或测量误差。离散复算将格内温度视为
常量，均匀源的八格解析层差与离散结果仍有明显差别。

### Inside the sphere / 球内支撑

Use the heat_support pin. Registration 8230636176 adds a third receiver
to the eight and twelve cell fits. After installation, use a fresh file.

```sh
PYTHONPATH=$PHYSICS python examples/heat_inscribed.py > inscribed.jsonl
python -I examples/check_inscribed.py < inscribed.jsonl
```

`thermal_modes.inscribe` retains positive centers strictly inside a ball.
It redistributes omitted watts proportionally. For absolute center offsets
d in radius units, solve 3h²+2h∑dᵢ=1−d·d for positive h. This places
the farthest cube corner on the sphere. Shrink slightly and cap by the
original cell size. The reference changes, so L1 costs are only comparable
within a receiver. The resulting density need not fill the sphere.

Read each record in order of the first minus third slab contrast, then
003, 021, 201, 220, 121, 211. The NumPy reader recomputes moments by
factored Gauss integration. For slabs it integrates the product of the
two survival functions to obtain mean min(z,s). It checks training,
movement, reported values and decisions on the serialized witnesses.
It cannot verify the optical targets or certify LP optimality.

The table counts 1% passes for the initially selected continuum fit,
then modes with both passing and failing witnesses, and modes with
witnesses on opposite sides of ±1e−12 K. The last two columns use the
computed L1 minimum with numerical allowance 1e−9. Adding 1e−7 to that
budget gave the same counts. Intermediate witnesses can interpolate the
reference. Such witnesses use the held value and are not predictions.

| Cells | Support | Contrast /8 | Modes /48 | Mixed /48 | Opposite /48 |
|---|---|---|---|---|---|
| 8 | point | 4 | 8 | 16 | 10 |
| 8 | full cube | 4 | 8 | 24 | 11 |
| 8 | interior | 8 | 9 | 11 | 2 |
| 12 | point | 8 | 9 | 20 | 7 |
| 12 | full cube | 8 | 8 | 16 | 9 |
| 12 | interior | 8 | 12 | 10 | 2 |

No mixed contrast witnesses were found at those budgets. With no
movement limit, all eight twelve-cell interior contrasts have both
outcomes. For the first harmonic set with second weights, x orientation
and eight cells, interior 121 has reference −1.272e−10 K and numerical
endpoint witnesses near −3.167e−10 and +1.710e−11 K.

球内缩格后，层差通过并不保证新模式的符号可靠。原两类支撑作独立对照。
近最优解的差异只证明容差内存在不同见证，没有证明严格最小值并列。无
见证时不作排除结论。层差与六项均按连续热核复算，不代替三维离散检验。

### Exact ties on a fixed support / 固定支撑上的严格并列解

Run `python -I examples/heat_twins.py` after installation for registration
8230720184. This separate synthetic control uses 1 pW in 16 equal cubes
of side R/8 inside the sphere. Their centers have x,z = ±R/4 and
y = ±R/4 or ±R/2. Fractions below are in units of 1/32. Start each
cube at 2. Set the lower eight to 1 and upper eight to 3. The new
centroid is R/8 above the center. Since |z|=R/4 on these centers,
the fractional L1 change must be at least (R/8)/(R/4) = 1/2.

On the upper eight add sign(x) on the inner y pair and subtract it
on the outer pair, or reverse both changes. Each upper weight remains
at least 2. Both alternatives still attain the lower bound. For the
six training modes, even x orders cancel by x symmetry. Mode 100
cancels between y radii and 110 cancels by y symmetry. The same
symmetries preserve the first moments. The z distribution is unchanged.
Identical cube widths give the same integration factor at all sites.

Mode 121 instead acquires a factor proportional to
±sin(π/16) [cos(π/8) − cos(π/4)] sin(27π/32).
The predicted rises are ±6.1100e−11 K. Mode 211 remains zero and
the slab contrast stays at −2.8353e−7 K. The sign concerns a signed
projection of positive temperature rises.

固定十六个等宽球内热源时，质心给出严格移动量下界。两组分配都取到
下界且满足完全相同的训练约束，仍允许 121 投影反号。211 与层差不能
区分它们。这是另造的解析对照，原光学拟合仅有数值并列证据。

### Distinguishing the ties / 区分并列热源

After installation run `python examples/heat_readout.py` for #7
registration 8230858384. Take the right minus left mean rise in
the middle quarter of y at two depths, the cold and insulated end
quarters of the cube. These are four disjoint volume averages. A
full-width y control gives less than 3.18e−22 K absolute contrast.
No temperature measurement or instrument resolution is assumed.

`thermal_receiver.response` gives K/W for uniform source boxes and mean
receiver temperatures in a cube with one isothermal bottom and insulated
other faces. Supply bounds in meters from the bottom corner. Every pair
must have a positive depth gap. For normalized depths u < v and lateral
frequency q = π hypot(m,n), the vertical factor is

    sinh(q u) cosh(q (1−v)) / (q cosh(q)).

Use u at zero frequency. Average both depths analytically and scale
by 1/(k L). The lateral cosines contribute at most four including
normalization. Each shell max(m,n)=j has 2j+1 terms. For fractional
gap g the omitted shells j≥N contribute at most
12 exp(−πNg) / (π k L (1−exp(−πg))) K/W. This bounds truncation alone.

On the fixed sixteen cubes, differences and 121 are odd in x and even
in y. That sector has two y radii times two depths. The x centroid
and 100 constraints force the sum over radii to vanish separately at
each depth, since the sine factors differ. The two remaining patterns
are the inner-minus-outer signs of heat_twins in each layer. Using the
64-term-per-axis matrix gives condition number 2.05 and reconstruction

    T121 ≈ 0.18736570 ΔT_cold + 0.03949945 ΔT_insulated.

The unrounded formula was checked on the full row space modulo those
two constraints. For 1 pW the residual is below 1.19e−23 K, and the
propagated truncation bound below 2.42e−21 K on the seven inputs.
This fit uses the analytic forward model. The independent check uses
cell-centered finite-volume eigenvectors and eigenvalues on aligned
64³ and 128³ meshes with the same readout weights. Among six resolved
inputs the largest relative errors were 0.428% and 0.106% rounded up.
The symmetric control remains unresolved.

For each region allow absolute error e. Add e times the sum of absolute
readout coefficients (about 0.45373), the propagated 64-term tail and
the observed reconstruction residual. Under the synthetic continuum
model, e = 1e−14 and 1e−12 K each preserve 1% in all six cases. At
1e−10 K all six retain sign but none guarantees 1%. At 1e−8 K no sign
is guaranteed. This excludes unknown geometry, calibration, model error
and floating-point bounds.

四个分区均温形成两组左右差，能区分十六个固定热源上的并列分配。整宽
对照与原整截面层差均不能提供此信息。独立离散算子复核保留同一组权重，
不从上层扰动推断下层。精度要求依赖假设的绝对测温误差和已知训练约束。
不外推到更一般的连续热源，也未证实仪器具备这样的分辨率。

### Testing the readout on larger supports / 更大支撑的读出反例

Use the inscribed.jsonl above and run
`python examples/heat_transfer_readout.py < inscribed.jsonl`
with NumPy and SciPy. Registration 8230933844 covers four opposite-sign
interior pairs at the original numerical movement budget. To maintain
a positive gap use the outer eighths in depth. Exchange x,y for 211.
Each test uses all four region means, with a common absolute error limit
per region. The geometry differs from the sixteen-cube example.

| Limit (K) | Separated original pairs /4 | Opposite alternatives found /8 |
|---|---|---|
| 1e−14 | 4 | 2 |
| 1e−12 | 4 | 2 |
| 1e−10 | 4 | 4 |
| 1e−8 | 0 | 8 |

The pair test requires one mean gap above twice the limit plus both
64-term tails. Then take each endpoint as the nominal readings and
search again over training-compatible power vectors. A witness must
differ by at most one limit including both tails in every region.
The script retains the powers and rechecks the projections with project
and the receivers at 80 terms. All 16 returned alternatives across
budgets passed that refinement. These are numerical witnesses under
the training and movement tolerances. Failure to find one proves no
exclusion. The test uses synthetic means without measurement noise draws.

At 1e−14 K for the first harmonic set, second weights, z direction and
twelve cells, the positive 211 endpoint +1.545e−10 K admits −1.956e−10 K.
The other tight counterexample also concerns 211. Additional independent
regions or different boundary conditions might distinguish these sources.

已知成对候选的读数区间互斥时，重新搜索整个数值可行集仍能找到反号
解。这里的误差限包括两个候选的级数截断界，不包含浮点与标定误差。
不得把固定十六支撑的可辨识性推广到较大支撑。

### Side regions and fixed-table certificates / 两翼读出与定表证明

Run `python examples/heat_wings.py < inscribed.jsonl` after installation
(NumPy and SciPy, registration 8231710207). Keep all four previous
receivers. Add [0,.375] and [.625,1] on the short transverse coordinate
of each receiver, with the same depths. All twelve readings use the
same power vector. The twelve-cell cases were reserved for transfer.

| Per-region limit (K) | Sign with 4 regions /8 | Sign with 12 regions /8 | Of those, twelve-cell signs /4 |
|---|---|---|---|
| 1e−14 | 6 | 8 | 4 |
| 1e−12 | 6 | 8 | 4 |
| 1e−10 | 4 | 7 | 4 |
| 1e−8 | 0 | 0 | 0 |

Every remaining endpoint admits an opposite sign larger than 1e−12 K
in magnitude. The script retains the new powers, the 80-term numerical
check, and the 64-term certificate table. For a separate check pass
the table as keyword arguments to `source_separator.verify` along with
the reported weights and adjustment. A positive rational gap excludes
all signed projections ≤1e−12 K within the table constraints.

`os_photonics.readout_sign.certify` takes dimensionless training rows,
targets and tolerance, baseline fractions and L1 limit, a detector
matrix in K for the entire power on each column, nonnegative truncation
bounds in K, nominal reference fractions, per-reading difference budget,
projection row oriented toward the desired sign and weak threshold in K.
For normalized alternatives the maximum tail coefficient in each row
bounds the unknown truncation. Add the nominal weighted tail and budget,
round outwards, then search for a separating combination. A missing
separator alone gives no conclusion. Check nonempty feasibility too.
`replay` takes the table as problem, candidate fractions, training row
count as rows, reference, tails_K and budget_K. It normalizes candidate
mass exactly, checks training bands, movement and the sum of actual
weighted tails plus discrepancy, and returns rational signed projection
and worst discrepancy. Both nominal and opposite candidates are checked.

合成十二区在 1e−12 K 时排除旧四区的两项反例。1e−10 K 时八格仍有
一个反号解，1e−8 K 时全部歧义。读出预算约束两种预测之差，若两个
独立预测各有测量误差，比较时需处理两边误差。训练和移动容差各
1e−9。仅对给定二进制浮点表、单位质量和所给尾界作有理复核。构造表
的舍入、材料与位置误差、真实仪器分辨率均未认证。原八格留出 0/46
仍保留。

### Delayed readings / 异时关断读出

With the same inscribed.jsonl input run
`python examples/heat_cooling.py < inscribed.jsonl`. Registration
8231788117 keeps the four original regions. Turn steady heating off
at zero and assume constant volumetric heat capacity C = 1e6 J/(m³ K).
Use the same source fractions at every delay. Dimensionless time
θ = k t/(C L²) uses conductivity k = 1 W/(m K) and side L = 568.32 nm.

`os_photonics.cooling_receiver.response` takes the steady box geometry,
capacity_J_m3K and positive time_s. For each triple i,j,l ≥ 0 use
cosines laterally, sine at l+½ in depth, and the product of source
and receiver box averages. The normalization is two per nonconstant
axis. Multiply by exp(−θ Q)/(k L Q), Q = π²(i²+j²+(l+½)²). Shell
max(i,j,l)=m ≥ 1 has at most 7m² terms and Q ≥ π²m². The tail starting
at order N is bounded by

    56 exp(−θ π² N²) / (π² k L (1−exp(−θ π² (2N+1)))).

This permits overlapping regions at positive delay. At θ=0 use the
previous depth-separated Green function. The cooling comparison uses
32 terms per axis and rechecks alternatives at 40. The independent
test propagates a full-width slab's steady mean-minimum profile by
Gaussian images with odd and even boundary reflections. All nine
means, including three with overlap, agree within 1.64e−9 K/W.

Sign exclusions out of eight endpoints, per-reading budget in K

| θ | 1e−14 | 1e−12 | 1e−10 | 1e−8 |
|---|---|---|---|---|
| 0 | 6 | 6 | 4 | 0 |
| .004 | 6 | 6 | 4 | 0 |
| .012 | 8 | 7 | 3 | 0 |
| .032 | 2 | 1 | 1 | 0 |
| three delays | 8 | 8 | 5 | 0 |
| steady and three delays | 8 | 8 | 5 | 0 |

Two single-delay rows each have one unresolved twelve-cell 211 case,
at (.004,1e−10) and (.032,1e−12). All other non-exclusions have opposite
witnesses. The joint twelve-cell holdouts give 4,4,2,0 signs. Numerical
trial points can miss a limit after normalization. Keep the rejected
trials (seven exact readout failures and one weak or unrefined trial)
and retry with 99% and 90% of the search radius. The scoring budget
stays fixed. Read the outer status for the exact-table conclusion.

四区三时刻共享热源，1e−12 K 时八端点均排除反号与弱值。放宽至
1e−10 K 时仍有三个反号，增加稳态读数也未消除。两个单时刻未决项
保留。模型假设瞬时关断、无曝光展宽、热参量和时钟已知，不含实测，
也不保证任意热源形状。尾界不计浮点舍入。

### Resolving the two individual delays / 单时刻未决复核

Run `python examples/heat_minimum.py < inscribed.jsonl` (registration
8231848495). Keep the original tables and limits. Search all training
bands and the movement tolerance together, instead of asking the
primal solver to hit the central training values. The six cases use
the same two positive 211 endpoints and their adjacent budgets.

`source_minimum.minimize(**problem)` minimizes the final row c of a
readout_sign table over the other rows A. The final band's endpoints
are ignored. The returned fractions are tentative. To replay the lower
bound call `source_minimum.lower(**problem, weights=w, adjustment=z)`.
Fix w = (y,−1). For every feasible unit-mass x with base b and L1
limit d, the minimum possible y·Ax over the measurement bands minus

    max_j (y·A[:,j] − c[j] − z[j]) + z·b + d max_j |z[j]|

is a lower bound on c·x. The existing exact separator verifies this
expression by setting the last band to [0,0]. Any y,z work for validity.
The numerical solver supplies a useful choice. For upper bounds clip
negative fractions to zero, then use readout_sign.replay to normalize
and check both actual tails. Each first trial exceeded movement after
normalization. Shrinking search bands by a fraction 1e−6 and reserving
1e−11 of L1 movement gave six feasible trials. All original constraints
remain in force. The largest bracket width is below 9.44e−17 K.

| θ | Limit (K) | Outward rounded minimum bracket (K) |
|---|---|---|
| .004 | 1e−10 | [−2.479538, −2.479536] × 10⁻¹⁰ |
| .032 | 1e−12 | [−3.38448, −3.38432] × 10⁻¹³ |

第一项出现强反号。第二项存在负值，但其绝对值达不到 1e−12 K。
可排除超过该阈值的反号，不能确认正号。四项相邻预算复验与旧判据
一致。保留原两项未决记录。结论仅适用于固定表和所列热源支撑，
不包含构表舍入或真实测量误差。

### Clock sensitivity / 时钟偏差

Run `python examples/heat_clock.py < inscribed.jsonl` for registration
8231907593. Keep the nominal synthetic reference readings and 1e−12 K
budget. Allow the competing source a clock scale 1+δ. Compare one
shared scale with three independent scales (one per delay).

For `cooling_receiver.response` set clock_radius = r in (0,1).
For |δ| ≤ r add δ times clock_slope_K_W to the nominal response.
Bound the residual with δ² times clock_quadratic_K_W plus
clock_tail_K_W. For each retained mode multiply its nominal term
by −θQ for the slope. Bound the quadratic coefficient by half the
absolute term at θ(1−r) times (θQ)². Use the earliest time for the
omitted shells too. This is a truncation model without floating
point guarantees. The script uses r=.001 for all remainder bounds.

Fix the nominal separator weights y. For the clock slope matrix B
bound |y B x| with two source_minimum lower bounds of opposite signs
over the training and movement constraints. Charge the worst column
roundoff when exporting the weighted row. For independent delays
sum three separate bounds. Subtract this linear cost times the drift
radius and a conservative sum of absolute weighted quadratic and tail
bounds from the nominal rational gap. This keeps the original tails
charged too. Positive gaps exclude all weak and reversed projections.

| Drift radius | 1e−7 | 1e−6 | 1e−5 | 1e−4 | 1e−3 |
|---|---|---|---|---|---|
| Shared /8 | 8 | 8 | 8 | 7 | 1 |
| Independent /8 | 8 | 8 | 8 | 7 | 1 |
| Twelve-cell holdout, either /4 | 4 | 4 | 4 | 3 | 0 |

共钟允许线性项抵消，但此处两组排除数量相同。40 阶直接核验各半宽
两端点时，浮点结果超过余项的最大差约 3.03e−20 K，在另设的
1e−18 K 比较容差内。固定表排除不包含该舍入误差。未能排除时仍
未决，未证明存在反号。仅标称参考、固定权重，不含读出积分时间、
未知触发零点和热源关断过渡。

### Refit across clock scales / 联合重求分离器

Run `python examples/heat_clock_hull.py < inscribed.jsonl` for
registration 8231961857. Refit the separating weights separately for
each reference and radius. For either radius (1e−4, 1e−3) and either
clock model all eight endpoints now exclude weak or opposite signals
on the given tables. Keep the earlier 7/8 and 1/8 fixed-weight counts.
The reference readings still use the nominal delays.

`source_hull.separate(vertices, bands, base, limit)` takes keyword
arguments. Each vertex is a full matrix with one row per constraint
and one column per source. For the affine part of clock uncertainty,
the vertices correspond to the two extreme common offsets or the eight
combinations of independent extreme offsets. Inflate the detector bands
by the same quadratic and earliest-time tail bounds as above plus
rounding of the affine corner matrices and a 1e−18 K sensitivity margin.
This margin does not certify floating point evaluation.

Let y be one row of separating weights. For each vertex A, use
source_separator.verify to show y A x is strictly below the minimum
weighted reading allowed by the bands, for all unit-mass nonnegative x
satisfying the L1 limit. The auxiliary movement adjustment can vary
across vertices. With y fixed, the inequality survives every convex
combination. Using unrelated weights would fail for a one-row example
with vertices [−1,−2] and [1,2] and reading zero. Both vertices exclude
zero separately but their midpoint is identically zero.

逐顶点使用同一组权重并有理复核。允许移动的热源仍须满足训练带和
原移动预算。两档时钟漂移均排除八个端点的反号和弱值，含十二格留出
四个端点。权重取决于标称观测，未给出适用于任意源的统一读出器。
若未找到共同权重，不能据此推断存在反号。

### Finite exposure / 有限曝光

Use the installed [cooling receiver](cooling_receiver.md) and rerun
`python examples/heat_exposure.py < inscribed.jsonl` from the checkout.
Registration 8232022158 uses the three earlier delays as start times
with no clock error. Widths use the same dimensionless time units.
Require all twelve readings within 1e−12 K for each endpoint.

| Width | Start worst error K | Midpoint worst error K | Integrated signs /8 |
|---|---|---|---|
| .001 | 8.584e−9 | 3.450e−11 | 8 |
| .008 | 6.972e−8 | 2.573e−9 | 8 |
| .024 | 2.131e−7 | 1.558e−8 | 8 |

Start and midpoint each cover 0/8 at all three widths. The table rounds
worst absolute discrepancies up, including both series tails. The 40-term
recheck of reference readings differs from the 32-term result by less
than 9e−22 K including tails. A separate 27-case slab check integrating
Gaussian images over time agrees within 1.75e−9 K/W.

起点和中点代替整窗平均均为 0/24。按各模衰减率积分后，重新反演
三个时窗共用的热源，固定表上排除反号与弱值 24/24。仅适用于已知
开窗时间、矩形曝光和给定热参量，未校验真实读出链。

### Trigger and gate errors / 触发零点和窗宽

Run `python examples/heat_trigger.py < inscribed.jsonl` for registration
8232074958. The nominal width W is .008 at all three earlier starts T.
For a competing source, allow a common additive start error bounded
by u and a separate common width error bounded by v = 2u. Times are
dimensionless. Keep the nominal reference, training and movement
limits and the 1e−12 K readout budget.

For a mean response A(T,W) and instantaneous response F, the width
slope is (F(T+W)−A(T,W))/W. The start slope is the previous fractional
clock slope divided by T. At integration fraction s in [0,1] the
earliest time is T−u+s(W−v). Bound the quadratic remainder mode by
mode there with an additional 0.1% shift of the earliest start toward
zero. Multiply the fractional quadratic coefficients by
((u+v)/(T−u))². Include the earliest tail, nominal tails, rounding
of affine vertices and the extra 1e−18 K sensitivity allowance.
Use one separator for all four vertices per reference and radius.
An independent approximation keeps W and moves the start to preserve
the actual midpoint. Compare it directly at 40 terms per axis.

| u | Excluded /8 | Twelve-cell excluded /4 | Equal midpoint within 1e−12 K /8 | Worst midpoint error K |
|---|---|---|---|---|
| 1e−6 | 8 | 4 | 2 | 1.264e−12 |
| 1e−5 | 8 | 4 | 0 | 1.265e−11 |
| 1e−4 | 2 | 0 | 0 | 1.279e−10 |

The four-corner 40-term comparisons lie within the 32-term Taylor
allowances. The six remaining wide-window cases are unresolved.

时零与宽度分别变化但所有观测共享相同偏差。最大半宽下仅排除两个
端点，十二格留出四个均未决。中点位置相同并不能替代窗宽信息。
保留固定表和理想盒形曝光限制，不据此推断仪器分辨率。

### Second-order joint gate uncertainty / 二阶联合时窗

Run `python examples/heat_quadratic.py < inscribed.jsonl` for
registration 8232129445. Keep the widest trigger and width box and
the previous limits. For the rectangular mean A and instantaneous F,
write e = T+W. The second derivatives are

    A_TT = (F′(e) − F′(T))/W
    A_TW = (F′(e) − A_T)/W
    A_WW = (F′(e) − 2 A_W)/W.

Transform the degree-two polynomial in the two scaled errors to
tensor Bernstein coefficients. In one variable on [−1,1], the
coefficients of x are (−1,0,1) and those of x² are (1,−1,1).
The nine matrices enclose the polynomial in their convex hull.
Use the same separation weights at all nine control points.

For a decay rate Q spend h = (T−u)/4 of the earliest start on
bounding Q exp(−h Q) by 1/(euler_number h). Use the previous
quadratic bound evaluated with the start shifted earlier by h,
multiply by (u+v)/(3 euler_number h) for the cubic remainder and
charge the earlier omitted tail. The 40-term direct results at all
four corners and (u/3,−v/2) fall within the bounds. This checks the
construction numerically, without certifying the floating-point table.

原一阶最宽档 2/8（十二格 0/4）不变。二阶共同分离达到 7/8，十二格
4/4。八格第一组谐波第二组权重 121 正端仍未决。差异说明原余项过宽
可能影响判别，并未证明未决端点存在反号。

### Subdivide the remaining timing box / 未决时窗分块

Run `python examples/heat_subdivide.py < inscribed.jsonl` for
registration 8232217824. This targets only the eight-cell x-axis 121
pair from the first harmonic set with the second weights. Bisect the
trigger and width intervals about zero, keeping the full union. For
each subrectangle, recenter the competing response and its derivatives
and remainder at the new local timing. Keep the reference readings
at the original nominal delays and width. Check the local center at
40 terms. All four local separators must succeed per endpoint.

Both the positive endpoint left unresolved above and its negative
control pass all four subrectangles. This is a targeted follow-up.
The single-box 7/8 and earlier 2/8 results remain unchanged.

只复核原未决正端及其负端对照。局部二阶展开各自限制备选时间参数，
不移动标称读数。两端各四个子块全排除反号及弱值。该复核是针对已知
难例的后续分析，并非新的盲测。原有支撑和固定表限制仍适用。

### Internal profiles / 支撑内部密度

Run `python examples/heat_profile.py < inscribed.jsonl` for registration
8232254685. Keep each nominal reading on the original uniform support
with width .008 in dimensionless time. A competing source may place
a common fraction of every cube's power in a concentric cube with
half the original side length, leaving the rest uniform on the full
cube. Keep the L1 limit on total powers per site. This does not
penalize rearrangement within a site.

The training, detector and projection columns are affine in the common
fraction. Test their two endpoint matrices with a single separator,
retaining both 32-term tails. With training alone the other original
endpoint still gives an opposite witness in all eight cases. With
the twelve measurements and a 1e−12 K budget all eight exclude weak
and opposite projections, including four twelve-cell holdouts. No
additional witness search was needed. Directly shrinking the nominal
sources without changing powers misses training and readout in all
eight cases. Peak readout discrepancies are 2.34e−9 to 3.68e−9 K.

各格热功率不变时，缩小均匀热源会改变观测。允许重新分配功率和改变
全体格子共用的混合比例，仍能排除八个端点的反号及弱值。此处固定时钟，
不覆盖各格独立混合、连续变化的立方体宽度或任意密度。

### Independent profiles / 各格独立混合

Run `python examples/heat_grouped.py < inscribed.jsonl` (registration
8232302579). Use the same two support shapes as above but permit an
independent split at every site. `source_minimum.minimize`,
`source_minimum.lower` and `readout_sign.replay` accept profiles=2.
Concatenate the full and half-width columns in matching site order.
Supply one baseline fraction and one movement adjustment per site.
The LP sums both profiles before measuring L1 redistribution. For
the rational lower bound, repeat the same adjustment in both blocks,
so the support penalty depends only on site totals. For replay, clip
negative trial fractions to zero and normalize exactly before summing.

Seven endpoints retain their sign. One twelve-cell 211 case with
harmonics (−2,1,2), weights (1,.25i,.7) and z axis has a nominal
−9.40398e−11 K and an admissible +1.26021e−11 K. The half-width
profile receives 61.74% of the alternative power. The 40-term check
gives a maximum discrepancy including both tails of 9.999991e−13 K
rounded up. This is very close to the 1e−12 K budget. The first
numerical trials missed movement seven times and training once.
With the smaller search region of the previous minimum replay, all
eight signed brackets have width below 1.43e−17 K.

每格独立混合时，八格四项均排除反号和弱值，十二格仅三项排除。余下
一项有反号见证，复算差接近预算。此前共同混合的 8/8 不代表这里的
可辨性。移动预算不约束格内密度，仍限于两个固定形状、已知时钟和
给定数值表。未包括构表舍入。

### Error budget needed for reversal / 反号所需预算

Run `python examples/heat_budget.py < inscribed.jsonl` (registration
8232361155). Keep both twelve-cell 211 endpoints of the preceding
counterexample and the same independent profile model. Minimize the
uniform absolute discrepancy required to admit a signed projection
at or below each specified threshold. Orient the projection toward
the reference endpoint first. The negative threshold tests reversal.

Use `readout_budget.search` with a zero-budget table containing both
tails and the final signed projection band. The LP adds one slack
variable, in scaled temperature units, to every detector band.
The detector weights' L1 norm multiplies each kelvin of additional
budget in the separator. Thus a positive rational gap at zero budget,
divided by this norm, gives a lower bound. Replay with
`readout_budget.bound`. The upper bound requires a feasible source
strictly below threshold. Normalize its nonnegative fractions exactly
and take the larger discrepancy including tails from the 32- and
40-term tables. A loose argument to replay permits reading back
the discrepancy, which becomes the actual candidate budget.

| Nominal sign | Threshold (K) | Outward rounded bracket (K) |
|---|---|---|
| negative | +1e−12 | [1.63996, 1.64041] × 10⁻¹³ |
| negative | −1e−12 | [2.58938, 2.58987] × 10⁻¹³ |
| positive | +1e−12 | [3.23741, 3.23743] × 10⁻¹¹ |
| positive | −1e−12 | [3.26414, 3.26416] × 10⁻¹¹ |

四个初次最优候选经归一化后都超出移动限制。缩小搜索域并在投影上
预留余量后四项均有可行见证，最大上下界宽度低于 1.34e−16 K。
原负端在不到 2.59e−13 K 就可强反号，原正端需要超过 3.26e−11 K。
仍采用 1e−12 K 判定上一节结果。这仅是同一合成算例的定向分析，
不包含仪器误差或构表舍入。

### One extra measurement / 单条补充读数

Run `python examples/heat_single.py < inscribed.jsonl` (registration
8232413271). Add only the fifth region from heat_wings.boxes, at
the cold end on one lateral wing, with the same x,y exchange for
211. Try a single extra reading at each of the three existing start
times with the original width .008. For the old 211 opposite witness,
the extra reading disagrees by 1.427e−10, 1.407e−10 or 1.129e−10 K
respectively (rounded up with 40-term tails). All exceed 1e−12 K.

After reoptimizing the independent profiles, every one-reading
choice still admits a 211 reversal of about +1.26021e−11 K. The other
seven endpoints keep their sign in each test. The recalculated
alternatives match the thirteenth reading and the original twelve
within budget. Each has its own source distribution. First trials
missed movement 23 times and training once before retrying under
tighter search limits. Maximum bracket width is below 1.43e−17 K.

单次补测可排除旧见证，重新分配后每个起点仍有反号解。各自允许
不同分配，不能推出三个新读数同时允许反号。旧失败保留，十二格
仅三项排除。仅合成定表且已知难例，未作新的盲测。

### Opposite wings / 镜面对称补测

Run `python examples/heat_mirror.py < inscribed.jsonl` for registration
8232452783. Refit one common source across the original twelve readings
and all added measurements in each schedule. Focus on the twelve-cell
211 pair from the preceding counterexample. Regions 5 and 9 are the
two transverse wings on the same half of the cold end. Regions 6 and
10 add the other half. Use one-based region numbers after the x,y
exchange. The first start is .004 and all widths are .008.

| Additional regions | Starts | Extra readings | Minimum oriented signal, negative endpoint (K, approximate) |
|---|---|---|---|
| 5 | all | 3 | −1.26021e−11 |
| 5,9 | first | 2 | +4.65556e−11 |
| 5,9 | all | 6 | +5.04873e−11 |
| 5,6,9,10 | first | 4 | +4.70706e−11 |
| 5,6,9,10 | all | 12 | +6.38206e−11 |
| 5 through 12 | all | 24 | +7.74603e−11 |

Three delays on one wing leave a feasible reversal. Adding two mirrored
measurements at the first delay excludes it in this model. The positive
control retains sign throughout. All twelve initial trials exceeded
movement. After searching inside the limits, all bracket widths are
below 1.40e−17 K with the same rational replay and 40-term checks.

同一翼的三个时刻共用一个热源仍有反号见证。首时刻镜面对称两翼
读数即可排除这个已知难例的反号和弱值。仅对冻结模型、独立格内
混合、精确时钟与固定表成立，不声称全局最少测点或真实可测。

### Return to the optical source / 换回光学热源

Use inscribed.jsonl and the same read-only Physics checkout as above.
Install OS Photonics and run
`PYTHONPATH=$PHYSICS python examples/heat_observed.py < inscribed.jsonl`
(registration 8232499944). Keep the twelve earlier readings and two
mirrored measurements at .004. Replace the nominal endpoint readings
by cooling the optical heat quadrature points directly. Test whether
any source with the two independent site profiles can match the new
data, allowing either sign. The x-axis case was held out. Its first
weights are .5−.5i, 1+.3i, .6 with harmonics (−1,0,1). Use the
preceding (−2,1,2) example for z.

`os_photonics.cooling_points.observe` accepts points_m in [0,L]³ and
integrated power_W per point. Supply receiver boxes and thermal
parameters as in cooling_receiver and gates as (start, duration)
pairs in seconds. It accumulates source moments before applying the
gate filters and integrates receiver modes by endpoint differences.
Avoid extremely narrow receivers where those differences cancel.
Outputs rise_K and tail_K have one row per gate, one column per box.
Independent comparisons use shrinking source boxes.

| Axis | Cells per side | Minimum uniform discrepancy K, approximate |
|---|---|---|
| z | 8 | 1.73724e−9 |
| z | 12 | 2.82330e−10 |
| x | 8 | 1.37027e−8 |
| x | 12 | 8.73376e−11 |

The two optical quadratures differ by at most 1.20e−19 K and thermal
orders 32 and 40 by at most 2.77e−22 K including tails. The rational
fixed-table lower bounds all exceed 1e−12 K. The first normalized
trials violate movement twice and training twice. Tighter searches
return upper bounds within 1.37e−17 K of the lower bounds. These are
discrete comparisons with synthetic optical data. No physical
accuracy guarantee follows from small inter-order differences.

保留原训练和格间移动约束，即使不要求符号一致，四个固定支撑算例
均无法解释光学积分点产生的十四个合成读数。原端点可分不表示该
支撑能替代光学热源。不能将排除全部候选算成符号可辨。仍需分离
支撑限制、移动预算、训练和数值误差。

### Separate the restrictions / 分离不相容来源

Repeat the preceding command with `--controls` appended to the script
name (registration 8232568169). Each control keeps unit mass, the two
profile blocks and all fourteen measurements. To omit the movement
constraint use a radius covering the entire simplex. To omit training
remove the centroid and modal bands. Compare against the original
problem included in each output record.

| Axis and grid | Original (K) | No movement cap (K) | No training (K) | Neither (K) |
|---|---|---|---|---|
| z, 8 | 1.737e−9 | 1.722e−9 | 5.069e−10 | 2.352e−10 |
| z, 12 | 2.823e−10 | ≤5e−21 | 8.801e−11 | ≤8e−21 |
| x, 8 | 1.370e−8 | 1.040e−9 | 1.022e−9 | 1.932e−10 |
| x, 12 | 8.734e−11 | ≤5e−21 | ≤8e−21 | ≤8e−21 |

Entries show approximate minimum discrepancies or feasible upper
bounds in kelvin. The largest bracket width is below 1.37e−17 K.
Without training or movement, even the best eight-cell mixture misses
the budget on both axes. The twelve-cell x case admits a witness
when removing either restriction separately. The twelve-cell z
case still fails when only training is removed.

八格即使只保留总量和支撑也达不到 1e−12 K。十二格单独去掉移动
限制后两个方向均有可行见证。单独去掉训练时只有 x 向可行。
这些结果用于解释冲突，原联合条件仍为 0/4。分组采用各自的重新
优化解，不说明某一解能同时满足各组条件。

### Required site movement / 匹配观测所需的格间移动

Run `PYTHONPATH=$PHYSICS python examples/heat_movement.py < inscribed.jsonl`
(registration 8232608859). Keep training and the fourteen optical
gate budgets. On each twelve-cell support minimize the L1 distance
of normalized site powers from the original baseline. Fractions of
the two profiles at a site count together.

Use `source_movement.search` on the constraint matrix and bands.
Its LP minimizes the sum of absolute site changes. To verify a lower
bound, `source_movement.lower` repeats the movement adjustment z on
all profiles and divides the positive rational separation gap at
zero movement by the infinity norm of z. A zero adjustment yields
only the trivial lower bound here. For an upper bound check each
candidate after exact normalization, including the 32- and 40-term
readings and both sides' tails.

| Axis | Original limit | Required L1 interval | Optical projection K | Outer projection interval K |
|---|---|---|---|---|
| x, 121 | .031282 | [.045608612, .045608614] | −1.27185e−10 | [−1.22631, −1.22472] × 10⁻¹⁰ |
| z, 211 | .065183 | [.100817948, .100817951] | 1.58477e−10 | [1.74600, 1.74760] × 10⁻¹⁰ |

The final column concerns a separate study allowing the unrounded
feasible movement plus 1e−7. Use rational lower bounds on both
orientations of the held projection. Every first trial missed
training upon normalization. The smaller search domains produced
feasible movement and projection witnesses. The optical projection
does not enter any fit.

匹配训练和十四项读数所需的最小移动量超过原限制。即使另设近最小
移动预算，两个留出投影的定表外界均保留符号但整体落在参考值 1%
范围之外。原联合 0/4 不改判。构表舍入、光学积分真误差和实际仪器
性能不在这些界内。

### Keep the optical position inside a cell / 保留格内光学位置

Use the same inscribed.jsonl, Physics checkout and installation as above
with NumPy. Registration [8232832490](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232832490).

```sh
python -I tests/ring_heat.py
PYTHONPATH=$PHYSICS python examples/heat_rings.py < inscribed.jsonl > rings.jsonl
```

Pass ring-major points_m and integrated power_W to
`os_photonics.ring_heat.reduce_rings` with azimuth (odd samples per
ring), count (new samples per ring) and method. Every block starts at
its own zero and spans one turn without repeating its endpoint. The
fourier rule evaluates the odd periodic interpolant at equally spaced
angles. For a difference d in turns its weights are sinc(Nd)/sinc(d)
with normalized sinc and N input angles. The nearest control takes
the closest original samples. Both scale by N/count then restore total
watts globally. Inspect raw_W before normalization. Nonpositive total
or any negative resampled power returns unresolved. No clipping.
Check the geometry separately, especially for irregular input. A
trigonometric interpolant can overshoot and thinning can alias modes.

The study changes the source representation. It keeps the optical
points inside the sphere for all thermal integrals and compares
trilinear deposits on **all** grid centers against the complete
53-angle rule for the movement check. This differs from changing
powers among the original inscribed boxes. Even the successful
reductions deposit about 0.66–2.20 pW on centers outside the sphere.
The grid is a mapping diagnostic only. None of these tests measures
temperature accuracy after replacing the points by those centers.

| Rule | Joint coverage of x,z on 8,12 | Largest gate discrepancy K including tails | Held 121 and 211 within 1% |
|---|---|---|---|
| nearest 9,17,27 | 0/12 | 4.54e−8 (upper rounding) | 0/6 |
| fourier 9 | 0/4 | 7.01e−13 | 2/2 |
| fourier 17 | 4/4 | 7.58e−18 | 2/2 |
| fourier 27 | 4/4 | 3.95e−21 | 2/2 |

The nine-angle Fourier rule misses normalized training by up to
1.02e−7 against 1e−9 and exceeds both twelve-cell movement limits.
The held modes and gates use point powers and do not depend on grid
size. No fit uses the held values. These comparisons to a synthetic
numerical reference give neither an inverse uniqueness result nor
an optical quadrature error bound.

按圆环顺序输入等角点，每点为积分瓦数。傅里叶方法同时插值位置和
功率，按全体总量重新归一。负功率返回未决。17 和 27 点时保留点源
位置可重现原十四窗与两个留出投影。9 点虽能满足窗读数，归一训练
仍失败。三线性沉积检查全网格，含球外中心。不能据此认定格中心
温度或原内接盒模型通过，原联合 0/4 保留。

### Different heating histories and asynchronous gates / 异时留出

With the preceding installation and SciPy for the independent image
integral, reproduce [registration B](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232894760).
Wait for the first command to finish before reading its reference.

```sh
PYTHONPATH=$PHYSICS python examples/heat_protocol.py < inscribed.jsonl > protocol.jsonl
PYTHONPATH=$PHYSICS python examples/heat_images.py protocol.jsonl < inscribed.jsonl
```

In cooling_points.observe pass history rows (near_s, far_s, multiplier)
to apply the same spatial power distribution from time −far_s to
−near_s, starting at bath temperature. Overlaps add. Omit history for
steady heating before zero. Optional offsets_s adds one nonnegative
delay per receiver to all start times. At decay rate λ multiply each
steady term by the sum of g exp(−λa)(1−exp(−λ(b−a))) for pulses (a,b,g).
The multiplier lies between zero and the sum of g. Delays only
decrease each absolute term. Use that sum times the original shell
bound and floor the leading exponential at exp(−700) to avoid
returning a spurious zero at late times. Floating point is excluded.

For the example only, express times in units of L²C/k. P uses (0,.045,1)
and Q combines (0,.006,.4) and (.011,.038,1.3). Gates are (.001,0),
(.003,.005), (.019,.013), with zero offsets or .0002 times the
zero-based receiver index. Columns 0–11 are simultaneous and 12–23
delayed. Orders 48 and 64 include tails on both sides. The largest
reference check is 6.77e−14 K or less. Across two directions, two
histories, three gates and 24 columns, the 17- and 27-angle reductions
each cover 288/288 within 1e−12 K. Nine angles cover 287/288. For x,
P, first gate, column 14, errors are 1.046e−12 and 1.006e−12 K.

The separate first-box check uses the full optical source. Integrate
Gaussian images over each axis by normal CDF differences. Translate
by twice the side, with alternating sign in depth, and subtract the
reflected image in depth only. Integrate over log age with the
pulse/exposure overlap weight. For 8 nodes and translations −2 to 2
the earliest P readings miss 1e−13 K on both axes (10/12 overall).
With 14 nodes and −3 to 3 all 12 agree within 1.98e−17 K. Images
beyond ten Gaussian standard deviations from the box are skipped.
This is independent thermal quadrature, without a certified image
remainder. The optical data are shared.

功率沿用同一空间分布。history 按距零时刻的近端秒数、远端秒数、
倍率给出，重叠相加，初始为浴温。offsets_s 为每区独立的非负秒数。
两组新协议均未用来调整光源。9 点的一项异步读数在两阶均超差。
镜像积分粗档 10/12，细档 12/12，仅检验同步首区。尾界只约束谱截断，
未包括光学离散、镜像截断、舍入及真实仪器误差。

## Reweighting several harmonics / 多谐波重加权

Use `saved = green_jones.nested_basis(harmonics=profiles, **settings)`
for a nonempty dictionary of integer windings to meridian index
functions. Use the settings of green_jones.basis without degrees.
Then `channels = green_jones.nested_weights(expansion=saved, weights=gains)`
scales every signed profile by its own complex gain. Pass this result to
green_jones.illuminate with degree 0, 1 or 2. Every nested profile must
meet the Green solver's checks. Recheck the final material for passivity
and the expansion for truncation sensitivity.

At degree two a pair j,k contributes to m=s+j+k for incident spin s.
Remove the smallest and largest remaining winding together. Every
removed pair involving the smallest has sum at most the sum of the
extremes. Every removed pair involving the largest has sum at least
that value. Equality selects the same pair. Thus the difference of
successive nested fields separates all removed unordered pairs by m,
including both interaction orders. For n profiles this takes ceil(n/2)
sets of standing waves. The argument is restricted to quadratic fields
in contrast. Powers formed from those fields can contain higher orders.

Run `python -I tests/jones_nested.py` and
`python benchmarks/jones_nested.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234542759).
It compares reused coefficients to fresh integrations of the same
truncation. It cannot validate the underlying field accuracy.

将绕向从小到大排列，每次一并移除两端。此步移除的无序对之和互异，
按末态角模分离相邻两次二阶复场的差，即可恢复各对贡献。n 个绕向
需向上取整 n/2 套驻波。各子集要能独立求解，重加权后应另查材料
被动性和截断误差。复用对照只验证相同截断下的系数。

### Five coupled profiles / 五项耦合

Run `python benchmarks/jones_multipath.py` for
[the five-winding comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234570102).
With windings −6, −3, 0, 3 and 6, the self control removes only
second-degree field products between distinct profiles. It retains
interference of first-degree fields when forming powers. Compare
two stress surfaces and two Green truncations with two collocation
truncations. Both methods meet the four endpoint tests on 12/12
phase windows. Nevertheless the maximum torque discrepancy is
3.62e−33 Nm for self and 1.01e−35 Nm or less for full. The smaller
sphere's peak force error is larger for full. These windows alone
cannot establish that coupling is negligible.

仅去掉不同绕向之间的二阶复场乘积，保留一次场之间的功率干涉。
完整和删项两组各 12 窗都通过，但删项后转矩峰值误差增大，小球
轴力则是完整方法峰值误差较大。不能据通过数推断可忽略耦合。

### Broken equatorial symmetry / 破坏赤道镜像

Run `python benchmarks/jones_odd.py`. Multiply the preceding five
index perturbations by 1 + 0.75 z/R. Use the same six phase windows,
including the 169 nm radius and 497 nm wavelength holdout. Compared
with iterative spherical collocation, the second-order nested Green
solution with this gradient meets all four endpoint tests on 12/12
windows. Omitting the gradient meets both power tests everywhere,
fails force and torque everywhere and reverses the axial sign on
4/12 windows. Peak discrepancies with the gradient are below
9.27e−30 N, 1.15e−35 Nm, 2.32e−20 W and 5.76e−24 W respectively.
Both approaches use spherical harmonics. These synthetic comparisons
leave the Cartesian voxel errors unresolved.

五项折射率扰动同乘 1 + 0.75 z/R，含新留出半径 169 nm、波长
497 nm。嵌套 Green 二阶解对照迭代球壳，12 窗四量双端全通过。
漏掉梯度时两个功率量仍全通过，轴力和转矩全失败，其中轴力
4 窗反号。两种算法均使用球谐展开，不能据此消除体素法的误差。

### Reference audit / 参考截断复核

Generate oblique.jsonl using the two-oblique-frame benchmark below.
Run `python benchmarks/jones_odd_audit.py <oblique.jsonl`.
At 178/473 nm, raising the collocation order from 15 to 17
(radial 18, polar 30, azimuth 61 at the higher order) changes
extrema by at most 5.17e−34 N, 2.15e−41 Nm, 1.49e−25 W and
3.05e−30 W. Vacuum integration at 2.4R with 32 by 65 nodes
agrees for force, torque and net power within 5.75e−34 N,
7.34e−41 Nm and 2.39e−24 W. The traction calculation uses
the same solved fields and does not check individual sidebands.
All 144 method-window outcomes remain unchanged.

178/473 nm 留出将球壳迭代从 15 阶提到 17 阶，再以 2.4R 应力面
复核轴力、转矩、净功率。应力面积分使用同一组已求场，不能
独立验证各侧带。144 项判定未变，原反号仍存在。

### Polar gradient on Cartesian sites / 体素中的极向梯度

[Endpoint transfer / 端点迁移](jones_gradient.md)

Run `python benchmarks/jones_odd_voxel.py >odd_voxel.jsonl` for
[the registered transfer](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235607258).
Use diameter counts 6, 7, 8 and two equivalent orientations. Each
control subtracts voxel quadratures of a baseline object and adds the
collocation quadratures of the same baseline before finding extrema.
The uniform baseline removes the entire perturbation. The even
baseline removes only the polar gradient.

| Method | Fz | Tz | Net | Other | All four |
| --- | ---: | ---: | ---: | ---: | ---: |
| Direct | 24 | 0 | 0 | 9 | 0 |
| Uniform | 47 | 1 | 0 | 36 | 0 |
| Even | 70 | 20 | 33 | 56 | 11 |

Counts are out of 72. The even baseline passes jointly in 2/36
at 142.08/532 nm and 9/36 at 169/497 nm. Uniform subtraction yields
nine negative sideband minima at the larger radius. Seven windows
give a definite opposite sign. Subtracting and adding powers need
not preserve a nonnegative quadratic form. These signed errors are
retained. The sampling check alone cannot certify field accuracy.

两种补偿都先减同格基线再加球壳基线，最后求相位窗极值。均匀
球基线删去整个扰动，偶项基线只删极向梯度。每法 72 项，直接
和均匀球补偿四量联合均为零。偶项补偿两几何各 2/36、9/36。
均匀球补偿在较大球上有 9 个负侧带功率下界，7 窗明确反号。
功率相减后相加未必保持非负性，保留非物理结果。

### Subtracting fields before squaring / 先减场再求功率

Run `python benchmarks/jones_odd_side.py <odd_voxel.jsonl`.
Keep m = ±1 from the second-order nested solution. For the remaining
m = ±1 + 3k with nonzero integer k, use voxel fields directly or
subtract the field of an axisymmetric baseline at the same sites
before squaring. Both the uniform sphere and the shell retaining
only the zero winding have zero continuum amplitude in those modes.
This is a hybrid estimate requiring a separate central response.

Of 72 windows, the raw, uniform and zero-winding methods pass all
four endpoint tests in 27, 68 and 69 windows. None yields negative
sideband minima. All three remaining zero-winding failures concern
sideband power. This does not establish convergence with grid size.

中心 m = ±1 采用嵌套二阶解，其余允许角模直接取体素场或先减同格
轴对称基线场再求功率。原场、减均匀球、减仅保留零绕向的壳层
联合各通过 27、68、69 窗，均无负侧带下界。最后一法余下 3 项
侧带未达标。该混合法仍依赖独立中心响应，未证明网格收敛。

### Two oblique frames / 两个斜向坐标系

Run `python benchmarks/jones_odd_holdout.py >oblique.jsonl` for
[the 178/473 nm holdout](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235783740).
The direct voxel calculation meets none of 36 windows. It reverses
six axial force signs and six torque signs. Keeping the nested center
and adding raw voxel sidebands also gives zero joint passes.
Subtracting the uniform and zero-winding fields gives 32/36 and
31/36 respectively. Both pass all 24 windows at diameter counts
7 and 8. This observation applies to the two chosen orientations
and does not give a general grid criterion.

半径 178 nm、波长 473 nm 双斜向留出。直接体素 36 窗均未通过，
轴力和转矩各 6 项反号。中心用球谐配体素原场也无联合通过。
减均匀场与减零绕向场分别通过 32、31 窗，其中网格 7、8 各法均
通过全部 24 窗。不能据此保证其他方向或几何的网格精度。

### Fourfold shell / 四重对称壳层

Run `python benchmarks/jones_fourfold.py >fourfold.jsonl` for the
[176/461 nm synthetic holdout](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236373751).
Two orientations, three voxel grids and six phase windows give 36
comparisons with an iterative spherical reference. All clear the
internal shift and heat checks. Only 12 axial force windows pass,
with 18 sign reversals. Torque, net power and sideband power each
pass zero windows, hence zero joint passes. Grid changes are reported
separately and convergence remains open.

The original second-degree Green and hybrid comparisons were
[unsupported](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236470992).
Two successive +8 steps from spin +1 require order 17. The first
order 15 trial misses this channel and the revised order 17 trial
exceeds the implementation limit of 16. Both stopped before scoring.

半径 176 nm、波长 461 nm 合成留出，两朝向、三网格、六相窗对照
迭代球壳。36 窗均过内部漂移和热差检查，轴力仅 12 窗通过，
18 窗反号，转矩、净功率、侧带功率及联合均为零通过。另报网格差，
未证明收敛。自旋 +1 连续两次加 8 要求 17 阶，原 15 阶不足，
补登记 17 阶超出实现上限 16，两次均在评分前拒绝，完整 Green
和混合方法未评。

### Sectoral modes / 扇区球谐

[Registered follow-up](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236605751)
on the same synthetic shell. Run in a NumPy and SciPy installation.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tests/green_sectoral.py
python benchmarks/jones_sectoral.py >sectoral.jsonl
```

Both `graded_interior.electric` and `winding_green` accept orders 1–19.
All required modes must still fit. At orders 17 and 19 the vacuum
field agrees to 1e−10 absolute. Sectoral harmonics, normalized gradients
and the two radial Wronskians agree with closed forms to 1e−11 absolute.
The complete second-degree Green model uses (order, radial, polar)
(17,32,30) and (19,36,34). Each window includes the analytic axial
flux and stress at 1.6 and 2.2 radii in the shift test. The prediction
uses the second grid and outer surface. Compare with the original
iterative reference at orders 15 and 17. The two rows of `edge17_W`
report power bounds for the combined ±17 channels on each Green grid.

同一合成壳层，内部电场及 Green 上限均改到 19，仍要求容纳全部
所需模式。17 和 19 阶的真空场绝对误差不超过 1e−10，扇区球谐、
归一化梯度和两种径向朗斯基行列式的解析核验不超过 1e−11。
完整二阶 Green 两档网格各计入轴向解析通量与 1.6、2.2 倍半径
应力面间的漂移。细档外面结果对照原 15、17 阶迭代参考。
`edge17_W` 两行分别是两档 ±17 通道合计功率范围。

All six windows meet the original joint limits. Four torque intervals
still lack a definite sign. Maximum absolute endpoint differences
rounded up are 8.82e−30 N, 1.75e−35 N m, 3.91e−20 W net and 4.94e−25 W
in sidebands. The ±17 power stays below 2.22e−51 W on these grids.
This grid comparison supplies no rigorous remainder bound. The original
voxel failures stand and the hybrid remains untested.

六窗均满足原联合判据，转矩仍有四窗不能定号。端点最大绝对差
向上取整为轴力 8.82e−30 N、转矩 1.75e−35 N m、净功率 3.91e−20 W、
侧带 4.94e−25 W。两档 ±17 合计功率均低于 2.22e−51 W。网格对照
未给出严格余项界，原直接体素失败保留，混合待测。

### Fourfold hybrid / 四重混合

[Follow-up B](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236673723).
Run `python benchmarks/jones_fourfold_hybrid.py >hybrid.jsonl`.
Keep the two central modes of the full second-degree Green expansion,
including return paths. At identical sites subtract complex dipoles
for the zero winding profile from the full profile. Retain only
m = ±1 + 4k with nonzero integer k in that difference, at 12 and 20
nodes and matching cutoffs. Combine each with both central grids and
all three flux evaluations. The reported omitted power is the maximum
over four phase samples and two grids inside the cutoff. It includes
the discarded central modes. Grid changes are separate from the shift
test.

二阶 Green 仅保留含返回路径的中心两模。同格复偶极矩扣除只含零绕向
扰动的背景，取 m = ±1 + 4k 的非中心项，12 和 20 节点同截断，
分别与两档中心网格的三种通量交叉。另报四个相位采样和两档积分中
截断内未取功率最大值，含舍弃的中心项。格间差不计入漂移检查。

All 36 synthetic windows clear the internal checks and meet the
force, torque and net power limits. Sideband and joint passes by
grid 6/7/8 are 3/2/2 along z and 6/4/4 on the tilted axis. The
largest relative endpoint error reaches 9.42% rounded up, so the
original 5% target remains open. No resolved sign reversals occur.
No claim of grid convergence.

36 窗均过内部检查、轴力、转矩、净功率。侧带和联合仅 21/36，
沿 z 三格依次 3、2、2，斜向 6、4、4。最大端点相对误差向上取整
为 9.42%，未满足原 5% 目标。无已定号反转，未证网格收敛。

### Fixed dipole tails / 固定偶极尾界

[Registration](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236689654)
and [cutoff handling](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236748870).
Run `python -I tests/axial_tail.py` and
`python benchmarks/jones_fourfold_tail.py >tail.jsonl`.

For axial plane waves `os_photonics.cylindrical_recoil.axial_tail`
takes two complex Cartesian moment arrays (nm³, one per arm at unit
relative phase) on identical sites in nm. Use the same vacuum wavelength,
unit axis and irradiance as for `amplitudes` and `winding_increment`.
For cutoff L ≥ 1 there is no incident extinction in the tail. With
k in nm⁻¹, q = k times the largest transverse radius divided by two,
s = q/(L+1) < 1, and D the sum of both arms' dipole norms, let

    A = k² D (1 + s + s²) q^L / L!

The real-argument Bessel bound |J_j(x)| ≤ (|x|/2)^j / j! follows by
taking absolute values in the Poisson integral for j ≥ 0. The tangent
projection matrix has Fourier support 0 and ±1 with each coefficient
of operator norm at most one by averaging. Thus at |m| = L+1+h the
field norm is at most A s^h, for every phase and polar angle. Integrate
over 4π and sum both signs to bound power by 8π I 1e−18 A²/(1−s²).
Divide by c for force, or multiply by (L+1+s²/(1−s²))/ω for torque.
These exact-arithmetic bounds exclude roundoff and errors in the dipoles.

For the six synthetic difference arrays, both polar Clenshaw–Curtis
grids with direct azimuthal FFT agree with Bessel integration in
36/36 windows at L = 20. All four tail limits meet SHIFT on 0, 6,
6 and 6 arrays at L = 4, 8, 12 and 20. At 12 the power bound is below
9e−31 W. This leaves the 15 hybrid sideband failures open.

两臂各给同一组位置（nm）的笛卡尔复偶极矩（nm³）。轴向入射时，
|m| > L ≥ 1 无入射消光。实参贝塞尔函数的阶乘上界与切向投影的
0、±1 三个分量给出上述幅度界，逐项平方后按几何级数求和并计入
一阶角矩，覆盖任意相位。不包舍入及输入偶极误差。两档独立极角
Clenshaw–Curtis 和方位 FFT 对 20 阶 Bessel 均 36/36 窗一致。
截断 4、8、12、20 时六组中分别 0、6、6、6 组的尾界满足全部
漂移预算。12 阶功率尾界低于 9e−31 W。混合侧带 15 项失败仍保留。

### Matched current substitutions / 同格极化电流替换

[Volume and field](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236787364)
and [source split](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236825496).
Use the installed package with NumPy and SciPy.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python benchmarks/jones_fourfold_current.py >current.jsonl
python - <<'PY'
from collections import Counter
import json
rows = list(map(json.loads, open("current.jsonl")))
assert len(rows) == 432
print(Counter((r["radius_nm"], r["method"]) for r in rows if all(r["passed"])))
PY
```

The synthetic 176/461 nm case keeps both axes. The new 158/503 nm
case uses axis (1,−2,2) and transverse (2,1,0). Both keep the same
normalized profile, three grids, six phase windows, Green central modes
and hybrid limits. For each profile, half sums and differences of
phase 0 and π probe fields recover each incident arm. Rotate back into
the voxel frame and compute p = (ε−1) E V/(4π), in nm³. Subtract the
zero winding background at identical sites. Start with shell fields
and independent clipped volumes, replace volumes, replace internal
fields, then use solver dipoles. Each increment is the signed endpoint
change from the preceding row, starting at the iterative reference.
The first difference still includes spatial sampling and central model
error. Independently integrated volumes leave site locations unchanged.

At fixed engine volumes use the identity

    4π Δp/V = (ε−ε₀) E₀ + (ε−1) (E−E₀).

Subscript 0 denotes the background. Replace the field in the first
term, the second, or both before adding the complex sources. The
reported interaction subtracts both single replacements from the double
replacement and adds the voxel baseline at each endpoint. This can
include motion of the extremizing phase. Mixed fields are diagnostics.

主集合成半径 176 nm、波长 461 nm，另留出 158/503 nm，轴向
(1,−2,2) 与横向 (2,1,0)。同归一化剖面、三格、六窗、中心模型
及判据。相位 0 和 π 的探针场半和半差给出两臂，旋回体素系后用
上式构造极化偶极矩。先用球壳场和独立裁切体积，依次代入引擎
体积、体素内场、求解器偶极。增量从迭代参考起逐行计算，首项
仍含空间采样和中心模型误差。独立体积不移动采样点。第二组
固定引擎体积，从体素场出发分别替换上式的直接材料项、场重分布项
和两项，复数相加后积分。交互差为双换减两次单换再加体素基线，
可能含极值相位移动。混合场只用于诊断。

| Method / 替换 | 176/461 nm | 158/503 nm |
|---|---:|---:|
| independent / 独立裁切 | 28/36 | 18/18 |
| engine / 引擎体积 | 28/36 | 18/18 |
| internal / 体素内场 | 21/36 | 18/18 |
| dipole / 引擎偶极 | 21/36 | 18/18 |
| voxel / 两项体素 | 21/36 | 18/18 |
| material / 换直接项 | 21/36 | 18/18 |
| redistribution / 换重分布项 | 26/36 | 17/18 |
| both / 两项球壳 | 28/36 | 18/18 |

All 432 records clear the internal checks. Only sidebands miss the
joint target. The two volume rules differ by at most 8.05e−27 W in
sideband endpoints. Replacing both field terms increases the original
pass count but also the worst relative error from 9.42% to 10.61%
(rounded up). On the holdout, replacing only redistribution loses a
window at grid 6 with 5.22% error. The results provide no uniform
correction and leave subcell integration open.

432 条都通过内部检查。联合未达标均源于侧带，两种体积下侧带端点
最大差低于 8.05e−27 W。两项都换后原集通过数上升，最差相对误差
也从 9.42% 升至 10.61%（向上取整）。留出仅换重分布项在网格 6
失败一窗，误差 5.22%。没有普适修正，仍需检验格内空间积分。

### Rotating the quadrature / 旋转积分网格

[Registration](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237045856).
Run `python benchmarks/jones_fourfold_roll.py >roll.jsonl` in the
same installed environment. Focus on the 176/461 nm synthetic case
along z at grid 6. Keep material and incident waves fixed in the lab.
Rotate only the site coordinates through jπ/16 for j = 0,…,7 over
one quarter turn. Evaluate the profile and iterative field anew
at each site. The four-grid rule joins even j with quarter weights.
The eight-grid rule joins all sites with eighth weights. Both average
complex sources before computing power. Only the eight-grid result
also includes drift from the four-grid rule. The single angles test
sensitivity. They provide no angular convergence certificate.

固定原 176/461 nm 合成材料与照明，只转动沿 z 的网格 6。每转
π/16 重新计算采样点处的材料和迭代场。四角取偶数序号，八角
取全部，复数源等权叠加后再求功率。八角漂移检查还含四角到八角
的变化。单角用于灵敏度检查，不证明角向收敛。

Single-angle joint passes in order are 0, 0, 0, 6, 2, 4, 4 and 3
out of six. The largest sideband endpoint error reaches 41.31%
rounded up. Four and eight angles both pass 6/6 with maximum errors
below 2.57% and 2.56%. For the original worst upper endpoint
(π/2 ± 0.4 rad), the reference is 6.20600e−19 W. Original minus
eight angles is −7.92249e−20 W and eight minus reference is
+1.34111e−20 W, giving the observed −6.58137e−20 W after rounding.
This split depends on the chosen quadrature. It tests the sampling
of continuum fields, leaving voxel internal-field error open.

八个单角依次通过 0、0、0、6、2、4、4、3 窗，最差侧带端点
相对误差向上取整为 41.31%。四角和八角均过全部六窗，最差
低于 2.57% 和 2.56%。原最差窗 π/2 ± 0.4 rad 上端参考
6.20600e−19 W，原角减八角约 −7.92249e−20 W，八角减参考
约 +1.34111e−20 W，总差约 −6.58137e−20 W。拆解依赖所选
积分规则，只检验连续场采样，体素内场误差仍未解决。

### Re-solving the rotating grids / 重求旋转网格

[Registration](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237762489).
Run `python benchmarks/jones_fourfold_grid.py >grid.jsonl` after installation.
Keep the preceding synthetic 176/461 nm shell and grid 6. For a grid
rotation α use beam axes x cos α − (z × x) sin α and z in grid
coordinates, with x and z normalized. Recompute the two incident arms
and both index profiles at every angle. Transform both sites and
complex moments back to beam coordinates. Add the full minus background
moments with equal weights before squaring the radiation field.
This changes only the hybrid sidebands. Keep the Green central terms
and the two iterative continuum references. Sample from zero with
the end excluded. The z grid repeats after π/2 by cubic symmetry.
Use 2π for the oblique grid. For 8 and 16 angles include the preceding
rule in the internal drift check. The signed change compares predicted
endpoints at successive counts.

保持原合成壳层和网格 6。在网格坐标内让光束横轴转 −α，每角重新
求两种材料、两臂的体素偶极。坐标和偶极同时转回光束坐标，在场
层面等权相加材料差源。仅改混合模型侧带，沿用中心 Green 项及
两阶迭代参考。沿 z 周期 π/2，斜轴扫 2π，等分含零不含终点。
8 和 16 角漂移计入前一档。change 为相邻两档端点之差。

| Axis / 轴 | Count / 角数 | Joint / 联合通过 | Worst sideband error / 最差侧带误差 |
|---|---:|---:|---:|
| z | 1 | 3/6 | 7.48% |
| z | 4 | 0/6 | 14.14% |
| z | 8 | 0/6 | 14.13% |
| z | 16 | 0/6 | 14.13% |
| (2,−1,3) | 1 | 2/6 | 11.27% |
| (2,−1,3) | 4 | 2/6 | 10.47% |
| (2,−1,3) | 8 | 2/6 | 10.70% |
| (2,−1,3) | 16 | 2/6 | 7.93% |

The oblique transverse axis starts at (1,2,0). Its 16-angle
π ± 0.4 rad sideband window is unresolved with drift 1.01584e−20 W
above 1e−20 W. It contributes to the displayed error maxima.
The remaining 47 records pass the internal checks. Only the sidebands
miss endpoint targets. Along z the final drift is below 1.24e−30 W
despite the large bias. The angular improvement for sampled continuum
fields does not transfer to these voxel fields. The original direct
voxel result remains 0/36.

斜轴初始横向为 (1,2,0)。16 角的 π ± 0.4 rad 侧带漂移
1.01584e−20 W 超出 1e−20 W，未决且计入误差统计。另 47 条
通过内部检查。仅侧带未达到端点目标。沿 z 最后漂移不到
1.24e−30 W，仍有较大偏差。连续场采样的角向改善无法迁移
到这组体素场。原直接体素仍为 0/36。

### Two grid axes / 两条网格轴

[Registration](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238109131).
Run `python benchmarks/jones_cubic.py` with the same installation.
On the unit sphere the mean sum of fourth powers of Cartesian
coordinates is 3/5. The z and oblique directions give 1 and 1/2,
so take weights 1/5 and 4/5 before forming radiated power from the
preceding difference sources. The benchmark checks all 35 monomials
through degree four on their signed permutation orbits. The sixth
x moment exceeds 1/7 by about 0.000972. Only the two representative
axes enter the field solve. Exact moment matching on the orbits does
not imply exact integration of the rolled electromagnetic response.

单位球面三坐标四次幂之和平均为 3/5。沿 z 和斜轴该和分别为
1 与 1/2，故在计算辐射功率前将上述差源按 1/5 和 4/5 加权。
逐一核对带符号置换轨道上四次以内 35 个单项式。x 六次矩超过
1/7 约 0.000972。场只取两个代表轴，轨道矩精确不保证旋转
后的电磁响应积分精确。

All 24 records pass the internal checks, yet only 2/6 windows pass
jointly at each count. Maximum sideband errors at 1, 4, 8 and 16
angles are 8.32%, 10.93%, 11.17% and 9.03%. Final drift is below
8.03e−21 W. The finest rule gives a larger worst error than the
oblique grid alone.

24 项内部检查通过，每档联合仅 2/6。1、4、8、16 角最差侧带
误差依次为 8.32%、10.93%、11.17%、9.03%。末档漂移低于
8.03e−21 W，最差误差仍高于单用斜轴。

### Any common weight / 任意共同权重

[Registration](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238143977).
Run `python benchmarks/jones_mix_limit.py`. At 16 rolls per axis each
phase quadrature is quadratic in the z weight w. Use endpoint
values and the halfway mixture, checking w = 0.2 by direct summation.
Use [endpoint boxes](contrast_phase.md) to bound errors over every
piece before taking the largest ratio to the smaller of the absolute
and relative budgets. Check actual values at the partition boundaries
for an upper bound on the best attainable ratio.

For both 32 and 1024 pieces the minimum worst ratio is about 1.58582
at w = 0. The coarse Green flux and reference with 12-node sideband
quadrature and the fine stress and reference with 20 nodes agree on
this exclusion. The w = 0.2 check differs by less than 2e−34 W.
No common convex weight can pass even before imposing the roll drift
test. The original unresolved oblique window still stands. This
calculation excludes only this two-axis rule under the numerical
model and omits rounding error.

每轴 16 角，以纯轴和各半结果重建 z 权重的二次函数，在权重
0.2 独立核对，功率差低于 2e−34 W。每片分别限制相位上下端点
误差，用绝对和相对预算中较小者归一，分片边界实算给出可达
上界。32 和 1024 片及两档参考和预测均在 z 权重为零时得到最小
最大比约 1.58582。即使先不加角向漂移门也已全部排除。斜轴原窗
仍未决。仅限此两轴规则和数值模型，不计浮点舍入。

### Reusing radiation amplitudes / 复用辐射振幅

Use `os_photonics.sideband_forms.forms` with NumPy and SciPy to
evaluate many real source mixtures without repeating the cylindrical
projection. Each source is a tuple of arrays with shape (site count, 3).
Give real Cartesian positions in nm and two complex dipole difference
arrays in nm³ for forward and reverse unit drives. All sources must
share the same origin, axes, phase reference, background subtraction
convention and incident field normalization. Site counts can differ.

```python
import numpy as np
from os_photonics.sideband_forms import forms

r = np.array([[32., 1., 2.]])
p = np.array([[1j, 0., 0.]])
a = forms(sources=[(r, p, p), (-r, p, -p)], direction=[0, 0, 1],
          wavelength_nm=461, irradiance_W_m2=1000, winding=4, nodes=12, cutoff=12)
weights = np.array([.2, .8])
print(weights @ a @ weights)
```

Each of the four phase rows (0, π/2, π, 3π/2) contains axial force
in N, axial torque in N m, net inward power in W and outgoing sideband
power in W. These are increments only. The paired winding selection
retains m = ±1 + k times the winding for nonzero integers k, excluding
the two central modes. Add the central contribution separately.
Build the real symmetric forms by taking real parts of complex Gram
matrices of the radiated amplitudes. Signed axial weights make force
and torque indefinite. Outgoing power is nonnegative in exact
arithmetic. Numerical near-zero eigenvalues can be negative.

输入每个差源的笛卡尔坐标（nm）及两臂单位驱动的复偶极差
（nm³）。采样点数可不同，原点、坐标轴、相位、背景相减约定和
归一必须相同。实系数混合在振幅层面完成。返回四相位各自的
轴向力、轴向力矩、净入射与出射侧带功率增量，单位 N、N m、W、
W。中心模需另加。轴向有符号权重使力和力矩不要求非负。侧带
出射功率精确运算下非负，数值零附近可能出现负特征值。

[Registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238182742).
Run `python -I tests/sideband_forms.py` and
`python benchmarks/jones_gram.py`. All 13 mixtures agree with
direct summation within 1e−6 times the drift limits. Power differences
stay below 2.89e−34 W. The power matrix eigenvalues span approximately
−3.03e−33 to 2.05e−17 W. No eigenvalues are clipped.

13 种组合与直接求和的差均小于漂移阈值的百万分之一。功率差
小于 2.89e−34 W，功率矩阵特征值约为 −3.03e−33 至 2.05e−17 W，
未裁去微小负值。

### Minimum power with uneven roll weights / 旋转权重不均时的最小功率

Call `roll_floor(a[:, 3], center_rad, half_width_rad, spread=.5,
pieces=64, iterations=48)` in the same module with genuine power
forms for two successive groups of the same even size. Weights are
nonnegative and sum to one. Either group can carry any fraction.
Each weight within a group differs from that group's mean by at
most spread times the mean. None removes this extra constraint.

For each phase piece use conditional gradient descent at the midpoint
with a line search on the quadratic. Linear minimization puts all mass
on one axis with high weights on its cheaper half. For spread=None
put all mass at a cheapest site. For any candidate w and weights v,
positive semidefinite power gives

    vᵀQv ≥ vᵀ(2Qw − 1 wᵀQw).

Minimize each entry in parentheses over the phase piece. Apply the
linear minimizer again to obtain a lower bound independent of descent
convergence. Direct evaluation at w gives an upper bound. The function
returns weights for the best upper bound. Floating-point inversions are
reported in inversion_W and the displayed lower bound is capped by
the attained value. This does not cover all rounding errors.

两轴各有相同偶数个角。轴间可自由分配总权，轴内偏离均值
不超过均值乘 spread，取 None 时只要求非负且总和为一。每片
中心用条件梯度法寻找低功率候选，利用正半定性给出上述切平面。
对括号内逐项求相位最小值，再将权重集中在代价较低的轴及角。
下界不依赖优化收敛。返回上界对应的权重。浮点上下倒置量记录在
inversion_W 中，下界显示值限于可达值，未包全部舍入误差。

[Registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238236543).
Run `python benchmarks/jones_floor.py`. For π ± 0.4 rad, the minimum
possible lower endpoint remains 6.089% above the reference even with
50% spread. This alone exceeds the 5% criterion. At 100% spread the
minimum is about 4.303% high. With free weights the fine 64-piece
comparison brackets the minimum between 98.336% and 98.352% of
reference. These last two cases remain unresolved as joint designs.
All 24 combinations at spread up to 50% are excluded. The largest
numerical bound inversion is below 9.63e−35 W.

在 π ± 0.4 rad 窗内，偏离均值上限 50% 时最低侧带下端仍高出
参考 6.089%。上限不超过 50% 的 24 项全排除。放宽至 100% 时
高出约 4.303%，自由权重高阶 64 片约为参考的 98.336% 至
98.352%。后两档未证联合达标。最大数值倒置低于 9.63e−35 W。

### Checking the low-power weights / 复核低功率权重

[Registration](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238285797).
Run `python benchmarks/jones_weight_check.py`. Freeze the preceding
20-node, 64-piece weights for 100% spread and free weights. Compare
the original windows and four additional phase windows centered at
−π/2 and π/4 with the same widths. Keep the object fixed. Add drift
from the eight even rolls, then also from the odd rolls. Renormalize
each subset globally. A missing subset leaves that stage unresolved.

| Weights / 权重 | Windows / 窗 | Quadrature / 积分 | Add even / 加偶 | Add both / 加奇偶 |
|---|---|---:|---:|---:|
| 100% | Original / 原 | 4/6 | 2/6 | 2/6 |
| 100% | Additional / 新 | 2/4 | 0/4 | 0/4 |
| Free / 自由 | Original / 原 | 6/6 | 1/6 | 1/6 |
| Free / 自由 | Additional / 新 | 3/4 | 1/4 | 0/4 |

Direct source sums agree within 1.93e−34 W. With free weights the
worst sideband error rises from 3.97% to 5.21% on the new windows.
Passing the original endpoints under quadrature refinement alone
does not give robustness to angular resampling.

固定上一节 20 节点、64 片候选权重，新增中心 −π/2 和 π/4
的四个同宽窗。偶数与奇数子集各自全局归一，依次纳入漂移。
空子集按未决。直接求和功率差小于 1.93e−34 W。自由权重
最差侧带误差从原窗 3.97% 增至新窗 5.21%，仅积分加密通过
不能保证重新采样仍通过。相位留出沿用同一物体。

### Transfer to a second sphere / 新尺寸与波长迁移

[Registration](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238317912).
Run `python benchmarks/jones_roll_transfer.py` with single-threaded
BLAS. This regenerates the 176/461 nm weights first, then solves a
167 nm radius sphere at 491 nm. Keep the normalized profile, drive,
two axes, grid 6 and ten phase windows. The first two rows use direct
voxel solutions at zero roll. The other rows keep the original Green
central method evaluated at the new size and wavelength and combine
recomputed noncentral differences. The two old weight vectors remain
fixed. Uniform and mixed controls use no fitted parameters.

| Method / 方法 | Quadrature / 积分 | Add even / 加偶 | Add both / 加奇偶 |
|---|---:|---:|---:|
| Direct z / 直接 | 0/10 | — | — |
| Direct oblique / 直接斜轴 | 0/10 | — | — |
| 100% | 10/10 | 6/10 | 3/10 |
| Free / 自由 | 0/10 | 0/10 | 0/10 |
| Uniform z / 均匀 | 10/10 | 10/10 | 10/10 |
| Uniform oblique / 均匀斜轴 | 10/10 | 10/10 | 0/10 |
| 1:4 | 10/10 | 10/10 | 10/10 |

The direct oblique force reverses sign for both widths at π/2 and
π/4. The uniform oblique hybrid misses the last stage due to drift.
The worst free-weight sideband error reaches about 12.28%. Directly
summing the hybrid sources agrees with the matrices to 1.45e−34 W.
Agreement on the second sphere cannot clear the earlier failures.

保持归一剖面、照明、两轴、网格 6 与十个相位窗，旧权重在计算
新参考之前冻结。新球半径 167 nm，波长 491 nm。直接斜轴在
π/2 与 π/4 的两档半宽均发生轴向力反号。均匀斜轴混合模型因
角向漂移未通过末档，自由权重最差侧带误差约 12.28%。混合源
直接求和与矩阵结果差低于 1.45e−34 W。旧几何的失败仍保留。

### Force sign on the oblique grid / 斜轴力的符号

[Registration](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238417727).
Run `python benchmarks/jones_roll_stress.py`. For the 167/491 nm
case at grid 6 and zero roll, solve the uniform core index throughout,
the zero-winding background, then the full profile. Check each set
of dipoles by independent Maxwell stress integration at radii 1.6R
and 2.2R using 32 and 40 polar nodes. Compare force, torque and
net power at phase endpoints to cylindrical projection with 12
and 20 nodes. The surface check does not supply sideband power.

A homogeneous sphere under these orthogonal equal drives has zero
axial force. Reflection in a plane containing the beam axis and
one polarization reverses the other polarization, eliminating the
interference force. The individual axial forces cancel by symmetry.
For a diagnostic subtract the uniform-grid axial force in each phase
quadrature before finding extrema. Keep the other observables unchanged.

在网格 6 零旋转下，用相同核心折射率的均匀球、仅零绕数背景、
完整剖面依次求偶极。取半径 1.6R、2.2R 的应力积分核对力、
矩及净功率。此法不核对侧带功率。均匀球在经过光轴和一条偏振
方向的平面反射时另一偏振变号，轴向力不变，因此交叉项为零。
两臂单独的力因对称性相消。诊断时逐相位减去均匀球体素轴向力
后再求极值，其余观测量不变。

All internal drifts stay below the original limits, including axial
force spread below 2.26e−32 N. The uniform z-grid force stays below
4.66e−34 N in magnitude. The uniform oblique result spans about
−3.024e−22 to +2.645e−22 N across the windows. Removing it from
the oblique full result changes axial force passes from 0 to 7/10
and removes all four detected reversals. Three misses remain with
worst error 6.86%. The z-grid force still misses 10/10. Neither
grid passes jointly. Stress agreement checks integration of the
same dipoles and does not establish their physical accuracy.

内部漂移均在原限值内，轴向力跨度小于 2.26e−32 N。均匀球沿
z 网格力绝对值小于 4.66e−34 N，斜轴各窗约为 −3.024e−22 至
+2.645e−22 N。逐相位减去后，斜轴力达标由 0 到 7/10，四窗
反号消失，但仍有三窗失败，最坏误差 6.86%。沿 z 的力仍全部
未达标。两轴均无联合通过。应力一致只核对同一组偶极的积分。

### Electric dipoles to spherical modes / 电偶极投影至球模

```python
from os_photonics.dipole_modes import project
modes = project(points_nm=[[0, 0, 0]], moments_nm3=[[0, 0, 1j]],
                wavelength_nm=491, order=7, polar=13, azimuth=31)
print(modes["U_nm"][1])  # l=1, m=0
```

Use NumPy and SciPy ≥1.15. In the right-handed shell frame with
exp(−iωt), supply real positions relative to the common phase origin
and complex dipoles per unit field. Both have shape (sites, 3).
Moments may carry additional leading batch axes. The vacuum far field
in direction n has Cartesian transverse amplitude

    k² (I − n nᵀ) Σ p exp(−ik n·r)

in nm multiplying exp(ikr)/r with r in nm. Integrate its two tangent
components against conjugated vector harmonics. Outputs use the
[vector shell](vector_shell.md) convention, ordered by degree l
from 1 and order m from −l through +l. Refine both projection nodes
and retained degree. The input point sources need not solve Maxwell
scattering inside a continuous object.

以共同相位原点及右手球壳坐标输入实位置和单位场对应的复电偶极，
形状均为 (点数,3)，偶极可增加批量前轴。真空远场按上式与共轭
矢量球谐积分，输出为 nm，按 l 递增、同阶 m 从 −l 至 l 排列。
需分别检验投影节点数与截断阶数。点源表示未保证连续体内场正确。

[Registration](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238468813).
Run `python -I tests/dipole_modes.py` for the analytic dipole and
`python benchmarks/jones_roll_modes.py` for the two grids at
167/491 nm. Spherical orders 14 and 18 use angular grids 22×45 and
28×57. Comparing to 12 and 20 cylindrical nodes, the maximum endpoint
differences are below 3.13e−31 N, 7.47e−38 N m, 1.73e−22 W net and
3.27e−29 W sidebands. All 20 internal checks pass. All 20 comparisons
to the continuum still miss, including the four force sign reversals.

上述原点偶极仅有 l=1、m=0 的 U 系数，解析值为偶极 z 分量乘
k²√(8π/3)。167/491 nm 体素在球谐 14 和 18 阶与圆柱积分两档
对照，20 项内部漂移通过。连续参考联合仍为 0/20，四窗反号保留。

### Coherent background restoration / 相干恢复背景

[Registration](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238509293).
Run `python benchmarks/jones_restore.py` after installation. Keep the
167/491 nm sphere and grid orientations at zero roll. Project the full
and background dipoles into spherical modes and add their complex
difference to a second-degree Green field for the zero winding alone.
The observable control performs the same arithmetic after computing
force, torque and powers. It need not preserve nonnegative power.
Neither method filters angular orders in the voxel difference.

Use spherical orders 17 and 19 with projection grids 26×53 and
30×61. For Green, use radial counts 32 and 36 and polar counts 30
and 34. Compare modal flux with stress at 1.6R and 2.2R for both
orders. Only modal flux supplies sideband power. The shell heat
check is on the independent iterative reference.

167/491 nm、两轴零旋转。全剖面和零绕数背景体素球谐振幅相减，
加到只含零绕数的二阶 Green 背景振幅。另以分别求出力、矩和
功率再相减相加作为对照，后者不保证功率非负。体素差源未筛选
角模。两档阶数同时核对应力面与模态通量，侧带功率仅来自后者。
热差检查仅针对独立迭代参考。

Both approaches miss all 20 joint targets. The observable subtraction
gives negative sideband lower endpoints in all ten axial windows.
Neither approach preserves the original direct force reversal on
the oblique grid. These diagnostics are not a correction for general
use.

两种方法均为 0/20。直接减观测量沿 z 十窗侧带下端点均为负。
斜轴力反号消失，仍未满足联合目标。仅供诊断。
