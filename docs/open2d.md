# Open 2D TE and TM scattering / 开放边界二维 TE 与 TM 散射

```python
from os_photonics import solve

def stripe(n=4, **options):
    row = [1]*(n//2) + [[1.2, 0.02]]*(n//2)
    case = dict(task="open2d", wavelength_nm=532, pitch_nm=120/n,
                indices=[row]*n, angle_deg=17, directions=64,
                pml_cells=3*n, padding_cells=3*n//2)
    case.update(options)
    return solve(case)["result"]

for args in ({}, {"pml_cells": 8}, {"rtol": 1e-4}, {"n": 8}):
    out = stripe(**args)
    print(out["status"], out["relative_residual"], out.get("scattering_nm"))
print(stripe(8, task="finite")["scattering_nm"])
```

Use polarization TE (default, Ey) or TM (Hy). The TE description below also sets the shared grid and radiation conventions. See the TM section for the magnetic-field operator.

polarization 默认 TE（Ey），也可选 TM（Hy）。下述 TE 说明给出共用的网格与辐射方向约定。磁场算子见 TM 一节。

## Physical contract for TE

Use [finite](finite.md) units and conventions. A nonmagnetic body is finite in
x,z and invariant in y, surrounded by a homogeneous lossless medium of index
background_n (default 1). No substrate or periodic copies. indices[z][x] is a
centered grid of square cells in increasing z and x. Enter n or [n,κ] at vacuum
wavelength_nm, with n>0, κ≥0. All lengths are nm. The incident Ey plane wave is
one at the origin with exp(−iωt). Angles run from +z towards +x. Ey is the total
complex field at object cell centers, in [real,imaginary] pairs.

Let k₀=2π/λ, K=k₀ background_n, h=pitch_nm and ε=(n+iκ)². The scattered field u
solves the stretched-coordinate equation

```text
−∂x[(sz/sx)∂x u] − ∂z[(sx/sz)∂z u] − sx sz k₀² ε u = k₀²(ε−background_n²) Einc
```

The contrast vanishes throughout the homogeneous padding and perfectly matched
layer (PML). Each stretch is 1+i pml_strength (depth/thickness)² in its own
layer and one elsewhere. The five-point stencil uses face stretches for
derivatives, center stretches for the mass and zero scattered field at exterior
ghost nodes. The analytic incident wave drives only the contrast. It is not a
discrete background eigenmode. The linear system is independent of the volume
integral solver. Right-preconditioned BiCGStab uses an incomplete complex
symmetric LDLᵀ factor with zero fill.

Read status first. Only converged runs return fields and cross sections. The
relative residual is recomputed as ‖Au−b‖₂/‖b‖₂ (zero for a zero source).
iteration_limit, pivot_breakdown, breakdown and residual_drift withhold physical
results. A nonfinite residual is null. Defaults are padding_cells=6 and
pml_cells=12 per side, pml_strength=3, rtol=1e−8 and max_iterations=500.
At most 65,536 padded nodes, 10,000 iterations, 4–4096 directions (default 128)
and 20 million object cell × direction pairs are supported. Storage for the
stencil and solve is linear in padded nodes.

## Independent checks

Far-field F, scattering_nm, extinction_nm and cell_absorption_nm use the same
continuum radiation and midpoint loss formulas as [finite](finite.md) on the
independently solved total field. Cross sections in nm times 1e−9 and incident
intensity in W/m² give W/m along y. Separately, flux_scattering_nm sums
Im(conj(u_inside) u_outside)/K across all outward bonds of the object rectangle.
flux_balance_error_nm subtracts this and absorption from extinction.
balance_error_nm instead uses the angular integral of |F|²/(8πK).
The first can vanish on a coarse grid while numerical dispersion, truncation or
angular quadrature affects the second. Neither tests open-boundary accuracy alone.

Synthetic example above, scattering cross sections in nm. The 60 × 120 nm
stripe occupies the right half of a 120 nm square. The first two mesh rows
use the same physical padding and PML thickness. Other rows vary a single
control from the first row.

| Object grid / 网格 | PML cells | Padding | rtol | Far field / 远场 | Flux / 通量 | Volume integral / 体积分 |
|---|---:|---:|---:|---:|---:|---:|
| 4 × 4 | 12 | 6 | 1e−8 | 3.640960 | 3.697001 | 3.596733 |
| 8 × 8 | 24 | 12 | 1e−8 | 3.547900 | 3.561101 | 3.537105 |
| 4 × 4 | 4 | 6 | 1e−8 | 3.655875 | 3.711208 | — |
| 4 × 4 | 8 | 6 | 1e−8 | 3.640218 | 3.698036 | — |
| 4 × 4 | 16 | 6 | 1e−8 | 3.640938 | 3.697048 | — |
| 4 × 4 | 12 | 6 | 1e−4 | 3.640958 | 3.696997 | — |

The 4 × 4 solution at rtol=1e−10 gave 3.640959757 nm. With 16 PML cells,
increasing padding from 6 to 9 gave 3.640941492 nm. These are sensitivity
checks specific to this geometry. They provide no general uncertainty bound. Vary grid, padding, PML
profile and width, angular samples and iteration tolerance independently.
The reported minimum samples per wavelength uses max |n+iκ| as a scale.
Strong loss, high contrast, coarse interfaces, grazing incidence and resonances
need additional refinement and can cause iteration failure. Run
`node tests/open2d.cjs` for lightweight checks including an analytic displaced
weak strip and a forced iteration limit.

## TE 物理与数值约定

沿用 [finite](finite.md) 的单位和方向。非磁结构在 xz 平面有限、沿 y 不变，外部为均匀无损
介质，默认折射率 1，无基底和周期副本。indices[z][x] 为居中方格，按 +z、+x 递增。
输入真空波长处的 n 或 [n,κ]，n>0、κ≥0。长度均为 nm。采用 exp(−iωt)，入射平面波
在原点的 Ey 为 1，角度从 +z 朝 +x。返回结构格心总场 [实部,虚部]。

按上式求解散射场 u。解析入射波仅通过介电常数差驱动散射，不要求它是离散背景本征波。
均匀缓冲区外接二次复坐标拉伸的完全匹配层，拉伸量为 1+i pml_strength (深度/厚度)²。
五点差分在格面取导数项系数、格心取质量项系数，最外虚节点散射场为零。
线性系统独立于体积分法，采用零填充不完全复对称 LDLᵀ 分解作右预条件的 BiCGStab。

先读 status。仅 converged 返回场与截面。按原算子重算相对二范数残差，零源时为零。
达到迭代上限、主元失效、迭代崩溃或递推残差漂移时不提供物理结果，非有限残差返回 null。
默认每侧缓冲 6 格、PML 12 格、强度 3、相对容差 1e−8、迭代上限 500。
含边界最多 65,536 格，迭代最多 10,000 次，方向数 4 至 4096（默认 128），
结构格数与方向数乘积最多两千万。求解存储随总网格数线性增长。

## 验证与局限

远场、消光与逐格吸收沿用体积分模块的连续辐射与中点求积公式，使用本模块独立求得的场。
截面乘 1e−9 及入射强度 W/m² 即得沿 y 单位长度功率 W/m。另在结构矩形每条向外跨界
网格边上累加 Im(conj(u内) u外)/K，得到独立散射通量。消光减通量与吸收为
flux_balance_error_nm，改用远场积分则为 balance_error_nm。前者在粗网格也可接近零，
后者还受数值色散、截断和角积分影响。单凭任何一项都无法判定边界精度。

上表为合成结果，120 nm 方形区域右半部填充 60 × 120 nm 条纹。前两行保持缓冲和 PML
物理厚度不变，其余各行与首行比较仅改变一项。容差收紧到 1e−10 得 3.640959757 nm。
PML 固定 16 格，缓冲从 6 格增至 9 格得 3.640941492 nm。这些变化仅说明本例敏感性。
需分别检查网格、缓冲、PML 强度与厚度、角采样及迭代容差。每波长最少格数以最大
|n+iκ| 估算。强吸收、高反差、粗糙离散界面、掠入射或共振可能需要加密，也可能迭代失败。
轻量测试包括偏心弱条纹解析对照和强制未收敛算例。

## Independent cylindrical reference / 独立圆柱参考

Run `python benchmarks/open_cylinder.py` after installation. A 50 nm
radius cylinder with n = 1.5 + 0.04i at 532 nm in vacuum is illuminated
at 30° from +z toward +x. TE has electric field along y. Choose pixels by
center inclusion and rescale the pitch to preserve total area. Compare
[cylindrical harmonics](cylinder.md), [volume integration](finite.md)
and the open-boundary stencil. All widths below are in nm.

| Method / 方法 | Diameter bins / 直径分格 | Scattering / 散射 | Absorption / 吸收 |
| --- | ---: | ---: | ---: |
| Cylinder | — | 39.74759 | 13.14398 |
| Integral | 4 | 39.98591 | 13.13732 |
| FDFD | 4 | 40.83179 | 13.42093 |
| Integral | 8 | 39.81302 | 13.14337 |
| FDFD | 8 | 39.99595 | 13.20551 |

At four bins changing only PML thickness from 12 to 8 cells shifts
scattering width by +0.06804 nm. Changing only solver tolerance from
10⁻⁸ to 10⁻¹⁰ shifts it by less than 2×10⁻⁹ nm. At eight bins the
discrete flux residual is about 10⁻⁹ nm but the far-field balance
residual is 0.118 nm. The standalone benchmark reports both plus
complex angle-dependent errors. PML thickness and buffer distance
remain approximately fixed in physical units during mesh refinement.
Changing spacing still changes the represented shape and boundary
stencil. This comparison does not isolate shape error or certify
convergence for other geometries.

在真空中以 532 nm、30° 入射到半径 50 nm、折射率 1.5+0.04i 的合成
圆柱。以格心选区并统一缩放格距以保持总面积。表中为沿 y 不变的
二维散射与吸收宽度，单位 nm。粗网格上仅将 PML 从 12 格减至 8 格，
散射宽度增加 0.06804 nm。仅收紧迭代容差变化不到 2×10⁻⁹ nm。细网格
离散通量残差约 10⁻⁹ nm，远场功率残差仍约 0.118 nm。加密时边界层和
缓冲区物理厚度近似不变，离散形状与边界格式仍会变化。不能将全部误差
归因于形状，也未证明其他结构收敛。

## TM magnetic field / TM 磁场

```python
from math import pi, sqrt
from os_photonics import solve

case = dict(wavelength_nm=532, angle_deg=30, polarization="TM", directions=128)
material = [1.5, 0.04]
exact = solve(dict(case, task="cylinder", n=material, radius_nm=50))["result"]
for n in (4, 8):
    axis = [2*i+1-n for i in range(n)]
    grid = [[material if x*x+z*z <= n*n else 1 for x in axis] for z in axis]
    count = sum(v != 1 for row in grid for v in row)
    model = dict(case, task="open2d", indices=grid, pitch_nm=50*sqrt(pi/count),
                 padding_cells=5*n//4, pml_cells=3*n)
    out = solve(model)["result"]
    if out["status"] == "converged":
        pairs = zip(out["far_field"], exact["far_field"])
        error = max(abs(complex(*a["F"])-complex(*b["F"])) for a, b in pairs)
        print(n, out["scattering_nm"], out["absorption_nm"], error)
```

Set polarization to TM for total Hy at cell centers with unit incident Hy at
the origin. Use the same incident intensity scaling for widths. Define εb=nb²,
γ=εb/ε. In the unstretched region Hy solves −div(γ grad Hy)−K² Hy=0.
Both Hy and γ times its normal derivative are continuous. The two PML derivative
terms use the same stretches as TE in the homogeneous background. The normalized
mass term K² is constant before stretching.

On each neighbor bond a,b the harmonic mean g=2εb/(εa+εb) follows by enforcing
one flux through two half cells. In units scaled by h², the scattered-field
operator uses g(Ha−Hb) on each bond. The drive at a is (1−g)(Hinc,a−Hinc,b)
and at b its negative. The physical far-field amplitude uses the same contrast
with **total** Hy and the observation phase difference. For unit direction d,

```text
F = Σ_bonds (1−g)(Ha−Hb)[exp(−iK d·ra)−exp(−iK d·rb)]
loss_a = Im(εa) |g(Ha−Hb)|² / (2 K εb)
```

Each bond contributes loss_a to cell a and the corresponding loss_b to b.
Their sum equals −Im(g)|Ha−Hb|²/K. This gives absorption directly from the
field gradients, independent of optical subtraction. A one-cell background
halo includes the exterior source endpoints. The scattered flux contour now
surrounds that halo. Only the original grid is returned in Hy and cell_absorption_nm.

TM 以原点入射 Hy 为 1，输出格心总场 Hy。设 εb 为背景介电率，γ=εb/ε，
非拉伸区满足 −div(γ grad Hy)−K² Hy=0。界面上 Hy 和 γ 乘法向导数连续。
均匀背景的 PML 沿用 TE 的坐标拉伸，拉伸前质量项固定为 K²。

每条相邻格心连线两端共用一个通量，取 γ 的调和平均 g=2εb/(εa+εb)。按 h² 缩放后，
算子在 a 端取 g(Ha−Hb)，驱动取 (1−g)(Hinc,a−Hinc,b)，b 端反号。
上式远场对总磁场差和观测相位差求和。吸收由各半格的场梯度独立求得，两端合计为
−Im(g)|Ha−Hb|²/K。为覆盖跨边界的等效源，散射通量积分框外扩一个背景格。
Hy 与 cell_absorption_nm 仍按原始网格返回。

### Synthetic TM cylinder / 合成 TM 圆柱

The table compares the example with [cylinder](cylinder.md). Widths are in nm.
表中对照上述例子和圆柱解析解，截面单位为 nm。复振幅误差取全部 128 个方向的最大值。

| Method / 方法 | Scattering / 散射 | Absorption / 吸收 | max abs ΔF | Far-field balance / 远场平衡差 |
|---|---:|---:|---:|---:|
| Cylinder | 7.050191 | 4.962758 | 0 | ≈0 |
| 4 × 4 | 7.709804 | 5.629090 | 0.053616 | 0.129452 |
| 8 × 8 | 7.392769 | 5.256387 | 0.024084 | 0.025631 |

On 4 × 4 the scattering change from 12 to 18 PML cells was −0.000430 nm.
Changing only padding from 5 to 8 cells gave −0.000414 nm. Tightening only
rtol from 1e−8 to 1e−10 changed scattering by less than 1e−9 nm.
On 8 × 8 the discrete flux imbalance was below 1e−9 nm, yet scattering and
absorption were still high by about 4.9% and 5.9%. Equal-area rasterization
leaves interface shape and gradient errors. These checks do not establish
a general convergence rate.

4 × 4 网格下，仅将 PML 从 12 格增到 18 格，散射变化 −0.000430 nm；
仅将缓冲从 5 格增到 8 格，变化 −0.000414 nm；仅将迭代容差从 1e−8
收紧到 1e−10，变化小于 1e−9 nm。8 × 8 网格的离散通量不平衡低于
1e−9 nm，散射和吸收却仍分别偏高约 4.9% 和 5.9%。等面积阶梯化留下界面
形状和场梯度误差，不能由这两组网格推断一般收敛阶。

## Absolute absorption and near fields / 绝对吸收与近场

```python
from os_photonics import solve

case = dict(task="open2d", wavelength_nm=532, pitch_nm=30, angle_deg=15,
            background_n=1.1, directions=32,
            indices=[[[1.4, 0.03], [1.2, 0.04]], [1, 1.2]],
            absorption=dict(source="synthetic", incident_W_m2=1000,
                            length_y_m=0.001, center_m=[0, 0, 0]))
for pol in ("TE", "TM"):
    out = solve(dict(case, polarization=pol))["result"]
    if out["status"] == "converged":
        a = out["absorption"]
        print(pol, a["power_W"], a["total_W"], a["flux_error_W"])
```

Pass the optional absorption object to request SI values. Specify the data source,
positive incident **time-averaged irradiance along the ray** I (W/m²), positive
extrusion length L (m) along y, and the geometric center of the material box
in bench metres. The center is also the incident phase reference. Axes are the
bench +x,+y,+z axes. Translating center_m moves the phase origin with the object.
The plane wave has infinite extent. L selects a segment of the invariant system,
with no end diffraction. Only converged solutions return the absolute map.

The normalized Ey or Hy result is unchanged. In absorption.field, use peak
phasors with exp(−iωt), E₀=√(2IZ₀/nb), H₀=√(2Inb/Z₀), Z₀≈376.730313 Ω.
incident_E_V_m and incident_H_A_m give magnitudes. For TE, Ey_V_m is at cell
centers. For TM, Hy_A_m is at centers and E=i curl(H)/(ωε₀ε) is evaluated on
faces with the same inverse-permittivity flux as the solve. Boundary faces use
the adjacent background center. With h in metres and grid.origin_m=(x₀,y₀,z₀),
the positions below omit y, which can be anywhere in the extrusion.

| Array [j][i] / 数组 | Shape / 形状 | x | z |
|---|---|---|---|
| Ey_V_m or Hy_A_m | nz × nx | x₀+(i+½)h | z₀+(j+½)h |
| Ex_V_m | (nz+1) × nx | x₀+(i+½)h | z₀+jh |
| Ez_V_m | nz × (nx+1) | x₀+ih | z₀+(j+½)h |

grid uses bench coordinates, minimum corner origin_m, shape [nx,1,nz] and
spacing_m [h,L,h]. generation_W_m3, power_W and effective_conductivity_S_m
are flat with index i+nx·j. The effective electrical loss coefficient is
σ=k₀ Im(ε)/Z₀ with k₀ in m⁻¹. It already includes the loss in the supplied
complex index. Do not add it again or use it as thermal conductivity.

TE loss density is σ|Ey|²/2. For TM each cell adds σ|E_t|²/4 from each of its
four face samples. The quarter combines peak phasor averaging and the half-cell
volume per component. half_cell_W contains these contributions in watts under
x_minus, x_plus, z_minus and z_plus (null for TE). A shared face has one
tangential E and allocates loss in proportion to each side's Im(ε).
The four terms represent two components integrated over the same cell.
They are not four disjoint volumes. Grid density is a uniform cell average.

Sum power_W to recover total_W. cross_section_error_W equals total_W minus
absorption_nm × 1e−9 I L. cell_l1_error_W sums absolute cell discrepancies
against the normalized loss map. flux_error_W and far_field_error_W subtract
total_W from extinction less the respective scattered powers. The synthetic
example yields 1.849723 nW (TE) and 1.432570 nW (TM). The TM cell sum differs
from the cross-section conversion by less than 1e−22 W, while the far-field
residual is about 3.07 pW. Agreement in the unit conversion does not certify
grid resolution. Check mesh and boundary convergence before thermal use.
Using all absorption as local heat assumes unit conversion to heat. The grid
contains no thermal properties, receiver remapping or temperature calculation.

可选 absorption 指定来源、沿入射光线的时均辐照度 I（W/m²）、沿 y 的正长度 L（m）和
材料框在 bench 中的几何中心（m）。中心也是相位原点，坐标轴与 bench 一致。平面波无限宽，
L 仅截取沿 y 不变的结构片段，忽略端面衍射。仅在收敛时输出绝对量，原归一化场保持不变。

field 按 exp(−iωt) 峰值复振幅输出。入射幅值 E₀、H₀ 及各场分量位置见上式和表格。
TM 的 Ex 位于 z 法向面、Ez 位于 x 法向面，按与求解一致的逆介电率通量计算；
外边界面使用背景邻格。grid.origin_m 为最小角点，shape 为 [nx,1,nz]，spacing_m
为 [h,L,h]，h 是米制格距。体吸收密度、逐格瓦数和等效电导率按 i+nx·j 展平。
电导率由复折射率虚部损耗换算，不能重复叠加，也不能用作热导率。

TE 体吸收为 σ|Ey|²/2。TM 每个面贡献 σ|E切向|²/4，包含峰值转时均及单分量半格积分。
half_cell_W 给出各格在 x、z 负侧和正侧的贡献（W）。共用面两端按各自介电率虚部分摊。
四项属于两个分量在同一单元内的积分，不能视为四个互不重叠的体积。映射时假设格内均匀。

逐格功率之和 total_W 与截面换算之差为 cross_section_error_W，逐格绝对差之和为
cell_l1_error_W。消光功率分别减离散通量或远场散射功率再减 total_W，得到两种闭合差。
合成例 TE 和 TM 分别吸收 1.849723 和 1.432570 nW。TM 截面换算差小于 1e−22 W，
但远场闭合差仍约 3.07 pW。热学使用前应另查网格和边界收敛。若全部作为局域热源，
须假设吸收完全就地转热。未提供热物性、接收端重映射或温度求解。

## Subcell circular dielectric / 圆形介质亚像素离散

```python
from os_photonics import solve
case = dict(task="open2d", wavelength_nm=600, pitch_nm=40, angle_deg=21,
            polarization="TM", directions=64, pml_cells=8, padding_cells=4,
            disk=dict(shape_zx=[4,4], radius_nm=80, n=[1.5,0.04],
                      center_xz_nm=[0,0]),
            absorption=dict(source="synthetic", incident_W_m2=1000,
                            length_y_m=0.001, center_m=[0,0,0]))
out = solve(case)["result"]
print(out["status"], out["disk"]["area_error_nm2"])
if out["status"] == "converged":
    print(out["absorption"]["power_W"])
```

Use disk instead of indices for one homogeneous dielectric cylinder with
Re(ε)>0 in the lossless host. shape_zx counts rows and columns. The optional
center_xz_nm offset is relative to the physical grid center (default [0,0]).
Keep the entire disk inside the grid. The phase reference and absorption.center_m
remain at the grid center. The solver integrates the circle–rectangle intersection
via a signed quadrant antiderivative. Inspect disk.fill_fraction[z][x] and the
signed difference area_error_nm2 from πR². A tiny area discrepancy alone says
little about field accuracy.

TE uses cell-area averaged permittivity. For TM, each bond has a square patch
centered on its midpoint. Integrate the two half patches separately to get
their filled fractions f₁,f₂. Write f=(f₁+f₂)/2, p=ε/εb and q for the squared
projection of the radial unit normal at the midpoint onto the bond (½ at the
center). The locally planar approximation to inverse permittivity uses a
harmonic normal coefficient and an arithmetic tangential coefficient.

```text
gN = 1/(1−f+fp)
gT = 1−f+f/p
g  = q gN + (1−q) gT
loss_side = f_side Im(p) [q |gN|² + (1−q)/|p|²] |ΔHy|² / (2K)
```

The two loss terms sum to −Im(g)|ΔHy|²/K. The scattered-field drive and
radiating dipoles both use this same g. In TM disk mode Ex and Ez are
effective face phasors. A single local conductivity cannot describe the
directional loss, so effective_conductivity_S_m is null. Use half_cell_W
for the integrated contributions. Each thermal cell still carries a uniform
average over its entire volume, including any fractional material occupancy.
The five-point stencil drops off-diagonal tensor terms and resolves neither
subcell hot spots nor the exact discontinuous near field.

圆形介质用 disk 替代 indices，限于无损背景内单根均匀介质圆柱，要求介电率实部为正。
shape_zx 为行列数，center_xz_nm 为相对网格中心的 x、z 偏移，默认 [0,0]。圆须完全落在
网格内，光学相位原点和 absorption.center_m 仍取网格中心。通过象限原函数积分圆与矩形
交叠面积。检查逐格填充率 fill_fraction 及总面积减 πR² 的误差 area_error_nm2。

TE 对介电率取格内面积平均。TM 以每条连线中点为中心，分别积分两侧半格的圆内占比，
记为 f₁、f₂，f 为其平均值。上式 p 为圆柱与背景的介电率之比，q 是中点径向单位向量
在连线方向投影的平方，圆心处取 ½。近似局部平界面，按法向调和平均和切向算术平均
组合逆介电率。等效源和远场共用 g，半格损耗之和满足离散耗散关系。

TM 圆形模式的 Ex 和 Ez 是等效面场。方向相关的损耗无法用单一格心电导率表达，
effective_conductivity_S_m 返回 null。使用 half_cell_W 获取两侧积分贡献。热源密度按
整个单元体积平均，含未填充部分。五点格式略去非对角张量项，无法给出亚格热点或精确
的界面不连续近场。

### Independent comparison / 独立对照

Run `node tests/open2d_curve.cjs` or append `--table` to include N=8 and a
lower-contrast case. The synthetic example uses the geometry above with
n=1.5+iκ. Compare the equal-area staircase with the subcell disk. The staircase
selects centers in the circle and uses h=R√(π/count). The disk uses h=2R/N.
Both use N padding and 2N PML cells, so physical padding differs slightly.
The reference is [cylinder](cylinder.md). Entries show staircase → disk.
ΔF is the maximum absolute complex difference over 64 directions. Δφ is the
signed phase error at observation angle 0° in mrad. S and A are signed
relative scattering and absorption errors in percent. Both lossless maps
give zero absorbed power.

| Mode | N | κ | max ΔF | Δφ mrad | S % | A % | Q % |
|---|---:|---:|---:|---:|---:|---:|---:|
| TE | 4 | 0 | .0722 → .0499 | 23.99 → 6.09 | 3.05 → −.69 | — | — |
| TM | 4 | 0 | .1055 → .0275 | 7.79 → 4.03 | 7.11 → .14 | — | — |
| TE | 4 | .04 | .0666 → .0483 | 23.56 → 6.17 | 2.56 → −.85 | 2.18 → 1.13 | 3.16 → 2.16 |
| TM | 4 | .04 | .1039 → .0299 | 12.62 → 5.07 | 6.78 → −.02 | 12.93 → 2.39 | 12.93 → 4.17 |
| TE | 8 | .04 | .0152 → .0132 | 5.44 → .69 | .58 → −.39 | .45 → .22 | .72 → .42 |
| TM | 8 | .04 | .0466 → .0181 | 5.65 → 2.08 | 4.03 → .65 | 5.38 → .90 | 5.38 → 2.27 |

Q sums absolute quadrant power discrepancies divided by the analytical total.
The test reconstructs the regular internal cylindrical harmonics of orders
0…9 from the exact boundary amplitudes. It integrates TE field intensity or
TM squared gradients with 24 radial × 16 angular midpoint samples per quadrant.
Doubling both counts changes the quadrant vector by less than 0.1% of total
power in L1. This check concerns coarse spatial distribution. In the 4 × 4
lossy disk, raising only the PML thickness from 8 to 12 cells changes scattering
by +0.03880 nm (TE) and −0.00365 nm (TM). Tightening only rtol to 1e−10 changes
either by less than 2e−8 nm. For TM n=1.1+0.01i at N=4, max ΔF improves from
0.0204 to 0.0128 but S changes from −3.63% to −3.68%. Check each observable
separately. The very small 4 × 4 TM scattering error does not persist at N=8.

运行上述命令可复算，附加 --table 输出细网格和低反差数据。合成例采用上述条件，
折射率为 1.5+iκ。箭头从等面积阶梯网格指向亚像素圆。阶梯网格按格心选取后缩放格距
至 R√(π/占用格数)，亚像素圆用 2R/N。两者缓冲 N 格、PML 2N 格，物理厚度略有差异。
对照圆柱解析解，ΔF 为 64 个方向最大复振幅绝对差，Δφ 为观测角 0° 的有符号相位差
（毫弧度），S、A 为散射、吸收相对误差百分比，无损时两法吸收皆零。

Q 为四象限功率绝对偏差之和占解析总吸收的百分比。按解析边界振幅重建 0 至 9 阶内场，
每象限以径向 24、角向 16 个中点积分 TE 场强平方或 TM 梯度模平方。两个方向同时加倍后，
各象限变化绝对值之和小于总功率的 0.1%。该检查只验证粗尺度分配。4 × 4 有损圆仅加厚
PML 至 12 格，TE 和 TM 散射变化分别为 +0.03880 和 −0.00365 nm。仅收紧 rtol 至
1e−10，两者变化均小于 2e−8 nm。若改用 1.1+0.01i 的低反差圆，4 × 4 TM 的 ΔF
从 0.0204 降至 0.0128，但 S 从 −3.63% 变为 −3.68%。应逐项判断，不能由某一网格
上的低误差推断单调收敛。

## Supported finite strip / 介质基底上的有限条纹

Run `python benchmarks/open_plate.py` after installation. Adding a real
substrate_n ≥ background_n switches to a dielectric half space. Specify
gap_nm ≥ 0 as an integer number of grid spacings from the last row's
outer face to z=0. Incidence is from z<0, angle from +z toward +x,
strictly within ±90°. Plane waves and rectangular cells only. The substrate
continues into the side and lower PML. No curved boundary averaging,
beam input, or external heat mapping in this branch.

For lattice pitch h, set ξ=k h sin θ in the host. In each medium use
sin²(ζ/2)=(n k₀ h/2)²−sin²(ξ/2). The background is a discrete incident
plus reflected wave above and a transmitted wave below, phase referenced
to the interface at the center of the x span. For TE use scalar Ey, for
TM scalar Hy. Normalize the incident scalar to one. At the half-grid
interface the normal flux matches and the two adjacent samples extrapolate
to equal means. Thus Y=s tan(ζ/2) where s=1 for TE and (n_host/n)² for
TM. r=(Y₁−Y₂)/(Y₁+Y₂), t=(1+r)cos(ζ₁/2)/cos(ζ₂/2). background reports
these scalar coefficients and phase increments in radians per cell.

Contrast currents use only departures from this bare interface. TM uses
harmonic inverse-permittivity faces, including the contact face and the
flux contour. Report flux_scattering_nm from net scattered bond flux,
absorption_nm from material loss and extinction_nm from work against the
background. No homogeneous angular transform applies here. These widths
use the host k normalization, with continuum irradiance interpretation
as resolution increases. PML reflections can change all three while
leaving the discrete balance accurate.

Synthetic touching strip, 532 nm, 25°, 60 × 20 nm, three equal stripes
of n=1.3, 1.45+0.02i, 1.3 on glass n=1.5. Entries are scattering and
absorption widths in nm. Compare [Sommerfeld integral](substrate2d.md)
with the square TM rule.

| Wave | Pitch nm | Difference stencil | Integral equation |
|---|---:|---|---|
| TE | 20 | 0.24417, 0.18040 | 0.24378, 0.17996 |
| TE | 10 | 0.24110, 0.18001 | 0.24124, 0.17987 |
| TM | 20 | 0.14094, 0.14755 | 0.12751, 0.12555 |
| TM | 10 | 0.13306, 0.13632 | 0.12782, 0.12843 |

固定 PML 厚 200 nm、留白 100 nm。另在 20 nm 网格分别增加吸收边界厚度
和留白。TM 细网格吸收宽度仍相差约 0.00789 nm。5 nm 网格的两种偏振在
默认 500 次迭代内均未达标，不能据此推断连续极限。空基底的散射与吸收应
为零。条纹与基底相隔 30 nm 时再核对镜面对称入射。以上均为合成算例。

### Optional factor fill / 可选预条件器

Set `extra_fill=True` in Python (`true` in JSON) to retain one additional
band in the complex symmetric incomplete LDLᵀ factor. Eliminating a cell
connects its right and lower neighbors. Keep this coupling and its
subsequent updates to the horizontal band. The original five-point matrix
is unchanged. BiCGStab tests the final residual against that original
matrix. The option uses two extra complex arrays over the grid and may
still encounter small pivots or fail to converge.

For the touching strip the 10 nm check compares both choices at fixed
resolution. With fill the previously unresolved 5 nm case converges in
212 TE and 183 TM iterations in the V8 replay (relative residuals below
1e−8). The widths in nm are

| Wave | Finite differences S, A | Integral equation S, A |
|---|---|---|
| TE | 0.240269, 0.179883 | 0.240603, 0.179836 |
| TM | 0.130092, 0.132220 | 0.128112, 0.129688 |

即使线性系统已收敛，TE 散射宽度的两法差异相较 10 nm 反而增大。
TM 吸收宽度差降至约 0.00253 nm。仍需独立判断边界截断与格距误差。

### Outgoing lattice channels / 离散半空间出射谱

With substrate_n, set escape_panels to a positive integer (e.g. 3) for
the optional escape result. It uses the solved contrast sources but
evaluates their radiation on an infinite lattice with a bare interface.
This is independent of the contour-flux readout. Any PML feedback already
present in the contrast sources remains. Require substrate wavenumber
times pitch below 2. Use the same benchmark command as above.

For receiver medium ratio m define q=2 sin(ξ/2)/(k h) and
ζ=2 asin(k h √(m²−q²)/2). Test the source against reciprocal unit
incidence from that medium at −ξ. In the upper evanescent region
use the decaying exponential. The outgoing discrete Green factor is
i/(2s sin ζ), and a unit outgoing plane wave carries s sin ζ in bond
flux. Thus a source overlap F contributes
|F|² dξ/(8πk s sin ζ). Split the integral at |q|=1. On each sign use
|q|=sin θ below 1, and |q|=√(1+(m²−1)sin²θ) above it. These are lattice
coordinates. The supercritical part propagates only in the substrate.
change_nm compares one and two times the requested panel count.

For a unit point source on a matched infinite square lattice the imaginary
part of the on-site Green function below the first saddle is
1/[4 AGM(1,1−(k h)²/4)]. The independent arithmetic-geometric mean
test at k h=0.8 gives 0.27225501139, compared with k times the integrated
width. A continuum factor of 1/4 would miss this check.

在 20 nm 合成条纹上仅把 PML 从 10 格增加到 15 格，出射积分减去轮廓通量的
绝对差，TE 从 0.000218 降至 0.000017 nm，TM 从 0.000188 降至 0.000017 nm。
10 nm 时 TE 的上方、下方普通和超临界截面约为 0.05339、0.10327、0.08477 nm，
与独立积分方程各差不到 0.0002 nm。TM 最大差仍约 0.00237 nm。出射积分与
轮廓的差异用于诊断截断影响，不能作为连续解误差上界。

## Illumination from glass / 基底侧照明

Use `incidence_side="substrate"` for a plane wave in either open2d with
substrate_n or substrate2d. The default is host. Now angle_deg is measured
in the glass from −z toward +x. The interface remains z=0. Keep the same
**incident irradiance perpendicular to the beam** as for unit electric
amplitude in the host. For glass/host index ratio m, the incoming scalar
is Ey=1/√m (TE) or Hy=√m (TM, host impedance units). Do not scale the
reported widths by m again. The returned reflection is a scalar Ey or Hy
ratio at the interface. This convention includes no specular power in
the device scattering width.

For the continuum q=m sin θ, v=m cos θ, w=√(1−q²), Im w≥0. In the host
the TE amplitude is 2v/[√m(v+w)] and the TM electric vector is
(−w,−q)2v√m/(v+m²w), multiplied by exp[i k(q x−w z)].
The difference calculation instead conserves the tangential lattice
phase and uses the decaying root of its discrete dispersion relation.
Its critical angle is grid dependent. The returned host_kz in the
substrate-incident lattice background is a complex phase increment per
cell toward −z. A continuum evanescent mode can still propagate on a
coarse grid near cutoff. Check this before using the widths.

运行 `python benchmarks/open_plate.py`。在无条纹界面以 25° 和 55° 检查
复场和功率。55° 时另检验倏逝衰减。玻璃侧 55° 照明合成接触条纹，
10 nm 网格的差分出射谱与积分方程对照（散射、吸收宽度，单位 nm）如下。

| Wave | Difference lattice | Integral equation |
|---|---|---|
| TE | 0.51213, 0.39619 | 0.50970, 0.39430 |
| TM | 0.35193, 0.29788 | 0.33898, 0.27979 |

TM 吸收仍相差约 0.0181 nm。这里的功率按基底内入射辐照度归一，不能用
倏逝场在界面处的法向净功率作分母。未考虑玻璃背面或仪器光瞳。

### Coherent glass pupil on the lattice / 基底侧相干差分解

Use the same bins as [subfocus](subfocus.md). With substrate_n and
incidence_side="substrate", omit angle_deg and pass e.g.

```json
{"glass_pupil":{"source":"synthetic","power_W":0.001,"panels":3,
  "focus_nm":[0,0],"pupil":[{"range_deg":[30,58],"amplitude":[1,0]}]},
 "escape_panels":3,"extra_fill":true}
```

power_W covers the modeled invariant length. Set glass_pupil.panels
independently of escape_panels. The first integrates coherent incident
amplitudes, the second integrates scattered radiation. Both should be
refined, especially for long focus offsets. No incident quadrature
convergence is implied by linear solver status. The source is referenced
to the lattice phase at focus_nm in uninterrupted glass.

For incident substrate angle θ the tangential phase ξ=m k h sin θ.
Split at the discrete critical angle. The normal bond flux uses sin ζ
with ζ the positive glass normal phase increment. Parseval in ξ requires
multiplying the continuum amplitudes by √[(dξ/dθ)/sin ζ]. For the
coherent cross term the Fourier Jacobian cancels with the integration
measure and bond flux cancels the outgoing pole. Use beam.ports with
escape_panels to get background, scattered, interference and total watts
on both sides. optical_theorem_W compares work with the two cross terms.
balance_W includes the difference between infinite-lattice radiation and
finite-boundary flux. The two diagnostics test different errors.

运行 `python benchmarks/open_plate.py`。两侧反相 TE 照明下，10 nm 与 5 nm
差分网格吸收为 1.969 和 2.449 nW，对应积分方程为 1.960 和 2.446 nW。
有限宽度、入射相干性和数值离散均会影响暗区结果。两法差异不是误差界。

### Near the critical angle / 临界角附近的网格误判

With a substrate there are two choices for mapping a prescribed physical
direction to the lattice. Write q=n_incident sin θ / n_host.

* Default incidence_coordinate="phase" preserves the transverse phase
  advance ξ=k h q. The discrete transverse derivative measures
  q_d=2 sin(ξ/2)/(k h). Bare total reflection starts at |q_d|>1.
* "gradient" preserves q_d=q by ξ=2 asin(k h q/2). The incident angular
  Jacobian gains 1/cos(ξ/2). This places the light line at the continuum
  angle but changes the transverse phase. Require m k h<2. Use the same
  convention for both the incident pupil and its focus phase.

Plane-wave background reports phase_q and gradient_q. For a glass pupil,
background.light_line_mismatch gives the **incident power fraction** on
which the lattice and continuum disagree about propagation, from exact
bin overlap. Zero does not certify phase accuracy or a converged response.

532 nm、玻璃折射率 1.5、无条纹。临界角约 41.810315°。
1 mW 光瞳只占 41.85°–41.90°，连续模型无上方传播波。
20 nm 网格按相位匹配得到 41.930320°，整段误判，TE、TM 上方功率
分别约 149.815 和 306.052 µW。10 nm 时临界角降到 41.840153°，
误判消失。20 nm 按梯度匹配也能恢复全反射，仍需单独检查相位及格距。
安装后执行 `python benchmarks/open_plate.py`。

### 玻璃侧有限角窗口

在 `glass_pupil` 内给出 `glass_edges_deg: [-90,-58,-44,0,44,58,90]`，
顶层指定 `incidence_coordinate: "gradient"` 和 `escape_panels: 3`。
默认按梯度分窗，要求 1–32 个连续窗口，覆盖 −90° 到 +90°，相邻边界差大于 1e−7°。
角度以指向玻璃的法线为零，正向朝 +x，按离散梯度 q=m sin θ 定义，
与格点色散下的群速度方向有差别。镜面项和相干交叉项在入瞳积分中
按每个边界切段。另按 θ 积分散射密度，在两个临界角分段。

`beam.glass_bins` 逐窗给出背景、散射、有符号干涉和总功率（W）。
`scattering_change_W` 只比较散射角积分面板数翻倍的变化。
`glass_minus_lower_W` 将窗口和与原全端口比较，两者共用入瞳求积。
还应独立加密入瞳、格距和吸收边界。

`python benchmarks/open_plate.py` 与 subfocus 对照同一合成条纹、
20 nm 间隙、1 mW 均匀 30°–58° 入瞳、焦点 [20,−40] nm。
TM 在 −58° 至 −44° 的暗窗，20 nm 格距下积分法和格点法分别为
19.771 与 20.477 nW，10 nm 时为 19.537 与 19.896 nW。
44°–58° 窗中背景均为 500 µW，10 nm 时干涉项约 −3.331 和
−3.414 µW。分窗闭合不能保证两法在 20 nW 限值上判断一致。

### 格点能流方向

在 `glass_pupil` 指定 `receiver_coordinate: "flux"` 可按玻璃内远区
格点能流方向划窗。对于横、纵相移 ξ、ζ，流过相邻格点间的功率正比于
sin ξ、sin ζ，故以 atan2(sin ξ, sin ζ) 定义角度。求解器将接收窗
反解为 `gradient_range_deg` 后积分，不重复乘角度雅可比。
显式指定接收坐标 `"gradient"` 或 `"flux"` 也允许入射按 `"phase"`
匹配。入射积分限由格点横向相位反解，入瞳未覆盖的区域仍可接收散射。

532 nm、1 mW、玻璃 1.5、无条纹、59.9°–60.1° 均匀全反射入瞳。
连续极限在 60°–90° 应得 500 µW。按梯度入射并按能流接收，
20、10、5 nm 格距依次得到 0、255.111、439.071 µW。按相位入射
则为 0、0、317.192 µW。安装算例用 4000 个等权方向独立累加验证。
这是离散色散在窄接收边缘上的影响，不能当作实物探测器角度偏差。
