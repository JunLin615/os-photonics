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
