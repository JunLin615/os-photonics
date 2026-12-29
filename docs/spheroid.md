# Dynamic spheroid benchmark / 旋转椭球动态全波对照

```js
const run = require("./os_photonics/spheroid.cjs")
const sample = {"task":"spheroid","equatorial_nm":85,"polar_nm":100,"n":[1.5,0.02],"wavelength_nm":532,"diameter_cells":6}
const r = run(sample)
console.log(r.status, r.boundary_relative_l2, r.scattering_nm2, r.voxel)
```

The scatterer is a homogeneous, isotropic, nonmagnetic spheroid centered at
zero with semiaxes (equatorial_nm, equatorial_nm, polar_nm). Specify vacuum
wavelength and **radii** in nm, absolute passive index n or [n,κ] and real
background_n (default 1). Plane wave along +z, unit x polarization, exp(−iωt).
For host wavenumber k, maximum radius R and relative index m, require
0.01 ≤ kR ≤ 5, 0.001 ≤ |mkR| ≤ 6 and maximum/minimum radius ≤ 1.5.
Optional angles_deg are scattering angles from +z. Omit diameter_cells for
the independent Maxwell boundary solution alone.

均匀、各向同性、非磁旋转椭球位于原点。输入赤道与极向**半径**、真空波长（nm）、
绝对折射率 n 或 [n,κ]、实背景折射率（默认 1）。沿 +z 入射，单位 x 偏振，时间因子
exp(−iωt)。k 为背景波数，R 为最长半轴，m 为相对背景的折射率。限定 0.01 ≤ kR ≤ 5、
0.001 ≤ |mkR| ≤ 6、最大最小半轴比不超过 1.5。angles_deg 从 +z 计。不指定
diameter_cells 时只计算独立的麦克斯韦边界解。

## Boundary solution / 边界解

Use outgoing vector spherical waves outside and regular ones inside. Axial
incidence leaves only azimuthal order one. Each degree l contributes exterior
and interior M_odd and N_even amplitudes. For radial function f (spherical Hankel
of the first kind or spherical Bessel), D = (ρ f)′/ρ and ρ the local wavenumber
times surface radius, use π_l = P′_l(cos θ) and τ_l = d(sin θ π_l)/dθ.
After factoring out cos φ for E_t,H_φ and sin φ for E_φ,H_t, let
g = d log r(θ)/dθ, h = √(1+g²),

```
M = π_l f / h                  B = τ_l f
N = [τ_l D + g l(l+1) sin θ π_l f/ρ] / h
A = π_l D

(E_t, −E_φ, H_t, H_φ)
M_odd  = (M, B, −i m N, −i m A)
N_even = (N, A,  i m M,  i m B)
```

The exterior uses m = 1. H includes the host impedance. Enforce the four
tangential continuities by area-weighted complex least squares at 2L+4
Gauss nodes in cos θ. Scale columns before reorthogonalized QR, exposing
the smallest pivot as an indicator only. The direct scattered field has no
voxel inputs. For exact host matching use the analytic zero solution.

轴向入射仅需方位阶数一。外部使用出射球波，内部使用正则球波。每阶 l 各有内外两组
电磁多极系数。上式 g 为表面半径对极角的对数导数，H 已乘背景阻抗，外部 m=1。
在 cos θ 的 2L+4 个高斯点对四个切向连续条件按面积加权，以列缩放和二次正交化
QR 解复数最小二乘。最小主元仅作诊断。全波解不使用体素信息，折射率完全匹配时取解析零解。

Following the Mie convention, the far field is i exp(ikr)/(kr) times
(S2 cos φ, −S1 sin φ) in the θ,φ basis. differential_nm2_sr averages over
azimuth. Extinction uses the forward optical theorem, scattering integrates
the far field, and absorption independently integrates inward Poynting flux
just inside the surface. Cross sections in nm² multiply by 1e−18 and incident
W/m² for power in W. Small negative loss from cancellation is retained.

远场按 Mie 约定，在 θ、φ 基底为 i exp(ikr)/(kr) 乘 (S2 cos φ, −S1 sin φ)。
微分截面为方位平均。消光取前向光学定理，散射积分远场，吸收独立积分内表面向内的
坡印廷通量。截面乘 1e−18 与入射 W/m² 得 W，保留相消导致的微小负吸收。

## Error checks / 误差检验

* order L defaults to 12 (4–26). Test the four field jumps at a different
  4L+9 node set in surface L² relative to incident traces. Repeat at L−2
  keeping nodes fixed, then L keeping just L+4 nodes. Report signed changes
  and angular L² differences of complex far fields relative to the fine field.
* The metric takes the maximum of these relative field errors, power changes,
  balance error and negative absorption, scaling powers by the larger of
  |extinction| and scattering + |absorption|. Above rtol (default 0.001) status
  is unresolved. A single centered expansion can converge poorly for aspherical
  surfaces. These checks are estimates and may miss errors in weak channels.
* Optional diameter_cells reuses [ellipsoid](ellipsoid.md) for the grid and
  its [voxeliter](voxeliter.md) x-polarized run. This option incurs the three
  polarizations of that benchmark. Only report voxel minus dynamic differences
  if both calculations pass. Grid and reference statuses are independent.

默认阶数 12（4 至 26）。在另一组 4L+9 个节点检查切向场跳量相对入射场的面积加权
L² 范数。另固定节点降两阶、固定阶数减至 L+4 个节点，对比复远场及截面。
功率项按消光绝对值与散射加吸收绝对值两者较大值归一。误差指标还包含功率不平衡和负吸收，
最大值超过 rtol（默认 0.001）则报告 unresolved。单中心展开在非球面可能收敛较差，
弱通道仍需独立加密。可选体素比较复用 ellipsoid 的三轴计算，仅取沿 +z 入射的 x 偏振结果。
两种状态分开报告，仅在两者通过时给出体素减动态解差值。

## Synthetic evidence / 合成检验

Run `node tests/spheroid.cjs` for a complex Mie sphere comparison in a host
of index 1.2, a lossless oblate spheroid, low-frequency prolate limit and
under-resolved truncation. In the example above kR ≈ 1.181. L = 12 gives
6028.47699 nm² scattering, 1536.61627 nm² absorption, relative boundary
mismatch 3.25×10⁻⁵. L = 20 gives 6028.47693 and 1536.61626 nm².
Vary diameter_cells in the example to reproduce these signed differences.

测试覆盖背景折射率 1.2 下的复 Mie 球解、无损扁球、长球低频极限及阶数不足。
示例 kR ≈ 1.181，12 阶散射、吸收分别为 6028.47699、1536.61627 nm²，
边界相对失配 3.25×10⁻⁵。20 阶得到 6028.47693、1536.61626 nm²。
更改示例中的 diameter_cells 可复算下表，误差含几何与电磁离散两项。

| Diameter cells | Cubes | Δ volume nm³ | Δ scattering nm² | Δ absorption nm² |
|---|---|---|---|---|
| 4 | 32 | +973599 | +4203.56 | +429.05 |
| 5 | 41 | −402401 | −1830.94 | −316.13 |
| 6 | 72 | −359734 | −1470.63 | −259.82 |
| 7 | 135 | +122287 | +84.54 | +22.77 |
| 8 | 200 | +98599 | −62.81 | +5.07 |
