# Axial two-sphere scattering / 双球轴向多次散射

```js
const run = require("./os_photonics/dimer.cjs")
const sample = {"task":"dimer","radius_nm":50,"gap_nm":25,"indices":[[1.6,0.01],[1.45,0.02]],"wavelength_nm":532,"diameter_cells":4}
const r = run(sample)
console.log(r.status, r.midpoint_Ex, r.sphere_absorption_nm2, r.voxel.difference)
```

Two nonmagnetic spheres of the same radius R lie on z at ±(R+gap_nm/2).
indices lists passive absolute indices in **negative, positive z** order.
Use n or [n,κ] for each, real background_n (default 1), vacuum wavelength
and lengths in nm. The incoming plane wave is x polarized, travels toward +z,
has unit field at the origin and time dependence exp(−iωt). S1 and S2 follow
[mie](mie.md), referenced to the midpoint. angles_deg is measured from +z.
Differential cross section averages over azimuth. Multiply cross sections in
nm² by 1e−18 and incident W/m² to get watts.

两个等半径非磁球沿 z 轴布置，中心位于 ±(R+gap_nm/2)。indices 按**先负 z、后正 z**
列出两球绝对折射率 n 或 [n,κ]。背景折射率为正实数，默认 1，真空波长和长度单位 nm。
x 偏振平面波沿 +z 传播，原点入射场为 1，时间约定 exp(−iωt)。S1、S2 沿用 Mie 约定，
以双球中点为相位参考，散射角从 +z 计，微分截面为方位平均。截面乘 1e−18 和辐照度
W/m² 得 W。

## Coupled multipoles / 多极耦合

Use regular M_odd and N_even vector spherical waves of azimuthal order one
about each center. The diagonal response to the local incident coefficients
is −b_l and −a_l from Mie theory. To translate an outgoing wave to the other
center, project i H_r and E_r on the receiving sphere, with H scaled by host
impedance. Use the respective sin φ and cos φ coefficients and the functions
√(1−μ²) P′_l(μ) of squared norm 2l(l+1)/(2l+1). Each unknown includes its
radial factor l(l+1) j_l(kR)/(kR). The finite system solves all repeated
interactions by pivoted elimination. Neither the voxel field nor an effective
polarizability enters this solution.

Integrate coherent far-field power and evaluate extinction from forward amplitude.
Each sphere's absorption uses its total regular coefficients and the Wronskian
loss factors from mie. midpoint_Ex is the complex total field between the spheres,
including incident light. Symmetry cancels y and z components there. single_pass_Ex
omits repeated scattering but retains both finite spheres and their illumination phases.

轴向照明只激发方位阶数一。各中心展开为正则 M_odd、N_even 矢量球波，用 Mie 系数
−b_l、−a_l 求出出射响应。将另一个球的出射波在接收球面上投影到 i H_r 和 E_r，
H 已乘背景阻抗。用 √(1−μ²) P′_l(μ) 的正交性提取模式，未知量包含径向因子
l(l+1) j_l(kR)/(kR)，主元消去求解全部往返耦合。积分相干远场求散射，前向振幅给出消光。
两球各自吸收由总正则入射系数及 Mie 解析损耗因子计算。midpoint_Ex 为中点总电场复振幅，
包含入射场，另两方向因对称性为零。single_pass_Ex 仅省去球间再散射。

## Resolution / 分辨率

Use 0.03 ≤ kR ≤ 3, k times center separation ≤ 12 and gap ≥ 0.02R, with k
the host wavenumber. The multipole order L defaults to 10 (4–15). Repeat with
L−2 at fixed 4L+12 Gauss nodes and with 2L+8 nodes at fixed L. Differences are
fine minus reduced. The metric takes the maximum of complex midpoint change
in incident-field units, power changes including individual sphere absorption,
and power imbalance. Normalize powers by the larger of absolute extinction and
scattering plus absolute absorption. Above rtol (default 0.001) return unresolved.
These changes do not bound the error, particularly near contact or resonances.
No touching spheres, oblique illumination or different radii.

可用范围如上，k 为背景波数。阶数默认 10，可取 4 至 15。固定节点降两阶，固定阶数
减少高斯节点，输出细解减粗解。按单位入射场衡量中点复场变化，功率变化及不平衡按
消光绝对值与散射加吸收绝对值中较大者归一。最大项超过 rtol（默认 0.001）报告
unresolved。近接触和共振时需特别检查加密结果，变化量不能保证误差上界。限等半径、
非接触、轴向照明。

Optional diameter_cells (2–10) requests a [voxeliter](voxeliter.md) whole-cube
center mask. The z=0 plane of grid centers remains empty, so voxel.gap_nm can
exceed a narrow physical gap. Check actual centers, volume and solver status.
Only converged comparisons give voxel.difference (voxel minus multipole).
The returned voxel.device permits reuse. Omit diameter_cells to skip this solve.

可选 diameter_cells（2 至 10）启用整格体素对照，z=0 的格心平面为空，实际空隙可能被放大。
检查体素间隙、质心、体积与求解状态。两者通过才给出体素减多极解差值。
voxel.device 可重用。省略该参数可只算多极解。

## Synthetic checks / 合成检验

Run `node tests/dimer.cjs` for translated Mie phases, reciprocity upon index
reversal, lossless balance, a quasistatic limit and dense voxel field comparison.
For the example above midpoint_Ex = 0.789102 + 0.055196i versus single-pass
0.771749 + 0.060327i. Vary diameter_cells to reproduce the table.
With gap_nm=1, the default order fails the midpoint check despite power balance.

测试覆盖平移 Mie 相位、调换材料后的消光互易性、无损平衡、静电极限与稠密体素场对照。
更改示例的 diameter_cells 可复算下表。间隙缩至 1 nm 时，默认阶数虽功率闭合，
仍未通过中点场检查。

| D | cubes | voxel gap nm | Δ scattering nm² | abs ΔEx |
|---|---|---|---|---|
| 3 | 30 | 33.33 | +141.51 | 0.03423 |
| 4 | 64 | 25 | −49.66 | 0.02512 |
| 5 | 138 | 20 | +49.90 | 0.04014 |
| 6 | 224 | 16.67 | −7.53 | 0.03291 |

## Internal absorption map / 球内吸收分布

```js
const run = require("./os_photonics/dimer.cjs")
const thermal = run({"task":"dimer","radius_nm":50,"gap_nm":25,"indices":[[1.6,0.01],[1.45,0.02]],"wavelength_nm":532,"heat":{"irradiance_W_m2":1000000,"nodes":6}})
console.log(thermal.heat.status,thermal.heat.spheres.map(s=>[s.power_W,s.centroid_nm]))
```

Optional heat requires incident irradiance_W_m2 perpendicular to the incoming
wave. The additional range for each internal |kR m| is 0.03–6, where m is the
index relative to the host. Use heat.nodes from 2 to 12 (default 6). Each
sphere is integrated in radius and cos θ on both hemispheres separately,
doubling the base Gauss node count on each axis. Azimuth is analytic.

可选 heat 要求垂直入射光束的辐照度 irradiance_W_m2。每球内尺寸参数 |kR m| 限于
0.03 至 6，m 为相对背景的折射率。heat.nodes 取 2 至 12，默认 6。
对两个半球分别按半径和极角余弦做高斯积分，每轴节点数加倍。方位向解析积分。

The two power calculations share the coupled incident modes. The map does
not use the Mie loss coefficients or rescale the integrated power. Match
tangential E and H for each regular interior wave. For x=kR, f=j_l(mx),
h=h_l^(1)(x), and D denoting (t f(t))′/t at the corresponding argument,
multiply the regular incident M and N coefficients respectively by

```
(i/x²) / (f D_h − m D_f h)
(i/x²) / (m f D_h − D_f h)
```

The numerator follows from the spherical Wronskian. Evaluate the regular
waves by series, sum complex amplitudes before squaring, and compute
I × 10⁹ k Im(m²) |E|² in W/m³ with k in nm⁻¹. This assumes all optical
loss is converted locally to heat. No temperature or thermal transport
is solved.

两条吸收路径共享双球入射模式。图中不使用 Mie 损耗系数，也不按总功率缩放。
用切向电磁场连续条件和球函数朗斯基恒等式得到上式内场系数。按级数计算正则波，
先相干求和，再计算吸收密度。假设吸收就地转热，未求温度或热传输。

Each sphere's rings are quadrature samples, not spatial cells. radius_nm
and mu are local spherical coordinates, rho_nm and z_nm are cylindrical
coordinates in the original frame. The density at lab azimuth φ from +x is

```
xz_W_m3 cos²φ + yz_W_m3 sin²φ
power_W = (xz_W_m3 + yz_W_m3) × volume_nm3 × 0.5 × 10⁻²⁷
```

volume_nm3 includes the full azimuthal weight. facing_W integrates the
hemisphere pointing into the gap. outer_W covers the reverse hemisphere.
centroid_nm is global and null at zero power. Do not treat ring weights
as disjoint voxels or use the map as a conservative thermal mesh directly.

rings 为求积节点。radius_nm 与 mu 是球心局部半径与极角余弦，rho_nm、z_nm 为全局柱坐标。
方位角从 +x 计。volume_nm3 已含整圈权重。facing_W 为朝间隙半球的功率，outer_W 为背向半球
功率。centroid_nm 为全局吸收质心，零功率时为 null。环权重没有互不重叠的体素边界，
不能直接当作守恒传热网格。

Check heat.status separately. The per-sphere errors include the volume
minus modal integral, summed absolute hemisphere changes under quadrature
refinement, and an upper estimate of the integrated absolute azimuthal
density change from L−2 to L on the same nodes. Normalize by the larger
of integrated and absolute modal power. If the maximum exceeds rtol or
the optical result is unresolved, the heat result is unresolved. No
pointwise error bound follows.

In the synthetic example the two powers are 101.003 and 233.747 pW.
The latter splits into 114.762 pW facing and 118.985 pW outer. Its centroid
is z=62.999 nm. Both integral differences are below 1.3×10⁻¹² nm². With
heat.nodes=2 the optical result passes while heat refinement fails. Tests
also check both meridians against weak-loss host and static sphere limits.

单独检查 heat.status。逐球比较体积分与模式损耗、加密前后两个半球功率绝对差之和、
同一节点上降两阶引起的方位密度变化绝对值积分上估计。以两条路径较大的功率归一，
超过 rtol 或光学解未收敛则标为 unresolved。这不保证逐点误差。
合成例两球分别吸收 101.003 和 233.747 pW，后球面对间隙和背向间隙分别为 114.762、
118.985 pW，质心 z=62.999 nm。heat.nodes=2 时光学解通过但热源加密检查失败。
测试还比较了弱损耗背景与静电球极限下两条子午面的局部密度。
