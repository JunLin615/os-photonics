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
