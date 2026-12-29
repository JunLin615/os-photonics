# Voxel sphere checks / 体素球对照

Run `node tests/spherecheck.cjs` from the checkout with Node 18+.
在仓库根目录使用 Node 18+ 运行上述测试。以下均为合成数据。
The following inputs are synthetic.

```js
const compare = require('./os_photonics/spherecheck.cjs')
const input = {
  task:'spherecheck',wavelength_nm:532,radius_nm:50,n:[1.5,0.01],
  diameters:[2,3,4,5],max_cells:64,
  rtol:0.05,atol_nm2:1e-8,volume_rtol:0.1
}
for (const match_volume of [false,true]) {
  const report = compare({...input,match_volume})
  console.log(report.reference)
  for (const g of report.grids) {
    console.log(g.cells,g.status,g.reasons,g.volume_relative,g.errors)
  }
}
```

## Geometry / 几何

Compare one homogeneous nonmagnetic sphere to [cubic discrete dipoles](voxel.md).
Supply positive radius_nm and vacuum wavelength_nm, absolute sphere index
n or [n,κ], and a real positive background_n (default 1). Use the same
material at that wavelength in both methods. Illumination is a unit +x
electric wave along +z with exp(−iωt) and the sphere at the origin.
Cross sections in nm² multiply by 1e−18 and incident irradiance in W/m²
to give W. Keep the input and material provenance with results.

将均匀非磁球与[立方体离散偶极](voxel.md)对照。输入正半径 radius_nm、
真空波长 wavelength_nm、球体绝对折射率 n 或 [n,κ] 和正实背景折射率
background_n（默认 1）。双方共用同一波长处的材料。单位 +x 偏振电场
沿 +z 传播，采用 exp(−iωt)，球心在原点。截面单位为 nm²，乘 1e−18
和入射辐照度（W/m²）得到瓦数。应保留输入和材料来源。

diameters is a strictly increasing list of integers 1…128 (default
[2,3,4,5]). For D cells across a diameter, take pitch 2r/D and keep
cubes whose centers are inside or on the sphere. Missing positions
are background. With match_volume:true, retain this mask but rescale
the pitch to (4πr³/(3N))^(1/3) for N occupied cubes. The default false
keeps nominal pitch. nominal_volume_relative and volume_relative are
signed volume differences divided by sphere volume before and after
the optional rescaling. equivalent_radius_nm is the radius of a smooth
sphere with the represented volume. The Mie target radius never changes.

diameters 为 1 至 128 之间严格递增的整数列表，默认 [2,3,4,5]。直径划分
D 格，初始格距为 2r/D，保留格心落在球内或球面上的立方体，其余位置为
背景。match_volume:true 保留格点掩模，将格距改为 (4πr³/(3N))^(1/3)，
N 为保留格数。默认 false 保持原格距。nominal_volume_relative 与
volume_relative 分别为缩放前后的体积差除以目标球体积，保留符号。
equivalent_radius_nm 为与当前格点总体积相同的光滑球半径。Mie 参考
始终使用目标半径。

## Budgets and evidence / 预算与证据

The [Mie reference](mie.md) uses four more multipoles than the default
estimate and reports the absolute changes in order_changes. Angular
integration of the voxel far field uses polar_nodes and azimuth_nodes
(defaults 12 and 24). Each result gives extinction_nm2, scattering_nm2
and absorption_nm2. For each channel, errors reports signed delta
(voxel minus Mie), absolute magnitude and signed relative error, null
for a zero reference. refinement records absolute changes from the
previous computed grid. A small change alone cannot establish accuracy.

[Mie 参考](mie.md)比默认估计多取四阶，order_changes 给出两种截断间
的绝对变化。体素远场角积分使用 polar_nodes 与 azimuth_nodes，默认
12 和 24。各格输出消光、散射、吸收截面。errors 中的 delta 为体素
减 Mie，absolute 为差的绝对值，relative 为有符号相对误差，参考为零
时返回 null。refinement 记录相对前一次实际计算网格的绝对变化。
变化小本身不能保证精度。

Each default direct solve is capped at max_cells (1…64, default 64). The mask is
counted by columns before solving. unknowns = 3N, and dense_matrix_bytes
estimates a single complex double matrix as 16(3N)² bytes. Actual memory
includes elimination workspaces, arrays and runtime overhead. Dense
work grows cubically with N. The table lists each status.

默认直接求解受 max_cells 限制（1 至 64，默认 64）。求解前按列统计格数。
未知数为 3N，dense_matrix_bytes 仅估计一份双精度复矩阵的字节数
16(3N)²，实际内存还包括消元工作区、数组和运行时开销。稠密计算耗时
随 N 的三次方增长。状态含义如下。

| Status | Meaning | 含义 |
| --- | --- | --- |
| over_budget | Size counted, solve skipped | 已计数，超预算跳过求解 |
| unresolved | Voxel solver rejected the model or failed numerically | 体素求解器不支持该模型或发生数值失败 |
| computed | No tolerances supplied | 已计算，未指定容差 |
| within_limits | All requested checks passed on this grid | 此网格通过所设检查 |
| outside_limits | See reasons for failed quantities | 见 reasons 中超限项目 |

Omit all three limits or supply all three. For reference value C,
the absolute limit is atol_nm2 + rtol × |C| for that channel and its
Mie order change. Check voxel balance against the extinction limit,
Mie angular residual against the scattering limit, and absolute volume
fraction error against volume_rtol. The limits in the example are
illustrative. Reaching them does not validate other sizes, host media,
contrasts or orientations.

三项限值同时省略或同时指定。参考值 C 的通道及 Mie 截断变化使用绝对
限值 atol_nm2 + rtol × |C|。体素能量残差按消光限值核对，Mie 角积分
残差按散射限值核对，体积相对误差绝对值与 volume_rtol 比较。上例限值
仅供演示，不能推广到其他尺寸、背景、材料反差或取向。

## Example errors / 样例误差

Mie gives extinction 331.70326, scattering 222.25353 and absorption
109.44973 nm². The table gives signed errors in percent.
Mie 消光、散射、吸收依次为 331.70326、222.25353、109.44973 nm²。
下表为有符号百分比误差。

| Pitch / 格距 | D | N | Volume / 体积 | Extinction / 消光 | Scattering / 散射 | Absorption / 吸收 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Nominal / 原始 | 2 | 8 | +90.99 | +200.26 | +253.36 | +92.42 |
| Nominal / 原始 | 3 | 19 | +34.40 | +66.66 | +80.70 | +38.14 |
| Nominal / 原始 | 4 | 32 | −4.51 | −7.41 | −8.46 | −5.29 |
| Matched / 等体积 | 2 | 8 | 0 | −1.74 | −0.86 | −3.52 |
| Matched / 等体积 | 3 | 19 | 0 | +0.70 | +0.80 | +0.51 |
| Matched / 等体积 | 4 | 32 | 0 | +0.07 | +0.33 | −0.46 |

D=5 needs 81 cells and is skipped under the direct budget. Matching volume also moves centers,
so this comparison cannot isolate a pure volume effect. Boundary shape,
dipole approximation and angular sampling still need independent checks.

D=5 需 81 格，直接解超预算而跳过。等体积缩放同时改变了格心位置，因此无法从
这两组结果分离出纯体积效应。边界形状、偶极近似和角采样仍需独立核对。

## Iterative grids / 迭代网格

```js
// Reuse input above, overriding the direct budget.
const larger = {...input,solver:'iterative',match_volume:true,
  diameters:[4,5,6],max_cells:136}
for (const iteration_rtol of [1e-10,1e-12]) {
  const report = compare({...larger,iteration_rtol})
  console.log(report.reference.order_changes,report.reference.angular_error_nm2)
  for (const g of report.grids) {
    console.log(g.cells,g.status,g.iteration,g.scattering_nm2,g.refinement,g.errors)
  }
}
```

solver defaults to 'direct' with no automatic fallback. Set 'iterative'
to use [voxeliter](voxeliter.md) for every grid. Its max_cells defaults
to 256 (1…1024). dense_matrix_bytes then describes a hypothetical direct
matrix. See iteration.budget for actual Krylov basis estimates and pair
counts. Each solve uses iteration_rtol (default 1e−10), balance_rtol
(1e−7), max_iterations (80) and restart (12). These four controls apply
only to 'iterative'. The comparison limit rtol is independent.

solver 默认为 'direct'，不会自动切换。选择 'iterative' 后所有网格均由
[voxeliter](voxeliter.md) 求解，max_cells 默认 256（1…1024）。
此时 dense_matrix_bytes 只用于估计假设采用直接解时的矩阵大小。
iteration.budget 给出 Krylov 基底存储估计及点对数。每次迭代求解使用
iteration_rtol（默认 1e−10）、balance_rtol（1e−7）、max_iterations
（80）及 restart（12）。这四项只适用于迭代解，与截面对照限值 rtol
相互独立。

iteration.residual is the explicitly recomputed relative field equation
residual. Inspect iteration.history, iterations and matvecs for work and
stagnation. A failed linear or power check yields unresolved with
iteration.status in reasons. These rows cannot pass limits or enter
refinement. Over-budget grids are counted before invoking either solver.

iteration.residual 为显式重算的场方程相对残差。结合 iteration 下的
history、iterations、matvecs 检查成本与停滞。线性求解或功率核对失败
时标为 unresolved，reasons 记录 iteration.status。失败行不会通过限值
或参与 refinement。超预算网格在调用求解器前已跳过。

For 81 cells tightening the residual target changes scattering by
2.62e−9 nm². The Mie order change is 1.14e−13 nm² and its angular
residual is −7.39e−13 nm². These differences indicate sensitivity,
without bounding the absolute error. At the default iteration target
the scattering changes by 1.085 nm² from 32 to 81 cells and 0.197 nm²
from 81 to 136. Yet the relative differences from Mie grow from +0.327%
to +0.815% to +0.904%. A decreasing grid step difference and a successful
linear solve do not establish geometric convergence.

81 格时收紧残差限值引起的散射截面变化为 2.62e−9 nm²，Mie 增阶变化
为 1.14e−13 nm²，角积分残差为 −7.39e−13 nm²。这些差值反映敏感性，
无法给出绝对误差上界。默认迭代容差下，32 至 81 格与 81 至 136 格
散射截面变化分别为 1.085 和 0.197 nm²，但相对 Mie 的偏差从 +0.327%
增至 +0.815% 和 +0.904%。相邻网格差减小且线性求解通过仍无法证明
几何收敛。

## FFT grid comparison / 卷积网格对照

```python
from os_photonics import solve
grids = solve(dict(task="spherecheck", solver="fft", wavelength_nm=532, radius_nm=60,
                   n=[1.5, .01], diameters=[6, 10, 14], max_cells=1600,
                   polar_nodes=6, azimuth_nodes=12, match_volume=True,
                   iteration_rtol=1e-8, balance_rtol=1e-6))["result"]["grids"]
for g in grids:
    print(g["cells"], g["status"], g.get("errors"))
```

For the synthetic homogeneous sphere, 136, 552 and 1472 cells give
scattering deviations of +0.741%, +1.105% and +0.858% from Mie.
Absorption deviations are +0.258%, +1.047% and +0.779%. The last
grid uses 32³ padded sites (4.5 MiB for the transform buffers).
Matching volume does not match boundary shape. Compare with
[the pair operator](voxeliter.md) separately for implementation error.

合成球的三个等体积网格精度不单调。即使线性残差通过，散射和吸收仍需
对照 Mie。FFT 通过减少格点交互成本允许更大算例，不改善格内场近似。
