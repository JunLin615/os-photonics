# Weak-guidance channel modes / 弱导通道模式

```js
const channel = require('./os_photonics/channel.cjs');
const index_grid = Array.from({length:15},(_,j) =>
  Array.from({length:15},(_,i) => Math.hypot(i-7,j-7)<4 ? 1.47 : 1.45));
const result = channel({wavelength_nm:1000, spacing_nm:500,
  n_clad:1.45, count:1, index_grid});
console.log(result.modes[0].n_eff); // approximately 1.462806
```

This synthetic coarse circular core illustrates the API. Refine the core
and increase the window before using the result. Run
`node tests/channel.cjs` for an independent parabolic-index comparison.
The example uses a synthetic real index at one vacuum wavelength.

合成圆芯粗网格仅演示接口。使用前应细化芯区并扩大窗口。运行上述测试可复核
抛物线折射率解析对照。示例折射率为单个真空波长下的合成实数。

## Geometry and physics / 几何与物理

Supply a rectangular real index_grid[y][x] with 3–65 samples per axis,
centered on the origin. Column and row numbers increase with +x and +y.
Use equal spacing_nm in both directions. Each outermost sample equals
n_clad, with homogeneous cladding assumed beyond the mapped device.
All samples must be ≥ n_clad. The solver imposes zero field one grid
step outside each edge. Specify count from 1 to 8, default 1.

For exp(iβz − iωt), k = 2π/λ and peak index p, solve

    [−h² ∇² + (kh)² (p² − n²)] ψ = (kh)² (p² − n_eff²) ψ

with the five-point transverse Laplacian at pitch h. The approximation
neglects vector boundary conditions, polarization splitting, loss and
leakage. The implementation restricts Δ = (p² − n_clad²)/(2p²) to
(0, 0.05]. This guard does not ensure scalar accuracy. Check against
a vector model for strong gradients or polarization-sensitive work.

矩形实折射率数组 index_grid[y][x] 每轴 3 至 65 个采样点，原点位于中心，
列、行分别沿 +x、+y 递增，两个方向间距均为 spacing_nm。最外圈取 n_clad，
内部不得低于包层折射率，器件外假定均匀包层。各边再向外一步施加零场边界。
count 指定求解阶数，默认 1，最多 8。

采用 exp(iβz − iωt) 和五点横向差分，忽略矢量边界条件、偏振分裂、损耗与泄漏。
实现限制相对折射率差 Δ 在 (0, 0.05] 范围内。该限制无法保证标量近似的精度，
强梯度或偏振敏感问题需用矢量模型核对。

## Diagnostics / 诊断

Banded Cholesky solves and block inverse iteration with Rayleigh–Ritz
projection target the largest effective indices. The solver keeps up to
three extra trial vectors. diagnostics reports residual_n2, the operator
residual norm divided by (kh)², and margin_n2 = n_eff² − n_clad².
Default tolerance_n2 is 1e−9 with max_iterations 80 (range 1–500).
Unconverged orders, cutoff within the residual and values below cladding
are excluded from modes. Only finite-box bound candidates are returned.
A missing candidate does not disprove physical guidance. Near degeneracy,
compare subspaces because individual real eigenvectors can rotate.

field_m_inv is a real scalar envelope with sum |ψ|² h² = 1 using metres.
The largest absolute sample is positive. This area normalization does
not provide vector power waves. edge_fraction is the fraction of that
norm in the outermost ring. max_transverse_phase_step_rad = kh √(p²−n_clad²)
indicates sampling of transverse oscillations. Neither quantity bounds
mesh or wall error. Repeat at smaller h and separately at larger padding.
Keep the original map and its source with every result.

带状 Cholesky 分解配合分块逆迭代与 Rayleigh–Ritz 投影求最大有效折射率，
最多额外保留三个试探向量。residual_n2 为算子残差范数除以 (kh)²，
margin_n2 为有效折射率平方减包层折射率平方。默认容差 1e−9，迭代上限 80，
可设 1 至 500。未收敛、残差覆盖截止或低于包层的解只记录诊断。
有限窗口内缺少候选模不能排除实际导引。简并附近应比较子空间。

field_m_inv 是实标量包络，按米计算的面积平方范数为 1，最大绝对值处取正。
这种归一化不能直接当作矢量功率波。edge_fraction 给出最外圈范数占比，
max_transverse_phase_step_rad 表示横向振荡采样尺度。二者均非误差上界。
应分别减小网格间距、增大包层留边，并保存原始折射率图和来源。
