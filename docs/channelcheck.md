# Independent channel checks / 通道模式分项核验

```js
const channelcheck = require('./os_photonics/channelcheck.cjs');
const index_grid=Array.from({length:15},(_,j) =>
  Array.from({length:15},(_,i) => Math.hypot(i-7,j-7)<4 ? 1.47 : 1.45));
const input={wavelength_nm:1000,n_clad:1.45,spacing_nm:500,index_grid,padding_cells:3};
const r=channelcheck(input);
console.log([r.window_comparison.matches[0],r.mesh_comparison.matches[0],r.warnings]);
```

In this synthetic example, padding changes the fundamental effective
index by +1.94×10⁻⁵ and the nested mesh by −3.27×10⁻⁴. Both overlap
powers exceed 0.999. A high overlap alone cannot validate phase over
a long path. Run `node tests/channelcheck.cjs` for the independent
power and overlap sums, analytic parabolic profile, clustered modes,
a cutoff-sensitive case and a deliberately unconverged solve.

合成算例中扩窗和加密分别使基模有效折射率变化 +1.94×10⁻⁵ 和 −3.27×10⁻⁴，
两次重叠功率均大于 0.999。高重叠仍不足以保证长程相位精度。测试覆盖独立
求和、抛物线解析解、近简并、截止敏感和主动限制迭代次数的未收敛情况。

## Geometry / 几何

Use [channel](channel.md) inputs, axes, scalar power normalization and
exp(iβz − iωt). Start with 3–32 nodes per axis and a cladding rim.
All three solves retain wavelength, cladding, mode count and eigensolver
settings. Each comparison changes one geometric discretization.

- `window` adds padding_cells (default 3) of homogeneous cladding per
  side at fixed pitch h, up to 65 nodes per axis.
- `mesh` halves h without padding. Channel imposes zero field one step
  beyond each extreme node. To preserve the wall separation (N+1)h
  this requires 2N+1 new grid samples per axis. Old zero-based index i
  moves to 2i+1.
- Supply `refined_grid` sampled from the same physical section with
  exact agreement at shared nodes. Without it, the solver bilinearly
  interpolates n² with cladding outside. That tests the interpolant,
  not newly resolved material features. For a sharp interface prefer
  nested samples from the original geometry.

沿用 channel 的输入、坐标、标量功率归一和相位约定。每轴初始 3–32 点，
边缘为包层。三次计算采用相同波长、包层、阶数和本征求解设置。
window 保持间距不变，每侧增加 padding_cells 个包层点，默认 3，最多扩至
每轴 65 点。mesh 不扩窗，将间距减半。外部零场边界相距 (N+1)h，因此每轴
变为 2N+1 点，原零基索引 i 对应 2i+1。可提供同一截面的细网格 refined_grid，
共有节点须完全一致。默认对 n² 作双线性插值，外侧延拓包层，仅验证插值模型。
对陡峭界面应由原几何重新采样。

## Reading the reports / 结果解读

Mode power uses h² Σ|ψ|² with h in metres. `shared_power` counts the
same rectangle of width Nx h and height Ny h from the original cell
faces. Fine samples on a face receive half weight along that axis.
`edge_fraction` uses each run's own outer ring, whose thickness changes
with pitch. Effective area uses power²/(h² Σ|ψ|⁴) and is reported in μm².

总功率按米制网格面积求和。shared_power 采用原网格像元外边界围成的固定
矩形，细网格处于边界线上的样点在对应轴上取一半权重。edge_fraction 使用
各自最外圈，厚度随间距变化。有效面积由功率平方除以场模四次方积分得到。

The baseline field is extended by zero for the window comparison or
bilinearly interpolated to the mesh including zero at the external walls.
`mapped_power` precedes renormalization. `overlap_powers` gives normalized
squared inner products in target_orders order. `projection_power` sums
over the returned candidate subspace. Most-overlapping matches are chosen
independently for each baseline mode. Signed deltas are candidate minus
baseline. Inspect shared_match, order_exchange, clustered_orders and
weak_overlap before interpreting any delta. A near-degenerate pair can
rotate as a basis even when its subspace is stable.

基线场扩窗时补零，加密时连同外部零场节点双线性插值。mapped_power 为重新
归一前的映射功率。overlap_powers 按 target_orders 顺序给出归一内积模方；
projection_power 是候选模空间的投影功率。逐个基线模式独立选择最大重叠，
差值取候选减基线。若多个基线模式指向同一候选、阶次交换、近简并或重叠弱，
不能直接把差值解释为同一物理模式的变化。

Defaults min_overlap = 0.95 (power), cluster_gap_n2 = 10⁻⁶ and
cutoff_margin_n2 = 10⁻⁵ are adjustable warning thresholds. Compare
n_eff² separations and cladding margins with residuals and shifts.
Missing modes, status changes and unconverged orders remain visible.
No warning is a convergence certificate. A finite scalar box cannot
establish physical cutoff, leakage, polarization or vector accuracy.

默认预警阈值均可调，分别对应重叠功率、有效折射率平方间距和包层裕量。
同时检查残差和分项变化。缺失模式、状态变化和未收敛阶次均保留。即便没有
警告也不能证明收敛。有限标量窗口不能确定实际截止、泄漏、偏振或矢量精度。
