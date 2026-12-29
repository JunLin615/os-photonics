# Forward modal propagation / 正向模态传播

```js
const taper = require('./os_photonics/taper.cjs');
const core = offset => Array.from({length:15},(_,j) =>
  Array.from({length:15},(_,i) => Math.hypot(i-7-offset,j-7)<4 ? 1.47 : 1.45));
const result = taper({
  wavelength_nm:1000, n_clad:1.45, spacing_nm:500,
  incident:[[1,0]], refine:true,
  slices:[{z_nm:0,index_grid:core(0)}, {z_nm:50000,index_grid:core(1)}]
});
console.log(result.retained_fraction, result.refined.retained_fraction);
```

For these synthetic shifted cores the one-mode fraction changes from
0.92874 to 0.96324 with a midpoint. This is a discretization warning.
Run `node tests/taper.cjs` to check uniform propagation and independent
field reconstruction. No measured loss or absolute wattage is inferred.

合成偏移芯区只保留一个模式，插入中间截面后保留比例从 0.92874 变为 0.96324，
说明纵向离散仍有影响。上述测试检查均匀段传播和独立实空间场重建。
不据此推断实测损耗或绝对功率。

## Conventions / 约定

Use a common [channel](channel.md) grid at all increasing z_nm positions.
Keep the same origin, transverse pitch, uniform cladding and vacuum
wavelength in nm. Propagation follows +z with exp(−iωt).
incident is an ordered list of [real, imaginary] modal coefficients at
the first plane. Its length sets count (1–8). Include explicit zeros for
unexcited orders. Use the same count and solver settings as for any
input modal projection, since degenerate modes may rotate within a subspace.
The channel basis uses unit area norm, with the largest sample positive.
The sum of squared coefficient magnitudes is a scalar power proxy.

所有 z_nm 严格递增的截面共用同一[通道网格](channel.md)，原点、横向间距、
均匀包层和真空波长保持一致。沿 +z 传播，时间约定 exp(−iωt)。
incident 为首截面按阶次排列的 [实部,虚部] 模态系数，长度决定 count（1 至 8）。
未激励阶次填零。简并模式可能在子空间内旋转，输入投影应沿用相同阶数与求解参数。
模式面积范数为一，最大幅值点取正，系数模平方之和表示标量功率尺度。

## Algorithm and diagnostics / 算法与诊断

For each interval Δz, propagate half a step in the left basis, project
with the real signed overlap Oji = h² Σ ψright,j ψleft,i, and propagate
half a step in the right basis. Each diagonal propagation factor is
exp(iβ Δz/2) using metres. The overlap matrix retains sign changes and
mode mixing. Its rows follow the next plane's modes and its columns
the previous plane's modes. Each segment reports complex outgoing
coefficients after the second half step. The final outgoing_orders
identifies rows even if the available mode count changes.

每段先按左侧基底传播半步，再用带符号重叠矩阵投影，最后按右侧基底传播半步。
每个模式乘以 exp(iβ Δz/2)，长度用米。重叠矩阵按网格面积积分，保留符号和模式
混合，行对应下一截面，列对应上一截面。每段输出第二个半步后的复振幅。
若可用模数改变，末端 outgoing_orders 给出对应阶次。

- retained_fraction is the running norm squared divided by incident norm
  squared. Segment discarded_fraction is the local decrease relative to
  that same input. The top-level value sums these decreases.
- omitted_by_input gives 1 minus each overlap column's squared norm.
  These separate launches do not capture interference in a superposition.
- max_relative_phase_rad is the largest endpoint modal β spread times Δz.
  Inspect planes for edge fractions, cutoff margins and numerical residuals.
  An empty or unresolved basis yields null retained_fraction.
- refine inserts a midpoint by averaging n² pointwise. longitudinal_delta
  compares retained fraction and the complex output difference norm
  relative to input norm. Include physical intermediate profiles where
  available. Repeat with more modes, smaller transverse pitch and a
  larger window separately.

保留比例以初始范数平方为分母。每段 discarded_fraction 使用同一分母，
总值为各段之和。omitted_by_input 为一减各重叠矩阵列的范数平方，不含多模
相干干涉。max_relative_phase_rad 为两个端面中较大的传播常数跨度乘段长。
检查各截面边缘占比、截止裕度及迭代残差。基底为空或未解时保留比例为空。

refine 取各点 n² 的平均值插入中面，longitudinal_delta 给出保留比例变化
和相对于输入范数的输出复场差范数。应优先提供实际中间截面，再分别增加
保留模式、减小横向间距及扩大窗口。

This forward-only weak-guidance model rejects reflections:true.
It omits backscatter, polarization conversion, radiation transport
and re-entry of discarded fields. Projection deficits depend on the
retained basis and slicing. They cannot be assigned to heat or measured
insertion loss. Avoid interpreting abrupt jumps with this model.

此正向弱导近似拒绝 reflections:true。模型忽略反射、偏振转换、辐射传播及被舍弃
场的再耦合。投影差额随基底和分段改变，不能当作热量或实测插入损耗。
突变结构不宜采用此模型解释。
