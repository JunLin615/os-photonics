# Finite 2D slab-guide scattering / 二维平板波导有限段散射

```js
const guide2d = require('./os_photonics/guide2d.cjs');
const p=[1,1,1,2,2,1,1,1];
const input={wavelength_nm:1000,polarization:'TE',spacing_nm:100,dz_nm:50,index_grid:[p,p,p,p]};
const r=guide2d(input);
console.log([r.R,r.T,r.guided_R,r.guided_T,r.balance_error,r.left.spectrum]);
const defect=p.slice();
defect[5]=2.3;
const perturbed=guide2d({...input,index_grid:[p,defect,p,p]});
console.log([perturbed.R,perturbed.T,perturbed.relative_residual]);
```

The first synthetic guide transmits unit power with three longitudinal
steps of phase. The second changes one cell. Use `node tests/guide2d.cjs`
for the independent analytic reflection test and unequal-port reciprocity.

第一例为合成均匀波导，透射功率为 1，相位累积三个纵向步长。第二例改变
一个单元。测试包含独立解析反射和不同引线间的互易核验。

## Inputs and outputs / 输入与输出

Use real positive lossless, isotropic, nonmagnetic indices, invariant in y.
At vacuum wavelength_nm and exp(−iωt), index_grid[z][x] gives cell-center
samples ordered along +z then +x. Use 2–128 rows and 3–40 transverse
cells, transverse spacing_nm h and longitudinal dz_nm d. The transverse
origin is at the grid midpoint. First and last center rows at z = 0 and
(Nz−1)d define the reference planes and extend unchanged to infinity.
Use the cladding index at the transverse ends of each lead profile.
The sides in x have zero primary field at the outer cell faces.

介质为正实折射率、无损、各向同性、非磁，沿 y 不变。采用真空波长和负时间
指数。矩阵行沿 +z，列沿 +x，均为单元中心。横向 3–40 格，纵向 2–128 行，
长度单位 nm。横向原点在网格中点。首末两行中心为参考面，向外延伸为均匀
引线，引线横向两端填包层。横向最外单元面施加主场为零的边界。

Launch 1 W/m from side left (default) or right, in bound order (default 0).
The [fdfdmode](fdfdmode.md) basis fixes the incident sign. count defaults
to order+1 and controls reported guided projections only. The entire
transverse spectrum is always used for axial termination. At each port
[modalport](modalport.md) gives both directions, residual fields, projection
warnings and phases at the reference plane. field[z][x] gives peak complex
Ey (TE, V/m) or Hy (TM, A/m). R and T include all propagating box channels.
guided_R and guided_T include only the resolved requested bound orders.
Unreported guided modes and box radiation can both contribute to the
difference. R = 1 − net inward flux at the incident port. Small negative
values near zero retain cancellation error.

默认左侧基模入射，功率 1 W/m，side 可选 right，order 为导模阶次。
入射符号遵循 fdfdmode。count 默认 order+1，仅控制导模投影，出射条件
始终采用全谱。两端 modalport 结果记录参考面双向振幅、残余场和诊断。
field 给出峰值复 Ey 或 Hy。R、T 包含所有传播盒模，guided_R、guided_T
仅统计已请求且可分辨的束缚模。未报告的导模和盒内辐射均可贡献差值。
反射率由 1 减入射侧向内净通量得出，保留相消导致的微小负数。

## Discrete model and limits / 离散模型及限制

Solve div(q grad F) + k² n² q F = 0 with q = 1 for TE or 1/n² for TM.
Use harmonic face q along both axes. For each lead, symmetrize its
transverse operator with √q and diagonalize by real Jacobi rotations.
For every eigenvalue λ = (βd)², choose the outward-current root or
decaying root of γ + γ⁻¹ = 2 − λ. The resulting full outgoing map
gives the exterior sample from the reference field. Add (γ⁻¹ − γ)
times the flux-normalized incident profile on the launch side.
The finite segment uses block elimination. relative_residual divides
the largest absolute local equation mismatch by the maximum local sum
of absolute stencil terms. balance_error is 1 − R − T.

采用上式离散亥姆霍兹方程，TE 系数 q = 1，TM 系数 q = 1/n²，两轴面系数
都取调和平均。对引线横向算子用 √q 对称化后求全谱。每个通道选择向外
传能或衰减的纵向根，借此从参考面场构造外侧相邻采样。入射端叠加入射波
修正。有限段用分块消元求解。相对残差为最大局部方程失配除以各点离散项
绝对值之和的最大值，能量残差为 1 − R − T。

Require k d max(n) < 2. Discrete channel thresholds within 1e−10 of
λ = 0 or 4 and unresolved block pivots are rejected. These guards do
not establish convergence. Vary both pitches and expand the cladding
across **all** rows independently. The transverse box can reflect radiation.
Only z is open. The port eigenmode checks do not establish convergence
of the complete scattering problem. There is no PML, material absorption
or vector polarization conversion in this model.

要求 k d max(n) < 2，拒绝离散通道阈值附近与主元不可分辨的情况。该限制
不保证收敛。应分别加密两轴并对所有行同步扩展包层。仅纵向开放，横向盒壁
会反射辐射。端口本征模检查不能保证整体散射收敛。未建模 PML、材料吸收或
矢量偏振转换。

In the analytic TE check a uniform transverse shift Δ(n²) in one row
reduces to a scalar defect with V = (kd)² Δ(n²). At that row the exact
reflection amplitude is −V/(V + 2i sin θ), with θ the incident grid
phase step. The tests include phase back to the reference plane.
解析 TE 检验对单行全部横向单元增加相同的介电常数，按上式复核反射振幅，
并计入返回参考面的传播相位。
