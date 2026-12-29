# Vector-mode tracking / 全矢量模式跟踪

```js
const vectortrack=require('./os_photonics/vectortrack.cjs');
const input={spacing_nm:250,count:2,samples:[980,990,1000,1010,1020].map(wavelength_nm=>({
  wavelength_nm,index_grid:Array.from({length:3},()=>Array(4).fill(1.5))}))};
const r=vectortrack(input);
console.log(r.centers[0]);
```

Synthetic PEC rectangle. The center group indices are about 1.586006
and 1.656601. Run `node tests/vectortrack.cjs` for the independent
uniform-box dispersion relation n_g = n²/n_eff, nonuniform wavelength
samples, a crossing, exact degeneracy and rejection cases.

合成理想导体矩形盒示例中心群折射率约为 1.586006 和 1.656601。
测试含均匀盒独立解析群折射率、非均匀波长、交叉、精确简并与拒绝情形。

## Inputs / 输入

Supply 5–31 strictly increasing vacuum wavelength_nm samples. For each
provide the real cell-centered index_grid at that wavelength on the
same Cartesian grid and with the same axes and geometry. Use the
[vectorchannel](vectorchannel.md) PEC box, spacing_nm, exp(iβz−iωt),
count 2–4 and its solver settings. Include relevant material dispersion.
No resampling or refractive-index interpolation is performed.

提供 5–31 个严格递增的真空波长点，各点在同一笛卡尔网格和几何上提供该波长
的实折射率单元数组。沿用 vectorchannel 的理想导体盒、间距、相位和求解
设置，count 取 2–4。需自行包含材料色散，程序不插值折射率或重采样。

## Matching and identifiability / 匹配与可辨识性

At each sample form a unit Euclidean vector from the real transverse
(Ex,Ey,Z₀Hx,Z₀Hy) edge arrays, with Z₀ in ohms. Squared dots measure
shape similarity, not power transfer. For each adjacent pair, try all
bijections and maximize summed squared overlap. The per-mode margin is
the score loss for the best alternative sending that mode elsewhere.
A match requires overlap ≥ min_overlap (default 0.9) and margin >
min_margin (0.1). Modes separated in n_eff² by at most cluster_gap_n2
(10⁻⁵) plus both residuals are flagged clustered. Every five-sample
window tracks outwards from its own center order. orders and signs
map the sampled eigenfields back to that local branch. Do not treat
center order as a persistent label across windows.

每个样点将横向实场 (Ex,Ey,Z₀Hx,Z₀Hy) 展平后按欧氏范数归一。点积平方用于
形状匹配，不能当成交接功率。相邻样点枚举全部一对一分配，使重叠平方和最大。
每个模式的余量为改派此模式后的最佳得分下降量。默认重叠至少 0.9、余量大于
0.1。当有效折射率平方间距不超过 10⁻⁵ 加两项残差时标为近简并。每五点以
中心阶次为锚向两侧跟踪，orders 和 signs 给出局部分支的阶次与符号映射。
不同窗口中心的同一序号并不保证是同一分支。

For subspace checks, orthonormalize the requested vectors twice and
diagonalize the cross-Gram product. principal_powers lists squared
cosines of principal angles, smallest first. If every minimum meets
min_overlap, subspace_mean differentiates the mean index of the full
requested subspace even when individual labels are ambiguous. It cannot
resolve splitting or identify a polarization. Incomplete solves,
dependent bases and missing orders invalidate local derivatives.
The method cannot detect a hidden crossing with a mode outside count.
Repeat with additional orders and closer samples. A high shape overlap
does not prove a unique physical continuation through an avoided crossing.

对子空间做两次正交化，计算交叉 Gram 矩阵乘积的特征值。principal_powers
给出升序主角余弦平方。若各步最小值达标，则可对整个请求子空间的平均折射率
求导，即使单模标签不明也可报告平均值，不能据此分辨劈裂或偏振。缺阶、
未收敛或线性相关会阻止局部求导。超出 count 的隐藏交叉无法检出，需增加
阶次并细化采样。高重叠也不能唯一确定避交叉的物理延续方式。

## Differentiation / 求导

Differentiate ω n_eff on the actual angular-frequency nodes with a
centered five-point Lagrange stencil and compare the inner three.
delta is five minus three. amplification is the larger sum of absolute
coefficients mapping index errors into group-index errors. A common
absolute index error bound ε thus contributes at most amplification × ε
from sampled index perturbations, excluding branch and truncation error.
By default amplification above 10⁶ or |delta| above 0.01 suppresses
group_index. Adjust max_amplification and max_group_delta to the experiment.
Compare mesh and wall sensitivity separately. No open-guide or measurement
uncertainty claim follows from these diagnostics.

在实际角频率节点上用五点拉格朗日插值对 ω n_eff 求导，并与内部三点比较。
delta 为五点减三点。amplification 取两个公式中较大的折射率误差系数绝对值和；
若各点绝对误差不超过 ε，则对应扰动上界为 amplification × ε，不包括分支
选择与截断误差。默认放大率超过 10⁶ 或差值模超过 0.01 时不输出群折射率，
可按研究需要调整。另需核对网格与盒壁影响。

The synthetic crossing test reverses the index contrast between
orthogonal strips around 995 nm. Center order 0 follows [1,1,0,0,0],
and its group index differs from an order-only estimate by more than
0.3. In a uniform square, individual group indices are withheld while
the two-mode mean recovers the analytic value.

合成交叉测试在 995 nm 附近交换两条正交区域的折射率对比。中心第零阶沿
[1,1,0,0,0] 跟踪，与仅按阶次求导相差超过 0.3。均匀方盒中单阶结果为空，
双模平均值与解析解一致。
