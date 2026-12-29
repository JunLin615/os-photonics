# Vector order polarization / 矢量衍射级偏振

Run `node tests/vectororders.cjs` from the checkout with Node 18+.
在仓库根目录用 Node 18+ 运行上述测试。下例为合成输入。
The example is synthetic.

```js
const solve = require('./os_photonics/vectororders.cjs')
const result = solve({
  task:'vectororders',wavelength_nm:532,period_nm:700,thickness_nm:100,
  indices:[[1.5,1,1],[1,1.5,1],[1,1,1]],angle_deg:22,azimuth_deg:31,
  stokes:[1,0,1,0],slices:16
})
console.log(result.R,result.T,result.A,result.balance_row)
console.log(result.orders.find(o => o.m===0 && o.n===0 && o.side==='T'))
```

## Geometry and basis / 几何与偏振基

Use the rectangular periods, pixel indices, optional displaced layers
and incident angles of [lattice](lattice.md). Use nm and exp(−iωt).
Supply normalized stokes = [1,Q,U,V], default [1,0,0,0], instead of
polarization. Require Q² + U² + V² ≤ 1. Compare different harmonics
and slices in separate calls. All propagating orders must be retained.

沿用 [lattice](lattice.md) 的矩形周期、像素折射率、可选错位层和入射角。
长度单位 nm，采用 exp(−iωt)。使用归一化 stokes = [1,Q,U,V]，
默认 [1,0,0,0]，请省略 polarization。要求 Q² + U² + V² ≤ 1。
分别调用以对照不同 harmonics 与 slices，须覆盖全部传播级次。

For incident azimuth φ and signed polar angle θ use
s = (−sin φ, cos φ, 0), p = (cos θ cos φ, cos θ sin φ, −sin θ).
For each outgoing unit direction u choose s in the xy plane orthogonal
to u, with nonnegative projection on incident s. At a tie use the positive
azimuthal direction and at zero transverse wave number use incident s.
Set p = s × u. Thus p × s = u even in reflection. Save the returned
axes when comparing amplitudes across angles where basis signs may flip.

入射方位角 φ、有符号极角 θ 对应 s = (−sin φ, cos φ, 0)，
p = (cos θ cos φ, cos θ sin φ, −sin θ)。各出射单位方向 u 的 s 位于
xy 面，垂直 u，在入射 s 上的投影非负。投影为零时取正方位方向，横向
波数为零时取入射 s。令 p = s × u，反射也满足 p × s = u。跨角度比较
振幅时应保留输出的基矢，以处理基的符号变化。

Each propagating (m,n,side) gives a complex 2×2 jones matrix with output
rows and input columns both ordered p,s. R uses the entrance phase plane
and T the exit plane. Restore the incident cos θ tangential factor for p,
divide outgoing radial tangential E by signed u_z and scale both output
components by √(|k_z,out|/k_z,in). For unit incident power the squared
moduli are power fractions without further impedance corrections.

每个传播级 (m,n,side) 输出 2×2 复 jones 矩阵，出射为行，入射为列，
都按 p,s 排列。R 参考入口面，T 参考出口面。入射 p 恢复切向因子
cos θ，出射切向电场在有向径向的分量除以带符号 u_z，两个出射分量
均乘 √(|k_z,out|/k_z,in)。单位入射功率下矩阵元素模方即相应偏振
通道的功率比例，无需另作阻抗修正。

## Stokes response / Stokes 响应

Follow [orderbeam](orderbeam.md) with Q = |p|² − |s|² and
U+iV = 2〈conj(p) s〉. Use the opposite V sign when exchanging with
a convention based on 2 Im〈p conj(s)〉. mueller applies the full
Jones matrix to coherency. Each output stokes starts with power, its
fraction of total incident power. Local output bases differ by order.

沿用 [orderbeam](orderbeam.md)，Q = |p|² − |s|²，
U+iV = 2〈conj(p) s〉。对接采用 2 Im〈p conj(s)〉 的约定时须反转
V 的符号。mueller 保留完整 Jones 矩阵对相干矩阵的作用。出射 stokes
首项 power 是该级占入射总功率的比例。不同级的局域偏振基各异。

Four Maxwell solves use p, s, (p+s)/√2 and (p+i s)/√2. The first two
give the Jones columns. For each layer the four independently integrated
dissipations P,S,D,C give absorption_rows = [a,(P−S)/2,D−a,C−a] where
a = (P+S)/2. Dot each row with incident stokes for layer_absorption.
balance_row subtracts all outgoing Mueller intensity rows and layer
loss rows from [1,0,0,0]. Its dot product with the input equals
balance_error up to roundoff. Multiply fractions by incident watts per
cell for output watts per cell.

四次 Maxwell 求解分别使用 p、s、(p+s)/√2 和 (p+i s)/√2，前两次
给出 Jones 矩阵的列。每层四次积分耗散 P,S,D,C 给出 absorption_rows
中的一行 [a,(P−S)/2,D−a,C−a]，其中 a = (P+S)/2。行与入射 stokes
点乘得到 layer_absorption。balance_row 为 [1,0,0,0] 减所有出射
Mueller 强度行与层损耗行，与入射向量的点积在舍入误差内等于
balance_error。比例乘单元入射瓦数得到单元出射或耗散瓦数。

The example gives R ≈ 0.036444 and T ≈ 0.963556. Specular transmission
from s to p is approximately −0.047513 + 0.015740i. Tests compare the
coplanar limit to independent TE/TM kernels, a uniform lossy slab to film,
and a partially polarized two-layer case to independent incident drives.
Small balance residuals do not establish Fourier or slice convergence.
Retain the lattice warnings, especially for high-contrast 2D patterns.

上例 R 约 0.036444，T 约 0.963556。零级透射从 s 到 p 的振幅约为
−0.047513 + 0.015740i。测试以独立 TE/TM 核对共面极限，用膜系递推
核对均匀有损膜，并用另选入射态核对部分偏振的双层例。功率残差小
不能证明傅里叶阶数或轴向切片收敛，请保留 lattice 的警告，尤其是
高反差二维图案。
