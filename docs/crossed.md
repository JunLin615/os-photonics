# Crossed rectangular gratings / 双周期矩形像素光栅

Run `node tests/crossed.cjs`. This independent single-layer solver uses
normal-component inverse Fourier rules along **both** lateral directions.
Compare with [lattice](lattice.md), which uses direct transverse convolution
for patterns varying in both axes. The following L-shaped cell is synthetic.

在仓库根目录运行上述测试。独立单层求解器沿两个横向方向分别对法向分量
使用逆傅里叶分解规则。可与双向图案采用直接横向卷积的 lattice 对照。
以下为合成 L 形单元。

```js
const solve = require('./os_photonics/crossed.cjs')
const input = {task:'crossed',wavelength_nm:600,period_nm:500,period_y_nm:435,
  angle_deg:19,azimuth_deg:31,thickness_nm:80,harmonics:1,
  indices:[[1,2.4,1],[1,2.4,2.4],[1,1,1]]}
const result = solve(input)
const spec = result.orders.find(o=>o.m===0 && o.n===0 && o.side==='T')
console.log(result.R,spec.jones[0][1],result.minimum_loss)
```

## Coordinates and response / 坐标与响应

Lengths in nm. Use vacuum wavelength, exp(−iωt), propagation toward +z,
incident_n and substrate_n real positive (both default one). angle_deg is
signed from +z with magnitude below 90°, azimuth_deg from +x toward +y,
both default zero. period_nm is along x, period_y_nm defaults to the same
value. Rectangular indices[y][x] in increasing y,x order tile the centered
cell with equal pixels (up to 128 per axis). Values are real n or [n,k]
for n+ik, n>0 and k≥0. Optional shift_x_nm and shift_y_nm translate the
material, leaving the phase origin fixed. Each pixel extends through
thickness_nm. Assume isotropic nonmagnetic material at one frequency.

长度用 nm，真空波长，exp(−iωt)，沿 +z 传播。两端折射率为正实数，
默认 1。angle_deg 从 +z 起有符号计，绝对值小于 90°。azimuth_deg 从
+x 朝 +y，两角默认零。y 周期默认同 x 周期。矩形 indices[y][x] 按 y、x
递增方向等分居中单元，每轴至多 128 像素。每项为 n 或 [n,k]，表示
n+ik，n>0、k≥0。可选材料平移不改变相位原点。单层内像素贯穿厚度，
单频、各向同性、非磁性。

Propagating orders (m,n) add 2π(m/Px,n/Py) to the incident lateral
wavevector. Use [vectororders](vectororders.md) power-wave Jones bases.
The returned s axis is perpendicular to the lateral wavevector and chosen
in the incident s hemisphere (incident s at normal output). p = s × direction
also for reflection. Each [real,imaginary] entry maps an incident column
p,s to an outgoing row p,s. The phase origin is x=y=0 at the first surface
for incidence/reflection, last surface for transmission. R,T,A are separate
unit p,s inputs. For a unit coherent vector v the order power is ‖Jv‖².
loss = I − Σ J†J gives the net deficit v† loss v, including numerical error.
minimum_loss is its smaller eigenvalue. Keep small signed roundoff.
No local dissipation calculation is made.

传播级 (m,n) 在入射横向波矢上增加 2π(m/Px,n/Py)。采用 vectororders
功率波 Jones 约定，s 垂直于横向波矢并朝向入射 s 所在半球，法向出射
沿用入射 s。反射也取 p = s × 方向。矩阵按出射行、入射列排 p,s，
复数为 [实部,虚部]。参考点为 x=y=0，入射、反射取首面，透射取末面。
R,T,A 对应纯 p 和纯 s 入射。单位相干向量 v 的各级功率为 ‖Jv‖²，
总缺额为 v† loss v，含数值误差。minimum_loss 是 loss 的较小特征值。
保留微小带符号舍入差。无局部耗散计算。

## Discretization / 离散方法

At fixed y build the truncated x convolution of 1/ε, invert the matrix
and Fourier integrate that matrix in y. This gives the operator for εEx,
whose normal displacement is continuous at vertical x walls. Exchange
x and y for εEy. Use direct convolution for εEz. Pixel integrals are
analytic. Couple all orders in the transverse Maxwell system for
[Ex,Ey,Z₀Hy,−Z₀Hx]. A short diagonal [2/2] Padé propagator gives the
sum and difference of transmission and reflection in identical auxiliary
ports. Double by scattering composition and terminate in the outgoing
admittances, including evanescent modes. Vary extra_doublings from 0
(default) to 4 to test axial step sensitivity separately.

固定 y 后对 1/ε 的 x 截断卷积矩阵求逆，再沿 y 对矩阵做傅里叶积分，
得到 εEx 算子，利用 x 方向界面的法向电位移连续性。交换 x、y 得
εEy 算子。εEz 用直接卷积。像素积分解析计算。以横向 Maxwell 方程
耦合全部谐波，用短段 [2/2] Padé 传播求对称辅助端口的透反射和差，
再级联倍增并接入含倏逝模的出射导纳。extra_doublings 可由默认 0
增至 4 来单独检查轴向步长敏感性。

Use |m|,|n| ≤ H = harmonics, 1–4 (default 1). Dense arithmetic scales
as (2H+1)⁶ per doubling. Grazing and incomplete propagating order sets
are rejected. Finite truncation can still miss resonances and corner
fields. Check H before interpreting conversion. For the L example:

截断范围 |m|,|n| ≤ H，H 为 1 至 4，默认 1。每次倍增计算量随
(2H+1)⁶ 增长。拒绝掠射和遗漏传播级。有限阶仍可能漏掉共振及角点场。
解释偏振转换前须检查 H。上例结果如下。

| H | R(p) | R(s) | t_ps (0,0) |
|---|---:|---:|---|
| 1 | 0.21875 | 0.12497 | 0.04453 + 0.01182i |
| 2 | 0.26437 | 0.14210 | 0.03932 + 0.02881i |
| 3 | 0.28511 | 0.14450 | 0.03574 + 0.03792i |

## Independent checks / 独立核验

For indices [[1,3],[3,1]] at normal incidence, take period 4 nm,
thickness 90 nm and wavelength 600 nm. In the electrostatic limit,
rotating the curl-free electric and divergence-free displacement fields
by a quarter turn and exchanging them maps ε to 1/ε. Multiplication
by ε₁ε₂ then exchanges the two phases. The checkerboard is invariant
under that exchange up to translation and has isotropic in-plane response.
Thus ε_eff² = ε₁ε₂ and the limiting slab index is √3. Independent film
recursion gives R = 0.24929. At this small finite period, lattice with
H=1 and 48 slices gives 0.33401. Crossed rules at H=1,2,3 give
0.20811, 0.22097, 0.22951. This narrows the discrepancy for this example.
The static limit does not quantify all finite-period or truncation errors.

法向入射棋盘 indices=[[1,3],[3,1]]，周期 4 nm，厚 90 nm，波长 600 nm。
静电极限下无旋电场和无散电位移旋转 90° 并交换，可将 ε 变为 1/ε，
再乘 ε₁ε₂ 对应两相互换。棋盘互换两相仅相当于平移，且面内等效响应
各向同性，故 ε_eff² = ε₁ε₂，极限均匀膜折射率为 √3。独立膜系递推
给出 R = 0.24929。小而有限的周期下，lattice 一阶 48 片得到 0.33401，
本算法一至三阶依次得到 0.20811、0.22097、0.22951。此例缩小了与
极限解的偏差，静电极限无法量化所有有限周期和截断误差。

Tests also check conical stripe reduction, signed reciprocity and a shifted
lossy pattern rotated by 90° with both periods exchanged. No measured data.
另核验锥形条纹退化、互易符号，以及错位有损图案旋转并交换两周期。
无实测数据。
