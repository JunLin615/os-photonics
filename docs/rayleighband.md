# Rayleigh edges and finite bandwidth / 衍射级截止与有限谱宽

Run `node tests/rayleighband.cjs`. This synthetic example spans the
opening of the first diffraction orders on both sides of a binary grating.
在仓库根目录运行上述测试。合成算例跨过二元光栅两侧的一级衍射截止。

```js
const solve = require('./os_photonics/rayleighband.cjs')
const input = {task:'rayleighband',source:'synthetic',
  device:{period_nm:600,thickness_nm:80,fill:0.5,ridge_n:1.5,groove_n:1},
  spectrum:[[570,1],[630,1]],harmonics:[1,2],atol:0.01}
const result = solve(input)
console.log(result.status,result.quadrature,result.cutoffs[0])
const refined = solve({...input,panels:2})
console.log(refined.R,refined.T,refined.orders)
```

## Input and interpretation / 输入与物理量

Provide a single [conical](conical.md) device or its layered form.
Use positive real constant ports. Ridge and groove indices can also use
[materials](materials.md) tables or analytic models covering the entire
band. Geometry, incidence and incident polarization remain fixed.
Use a source label and 2–64 increasing spectrum knots [vacuum wavelength
in nm, nonnegative relative power per nm]. Linearly interpolate the
power density, zero outside the specified band, and normalize the area.
This is an incoherent wavelength average. Spectral lines, temporal phase
and angular source spread require separate treatment.

device 使用 conical 的单层或多层剖面，端口折射率为正常数。脊、槽也可
用覆盖全谱段的材料表或解析模型。几何、入射方向及入射偏振固定。
提供来源和 2 至 64 个波长递增的 [真空波长 nm, 每 nm 相对功率] 节点。
功率谱密度非负，区间内线性插值，区间外为零，面积归一。跨波长作
非相干平均。分立谱线、时域相位和光源角展宽须另行处理。

Use the incident transverse p,s basis with stokes = [1,Q,U,V],
U+iV = 2⟨conj(p) s⟩, default unpolarized. cone.axis is a unit vector
with a nonzero z sign selecting the outgoing side. cone.na sets the
half angle asin(NA/index). Default collection is the entire transmitted
hemisphere. R,T,A,layer_A and collected are fractions of **all** incident
band power. For each side and m, orders reports power, collected and
open_weight (fraction of the spectrum for which the order propagates).
A closed order contributes zero. No coherent Jones matrix is assigned
to directions or wavelengths averaged together.

入射基为横向 p,s，stokes=[1,Q,U,V]，U+iV 约定见上，默认非偏振。
cone.axis 为单位矢量，非零 z 分量符号决定收集侧，半角由 cone.na 除以
介质折射率后取反正弦。默认收集整个透射半球。R、T、A、layer_A、
collected 均按全谱入射功率归一。各侧与级次 m 返回平均功率、收集功率和
开放谱权重 open_weight。关闭级贡献零。不把不同方向或波长的相干矩阵
直接平均。

## Edge handling / 截止处理

Let sx,sy be incident transverse wavevector components divided by k₀.
The m order has x=sx+m λ/P. For exterior index n the propagating
root q = √(n²−sy²−x²) reaches zero at a Rayleigh edge. Split at every
edge, each spectral or material knot and the ideal collection aperture
crossings. Find aperture crossings by solving axis_x x + |axis_z| q =
n cos(half angle) − axis_y sy and rejecting extraneous squared roots.
No complex interpolation is performed through an edge.

sx、sy 为入射横向波矢除以 k₀。各级 x=sx+m λ/P，在折射率 n 的端口中
传播根 q 为零时到达 Rayleigh 截止。按截止波长、谱密度及材料节点、
理想收集锥边界切分积分区间。按上式求锥边并排除平方产生的伪根。
不跨截止点插值复振幅。

On [a,b] use λ=a+(b−a)u²(3−2u). This flattens square-root endpoints.
Four-point Gauss–Legendre in each uniform u panel avoids exact grazing.
cutoffs includes one-sided interior probes at two detunings separated
by a factor of four when the corresponding interval exists. power_over_q
is a diagnostic on the propagating side. It is null on the closed side.
A finite ratio can indicate ordinary square-root onset. The test case
gives reflected −1 powers 0.002613 and 0.001325 at 599.94 and 599.985 nm.
A resonance can change the behavior. No exact grazing value is returned.
A stationary grazing zero order or numerically inseparable events are
rejected.

按上述三次换元平滑平方根端点。每个等长 u 子区间内用四点高斯求积，
不求精确掠射。每个截止点在存在相邻区间的各侧取两处探测，波长偏移
相差四倍。传播侧 power_over_q 用于观察平方根开启，关闭侧为 null。
示例在 599.94 和 599.985 nm 的反射 −1 级功率约为 0.002613 和
0.001325。共振可能改变该趋势。不返回精确掠射值。拒绝始终处于掠射的
零级及数值上无法区分的边界。

## Resolution / 分辨率

harmonics selects two increasing truncations from 1 to 6. Both must
cover all open orders. panels is 1–16 per segment. The solver also
limits combined depth, order and spectral work. Results use the higher
H and twice the specified panels. quadrature compares the two panel
counts at higher H. fourier compares both H at the finer panel count.
Each max includes totals, collection, layer absorption and per-order
powers. Band status is sampled only when both changes and the maximum
fine-grid matrix balance residual meet absolute atol. Each cutoff has
its own status based on probe Fourier changes. Neither proves a global
error bound. Narrow resonances may escape both meshes.

harmonics 给出 1 至 6 之间递增的两个截断阶，两者均须覆盖全部传播级。
每段 panels 取 1 至 16，总计算预算还约束层数、阶数与谱积分规模。
结果取高阶及两倍子区间数。quadrature 在高阶比较积分加密前后，
fourier 在细谱网格比较两阶。各自最大差涵盖总量、收集、分层损耗与
逐级功率。两项变化和细网格最大矩阵闭合差都满足绝对容差 atol 时，
全谱状态为 sampled。每个截止点另按探测位置的阶数变化给状态。
均不保证全域精度，两组网格可能同时漏掉窄共振。

| panels | R | quadrature.max | fourier.max |
|---:|---:|---:|---:|
| 1 | 0.143065 | 0.032135 | 0.000884 |
| 2 | 0.142159 | 0.000906 | 0.000863 |
| 4 | 0.142288 | 0.000129 | 0.000874 |
| 8 | 0.142260 | 0.000027 | 0.000922 |

Independent tests compare coplanar TE/TM on both sides of the cutoff,
an aperture edge at 585 nm and a triangular spectrum against midpoint
integration of a lossy uniform film. These are synthetic checks only.
独立检验覆盖截止两侧的共面 TE/TM、585 nm 收集锥边界及三角谱有损
均匀膜的中点积分。均为合成算例。
