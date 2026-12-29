# Polarized grating orders / 偏振衍射级

Run `node tests/orderbeam.cjs` from the checkout with Node 18+.
在仓库根目录用 Node 18+ 运行上述测试。以下参数为合成示例。
The following inputs are synthetic.

```js
const solve = require('./os_photonics/orderbeam.cjs')
const input = {
  task:'orderbeam',wavelength_nm:532,period_nm:400,angle_deg:20,
  thickness_nm:50,fill:0.5,ridge_n:1.5,groove_n:1.5,substrate_n:1.5,
  harmonics:1,slices:40,stokes:[1,0,1,0],cone:{axis:[0,0,1],na:0.5}
}
const result = solve(input)
console.log(result.R,result.T,result.A,result.collection)
```

Use the shared single profile or layers input of [TE](grating.md) and
[TM](tm.md). One isotropic grating is periodic along x and invariant
along y. The incident plane wave travels toward +z in the xz plane
with signed angle_deg measured toward +x. Use exp(−iωt), vacuum
wavelength and lengths in nm. Both exterior indices are positive real.
Complex amplitudes use [real,imaginary]. Reflection is referenced to the
front face and transmission to the rear face with common lateral origin.

沿用 [TE](grating.md) 和 [TM](tm.md) 共有的单层或 layers 输入。
各向同性光栅沿 x 周期、沿 y 不变。入射平面波在 xz 面内朝 +z 传播，
angle_deg 从 +z 向 +x 为正。采用 exp(−iωt)，真空波长和长度单位 nm，
两侧外介质折射率均为正实数。复振幅用 [实部,虚部] 表示，反射与透射
分别参考前表面和后表面，共用横向坐标原点。

## Basis and power / 基与功率

Every propagating order has unit direction u = (kx,0,±q)/n where
kx = n₀ sin θ + m λ/period and q = √(n²−kx²) in vacuum wave number
units. Use s = +y and p = s × u, so p × s = u even in reflection.
TE amplitudes are E_y ratios. TM amplitudes r_H and t_H are H_y ratios.
Since H_y = n E_p/Z₀, both TM coefficients multiply by n₀/n to convert
to local electric ratios. Equivalently, multiply the fixed tangential
E_x ratio by cos θ / u_z. The negative u_z in reflection reverses the
p sign relative to fixed +x. Do not flip r_H again.

每个传播级单位方向为 u = (kx,0,±q)/n，其中 kx = n₀ sin θ + m λ/周期，
q = √(n²−kx²)，波数以真空波数归一。取 s = +y、p = s × u，反射时仍有
p × s = u。TE 振幅为 E_y 比值，TM 的 r_H 和 t_H 是 H_y 比值。
由 H_y = n E_p/Z₀，两个磁场系数均乘 n₀/n 转为局域电场比值。等价做法
是将固定切向 E_x 比值乘 cos θ / u_z。反射时 u_z 为负，局域 p 相对
固定 +x 反号。直接用 r_H 时无需再次反号。

jones.p and jones.s include √(q/q₀) multiplying the electric ratios,
where q₀ = n₀ cos θ. Their squared magnitudes are normal power fractions.
Input stokes defaults to [1,0,0,0]. Use [1,Q,U,V] in the incident p,s
basis with Q²+U²+V² ≤ 1. Q is p minus s power and U+iV = 2〈conj(E_p) E_s〉
for power-normalized fields. Output stokes uses these same conventions
in each outgoing basis, with I = power relative to total incident power.
A is the incident p,s power weighted sum of the two computed material losses.

jones.p 与 jones.s 是局域电场比值再乘 √(q/q₀)，其中 q₀ = n₀ cos θ，
模方即法向功率比例。入射 stokes 默认 [1,0,0,0]。按入射 p,s 基输入
[1,Q,U,V]，满足 Q²+U²+V² ≤ 1。Q 为 p 功率减 s 功率，功率归一场
满足 U+iV = 2〈conj(E_p) E_s〉。出射 stokes 按各级自身的基沿用该约定，
I = power 为该级功率占总入射功率的比例。A 为两种材料损耗按入射
p,s 功率占比的加权和。

## Collection / 收集

cone.axis is a unit vector. Negative z selects reflection R and positive
z selects transmission T. Limit cone.na to [0,n] in that medium. Accept
orders on the selected side within asin(na/n), including the boundary
with 8 machine epsilons of angular slack in radians. collection.accepted
lists their m values. collection.power sums incident power fractions.
collection.local_sum adds the four local Stokes channels, equivalent to
aligning each order's p,s axes before summing intensities. A laboratory
analyzer, propagation to a common image, and coherent interference between
orders require separate optical modeling.

cone.axis 是单位向量，z 负选反射 R，z 正选透射 T。cone.na 取所选介质
的 [0,n]。接收该侧与轴夹角不超过 asin(na/n) 的传播级，含边界并预留
8 倍机器精度的弧度容差。collection.accepted 列出入选级次 m。
collection.power 是总入射功率的采集比例。collection.local_sum 逐项
相加局域 Stokes，相当于先对齐各级 p,s 基再作强度求和。固定实验室
检偏器、共面成像及级间相干干涉需另行建模。

The example gives R ≈ 0.0402652 and collected T ≈ 0.959735 in order zero.
Exact grazing and missing propagating orders are rejected. Retaining all
open channels alone does not ensure numerical accuracy. Check harmonics and
slices independently, including relative phase. Tests compare a lossy
oblique slab with the independent film recursion and verify that translating
a profile by δ multiplies both Jones entries by exp(−i2πmδ/period),
leaving per-order Stokes unchanged.

示例 R 约 0.0402652，收集零级透射约 0.959735。程序拒绝精确掠射和遗漏
传播级的设置。包含所有传播级仍无法保证精度，应独立加密 harmonics 与
slices，核对相对相位。测试对照斜入射有损膜的独立递推解，并验证平移
δ 后两个 Jones 系数均乘 exp(−i2πmδ/周期)，每级 Stokes 保持不变。
