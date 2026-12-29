# Circular cylinder scattering / 圆柱散射

Run `node tests/cylinder.cjs` with Node 18+ from the checkout.
在仓库根目录用 Node 18+ 运行上述测试。下例为合成数据。
The example uses synthetic data.

```js
const cylinder = require('./os_photonics/cylinder.cjs')
const input = {task:'cylinder',wavelength_nm:532,radius_nm:50,n:[1.5,0.04],
  polarization:'TE',angle_deg:30,directions:128}
for (const polarization of ['TE','TM']) {
  const r = cylinder({...input,polarization})
  console.log(r.forward,r.extinction_nm,r.scattering_nm,r.absorption_nm,r.warnings)
}
```

## Coordinates and normalization / 坐标与归一

A homogeneous nonmagnetic circular cylinder is centered at x=z=0,
infinite along y, illuminated perpendicular to its axis. Use positive
radius_nm and vacuum wavelength_nm, absolute n or [n,κ] for n+iκ with
n > 0 and κ ≥ 0. The infinite lossless host has real background_n > 0
(default 1). No substrate. Under exp(−iωt), TE means unit incident Ey
at the origin (default), TM means unit Hy. Incident angle_deg (default
0) and observation angles increase from +z toward +x. Match these labels
when comparing software, since some cylinder references reverse them.

均匀非磁圆柱中心在 x=z=0，沿 y 无限延伸，入射方向垂直柱轴。
radius_nm 为正半径，wavelength_nm 为真空波长。绝对折射率用正实数
n 或 [n,κ] 表示 n+iκ，其中 n > 0、κ ≥ 0。无限均匀无损背景实折射率
background_n 默认 1，无基底。采用 exp(−iωt)，TE 表示原点入射 Ey=1
（默认），TM 表示原点入射 Hy=1。入射 angle_deg（默认 0）和观测角
都从 +z 朝 +x 为正。不同圆柱文献可能反用偏振名，比较时请核对场分量。

Let k = 2π background_n / wavelength_nm and x = k radius_nm.
For either scalar field the scattered part has the [finite](finite.md)
asymptotic convention. Complex values are [real,imaginary].

令 k = 2π background_n / wavelength_nm，x = k radius_nm。两种标量场
的散射部分沿用 [finite](finite.md) 远场约定。复数为 [实部,虚部]。

```text
u_sc ~ F(θ) exp(i(kr+π/4)) / sqrt(8πkr)
differential_nm_per_rad = |F|² / (8πk)
extinction_nm = Im F(angle_deg) / k
```

forward is evaluated at the exact incident direction. far_field samples
[0°,360°) uniformly with directions points (4…4096, default 128).
Multiply widths in nm by 1e−9 and incident irradiance in W/m² for W/m
along the axis. This is a scattering calculation without thermal conversion.

forward 取精确入射方向。far_field 在 [0°,360°) 等距采样 directions
个方向（4…4096，默认 128）。各宽度单位 nm，乘 1e−9 再乘入射辐照度
W/m² 得沿柱轴的 W/m。计算不涉及热转换效率。

## Method / 方法

Set ε = (index/background_n)², z = x index/background_n and γ = 1
for TE or 1/ε for TM. In harmonic m remove the incident plane wave
factor i^m. Outside use J_m(x) + a_m H_m⁽¹⁾(x). Inside use b_m j,
where j and d are J_m(z) and z J′_m(z) divided by the same factor
(z/2)^m/m!. Match the field and the scaled derivative to b_m j and
b_m γd, respectively. The derivative outside uses x times the argument
derivative. This avoids dividing by an interior Bessel function.

令 ε = (柱体折射率/background_n)²，z = x 柱体折射率/background_n。
TE 取 γ = 1，TM 取 γ = 1/ε。第 m 阶去掉入射展开因子 i^m 后，
外侧场为 J_m(x) + a_m H_m⁽¹⁾(x)，内侧为 b_m j。j、d 分别为 J_m(z)
和 z J′_m(z) 除以同一因子 (z/2)^m/m!。将外侧场及其自变量导数乘 x
后的值分别与 b_m j、b_m γd 匹配，从而避免除以内侧贝塞尔函数值。

With w₀ = 1 and w_m = 2 for m > 0, the widths sum both signs.
Absorption is the inward internal boundary flux. The optical theorem and
the sampled angular integral supply separate checks.

取 w₀ = 1，m > 0 时 w_m = 2，合并正负阶。吸收由柱内边界向内通量
给出。光学定理和离散角积分提供独立检查。

```text
F(θ) = −4i Σ w_m a_m cos(m(θ−θ_inc))
scattering_nm = 4 Σ w_m |a_m|² / k
absorption_nm = −2π Σ w_m |b_m|² Im(conj(j) γd) / k
balance_error_nm = extinction_nm − scattering_nm − absorption_nm
angular_error_nm = integrated_nm − scattering_nm
```

Restrict 0.001 ≤ x ≤ 8 and 1e−5 ≤ |z| ≤ 10 for the compact power
series implementation. wronskian_error checks x(JY′−J′Y) against 2/π.
For s = max(x,|z|), the default max_order is ceil(s + 4∛s + 5).
Vary this heuristic within 0…28 and use directions > 2 max_order to
resolve the truncated intensity. Power closure alone cannot prove order
convergence. Check resonances and high contrast independently.

紧凑幂级数实现限于 0.001 ≤ x ≤ 8 和 1e−5 ≤ |z| ≤ 10。
wronskian_error 检验 x(JY′−J′Y) 与 2/π 的偏差。取 s = max(x,|z|)，
默认 max_order 为 ceil(s + 4∛s + 5)。请在 0…28 内改变这一经验截断，
用 directions > 2 max_order 解析截断后的角强度。功率闭合不能证明
阶数收敛，共振与高反差情形应独立核对。

## Independent checks / 独立对照

The example gives extinction, scattering and absorption widths in nm
of 52.89157, 39.74759, 13.14398 for TE and 12.01295, 7.05019, 4.96276
for TM. Tests compare both with their electrostatic limits and weak
contrast disk transforms at x = 1. The table compares TE to the volume
integral in finite. Select cells by center inclusion on an N × N grid
and rescale pitch to radius_nm × √(π/occupied_count) to match area.

示例消光、散射、吸收宽度（nm）依次为 TE 的 52.89157、39.74759、
13.14398 和 TM 的 12.01295、7.05019、4.96276。两种偏振均检验静电
极限与 x = 1 的弱反差圆盘变换。下表以 finite 体积分解对照 TE。
在 N × N 网格按格心是否在圆内选格，再将格距调整为
radius_nm × √(π/占用格数)，保持面积一致。

| N | Scattering error / 散射偏差 | Absorption error / 吸收偏差 | max ΔF / 最大复振幅差 |
|---:|---:|---:|---:|
| 4 | +0.600% | −0.051% | 0.00818 |
| 8 | +0.165% | −0.005% | 0.00218 |
| 12 | −0.008% | −0.044% | 0.00030 |
| 16 | +0.022% | −0.012% | 0.00041 |

Grid errors are nonmonotone. The automated test uses N = 4 and 8 only.
网格误差非单调，自动测试只运行 N = 4 和 8。

## Total fields and dissipation / 总场与空间耗散

```js
const probe = cylinder({...input,polarization:'TE',
  points_nm:[[0,0],[30,40],[0,-65]],radial_nodes:16})
console.log(probe.points,probe.area_absorption_nm,probe.area_error_nm)
```

Use up to 4096 points_nm pairs [x,z] in nm. Exterior points require
k r ≤ 8. Each result gives position_nm and region (interior, boundary,
exterior). A boundary point within relative radius 1e−13 of the surface
uses the inner limit and also returns exterior_limit. This distinction
matters for normal electric fields and for loss. At the center only
the m = 0 scalar and m = 1 gradient can contribute. Omit both sampling
options to retain the original far-field output.

points_nm 可给至多 4096 个 [x,z] 坐标对，单位 nm。外部点要求 k r ≤ 8。
每点返回 position_nm 与 region（interior、boundary 或 exterior）。
半径相对差在 1e−13 内的界面点使用内侧极限，另给 exterior_limit。
法向电场与损耗应区分界面两侧。圆心处只有 m = 0 标量与 m = 1 梯度
有贡献。省略两项采样参数即保留原远场输出。

E_V_m and H_A_m are peak complex total fields in xyz order, in V/m
and A/m. Use Z = 376.730313668 Ω / background_n. TE has incident
Ey = 1 V/m and irradiance 1/(2Z) W/m². TM has incident Hy = 1 A/m
and irradiance Z/2 W/m². At fixed physical irradiance scale fields
by the square root of the requested to reported irradiance ratio,
and loss_W_m3 by that ratio. No heat conversion efficiency is assumed.

E_V_m 和 H_A_m 是按 xyz 排列的总场峰值复振幅，单位 V/m 和 A/m。
取 Z = 376.730313668 Ω / background_n。TE 入射 Ey = 1 V/m，
辐照度 1/(2Z) W/m²。TM 入射 Hy = 1 A/m，辐照度 Z/2 W/m²。
目标辐照度与输出 incident_irradiance_W_m2 的比值记为 η，场乘 √η，
loss_W_m3 乘 η。未假定热转换效率。

Inside, the regular mode at ρ = r/radius_nm includes ρ^m times the
normalized Bessel series. Outside, add the exact incident plane wave
to the outgoing Hankel sum. Restore i^m and differentiate the radial
and angular factors analytically. For the unit scalar u, derivatives
D_x,D_z use coordinates kx,kz. Let ε be relative to the host (1 outside).
In units of the incident electric and magnetic magnitudes, respectively,

内部正则模在 ρ = r/radius_nm 处包含 ρ^m 乘归一化贝塞尔级数。外部
为精确入射平面波加出射汉克尔级数。恢复 i^m 后，径向与角向因子
均解析求导。对单位标量场 u，D_x、D_z 按无量纲坐标 kx、kz 求导。
ε 为相对于背景的介电常数（外侧为 1）。分别以入射电、磁场模为单位，

```text
TE    E = (0,u,0)                         H = (i D_z u,0,−i D_x u)
TM    E = (−i D_z u,0,i D_x u) / ε        H = (0,u,0)
loss_per_nm = k Im(ε) |E|²
loss_W_m3 = 1e9 × incident_irradiance_W_m2 × loss_per_nm
```

Optional radial_nodes (2…64) integrates loss_per_nm with Gauss–Legendre
radial weights including the area Jacobian and 2 max_order + 3 uniform
angles. area_error_nm subtracts the internal flux absorption_nm from
area_absorption_nm. The two share modal coefficients. Increase max_order
and radial_nodes separately and check tangential continuity. A strongly
truncated incident expansion inside can give a visible jump at the
boundary even with accurate radial integration.

可选 radial_nodes（2…64）按高斯勒让德径向求积并计入面积雅可比，
结合 2 max_order + 3 个均匀角度积分 loss_per_nm。area_error_nm 为
area_absorption_nm 减柱内边界通量给出的 absorption_nm。两者共用模态
系数。应独立增加 max_order 和 radial_nodes 并检查切向连续性。即使
径向积分精确，过低的内场展开阶数也会在界面产生明显跳变。

For the example above, center Ey ≈ 1.068897 + 0.416668i V/m.
The equal-area 7 × 7 finite grid gives 1.067672 + 0.416177i V/m.
For both polarizations the 16-node area check differs from boundary
absorption by less than 1e−10 nm. Tests also check plane wave signs
in a matched host and both tangential fields at [30,40] nm.

上述算例圆心 Ey 约为 1.068897 + 0.416668i V/m，等面积 7 × 7
finite 网格给出 1.067672 + 0.416177i V/m。两种偏振的 16 节点面积
核验与边界吸收宽度差均低于 1e−10 nm。测试还核对无反差平面波
相位符号及 [30,40] nm 处两种场的切向分量。

## Polarization and collection / 偏振和角区间收集

```js
const polarized = cylinder({...input,collection:{
  axis_deg:0,half_angle_deg:25,stokes:[1,0,1,0],nodes:16
}})
console.log(polarized.forward.jones,polarized.collection)
```

Optional collection evaluates both polarizations. The existing scalar
fields, near fields and widths still refer to top-level polarization.
Each forward and far_field entry gains a dimensionless complex jones
matrix and a real mueller_nm_per_rad. For a direction u in the xz plane,
s = +y, p = s × u and p × s = u for both incident and scattered waves.
Thus J = diag(F_TM,F_TE) in the local electric (p,s) bases. Unit Hy
induces E_p = Z in the host for both waves, so the common impedance
cancels. Retain the original cylindrical outgoing factor for both entries.
At backscatter p reverses relative to the incident p. The forward sample
contains only scattered fields.

可选 collection 同时计算两种偏振。原有标量场、近场和宽度仍对应顶层
polarization。forward 和 far_field 各项增加无量纲复 jones 矩阵及实数
mueller_nm_per_rad。对 xz 面内传播方向 u，入射与散射都取 s = +y、
p = s × u，满足 p × s = u。局域电场 (p,s) 基下 J = diag(F_TM,F_TE)。
背景中入射及出射单位 Hy 均对应 E_p = Z，公共波阻抗相消。两个系数
共用原圆柱出射因子。背向散射的 p 与入射 p 反向。前向只计散射场。

Use normalized incident stokes = [1,Q,U,V] with Q²+U²+V² ≤ 1, default
unpolarized. As in [orderbeam](orderbeam.md), Q is p minus s intensity
and U+iV = 2〈conj(Ep) Es〉. For P = |F_TM|², S = |F_TE|²,
C = conj(F_TM) F_TE, a = (P+S)/2 and b = (P−S)/2, the per-radian
Mueller matrix is the following array divided by 8πk.

输入归一化 stokes = [1,Q,U,V]，要求 Q²+U²+V² ≤ 1，默认非偏振。
沿用 [orderbeam](orderbeam.md) 约定，Q 为 p 强度减 s 强度，
U+iV = 2〈conj(Ep) Es〉。令 P = |F_TM|²、S = |F_TE|²、
C = conj(F_TM) F_TE、a = (P+S)/2、b = (P−S)/2。逐弧度 Mueller 矩阵
为下列数组除以 8πk。

```text
a   b    0      0
b   a    0      0
0   0    Re(C) −Im(C)
0   0    Im(C)  Re(C)
```

axis_deg is an absolute observation angle within ±360°. half_angle_deg
spans 0…180° on either side, wrapping across the origin. The sector
accepts all rays equally. mueller_nm integrates the matrix over the
sector in radians. stokes_nm is its product with incident stokes.
width_nm is the first component and fraction divides by the full
scattered width total_nm of the same input (null at zero). Multiply
width_nm by 1e−9 and irradiance in W/m² for collected W/m along y.
Only fields in the same direction interfere. Summing output Stokes
assumes the local bases are aligned by the receiver. Modeling a fixed
laboratory analyzer or a coherent focus needs further optical transport.

axis_deg 为 ±360° 内的绝对观测角，half_angle_deg 是轴两侧各 0…180°
的半角，可跨越角度零点。区间内等权接收。mueller_nm 按弧度积分矩阵，
stokes_nm 为它乘入射 stokes。width_nm 为第一分量，fraction 是其除以
同一输入全角散射宽度 total_nm 的比例，分母为零时取 null。width_nm 乘
1e−9 和辐照度 W/m² 得到沿 y 的采集功率 W/m。仅同方向内两分量相干
叠加。出射 Stokes 相加假定接收端已对齐各局域基。固定实验室检偏器或
相干聚焦需另行传播。

The primary integral uses the exact cosine product identity for the
retained orders. quadrature independently samples the sector with
2…128 Gauss–Legendre nodes (default 32). Its maximum absolute matrix
entry error must be ≤ atol_nm + rtol × |M₀₀| (defaults 1e−12 and 1e−7)
to pass. sector_quadrature_error flags a failed sampled check. Neither
method uses the displayed directions grid. Increase max_order separately.

主结果用余弦积化和差公式精确积分已保留阶次。quadrature 在区间内独立
取 2…128 个高斯勒让德节点（默认 32）。矩阵元素最大绝对误差须不超过
atol_nm + rtol × |M₀₀|（默认 1e−12 和 1e−7），否则标记
sector_quadrature_error。两种方法都独立于 directions 展示网格。
仍应单独增加 max_order。

For the synthetic example the 50° sector yields 4.0214233 nm of
23.3988918 nm total. Tests recover both full-circle modal widths and
verify U and V signs using direct linear and circular Jones projections.

上述合成算例在 50° 区间内采集 4.0214233 nm，总散射宽度 23.3988918 nm。
测试还原两偏振全角模态宽度，并用线偏振及圆偏振 Jones 直接投影核对
U、V 符号。
