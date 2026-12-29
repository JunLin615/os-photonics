# Scattered light in a cone / 圆锥内的散射光

Run `node tests/solidangle.cjs` with Node 18+ in the checkout.
在仓库根目录用 Node 18+ 运行上述测试。以下算例为合成输入。
All examples use synthetic inputs.

```js
const collect = require('./os_photonics/solidangle.cjs')
const input = {task:'solidangle',wavelength_nm:532,pitch_nm:20,
  cells:[{ijk:[0,0,0],n:1.5}],axis:[0,0,1],na:1}
console.log(collect(input))
```

Use [voxel](voxel.md) inputs with solver 'direct' (default) or
[voxeliter](voxeliter.md) inputs with solver 'iterative'. Keep their
material, geometry, accuracy and work limits. Supply an outward unit
axis in the same right-handed xyz frame and 0 ≤ na ≤ background_n.
The cone half angle is asin(na/background_n) in radians. Vacuum wavelength
and positions use nm. The lossless host defaults to index 1.
Use opposite axes with na = background_n for two complementary hemispheres.

默认 solver 为 'direct'，输入沿用 [voxel](voxel.md)。选择 'iterative'
时沿用 [voxeliter](voxeliter.md)，遵守各自的材料、几何、精度与预算限制。
axis 是同一右手 xyz 坐标系内的出射单位轴，0 ≤ na ≤ background_n。
半角为 asin(na/background_n)，单位弧度。真空波长与位置单位 nm。
无损背景折射率默认 1。令 na = background_n，取相反轴即可覆盖两个互补半球。

## Measurement / 观测量

The cone has uniform unit intensity acceptance in the far zone. In each
outgoing direction u, coherently sum k² p_j exp(−ik u·r_j) over the
complex volume moments, with k = 2π background_n / wavelength_nm and
exp(−iωt). Project onto the local meridional and azimuthal unit vectors
p = eθ and s = eφ around axis, with p × s = u. The azimuth starts
at quadrature.x_axis. Integrate intensities over solid angle.

远场圆锥内各方向强度接收率均为 1。采用 exp(−iωt)，
k = 2π background_n / wavelength_nm。沿每个出射方向 u 对复体积偶极矩
相干求和 k² Σ p_j exp(−ik u·r_j)，再投影到绕 axis 的局部子午方向
p = eθ 与方位方向 s = eφ，满足 p × s = u。方位零点由
quadrature.x_axis 给出。各方向的强度按立体角积分。

For projected amplitudes P,S the reported channels in nm² integrate

- p_nm2 and s_nm2 integrate |P|² and |S|²
- collected_nm2 and Q_nm2 give their sum and difference
- U_nm2 and V_nm2 integrate 2 Re(conj(P) S) and 2 Im(conj(P) S) with conj denoting conjugation

各通道单位为 nm²。p_nm2、s_nm2 对应两个投影的模方积分，collected_nm2、
Q_nm2 分别为和与差，U_nm2、V_nm2 对应 2 conj(P) S 的实部与虚部积分，
conj 表示共轭。局部基随方向改变，固定实验室检偏器需另行建模。

These local bases rotate with direction. A fixed laboratory analyzer
requires a separate model. fraction divides collected_nm2 by total
scattering_nm2, returning null at zero total scattering. Multiply
collected_nm2 by 1e−18 and incident irradiance in W/m² for collected W.
Even the forward cone excludes the incident wave and its interference.
No transmitted beam power, imaging optics or coherent mode coupling is inferred.

fraction 为采集截面除以总散射截面，总散射为零时返回 null。采集截面乘
1e−18 与入射辐照度（W/m²）得到采集功率（W）。前向圆锥同样排除入射场
及其与散射场的干涉，无法据此得到透射光束功率、成像或相干模式耦合。

## Resolution / 分辨率

For n = cone_polar (default 8, 2…48), m = cone_azimuth (16, 3…96),
the reported integral uses 2n Gauss–Legendre nodes in cos θ and 2m
uniform azimuth midpoints. quadrature.changes gives absolute differences
when halving only the polar count or only the azimuth count (unshifted
coarse azimuths). Each channel uses cone_atol_nm2 + cone_rtol × collected_nm2
(defaults 0 and 1e−6). Check full sphere balance on the source grid
(polar_nodes, azimuth_nodes) with the same formula scaled by total
scattering instead. unresolved reports violations in reasons.
source_unresolved suppresses collection on iterative failure. Even
within_limits can miss angular aliasing or spatial errors. Vary both source
and cone grids, cell pitch and iteration tolerance independently.

设 n = cone_polar（默认 8，范围 2…48），m = cone_azimuth（默认 16，
范围 3…96）。主积分用 2n 个 cos θ 高斯勒让德节点与 2m 个等距方位中点。
quadrature.changes 分别记录只减半极角或方位节点数时的绝对变化，粗方位
从零开始。各通道限值为 cone_atol_nm2 + cone_rtol × collected_nm2
（默认 0 与 1e−6）。源网格（polar_nodes、azimuth_nodes）的全空间能量
平衡按总散射截面设同类限值。unresolved 的 reasons 列出超限项，迭代失败
则返回 source_unresolved 并跳过采集。within_limits 仍可能遗漏角采样混叠
或空间误差，需独立改变全空间及圆锥网格、格距与迭代容差。

The single transverse dipole example gives 0.02571617 nm², half the
total scattering, with p:s power ratio 1:3. For c = cos(half angle),
the transverse and axial dipole fractions are (4−3c−c³)/8 and
(2−3c+c³)/4 from integrating 1−(u·dipole_axis)².

上述单横向偶极采集截面为 0.02571617 nm²，占总散射一半，p 与 s 功率比
为一比三。令 c 为半角余弦，对 1−(u·偶极轴)² 积分可得横向与轴向偶极的
采集比例分别为 (4−3c−c³)/8 和 (2−3c+c³)/4。
