# Conical binary gratings / 锥形入射二元光栅

Run `node tests/conical.cjs` in the checkout. The synthetic example has
nonzero specular conversion as well as nonzero diffracted conversion.
在仓库根目录执行上述测试。以下为存在镜面及非零级偏振转换的合成例子。

```js
const solve = require('./os_photonics/conical.cjs')
const input = {task:'conical',wavelength_nm:600,period_nm:900,angle_deg:25,
  azimuth_deg:55,thickness_nm:140,fill:0.5,ridge_n:[1.5,0.03],groove_n:1,
  harmonics:4}
const result = solve(input)
const specular = result.orders.find(o=>o.m===0 && o.side==='T')
console.log(specular.jones[0][1],result.A,result.balance_norm)
```

At this truncation t_ps ≈ 0.022374 − 0.003936i, A ≈ [0.046038, 0.038806].
在此截断阶数下，前者为 s 入射到 p 出射的零级透射复振幅，后者为
纯 p 和纯 s 入射的吸收率。

## Scope and coordinates / 范围与坐标

Use vacuum wavelength and lengths in nm, exp(−iωt), propagation toward +z.
The period is along x, y is invariant. angle_deg is measured from +z
in the azimuth plane, signed with magnitude below 90°. azimuth_deg
runs from +x toward +y. Both default to zero. incident_n and substrate_n
are positive real constants (default 1). For each rectangular profile
use thickness_nm, fill in [0,1], ridge_n and groove_n as real n or [n,k]
(n>0, k≥0), and optional shift_nm toward +x from the centered position.
For a stack put those profile keys inside layers in +z order with one
common period. Use isotropic, nonmagnetic media at a single frequency.

采用真空波长，长度为 nm，时间因子 exp(−iωt)，沿 +z 传播。x 周期，
y 不变。angle_deg 为方位面内相对 +z 的有符号角，绝对值小于 90°。
azimuth_deg 从 +x 向 +y，角度默认零。两端折射率为正实数，默认 1。
每层给定厚度、占空比、脊和槽折射率 n 或 [n,k]（n>0，k≥0），可选
shift_nm 为相对居中的正 x 位移。多层时将上述剖面参数放入沿 +z
排列的 layers，共用周期。限单频、各向同性、非磁介质。

For each propagating side R or T, the order m conserves ky and adds
2πm/period to kx. With the [vectororders](vectororders.md) convention
choose transverse s perpendicular to the order's lateral momentum and
aligned to the incident s hemisphere, then p = s × direction. At zero
lateral momentum retain incident s. Use the returned axes, including
reflected p. Jones rows are outgoing p,s and columns incident p,s.
Each [real,imaginary] entry includes √(q_out/q_in) with q = |kz|/k₀.
Reference x=y=0 at the first face for incident and reflected light and
the last face for transmission. power, R,T,A and layer_absorption are
per unit incident p and s respectively. For unit complex input v the
order power is ‖Jv‖² and layer heat fraction is v† layer_loss v.
balance_norm is the infinity norm of I − Σ J†J − Σ layer_loss.

各传播级守恒 ky，kx 增加 2πm/周期。按 vectororders 约定选与横向
波矢垂直、朝向入射 s 所在半球的 s，再取 p = s × 传播方向。横向波矢
为零时沿用入射 s。请使用返回基矢，尤其反射 p。Jones 行为出射 p,s，
列为入射 p,s，元素按 [实部,虚部] 存储，已含纵向波数模比的平方根。
入射和反射参考首面，透射参考末面，均取 x=y=0。各功率数组分别
对应纯 p 和纯 s。任意单位复输入 v 用 ‖Jv‖² 求各级功率，用
v† layer_loss v 求各层吸收率。balance_norm 检查完整矩阵闭合。

## Numerics and checks / 数值方法与验证

Integrate each binary Fourier coefficient analytically. Use the inverse
rule for displacement normal to vertical walls. Propagate the coupled
[Ex,Ey,Z₀Hy,−Z₀Hx] harmonic state by short matrix exponentials (scaled
infinity norm ≤ 1/2, Taylor degree 16). The generator has zero diagonal blocks.
Even powers have only diagonal blocks and odd powers only off-diagonal
blocks. Multiply the two active blocks per term, reducing the dense
complex products in this series by a factor of four. The scaling,
degree and subsequent interface eliminations are unchanged.
传播矩阵生成元的对角块为零，奇偶次幂各自仅需递推两个非零块。
此优化不改变谐波截断、展开阶数和倍增次数。

Convert to scattering matrices
and double at most 28 times, terminating the stack in outgoing modal
admittances. Normal flux differences yield the layer loss matrices.
There is no axial slice parameter. Long phases, near poles and high
contrast can still require independent checks. The implementation rejects
ill-conditioned solves, external grazing orders or omitted propagating
orders. Keep 0 ≤ H = harmonics ≤ 12 (default 4), at most 32 layers
and layer count times (2H+1)³ ≤ 20000.

解析积分二元剖面傅里叶系数，竖壁法向位移用逆规则。对四分量谐波态
计算短段矩阵指数（缩放后无穷范数 ≤ 1/2，16 阶泰勒），转为散射矩阵
并倍增至多 28 次，以出射模态导纳终止。由法向能流差求逐层吸收矩阵。
无需轴向切片。长相位、近极点和高折射率反差仍需独立核对。病态求逆、
外端口掠射及传播级覆盖不足会拒绝。截断阶 H 默认 4，允许 0 至 12，
至多 32 层且层数乘 (2H+1)³ 不超过 20000。

The example's largest propagating Jones Frobenius change for H=2→4,
4→6, 6→8 and 8→10 was 0.01264, 0.001333, 0.000423 and 0.000184.
Power closure alone cannot bound Fourier error. Tests also compare
the first Born derivative against projection of the outgoing free-space
dyadic onto each local p,s axis for a weak shifted ridge. The finite
difference uses ±10⁻⁴ permittivity contrast. Other checks include
arbitrary-azimuth uniform film, coplanar grating and tm, split layers,
and vectororders at H=2 with 40 axial slices. The latter shares Fourier
factorization. All examples are numerical, without measured data.

上述例子按 2→4、4→6、6→8、8→10 加密时，各传播级 Jones 的最大
Frobenius 变化分别为 0.01264、0.001333、0.000423、0.000184。
功率闭合无法界定傅里叶截断误差。独立一阶 Born 对照用 ±10⁻⁴
介电常数反差差分，并将自由空间出射格林张量投影到各级局域偏振轴。
另核验任意方位均匀膜、共面 grating 和 tm、分层复算，以及 H=2、
40 片的 vectororders（共享傅里叶分解规则）。无实测数据。

## Internal vector fields / 条纹内部矢量场

Optionally add nearfield to the first example. Existing order outputs
remain for both input polarizations. Only nearfield uses the specified
coherent state. 此选项只指定近场入射态，原衍射级输出仍含两个入射偏振。

```js
const nearfield = {source:'synthetic',incident_W_m2:1000,jones:[1,0],
  probes:[{x_nm:225,x_side:'-'},{x_nm:225,x_side:'+'},{x_nm:0}],
  x_intervals:32,z_intervals:8}
const local = solve({...input,nearfield}).nearfield
const layer = local.layers[0]
console.log(layer.planes[4],layer.volume_A,layer.flux_A,layer.volume_error)
```

Supply a source label, positive incident irradiance I perpendicular to
the beam and a unit complex p,s Jones vector (default pure p). The peak
incident E is √(2 Z₀ I/n_in) V/m. Each probe has x_nm and optional y_nm
(default 0). Probe order indexes planes[j].points. Every layer includes
both end planes in +z order, with global z_nm measured from the entrance.
The structure is invariant along y. Fields retain exp(i ky y), with no
finite-aperture model. A separate terminated scattering sweep evaluates
the planes without forward propagation of growing evanescent solutions.

填写来源、垂直光束截面的正辐照度及单位 p,s 复向量（默认纯 p）。
入射电场峰值按上式计算。探针给出 x_nm，y_nm 默认 0。每个深度平面
按探针顺序返回 points，每层都含首末面，z_nm 从入口起沿 +z 计。
结构沿 y 不变，场保留 exp(i ky y)，未考虑有限孔径。独立散射级联
从出射端加载后求取内部场，避免向前传播增长的倏逝解。

E_V_m and H_A_m are Cartesian peak complex fields. generation_W_m3
uses ω ε₀ Im(εᵣ) |E|² / 2. At a vertical wall specify x_side as
'-' or '+' for the material on the lower or higher x side. Reconstruct
the continuous normal displacement from the inverse-rule coefficients
and divide by local permittivity to obtain Ex. Ex_series_V_m separately
gives the truncated Fourier sum. This distinction matters at a jump.
At interlayer planes interfaces reports the largest tangential mismatch
in E and Z₀H relative to incident E. series_jump uses the Fourier
sum, reconstructed_jump the wall-corrected Ex. Finite harmonics may
match the former closely while the latter jumps. Avoid interpreting
point values at corners as resolved extrema.

E_V_m 和 H_A_m 为笛卡尔峰值复矢量。体热源按上式计算。竖壁须明确指定
x_side，'-' 或 '+' 分别取 x 较小或较大一侧材料。用逆规则系数恢复连续
法向电位移后除以局部介电常数得到 Ex，另给出截断级数 Ex_series_V_m。
层间水平面 interfaces 返回相对入射电场的 E 和 Z₀H 最大切向差。
series_jump 使用截断级数，reconstructed_jump 使用按竖壁修正的 Ex。
截断级数的匹配不意味着修正后场也匹配。棱角点值不能代表已分辨极值。

volume_A integrates one period of deposition with midpoint quadrature
in each material separately and composite Simpson in depth, divided by
I cos θ times the period per unit y length. flux_A is the independent
projection v† layer_loss v. volume_error = volume_A − flux_A.
x_change and z_change subtract the corresponding half-resolution
integral. load_error compares reflection operators before and after
subdivision. These checks share the harmonic truncation. Refine H too.
Use 1–64 probes, even x_intervals from 4–256 (default 32 per material)
and z_intervals divisible by four from 4–128 (default 8 per layer).
Combined limits apply to plane count times samples and modal work.

volume_A 对各材料横向分别用中点积分，深度用复合辛普森积分，并按
单位 y 长度的入射功率归一。flux_A 来自独立的层能流矩阵投影。
volume_error 为两者之差。x_change 和 z_change 为各轴细网格积分减
半分辨率积分。load_error 比较细分前后反射算子。它们共享谐波截断，
还须加密 H。探针 1 至 64 个，x_intervals 为 4 至 256 的偶数（每材料
默认 32），z_intervals 为 4 至 128 的 4 的倍数（每层默认 8），并受
总采样及模态运算预算约束。

Synthetic p excitation at z = 70 nm / 合成 p 入射，深度 70 nm

| H | volume_A − flux_A | Ridge wall / 脊内壁 W/m³ | Center / 中心 W/m³ |
|---|---:|---:|---:|
| 2 | −8.00e−6 | 7.240e8 | 4.085e8 |
| 4 | −2.25e−6 | 7.929e8 | 3.030e8 |
| 6 | −3.81e−7 | 7.983e8 | 3.146e8 |
| 8 | +6.00e−7 | 7.993e8 | 3.077e8 |

## Periodic receiver / 周期体热源

Set nearfield.volume to e.g.
`{"shape":[16,8],"length_y_m":1e-5,"center_m":[0,0,0],"loss_atol":1e-5}`.
The bench-aligned box center corresponds to optical (0,0,total depth/2).
The receiver spans one x period and a specified invariant length in y.
Use the returned nearfield.volume with periodic_strip as in
[conical_heat.py](../examples/conical_heat.py). Its quarter-cell split
uniformly subdivides each mapped cell, preserving its first moment.

The transfer wraps material midpoint cells at the seam and integrates pairs
of depth panels with Simpson weights. Each such source tile distributes its
watts by overlap. The reference axial moment uses the original depth nodes.
shift_z_m is mapped minus reference centroid. Power is averaged over whole
receiver cells, including mixed cells. The gate compares summed absolute
layer flux discrepancies with loss_atol times incident watts. On failure
the grid is withheld. No rescaling to match external flux.

用周期边界联算时，x 方向首尾相接，热学假设均匀导热、背面定温。
mapping_error_W 是体网格与原积分总功率之差，flux_l1_W 是逐层积分与
层间能流差异的绝对值之和。两者均不能代替谐波阶数和局部网格收敛检查。
示例用相反圆偏振检测偏振耦合，并平移半个周期复核温度场。

## Depth moment from flux / 能流一阶矩

planes[j].net is the period-averaged normal Poynting flux divided by
incident normal irradiance. The orthogonal Fourier components give
this directly from virtual forward and backward waves. Let P be net,
D the whole stack depth and z the distance from the front. The integral
of (D−z)(−dP/dz) within each layer is [(z−D)P] at its boundaries
minus the integral of P. moment.flux_moment_nm uses this identity.
volume_moment_nm instead integrates the reconstructed Joule dissipation.
difference_nm is volume minus flux. Both changes are fine minus
half-resolution in depth. Moments retain the absorption fraction.
For a homogeneous slab with periodic sides and isothermal rear,
multiply their sum over layers by 1e−9 times normal irradiance divided
by conductivity for the mean rise at the insulated front.

[联算](../examples/conical_heat.py) 在 600 nm、25°、方位角 55°，
以正负相对四分之一周期相位的等权 p,s 作差。预期正面均温差随
H=2,4,6,8 由能流矩得到约 −1138、21、125、150 μK。
两种矩的温差在各阶相差不到 1.2 μK，但最后两阶仍相差 25 μK。
深度和材料积分一致无法判定横向谐波截断误差，尤其不能用低阶预测温差符号。
