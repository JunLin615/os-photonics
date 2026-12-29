# Periodic TM diffraction / 周期光栅 TM 衍射

Run `node tests/tm.cjs` from the repository root with Node 18+.
在仓库根目录使用 Node 18+ 运行上述测试。以下均为合成计算。
The following example uses synthetic indices.

```js
const tm = require('./os_photonics/tm.cjs')
const input = {
  wavelength_nm:532, period_nm:800, thickness_nm:180, fill:0.5,
  ridge_n:1.8, groove_n:1, incident_n:1, substrate_n:1.5,
  angle_deg:0, harmonics:4, slices:80, fields:true
}
const {orders, R, T, A, balance_error, Hy} = tm(input)
console.table(orders)
console.log({R,T,A,balance_error})
```

## Geometry and amplitudes / 几何与振幅

Use the [TE grating](grating.md) geometry and input fields. A centered
ridge occupies fraction fill of each x period. The grating extends
infinitely in y, with faces at z = 0 and thickness_nm. All lengths are
in nm and wavelength_nm is the vacuum wavelength. Supply passive ridge
and groove indices n or [n,k] for n + i k at this wavelength. The
semi-infinite exterior indices are real and default to 1. Incidence
is in the xz plane from +z toward +x at angle_deg (default 0).
Time dependence is exp(−iωt). This geometry has no TE–TM coupling.

与 [TE 光栅](grating.md) 共用几何和输入字段。每个 x 周期内居中的凸条
占比为 fill。光栅沿 y 无限延伸，两界面位于 z = 0 和 thickness_nm。
所有长度以 nm 表示，wavelength_nm 为真空波长。凸条与沟槽输入该波长处
的无源折射率 n 或 [n,k]，后者表示 n + i k。两侧半无限介质折射率为实数，
默认 1。入射面为 xz，angle_deg 从 +z 朝 +x 为正，默认 0。时间约定
exp(−iωt)，该几何中 TE 与 TM 不耦合。

Orders run from −M to M with M = harmonics. For order m, the transverse
wave number divided by k0 is incident_n sin(angle) + m wavelength_nm/period_nm.
q_front and q_back are outgoing normal wave numbers divided by k0, with
nonnegative real and imaginary parts. r_H,t_H reference unit incident
Hy at the front face. r,t are fixed +x electric amplitudes relative to
incident Ex. Reflection references the front and transmission the back.
Complex values are [real,imag]. With Z = q/n² in each exterior medium
and Z0 the incident order value, the relations are

级次从 −M 到 M，M 为 harmonics。第 m 级横向波数除以 k0 等于
incident_n sin(angle) + m wavelength_nm/period_nm。q_front、q_back 是
出射法向波数除以 k0，实部与虚部均非负。r_H、t_H 相对前界面单位入射
Hy，r、t 为相对入射 Ex 的固定 +x 电场振幅。反射和透射分别参考前后
界面。复数表示为 [实部,虚部]。两侧介质各级取 Z = q/n²，入射级取 Z0。

```text
r = −r_H Z_front / Z0       t = t_H Z_back / Z0
R = |r_H|² Re(Z_front)/Z0   T = |t_H|² Re(Z_back)/Z0
```

R,T at the top level sum the order powers. With fields:true,
Hy[j][m+M] is the Fourier coefficient at z = j dz_nm. absorption[j]
is the incident-power fraction dissipated **between** nodes j and j+1,
integrated across a period. A sums all slices. balance_error is 1−R−T−A.

顶层 R、T 汇总各级功率。设置 fields:true 后，Hy[j][m+M] 是 z = j dz_nm
处的傅里叶系数。absorption[j] 是节点 j 到 j+1 **之间**一个周期的吸收功率
占入射功率的比例。A 为各片之和，balance_error 等于 1−R−T−A。

## Discretization and checks / 离散与检验

In k0-scaled lengths the Hy system is B H″ + Q H = 0. Use the Fourier
convolution B of reciprocal permittivity for z derivatives. For the
discontinuous x derivative use the inverse C of the permittivity
convolution, so Q = I − D C D with D the diagonal normalized x wave
numbers. Match H and B H′ to the exterior waves. Linear lumped elements
in z give a block tridiagonal solve. Dissipation integrates the imaginary
quadratic forms of Q for H and −B for H′.

长度以 k0 归一化后，Hy 满足 B H″ + Q H = 0。z 导数使用介电常数倒数的
傅里叶卷积矩阵 B。对于间断的 x 导数，使用介电常数卷积矩阵的逆 C，
得到 Q = I − D C D，D 为归一化 x 波数对角阵。界面匹配 H 与 B H′。
沿 z 采用集中质量线性单元，形成块三对角方程。吸收来自 H 对 Q 及 H′
对 −B 的二次型虚部积分。

For the example above / 上述样例的总反射率

| M | slices | R |
| ---: | ---: | ---: |
| 4 | 80 | 0.04882851 |
| 8 | 80 | 0.04931842 |
| 12 | 80 | 0.04944403 |
| 8 | 40 | 0.04937731 |
| 8 | 160 | 0.04930381 |

Tests check an analytic oblique quarter-wave slab, Brewster reflection,
a weak grating's first Born order and lossy power balance. Include all
propagating orders plus evanescent orders. Independently refine M and
slices for the desired observable. Balance can be accurate on a coarse
grid. Discontinuous fields and resonances may converge slowly, especially
at high contrast. Defaults are M=4 and 80 slices. Limits are M=0…16
and 1…1024 slices. M=0 suppresses diffraction. Near-singular blocks may
fail. Use a larger solver if convergence cannot be demonstrated.

测试覆盖斜入射四分之一波膜解析解、布儒斯特角反射、弱光栅一级 Born
衍射和有损功率平衡。保留全部传播级和额外倏逝级，针对目标观测量分别
增加 M 和切片数。粗网格也可能满足功率平衡。高对比度下间断场和共振
可能收敛缓慢。默认 M=4、80 片，允许 M=0…16、1…1024 片。M=0 会抑制
衍射。近奇异矩阵可能求解失败。若不能证实收敛，应更换更大规模求解器。

## Shifted profiles and stacks / 位移与多层图案

The TM task now supports the same shift_nm and layers geometry as
[TE](grating.md). All values below are synthetic. Pass this object to
the exported tm function or to the public API with task set to "tm".

TM 现与 [TE](grating.md) 使用相同的 shift_nm 和 layers 几何输入。
以下为合成算例，可传给 tm 函数或在公开接口中设置 task 为 "tm"。

```js
const solveTM = require('./os_photonics/tm.cjs')
const ridge = {thickness_nm:90,fill:0.5,ridge_n:1.8,groove_n:1}
const device = {
  task:'tm',wavelength_nm:532,period_nm:800,
  layers:[ridge,{...ridge,shift_nm:200}],
  harmonics:4,slices:80,fields:true
}
const result = solveTM(device)
console.log(result.layer_absorption,result.layer_slices,result.z_nm)
console.table(result.orders)
```

Use a flat profile or layers ordered from front to back. Both forms
accept shift_nm (default 0) on each profile. Positive displacement
moves the ridge along +x relative to the common origin, modulo period_nm.
The field of order m acquires exp(−2π i m Δx/P) for a common translation
Δx. Relative shifts affect powers. A flat request retains dz_nm. For
a stack the total slices count is distributed by rounded cumulative
thickness, with at least one slice per layer. layer_slices records
the allocation. With fields:true, z_nm gives all node positions.
absorption[j] belongs to the interval from z_nm[j] to z_nm[j+1].
layer_absorption sums those intervals by layer.

使用单层参数或从前向后排列的 layers 数组。每层可设置 shift_nm，
默认 0。正值表示凸条相对于共同原点沿 +x 移动，按 period_nm 取模。
整体移动 Δx 时第 m 级场乘 exp(−2π i m Δx/P)，相对位移则会影响
功率。原有单层请求保留 dz_nm。多层按累计厚度占比取整分配总切片数
slices，每层至少一片。layer_slices 记录实际分配。fields:true 时
z_nm 为各节点位置。absorption[j] 是 z_nm[j] 至 z_nm[j+1] 区间的
吸收，layer_absorption 按层求和。

Both convolution matrices include the ridge phase before inversion.
At each interface match Hy and B Hy′. The adjacent elements contribute
B_left/h_left and B_right/h_right to the two off-diagonal blocks.
These are full matrices and may not commute. The loss integral uses
Im(v† M v) with the complete complex matrix for each derivative term.
Taking only the entrywise imaginary part loses the translation phase.

两种卷积矩阵均在求逆前包含凸条位移相位。各界面匹配 Hy 和 B Hy′。
左右相邻单元对两个非对角块的贡献分别为 B_left/h_left、B_right/h_right，
一般为不可交换的矩阵。每个导数项的损耗积分使用完整复矩阵计算
Im(v† M v)，仅取各元素虚部会丢失位移相位。

### Numerical evidence / 数值对照

| M | slices | R | T(−1) | T(+1) |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 80 | 0.095877 | 0.083183 | 0.147332 |
| 4 | 80 | 0.094724 | 0.092069 | 0.156908 |
| 8 | 80 | 0.094179 | 0.091865 | 0.157422 |
| 4 | 160 | 0.094680 | 0.092049 | 0.156872 |

The example's transmitted +1 order still changes by about 0.000514
from M=4 to 8. Inspect each layer's axial allocation, especially for
thin layers or high indices. The common grid comparison's nominal
single-layer sampling heuristic does not test individual layers.

本例 +1 级透射功率在 M 从 4 增至 8 时仍变化约 0.000514。检查每层
轴向切片分配，尤其是薄层或高折射率层。共用网格对照的单层采样经验
检查未逐层核对。

The TM tests include an independent weak-contrast integral. In air at
532 nm, period 800 nm, fill 0.5 and sin θ = 0.2, use two layers of
59 and 121 nm with ridge permittivity 1.00001, groove index 1 and
shifts 0 and 200 nm. First Born +1 transmitted Hy is
(−1.88121 + 3.39577i) × 10⁻⁶. M=2 and 128 slices give
(−1.88133 + 3.39580i) × 10⁻⁶. For the two-layer absorbing film in
the TE documentation with p polarization at 29°, the TM absorption
at 256 slices is 0.13187044 compared to 0.13186958 by film recursion.

TM 测试包含独立弱对比度积分。空气中波长 532 nm，周期 800 nm，
占空比 0.5，sin θ = 0.2。两层厚度分别为 59 和 121 nm，凸条相对
介电常数为 1.00001，沟槽折射率 1，位移分别为 0 和 200 nm。
一阶 Born 的 +1 级透射 Hy 为 (−1.88121 + 3.39577i) × 10⁻⁶。
M=2、128 片给出 (−1.88133 + 3.39580i) × 10⁻⁶。将 TE 文档的双层
有损均匀膜改用 p 偏振 29° 入射，256 片 TM 总吸收为 0.13187044，
相干膜系递推得到 0.13186958。
