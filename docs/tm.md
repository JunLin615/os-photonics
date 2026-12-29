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
