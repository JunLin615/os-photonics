# Square lattice vector diffraction / 方形晶格矢量衍射

Run `node tests/lattice.cjs` from the checkout with Node 18+.
在仓库根目录使用 Node 18+ 运行上述测试。以下样例使用合成折射率。
The example uses synthetic indices.

```js
const lattice = require('./os_photonics/lattice.cjs')
const input = {
  wavelength_nm:532, period_nm:700, thickness_nm:100,
  indices:[[1.5,1,1],[1,1.5,1],[1,1,1]],
  polarization:[1,0], harmonics:1, slices:32
}
const result = lattice(input)
console.log(result.R,result.T,result.A,result.cross_T,result.warnings)
console.table(result.orders)
```

## Geometry and port convention / 几何和端口约定

Use one nonmagnetic layer extruded in +z, periodic in x and y with
the same period P. Divide the centered square [−P/2,P/2)² into equal
rectangular pixels. indices[y][x] advances along +y by row and +x by
column. Entries are positive n or [n,κ] representing n + iκ with κ ≥ 0
at the vacuum wavelength. All lengths are nm. Supply real positive
incident_n and substrate_n for the two semi-infinite media, both
defaulting to 1. Incidence must be normal. Keep the original input,
material sources and refinement records with results.

模型为沿 +z 拉伸的单层非磁结构，x、y 方向周期均为 P。以原点为中心的
正方形 [−P/2,P/2)² 均分为矩形像素。indices[y][x] 的行沿 +y 递增，
列沿 +x 递增。像素为真空波长处的正折射率 n 或 [n,κ]，表示 n + iκ，
κ ≥ 0。长度单位 nm。两侧半无限介质 incident_n、substrate_n 为正实数，
默认 1。仅支持正入射。结果须配套保留输入、材料来源和加密记录。

Fields use exp(−iωt). The incident electric Jones vector polarization
defaults to [1,0] and is normalized to unit Euclidean magnitude. Each
component can be real or a [real,imag] pair. For each retained order
(m,n) the transverse wave vector divided by k0 = 2π/wavelength_nm
is K = (m,n) wavelength_nm/P. q_front and q_back are the outgoing
normal wave number magnitudes divided by k0, with nonnegative imaginary
parts. r_xy and t_xy give complex tangential Ex,Ey on fixed Cartesian
axes at z=0 and z=thickness_nm, respectively. Use exp(−i k0 q_front z)
for reflection and exp(i k0 q_back (z − thickness_nm)) for transmission.

场采用 exp(−iωt)。入射电场琼斯向量 polarization 默认 [1,0]，归一化
到单位模，各分量可取实数或 [实部,虚部]。各级 (m,n) 横向波矢除以
k0 = 2π/wavelength_nm 后为 K = (m,n) wavelength_nm/P。q_front 与
q_back 为出射法向波数除以 k0，取非负虚部。r_xy 和 t_xy 分别给出
z=0 和 z=thickness_nm 处固定直角坐标下的切向复电场 Ex、Ey。
反射沿 z 的相位因子为 exp(−i k0 q_front z)，透射为
exp(i k0 q_back (z − thickness_nm))。

Order R,T are normalized normal powers computed with the full outgoing
admittance Y = q I + K Kᵀ/q. Evanescent orders carry zero normal power.
The top-level R,T sum all retained orders. cross_R and cross_T count
**only the specular order**, analyzed in the Jones vector orthogonal
to the incident vector in the same fixed xy basis. They are included
in R,T. For circular input this is a fixed-axis analyzer convention.
Each absorption entry integrates one z slice per period, relative to
incident power. A is their sum.

各级 R、T 为使用完整出射导纳 Y = q I + K Kᵀ/q 计算的归一化法向功率。
倏逝级法向功率为零。顶层 R、T 汇总保留的各级。cross_R、cross_T
**只统计零级**在固定 xy 基底下与入射琼斯向量正交的分量，已经包含在
R、T 内。圆偏振也使用固定坐标分析器。absorption 各项为单周期单切片
的吸收占入射功率的比例，A 为其总和。

## Solver / 求解方法

Integrate the pixel Fourier coefficients analytically. Let ε denote
the relative permittivity convolution, E = (Ex,Ey), g = (Hy,−Hx) in
vacuum impedance units, and J K = (−Ky,Kx). K stacks the diagonal
transverse wave number matrices. After eliminating longitudinal
fields, Maxwell's equations in k0-scaled z read

解析积分像素的傅里叶系数。ε 表示相对介电常数的卷积矩阵，
E = (Ex,Ey)，g = (Hy,−Hx) 已乘真空阻抗，J K = (−Ky,Kx)。
K 由横向波数对角阵纵向堆叠而成。消去纵向场后，在按 k0 归一化的
z 坐标下，麦克斯韦方程为

```text
E′ = i (I − K ε⁻¹ Kᵀ) g
g′ = i (ε_t − (J K)(J K)ᵀ) E
Ez = −ε⁻¹ Kᵀ g
```

For a stripe use the inverse Fourier rule for the electric component
normal to the material steps. For general two-dimensional patterns use
direct transverse permittivity convolution, which can converge slowly
at discontinuities. Implicit midpoint propagation starts with the
outgoing substrate admittance and works back to the illumination face.
Forward substitution recovers the fields for independent midpoint loss
integration including Ez. balance_error = 1 − R − T − A. boundary_residual
is the norm of g − Y E at the exit reconstructed by forward integration.

条纹结构在介质台阶法向电场上使用逆傅里叶分解。一般二维图案采用直接
横向介电常数卷积，间断处可能收敛缓慢。隐式中点离散从出射侧导纳反推
到入射面，再正向恢复场值，在各切片中点独立积分包括 Ez 的吸收。
balance_error = 1 − R − T − A。boundary_residual 表示正向恢复的出口
g − Y E 的模。

## Evidence and limits / 对照与限制

Tests check an analytic quarter-wave film, the [TE](grating.md) and
[TM](tm.md) stripe limits, mirror parity and reciprocity of specular
conversion, and dissipative balance. A weak centered square provides
a two-dimensional first Born check. For contrast Δε = 1e−5, P = 900 nm,
square width P/3, thickness 100 nm and wavelength 532 nm in air, the
(1,1) transmitted Ey for unit Ex is (2.23706 − 1.72259i) × 10⁻⁷ to
first order. M=1 with 64 slices gives (2.23692 − 1.72254i) × 10⁻⁷.

测试核对四分之一波膜解析解、[TE](grating.md) 和 [TM](tm.md) 条纹极限、
零级偏振转换的镜像奇偶性和互易性，以及有损平衡。弱对比度居中正方形
提供二维一阶 Born 对照。空气中 Δε = 1e−5、P = 900 nm、边长 P/3、
厚度 100 nm、波长 532 nm，单位 Ex 入射时 (1,1) 透射 Ey 一阶结果为
(2.23706 − 1.72259i) × 10⁻⁷。M=1、64 片给出 (2.23692 − 1.72254i) × 10⁻⁷。

For the example at the top / 页首样例

| M | slices | R | cross_T |
| ---: | ---: | ---: | ---: |
| 1 | 32 | 0.03767012 | 0.00062682 |
| 2 | 32 | 0.03716621 | 0.00046343 |
| 3 | 32 | 0.03691742 | 0.00045652 |
| 2 | 16 | 0.03714143 | 0.00046241 |
| 2 | 64 | 0.03717241 | 0.00046368 |

M = harmonics (0…3, default 1) retains (2M+1)² orders. slices ranges
from 1 to 128 (default 32). Dense work scales as slices × (2M+1)⁶.
Always inspect warnings. M=0 removes diffraction. Incomplete order
coverage or no evanescent margin leaves the spectrum underresolved.
Exact exterior cutoff in the basis and singular solves are rejected.
The sample's cross_T changes about 1.5% from M=2 to M=3, despite
near-machine-precision balance. No estimate of remaining error is
implied. Refine both axes and seek a larger independent calculation
where truncation, corners or resonances dominate.

M = harmonics（0…3，默认 1），保留 (2M+1)² 个级次。slices 取 1 至 128，
默认 32。稠密计算耗时随 slices × (2M+1)⁶ 增长。应检查 warnings。M=0
会消除衍射，传播级缺失或没有额外倏逝级时频谱未充分分辨。基底内外部
截止级次或奇异求解会被拒绝。尽管功率平衡接近机器精度，样例 cross_T
从 M=2 到 M=3 仍变化约 1.5%。这不能估计剩余误差。需分别加密两轴，
当截断、尖角或共振主导时应使用更大规模独立计算对照。
