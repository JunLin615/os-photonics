# Rectangular lattice vector diffraction / 矩形晶格矢量衍射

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

Use nonmagnetic layers extruded in +z, periodic in x and y with
periods Px = period_nm and Py = period_y_nm. Omitting period_y_nm
keeps Py = Px = P. Divide [−Px/2,Px/2) × [−Py/2,Py/2) into equal
rectangular pixels. indices[y][x] advances along +y by row and +x by
column. Entries are positive n or [n,κ] representing n + iκ with κ ≥ 0
at the vacuum wavelength. All lengths are nm. Supply real positive
incident_n and substrate_n for the two semi-infinite media, both
defaulting to 1. The default incidence is normal. Keep the original input,
material sources and refinement records with results.

模型为沿 +z 拉伸的分层非磁结构。x、y 周期分别为 Px = period_nm 和
Py = period_y_nm。省略后者时 Py = Px = P。以原点为中心的矩形
[−Px/2,Px/2) × [−Py/2,Py/2) 均分为矩形像素。indices[y][x] 的行沿 +y 递增，
列沿 +x 递增。像素为真空波长处的正折射率 n 或 [n,κ]，表示 n + iκ，
κ ≥ 0。长度单位 nm。两侧半无限介质 incident_n、substrate_n 为正实数，
默认 1。默认正入射。结果须配套保留输入、材料来源和加密记录。

Fields use exp(−iωt). The incident electric Jones vector polarization
defaults to [1,0] and is normalized to unit Euclidean magnitude. Each
component can be real or a [real,imag] pair. For each retained order
(m,n) the transverse wave vector divided by k0 = 2π/wavelength_nm
is K = K_inc + (m/Px,n/Py) wavelength_nm. q_front and q_back are the outgoing
normal wave number magnitudes divided by k0, with nonnegative imaginary
parts. r_xy and t_xy give complex tangential Ex,Ey on fixed Cartesian
axes at z=0 and z=total thickness, respectively. Use exp(−i k0 q_front z)
for reflection and exp(i k0 q_back (z − total thickness)) for transmission.

场采用 exp(−iωt)。入射电场琼斯向量 polarization 默认 [1,0]，归一化
到单位模，各分量可取实数或 [实部,虚部]。各级 (m,n) 横向波矢除以
k0 = 2π/wavelength_nm 后为 K = K_inc + (m/Px,n/Py) wavelength_nm。q_front 与
q_back 为出射法向波数除以 k0，取非负虚部。r_xy 和 t_xy 分别给出
z=0 和 z=thickness_nm 处固定直角坐标下的切向复电场 Ex、Ey。
反射沿 z 的相位因子为 exp(−i k0 q_front z)，透射为
exp(i k0 q_back (z − thickness_nm))。

Order R,T are normalized normal powers computed with the full outgoing
admittance Y = q I + K Kᵀ/q. Evanescent orders carry zero normal power.
The top-level R,T sum all retained orders. cross_R and cross_T count
**only the specular order**, analyzed in the Jones vector orthogonal
to the incident vector in the transverse p,s basis defined below. They are included
in R,T. For circular input this is a fixed-axis analyzer convention.
Each absorption entry integrates one z slice per period, relative to
incident power. A is their sum.

各级 R、T 为使用完整出射导纳 Y = q I + K Kᵀ/q 计算的归一化法向功率。
倏逝级法向功率为零。顶层 R、T 汇总保留的各级。cross_R、cross_T
**只统计零级**在下述横向 p,s 基底下与入射琼斯向量正交的分量，已经包含在
R、T 内。圆偏振也使用固定坐标分析器。absorption 各项为单周期单切片
的吸收占入射功率的比例，A 为其总和。

### Oblique illumination / 斜入射

Use angle_deg θ with |θ| < 90° and azimuth_deg φ from +x toward +y,
both defaulting to zero. Set h = (cos φ, sin φ), s = (−sin φ, cos φ).
K_inc = incident_n sin θ h. Keep polarization in the **tangential xy**
basis even for oblique incidence. A pure p wave uses h and pure s uses s.
For a desired incident full transverse vector (a,b) in the p,s basis,
supply a cos θ h + b s. The kernel normalizes the tangential magnitude,
then divides powers by the actual incident normal Poynting flux.

入射角 angle_deg 为 θ，|θ| < 90°。方位角 azimuth_deg 为 φ，从 +x 朝 +y
为正，二者默认均为零。取 h = (cos φ, sin φ)、s = (−sin φ, cos φ)，
K_inc = incident_n sin θ h。斜入射时 polarization 仍用 **xy 切向分量**。
纯 p 输入 h，纯 s 输入 s。若要指定 p,s 基底下的完整横向振幅 (a,b)，
输入 a cos θ h + b s。内核先归一化切向场模，再用实际法向入射能流
归一化功率。

For the specular order convert each tangential vector E to
(h·E / cos θ_local, s·E), with cos θ_local = q/index. Keep the same
tangential p direction for reflection. A unit incoming transverse Jones
vector (a,b) defines the orthogonal analyzer (−conj(b),conj(a)).
Multiply the squared projection by q and divide by incident flux.
Specular evanescence gives zero transmitted normal power. A mixed input
can have nonzero orthogonal power even for an isotropic slab because
p and s can have different amplitudes and phases.

零级切向向量 E 转换为 (h·E / cos θ_local, s·E)，其中 cos θ_local = q/index。
反射保持相同的 p 切向正方向。若单位入射横向琼斯向量为 (a,b)，正交
分析器为 (−conj(b),conj(a))。投影模方乘 q 再除以入射能流。零级倏逝
透射时法向功率为零。即使均匀各向同性膜层，混合偏振输入也可能出现
正交功率，因为 p 与 s 的振幅和相位可以不同。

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

## Independent grid changes / 独立网格变化量

```js
const sample = lattice({...input, slices:16, refinement:{harmonics:2,slices:32}})
console.table(sample.refinement.grids)
console.log(sample.refinement.fourier.changes, sample.refinement.axial.changes)
```

Optional refinement runs four grids. Supply strictly larger harmonics
and slices within the solver limits. The top-level response remains
the original grid. fourier compares the two transverse truncations
at the larger slice count. axial compares the two slice counts at the
larger harmonic order. Each lists absolute power changes, including
specular cross_R and cross_T, and matched propagating orders by signed
(m,n) and side. delta_xy is the finer minus coarser complex tangential
field. amplitude_change is its Euclidean norm. When all_propagating_orders
is false, the reported differences omit missing orders. The coverage
test includes the oblique shift of each exterior diffraction cone.

可选的 refinement 求解四组网格。给出严格增大的 harmonics 和 slices，
仍需满足求解器上限。顶层输出保持原网格。fourier 固定较大切片数比较
横向截断，axial 固定较大谐波阶数比较切片数。两者报告功率绝对变化，
包括零级 cross_R 和 cross_T，并按有符号 (m,n) 和出射侧匹配传播级。
delta_xy 为细网格减粗网格的复切向场，amplitude_change 为该差的欧氏模。
all_propagating_orders 为假时，变化量未计入缺失级次。覆盖检查已考虑
斜入射时两侧衍射锥的平移。

For this example the Fourier change in cross_T is 0.000163391 versus
0.000001018 axially. Maximum propagating field changes are 0.00377617
and 0.00060462 respectively. One comparison per axis cannot establish
convergence. Compare the desired observable across more levels before
using a weak polarization signal.

本例横向加密引起的 cross_T 变化为 0.000163391，轴向为 0.000001018。
传播级最大复场变化分别为 0.00377617 和 0.00060462。每轴一次对照无法
证明收敛，使用微弱偏振信号前需增加层级复核对应观测量。

For an independent oblique check take θ = 22°, φ = 31°, P = 700 nm and
the same weak centered square as above with width P/3. For unit s
input, the first Born projection onto the plane normal to the outgoing
(−1,−1) direction predicts transmitted Ex = (3.30604 − 2.31892i) × 10⁻⁷.
M=1 and 80 slices give (3.30591 − 2.31887i) × 10⁻⁷. Tests also compare
the oblique absorbing slab to coherent film recursion and verify that
rotating pattern and illumination by 90° maps (m,n) to (−n,m) with
the same powers and rotated complex fields.

独立斜入射对照取 θ = 22°，φ = 31°，P = 700 nm，沿用上方弱对比度
居中方块并取边长 P/3。单位 s 入射，按 (−1,−1) 出射方向的横向投影，
一阶 Born 预测透射 Ex = (3.30604 − 2.31892i) × 10⁻⁷，M=1、80 片
得到 (3.30591 − 2.31887i) × 10⁻⁷。测试还用相干膜系递推核对斜入射
有损膜层，并验证图案和照明同时旋转 90° 后，(m,n) 对应到 (−n,m)，
功率不变且复场随之旋转。

## Unequal periods and coverage / 非等周期与级次覆盖

```js
const rectangle = lattice({...input,period_nm:630,period_y_nm:760,
  angle_deg:22,azimuth_deg:31,polarization:[1,[0,1]],substrate_n:1.3,
  indices:[[[1.5,0.03],1,1],[1,1.5,1]]})
console.log(rectangle.nearest_omitted_kxy_norm,rectangle.warnings)
```

The retained index set is still |m|,|n| ≤ M. nearest_omitted_kxy_norm
gives the minimum |K| over every omitted pair, in units of k0. Minimize
first over |m| > M with unrestricted n and then over |n| > M with
unrestricted m. Use the smaller distance. Reject incomplete_order_coverage
for collection even if all visible orders lie outside the requested cone.
In this example M = 1 gives 1.24904 below the substrate index 1.3.
Refine M before interpreting powers. An adequate order range still needs
independent resolution checks.

保留的级次仍为 |m|,|n| ≤ M。nearest_omitted_kxy_norm 返回所有遗漏级次的
最小 |K|，单位为 k0。分别在 |m| > M 且 n 不限、|n| > M 且 m 不限两组
内取最小距离，再取两者较小值。若有 incomplete_order_coverage，收集计算
应拒绝该结果，即使已知级次都在收集锥外。上例 M = 1 时最小距离为
1.24904，低于基底折射率 1.3。应先增大 M 再解释功率。覆盖传播级后仍需
独立检查分辨率。

The example is also a rotation test. Rotate the pixels, azimuth and
electric field by +90°, exchange the periods and compare (m,n) to
(−n,m). Both reflected and transmitted complex vectors must transform
as (Ex,Ey) → (−Ey,Ex). A separate y stripe with Px = 370 nm and
Py = 700 nm checks both polarizations against the 1D kernels at Py.

上例同时用于旋转测试。像素、方位与电场旋转 +90° 后交换两周期，
将 (m,n) 与 (−n,m) 对照。反射和透射复矢量均应按 (Ex,Ey) → (−Ey,Ex)
变换。另以 Px = 370 nm、Py = 700 nm 且仅沿 y 变化的条纹，对照以 Py
为周期的一维 TE 和 TM 求解结果。

## Layered cells / 分层单元

```js
const stack = {
  task:'lattice',wavelength_nm:532,period_nm:700,period_y_nm:420,
  harmonics:1,slices:64,polarization:[0,1],
  layers:[
    {indices:[[1,1.5,1]],thickness_nm:40},
    {indices:[[1,[1.6,0.02],1]],shift_x_nm:100,thickness_nm:60}
  ]
}
const response = lattice(stack)
console.log(response.R,response.T,response.layer_absorption,response.layer_slices)
```

Supply either a single top-level profile or layers ordered from entrance
to exit. Each profile has its own indices, positive thickness_nm and
optional shift_x_nm and shift_y_nm (zero by default). Shifts displace
the material in the positive coordinate directions for positive values.
Pixel counts can differ by layer. Keep both periods, harmonics and total
slices at the top level. A layer translation (a,b) multiplies the Fourier
coefficient of index (m,n) by exp(−i2π(ma/Px + nb/Py)). Use common
Cartesian phase origins for all layers and exterior amplitudes.

可按原接口给定顶层单剖面，或按入射至出射顺序给定 layers。每层分别
设置 indices、正厚度 thickness_nm 以及默认零的 shift_x_nm、shift_y_nm。
正位移沿坐标正向移动材料。各层像素数可以不同。两周期、harmonics 和
总 slices 均在顶层设置。平移 (a,b) 使 (m,n) 阶傅里叶系数乘
exp(−i2π(ma/Px + nb/Py))。各层与两侧复振幅共用横向相位原点。

Round cumulative depths to allocate slices, reserving at least one for
each remaining layer. layer_slices gives the counts and z_nm contains
all slice boundaries, including each physical interface exactly once.
The backward admittance update starts at the substrate. Across interfaces
the tangential E and g state is continuous. Recompute the Fourier material
operators for each profile and use its own longitudinal field when
integrating midpoint dissipation. layer_absorption sums slice absorption
per layer, normalized to total incident normal power per cell. Tiny signed
roundoff in lossless layers is retained. The optional refinement report
includes absolute layer_changes for each comparison.

按累计厚度比例四舍五入分配切片，为剩余各层至少预留一片。layer_slices
给出各层片数，z_nm 包含全部切片边界，每个实际界面只出现一次。导纳从
基底向前递推，界面处切向 E 与 g 连续。各剖面分别构建傅里叶材料算子，
积分中点耗散时使用该层纵向场。layer_absorption 按层累加切片吸收，
以单元入射法向总功率归一。无损层保留微小带符号舍入误差。可选加密报告
每组比较均给出逐层绝对变化 layer_changes。

The synthetic example gives TE R ≈ 0.0689982 and second-layer absorption
≈ 0.00994555. With [1,0] input, TM R ≈ 0.0388730 and absorption ≈ 0.00743554.
Compared with the 192-slice 1D solvers at the same transverse truncation,
both reflectance differences are below 3.1e−6 and layer loss differences
below 1.8e−6. This tests interface handling and axial resolution only.
The 2D factorization warning applies if any layer is patterned in both
directions. Independently refine Fourier order and slice count.

上述合成例中 TE 反射率约 0.0689982，第二层吸收约 0.00994555。改用
[1,0] 入射后 TM 反射率约 0.0388730，吸收约 0.00743554。与同一横向
截断的 192 片一维求解结果相比，反射率差均低于 3.1e−6，层吸收差均
低于 1.8e−6。此对照仅检验界面处理与轴向分辨率。任一层为双向图案
即保留二维因式分解警告。需独立加密傅里叶阶数与切片数。
