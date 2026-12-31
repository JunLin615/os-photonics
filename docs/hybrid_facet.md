# Open vector junction / 开放矢量端面

```sh
python -I -m os_photonics --python-example hybrid_facet | python -I -m os_photonics.hybrid_facet
python -I tests/hybrid_facet.py
```

NumPy required for computation. Two centered rectangular cores meet at
z=0, infinite cladding, positive real indices, μᵣ=1, full [x,y] widths
and vacuum wavelength in nm. Equal indices give a homogeneous half-space.
Use Ex or Ey reflection symmetry. No metal walls. No other symmetry
sectors, offsets, loss or incident radiation. Treat results as finite
projections and compare independent mode estimates before design use.

For exp(iβz−iωt), b=β/k₀, H transverse and U=(−Ey,Ex)/Z₀, project
derivatives in units of k₀ on whole-line Hermite functions. Retain
terms functions per parity and axis starting at order 0 or 1. Ex uses
odd-odd Hx and even-even Hy. Ey interchanges them. D is projected
transverse curl and G projected divergence. Integrate ε and 1/ε separately
over the core with 80-point quadrature per axis. Maxwell elimination gives

    b U = P H, P = I − Dᵀ [1/ε] D
    b H = Q U, Q = [ε] − Gᵀ G.

Use eigenvectors of QP, choosing b positive for forward propagation and
Im b positive for decay. Construct U=ZH. Check Z symmetry, ZQZ=P and
nonnegative real power. Normalize coefficients to absorb √(Z₀/2) and
the area scale so Re(H†U) is in watts. A forward guided candidate has
b above cladding and its largest magnetic coefficient positive. Reverse
waves preserve transverse E. For left incidence Hᵢ solve
(Z_left+Z_right)H=2Z_left Hᵢ and reverse the sign for a right drive.
S maps incoming to outgoing guided amplitudes in √W, complex pairs,
in listed port order. Radiation is outgoing flux minus all guided
projections for each unit drive. Roundoff can leave tiny signed residuals.
The projected continuum does not supply angularly resolved far fields.

Compare terms−2, terms and 25% wider scales. Neither flux balance nor
a stable count guarantees correct ports. At 1550 nm the synthetic
six-term Ex left trial gives 2.37344 versus 2.23642 for the independent
degree-eight rectbound variational estimate. Right guided power changes
from 0.94926 to 0.94343 W from four to six terms. For a homogeneous exit
right radiation changes from 0.67940 to 0.86095 W. Do not substitute
rectbound coefficients in S. Check convergence of the observable itself.

两侧为居中实折射率矩形芯与无限均匀包层，宽高、真空波长和尺度均用 nm。
无金属壁。全实轴 Hermite 函数分别投影旋度、散度和介电系数，选正向传播
与向外衰减的根，在零面匹配切向电磁场。仅含一个镜面对称扇区。导模候选
按侧别和降序排列，复功率波矩阵行出列入，反向保持横向电场，单位入射瓦
下净通量扣除全部导模得到辐射近似。无角分布。端口数量变化时不宜直接
比较矩阵。合成均匀出口辐射随加阶改变约 0.18 W，未收敛，不能用于定量
设计。与独立变分试探值的差异保留，不混用两套基底。

## Lateral registration / 横向配准

Choose polarization="both" for a full parity expansion (4–7 terms per
parity and axis). Supply center_nm=[x,y] independently on left and right,
relative to a common fixed Hermite origin. All four parity combinations
are retained per component. Dense dimension is 8 terms². A shifted
core requires this option. Inspect multiplicities for repeated indices.
Port order follows decreasing effective index on each side, without
assuming two modes or fixed polarization labels.

Run tests/hybrid_offset.py. At five terms a right shift [70,30] nm in
the synthetic example changes first-to-first guided transmission from
0.9151 to 0.8749 W and couples to other ports. Reversing x preserves
powers. The trial port counts change across refinements. Retain
unstable_port_count and do not cascade these matrices as fixed channels.

设 polarization 为 both，左右各给相对公共原点的 center_nm，保留全部奇偶
组合，每种每轴 4 至 7 项。非零错位不可用单扇区，精确简并暂不支持。
两侧分别按有效折射率降序，不假设固定极化或通道数。合成错位案例改变
原受对称性禁止的耦合，加阶后导模数仍有变化，不可直接按序号跨频级联。

## Coherent drives / 双向相干入射

Use hybrid_facet.drive(report["fine"], [[1,0],[0,1]]) on the saved
two-port example. Supply a complex amplitude for every guided port.
The Hermitian radiation matrix for each side is the outgoing flux
form minus the sum of guided power forms. Its quadratic form retains
interference for simultaneous incident waves. In tests/hybrid_drive.py,
changing relative phase by π changes left radiation from 0.05611 to
0.04132 W. A phase average recovers the incoherent sum.

Group positive real guided indices within 1e−10 of the group leader
in this projection. Repeated roots use a real spanning set, flux
orthonormalization and successive strongest coordinate projections
(first in near ties, Hx before Hy, then x and y indices with even
before odd in full parity). Inspect multiplicities. This defines a
local gauge only. No frequency tracking across a split is implied.
The square-core identity checks an entire two-dimensional subspace.

将保存的单次投影传给 drive，每个端口给一个复振幅。按两侧辐射厄米矩阵
求二次型，保留入射相位交叉项。简并根在实子空间内按通量正交化，再按
强分量依次定基，重数见 multiplicities。仅限该次投影的局部约定，跨频
分裂后仍需子空间追踪。正方形芯恒等端面同时核对两个简并通道。

## Recoupling / 多段辐射回耦

Insert layers in +z order. Each is a dictionary with guide (same format
as left) and positive length_nm. Exterior reference planes are 0 and
the summed length. Example after installation with NumPy:

```python
from os_photonics.hybrid_facet import solve
from os_photonics.utilities import guide
p = guide("hybrid_facet")["example"]
p["right"] = p["left"]
gap = dict(p["left"], n_core=1, n_clad=1)
r = solve(**p, layers=[dict(guide=gap, length_nm=100)])
print(r["fine"]["drives"][0])
```

At each interface match the entire projected H and U. In signed H
coordinates the forward transmission is F=(Z₁+Z₂)⁻¹ 2Z₁ and reflection
R=F−I. Reverse transmission is I−R and reflection −R. Compose scattering
blocks by solving the round trip with propagation exp(ik₀bL) in each
direction. This retains the discretized radiation spectrum and decaying
components even if the interior has no guided ports. No growing reverse
exponential is required. Dense work is cubic in transverse dimension per
section. The finite continuum can produce artificial returns, especially
over long distances. Check length, scale and basis sensitivity. The
synthetic 100 nm air gap gives 0.57356 W guided transmission at six
terms. See tests/hybrid_cascade.py for phase, splitting and reversal.

沿 +z 逐段给定 guide 和正长度，首末参考面为零与总长度。内部保留离散辐射
及倏逝分量，匹配全部切向场并解双向往返。即使气隙无导模也能回耦至出口。
均匀段解析相位、分段不变和次序反转见上述测试。长距离传播时离散连续谱
可能引起虚假返回，示例为有限投影，不保证精度。

## Section absorption / 分段吸收

Each finite layer may include k_core ≥ 0 for index n_core+i k_core.
External guides remain lossless. Cladding loss defaults to zero. During reverse substitution
recover both directions on both faces, propagating only toward decay.
Integrate the Hermitian part of H†U on entrance minus exit including
cross terms. The absorption matrices and drive(...)[“absorbed_W”]
follow the original layer order. Split a layer to resolve longitudinal
deposition. Recovering internal amplitudes stores dense blocks per layer.
These are absorbed optical watts. No assumption about thermalization
or transverse heat distribution is made. Roundoff residuals are retained.
In tests/hybrid_absorption.py a 1 W left input deposits 0.04061 and
0.01321 W in two synthetic sections. Compare coherent drives, reversal
and a 130+370 nm partition at fixed basis.

内部有限段可另给非负消光系数 k_core，外端无损，包层默认无损。回代逐段恢复两端
双向场，保留干涉项，取入口与出口净通量之差。按原次序返回吸收矩阵与瓦数，
可细分轴向位置。每段需保存稠密矩阵。不推断横向分布或转热比例，保留舍入
残差。测试含双向相干入射、倒序与分段对照。

## Local deposition / 局部热源

Set shape=[nx,ny,nz] on any finite layer to save a Hermitian absorption
matrix per core cell, x fastest. Set nodes (1–64, default 6) for axial
Gauss quadrature per cell. The cost and output scale with cell count
and squared number of ports. The same projected fields as at the
junction give local integrals of

    k₀ (Im(ε)|U|² − Im(1/ε)|D H|²).

Here D H is the projected transverse curl in the longitudinal electric
field. Evaluate full standing waves at each axial node. Integrate
transverse Hermite products separately on each cell. No normalization
to the flux result is applied. Compare quadrature_delta_W to the
caller's absolute budget and repeat with other scales, terms and nodes.

Use hybrid_heat.grid(trial, waves, index=0, heat_fraction=.5) with
one saved trial and the incident waves in its own port order. This
assumes **bench axes and origin equal guide axes and origin**.
By default the grid spans only the selected core. Its lower corner is in m,
heat_W is integrated power and generation_W_m3 is uniform inside each
cell. An offset changes the corner. No cladding heat conduction or
conversion law is inferred.

Run tests/hybrid_heat.py and, with OS Physics installed, examples/hybrid_heat.py.
For 1 µW incident, the synthetic device absorbs 40.598 nW, half assigned
to heat. The exit mean rise is 0.04608 K with one isothermal entrance
and insulated remaining faces. An independent depth moment checks the
thermal mapping, not Maxwell discretization.

有限段指定 shape 与每格轴向积分点 nodes 后，保存各芯区体元的吸收矩阵。
用同一投影的入射波重算驻波耗散，按 x 最快排列。与端面净通量之差单列，
不强制归一。grid 要求台架原点和方向等同波导坐标，默认仅覆盖所选芯区，
原点取下角，单位米。热化率由调用者指定，逐格瓦与 W/m³ 分列。示例只在
入口恒温，其余面绝热，深度矩仅核对热映射，未验证实际材料或光场精度。

## Sampled aligned ports / 跨频端口

Run `python -I -m os_photonics --python-example hybrid_band | python -I -m os_photonics.hybrid_band`.
Use hybrid_band.solve with positive decimal strings in Hz and fixed nondispersive
facet parameters excluding wavelength. The highest frequency fixes the fine
projection gauge, left then right by decreasing effective index. A real
orthogonal Procrustes fit of transverse H coefficients preserves the local
flux metric within each repeated eigenspace. Each minimum principal cosine
must meet min_overlap. S and the two radiation forms and section losses all
use the resulting coordinates. Check the three trial counts, subspace changes,
sampling and convergence separately. This cannot identify arbitrary crossings.

Pass the report to port_receiver.solve or touchstone.export_snp. Only solved
guided samples enter the file. Keep the report with the file for lost power,
coverage and basis information. Reference ohms label the power-wave format.
Use names scoped to this device when connecting components.

最高频率固定参考基，按两端各自的有效折射率排序。简并组内用实正交变换对齐，
不交换非简并支。端口数不稳定、重数变化或重叠不足时不补值。接收机按精确
频点记未覆盖输入。导出文件只含可用导模矩阵，需另存报告以保留参考面、
辐射和吸收。见 tests/hybrid_band.py，不能由对齐推断辐射精度。

## Finite cladding heat grid / 芯包层共同导热

In finite layers k_clad is the nonnegative imaginary index of the
infinite cladding. With shape set, padding=[px,py] extends the thermal
grid by those cell counts on each side at fixed pitch. regions labels
the x-fast cells. region_W reports core and mapped cladding absorption.
outside_W integrates the unmapped cladding by subtracting the window
from whole-plane Hermite products at the same axial nodes. It is excluded
from heat_W and included in quadrature_delta_W. Inspect both before using
the thermal result. The same heat_fraction applies in both materials.

有限段包层可吸收，外端仍无损。热网格按芯区格距两侧扩展，窗外吸收单列，
未摊回网格。需单独检查光学基底、轴向积分、热窗截断和边界条件。
tests/hybrid_clad.py 比较两侧相干入射、三种窗口和净通量。安装两仓后运行
examples/hybrid_clad.py，合成 1 µW 入射，芯区吸收 40.532 nW，窗内包层
3.529 nW，窗外 49.687 pW。窗内一半转热，双材料共同导热，最高 300.00856 K。

## Open S-bends / 开放 S 弯

Run with one BLAS thread and NumPy.
```sh
python -I -m os_photonics --python-example hybrid_bend | python -I -m os_photonics.hybrid_bend
python -I tests/hybrid_bend.py
```

For t=z/length_nm the core centre is offset_nm times (3t²−2t³−½).
The guide has constant spans in each fixed xy cross section, straight
parallel leads and zero end slopes. Sample midpoints in slices and
twice as many slices. Each open step retains both propagation directions
and projected continuum recoupling. max_S_change compares complex guided
entries at fixed transverse terms. Inspect base, fine and wide as well.
Use refined_parameters with hybrid_band.solve for multiple frequencies
or pass internal loss and sampling options in material for hybrid_heat.
Memory grows with slice count and the square of transverse matrix size.

以投影轴长为准，固定台架截面矩形随三次函数平移。开放横截面逐段阶梯近似，
并非沿法向保持截面宽度的任意弯曲。无金属边界。合成 80 nm 偏移、900 nm
轴长，首端口 1 W 入射，四段右端导模 0.97355 W、右端辐射 0.02644 W。
两段到四段复矩阵元素最大变化 0.01905。需分别核对分段和横向投影，不能视为
已收敛弯曲损耗。另核对镜像对称、直段相位和无导模极限。

## Line heating / 多频转热

For layers with shape, hybrid_band.solve also rotates the cell and
outside quadratic forms. Save its full JSON. Call hybrid_heat.band with
the port_receiver.solve keywords plus index and heat_fraction for a
single layer. Frequencies are mutually incoherent. Within a line all
complex incident channels interfere. Each receiver line retains drive
and deposition data. covered sums only available heat cells. The top
level grid is null on missing frequencies. Always check outside_W (optical
watts outside the thermal window) and quadrature_delta_W before transfer.
Use the original report because the Touchstone file contains only S.

tests/hybrid_spectrum.py 从保存的双频报告重算双向相干入射与非相干频间和。
2.5 µW 输入，所选段吸收 46.918 nW，窗外 12.447 nW，窗内八成转热
27.577 nW。另加缺测线后 1.25 µW 未覆盖，保留已算部分，整批网格为空。

## One thermal grid for several sections / 分段共同热网格

Use hybrid_heat.assemble with the same keywords as band, replacing index
by target with frame="bench", shape, origin_m and spacing_m. All layers
need shape. Exact axis-aligned overlap fractions integrate piecewise
uniform heat on the target grid. core_fraction gives the mapped volume
fraction of optical cores. Choose thermal materials independently. Check
all sections for optical window tails and quadrature errors. The grid
is withheld for missing frequencies or incomplete coverage of any sampled
box (per-axis fraction discrepancy above 1e−10). Check covered_heat_W
and uncovered_sections. Rebinning can change the power centroid.

tests/hybrid_assemble.py 核对两段错位体积、裁切及缺频。联装 Physics 后运行
examples/bend_heat.py。合成双频 S 弯映入同一 4×4×6 网格，转热 19.377 nW。
给定统一导热率，出口平均温升 0.05408 K，与接收网格功率深度矩相符。
只对网格内分片常量作交叠积分，未补光学窗外吸收。不同材料混合律需自行给定。

## Planar normal width / 平面曲线法向等宽

In hybrid_bend.solve replace offset_nm and length_nm by axis="x" or "y"
and knots such as [[0,0,0],[450,40,0],[900,0,0]]. Each row gives
[z_nm,transverse_nm,dtransverse_dz] with parallel end leads.
hybrid_bend.normal_sections uses cubic Hermite interpolation. For signed
normal distance d and slope m, the edge at centre parameter t has
z=t−dm/√(1+m²) and transverse position x(t)+d/√(1+m²).
Invert each edge separately at slice midpoints by bisection. A sufficient
monotonicity check requires half width times max absolute second derivative
below one. This may reject paths that are actually regular.

沿 xz 或 yz 平面的曲线保持法向等宽，另一轴固定。两边分别求交，禁止可能折返
的偏移，步进仍用台架横截面。tests/hybrid_normal.py 用斜直段解析投影宽度、
折返拒绝和镜面对称复反射矩阵核对。暂不支持三维扭转和旋转截面。

## Rotated cores and twist / 旋转截面和扭转

With polarization="both", specify angle_rad on any guide. Positive
rotation takes x toward y around the core centre. Widths are local,
field components and Hermite scales stay in bench axes. Evaluate
the full coupled xy overlap by 80×80 Gauss quadrature in the local
rectangle. In hybrid_bend.solve add twist_rad to the fixed projection
model to advance the starting angle by twist_rad times 3t²−2t³.
Use zero offset for a straight twisted guide. Do not combine twist
with normal_sections. Section absorption is retained, local thermal
grids for rotated sections require mapping as described below.

全扇区支持绕芯中心转角，坐标按 x 朝 y 为正。沿轴向三次函数扭转，
固定台架展开基。tests/hybrid_twist.py 核对四分之一转与宽高交换及镜像扭转。
合成 ±0.7 rad、四项展开仍为 unstable_port_count，不能给出器件定值。
旋转段可读总吸收，热源需另作坐标映射。

## Rotated thermal windows / 旋转热窗

For nonzero angle_rad the local grid from hybrid_heat.grid or band is
marked rotated_section. Its origin_m is the bench position of the lower
local corner. Local axes are rotated by angle_rad about +z. Use assemble
to clip each xy footprint against bench cells and transfer by area fraction
times axial overlap. Only use the resulting bench grid with Physics.
Each rotated transverse cell requires a dense overlap matrix.

tests/hybrid_rotated_heat.py 核对 45° 正方形面积、裁半、双端入射与热功率，
轴向十点。六点默认积分的转热误差超过原判据，见
[#1990](https://github.com/JunLin615/os-photonics/issues/1990#issuecomment-8240421693)。
逐层局部网格的原点是旋转后局部下角的台架坐标，须经 assemble 映入台架。

## Guide thermal return / 波导热反馈

With assemble(..., keep_weights=True), each section records sparse
[target index, volume fraction of this core] pairs. Use return_band
as in examples/bend_heat.py to evaluate a new response from a full
x-fast temperature array. Each section uses volume-average core
temperature and constant dn_dK and dk_dK referenced to its own cold
properties. All contributing cells must be inside valid_K. The
exterior port basis, section dimensions and claddings stay fixed.

Run examples/guide_equilibrium.py with OS Physics. hybrid_heat.steady
iterates without relaxation. Inspect history, thermal balance, outside_W,
and numerical errors separately. Only in-window heat drives the thermal
model. report, mapping and thermal refer to the last input. returned is
the next optical evaluation. A fixed point of this section-averaged model
does not establish stability or resolve gradients within a section.

按芯区交叠体积取均温，每步从原始折射率和消光系数重算，不累加热漂移。
固定外端口、包层、热网格和几何。合成 25 µW 入射，四次迭代返回 300.8030365 K，
最大未松弛差 4.06×10⁻⁷ K。单步限额为 unresolved，缺频为 incomplete。
窗外吸收不参与热求解。保留最后输入与返回两套响应，不保证动态稳定性。

## Spectral material inputs / 波导材料谱

In hybrid_band.solve replace scalar n_core or n_clad by a sourced
[materials](materials.md) object. This optional path needs Node.
Omit the corresponding k_core or k_clad. Only internal sections may
have loss. The materials array records actual evaluations (guide_index
0 left, 1 right, then internal sections). A material failure or unsupported
lead loss marks the frequency unavailable with a reason. If the highest
frequency lacks a basis, no other sample can align to it.

For core temperature tables in return_band and steady use a law with
only reference_K matching the initial temperature. Covered section
temperatures determine the interpolated complex index at each frequency.
Cladding temperatures stay prescribed. See tests/hybrid_materials.py.

复用膜系材料求值，必须覆盖所需波长和温度。内部段温变表随芯区均温更新，
端口与包层温度不动。合成 194 THz、310 K 复折射率约 3.46322+0.01532i，
散射矩阵与直接给定折射率对照。193 THz 在表外，状态保持不可用。
真实材料色散与独立温度标定需外部提供。

## Thermal expansion / 热膨胀

In return_band and steady, expansion_per_K is an optional list of
[width,height,length] coefficients per K for each finite layer. Expand
about each section centre in its transverse axes, keeping the entrance
fixed along z. Each step uses the cold dimensions and current mapped
temperatures. The external guide profiles remain fixed. The output
reference plane moves. In steady the default response is moved_exit.
Only use follow_exit=True for prescribed complex drives that move with
the output face. No additional propagation is applied. The bench thermal
grid and its properties stay fixed. Provide clearance for expansion.

tests/hybrid_expansion.py 以均匀波导解析相位核对热态出口。联算示例
examples/guide_equilibrium.py 的合成轴向系数为 0.001/K，固定输入面。
不跟随时报告出口变位，跟随后若热网格不足则 incomplete。扩大热网格后
长度从 500 nm 变为 500.403446 nm。逐步更新空间交叠，未求约束应力或
材料迁移，跟随假定驱动相位在移动端面给定。

## Constrained section return / 约束位移与应变光学

With NumPy and one BLAS thread, run

```sh
python -I -m os_photonics --python-example hybrid_mechanics | python -I -m os_photonics.hybrid_mechanics
python -I tests/hybrid_mechanics.py
```

Pass a hybrid_band request as band with polarization "both". Supply sections
in layer order. face_m contains three pairs of mean signed displacements
along the positive local width, height and bench z axes at the minus and
plus faces, in metres. The first z face is fixed, shared z faces must agree.
Transverse midpoints shift in the rotated geometry axes. Leads remain fixed
in cross section and the outlet plane follows the last face. Use the returned
reference planes for port_receiver and hybrid_heat.assemble. The result is a
hybrid_band report with reference geometry and moved spans under mechanics.
Material samples retain the evaluated tensors. Keep the input for replay.

For each photoelastic record supply source, symmetric dimensionless bench
strain (3 by 3) and samples of [vacuum nm, 6 by 6 real matrix]. Linear
interpolation only. Multiply [xx,yy,zz,2yz,2xz,2xy] strain by the matrix
to obtain [xx,yy,zz,yz,xz,xy] changes of optical impermeability B.
Invert I/n² + ΔB after resolving the real core index. Add the unchanged
scalar loss correction (n+ik)²−n² to the permittivity diagonal. The transverse
block enters Maxwell matching and the zz term enters longitudinal field and
Joule integration. Nonzero Bxz or Byz uses directional matching below. No mechanical solve,
shape warping, changing loss law or cladding strain. Distinguish total face
extension from the supplied optically active strain (e.g. elastic only if a
thermal table includes free expansion). Avoid double counting thermal motion.

合成示例按段提供局部宽、高和台架 z 轴负面与正面的有符号位移（米），
入口固定，轴向共面连续。应变为台架坐标下的对称张量，按上述顺序将工程
剪应变映射到无倍数的逆介电张量变化。光弹表按真空波长线性插值，表外不补。
允许纵横剪切耦合，损耗修正保持原值。输出分列几何总伸长、光学应变、
介电张量和多频端口，接收与热源须用新参考面。受约束的物理场由调用方提供，
未解弹性方程或局部翘曲，温变材料与位移需避免重复计入自由膨胀。

### Saved tetrahedral mechanics / 四面体物理场

Run `python -I examples/guide_solid.py` with OS Physics 2ff79c8 and NumPy.
For saved linear solid inputs and results, hybrid_solid.project needs only
NumPy. Supply groups of zero-based tetrahedron indices covering each entire
core box in the undeformed bench frame. Use conforming, non-overlapping
meshes. Boundary triangles integrate the mean displacement on each face.
Check registration with tolerance_m, total volume and all six face areas.
An inlet or shared z mismatch within tolerance is snapped to the preceding
face. Inspect raw face_m before use. Stress order in Pa is xx yy zz xy yz zx.
Choose total strain or elastic strain (subtract isotropic alpha times nodal
mean temperature change before volume averaging). Optional zero_shear_below
sets a caller-selected absolute strain threshold on shear only for the
optical projection. Raw strains remain available. Keep the solid inputs,
results and residuals with the report. Use hybrid_solid.return_band for
the optical response. This one-way return does not solve thermal equilibrium.

合成横向约束、入口轴向固定、出口无牵引，均匀升温 20 K。六个线性四面体，
核对横向应力 −37.333 MPa、轴向伸长 1/3 nm 和双频热源。按段列出覆盖整个
矩形芯区的四面体编号，网格需共形且无重叠。按边界三角形求各面平均位移，
按体积求总应变或扣除自由热膨胀的弹性应变。示例显式忽略低于 1e−16 的剪应变
以消除约 1.7e−20 的求解噪声，保留原场。仅单向回读，未求热平衡。

### Portable heat / 独立转热

Save the full hybrid_mechanics or hybrid_band result as guide.json and
the port_receiver drive (without report) as drive.json. Copy just
os_photonics/port_receiver.py and run
`python -I -S port_receiver.py guide.json --heat-fraction 0.8 < drive.json`.
Use port_receiver.heat in Python. Supply shape on every layer. The example
fraction is synthetic. Per-line complex drives include both ends. The
reader sums distinct-frequency powers, retains radiation, flux mismatch
and out-of-window absorption and emits x-fast grids in metres and W/m³.
Rotate local axes by angle_rad about bench z at the given origin for
rotated_section. With missing lines use covered_sections only as a subtotal.
Touchstone alone lacks the volume matrices. Use trusted JSON.

完整 JSON 与单文件标准库读取器即可独立复算热源。每段需保存体积分矩阵，
Touchstone 仅含导模。按谱线相干、跨频非相干，窗外吸收单列。旋转网格
原点为台架坐标，局部轴绕 z 旋转，x 最快。缺谱时不返回完整 grids。

### Crossing labels / 交叉支标号

Pass positive assignment_gap to hybrid_band.solve with SciPy to allow
reordered modes and split or joined eigenspaces of equal total dimension
on each side. The highest-frequency real H traces anchor all samples.
Each label scores the squared norm projected into a local Hermite H
subspace after Euclidean normalization. Maximize their sum with each
subspace taking exactly its multiplicity. assignment_margin is the cost
of the best different assignment minus the optimum (null if unique by
construction). Permutations inside the same subspace do not count.
A margin below the requested gap returns ambiguous_assignment without S.
Check min_overlap separately. Rotate only within each repeated eigenvalue,
including radiation and cell absorption. native_order maps reference
labels to local slots before within-block rotation. No mode creation,
continuous branch identification or interpolation follows from this check.

指定正 assignment_gap 后按左右端分别匹配到最高频磁场基，允许简并拆合及
次序交换。比较最优与次优分配的总投影平方差，同一简并块内置换不计。
低于给定间隔时不导出该频点。不同本征值不混合，同时检查最小子空间重叠。
tests/hybrid_crossing.py 注入已知置换与拆分检验端口及热源，并非真实交叉实测。

### Thermally constrained guide / 自热约束联算

With both engines installed run `python -I examples/guide_clamp_loop.py`.
Pass mechanics to hybrid_heat.return_band or steady on an unstrained cold
band. Supply a linear solid without delta_K, stress_free_K, groups, laws,
strain_kind and tolerance_m as in the example. No expansion_per_K may be
added. At each iteration integrate on the moved optical geometry, solve
steady conduction on the fixed bench grid and sample temperatures at
reference vertices by cell-centre trilinear interpolation with constant
half-cell edge extensions. All vertices must lie inside the grid within
tolerance_m. The displacement solve always starts from the reference mesh.
Inspect returned.nodal_K, solid, mechanical and report.solid_projection.
For follow_exit=True check both section means and full grid change over
at least two iterations. Fixed receivers return moved_exit when needed.
Inspect mechanical residual separately. Small deformation only. No moving
thermal boundary, stress-dependent absorption law or stability guarantee.

合成双频约束波导以冷态为参考，热网格固定，按移动后的芯区重映射功率。
参考节点按热格中心三线性插值，外半格取最近中心值，不接受网格外节点。
应力自由温度另给，受约束位移与自由膨胀不能叠加。随动接收机至少比较两轮
全网格与段均温，固定接收机保留出口移动状态。检查机械残差与热平衡。
此例只给正应变光弹系数，未模拟剪切光弹、移动热边界和应力相关损耗。

### Coupled archive / 联算归档

With Physics, NumPy and SciPy installed and BLAS restricted to one thread,
use the installed example. Set physics_source to the actual revision and
save build details separately. This field is user supplied. Utilities with
missing dependencies return missing_dependency. Inspect the physical status
even when the ZIP entry was written successfully.

```sh
python -I -m os_photonics --python-example hybrid_loop | python -I -m os_photonics.hybrid_loop
python -I tests/guide_loop_archive.py
```

For reuse call archive.write with a new filename, a list containing
`dict(id="hot", request=dict(utility="hybrid_loop", arguments=case), paths=[["status"]])`
and a source note. Obtain case with utilities.guide("hybrid_loop")["example"].
A trusted archive can be read without either solver. For the example use
new output filenames and the original heat fraction.

```sh
python -I -S examples/read_guide_loop.py run.zip hot --field report > hot.json
python -I -S examples/read_guide_loop.py run.zip hot --field drive | python -I -S os_photonics/port_receiver.py hot.json --heat-fraction 0.5
```

Omit --field for the final thermal grid, temperatures, solid request and
response, residual and returned optical state. The last thermal solve used
the previous optical iterate. output_power is independently evaluated on
the returned state. Their difference need not vanish. A one-step unresolved
record remains replayable but cannot be exported as a steady result.

安装两仓后按上述命令归档和复算，版本来源为调用者自报。标准库脚本仅导出收敛
记录，默认包含热网格、温度、固体输入、应力位移、残差、端口与接收功率。
末次导热的输入与回读光学态相差一次迭代，不能假定完全相同。缺依赖和未收敛
均须看物理状态。只读取可信文件，摘要用于检查意外损坏。

### Embedded cores / 非贴体芯区

Pass clip=True in hybrid_solid.project, return_band or the loop mechanics
settings with SciPy installed. Supply candidate host tetrahedra for each
section. The same cell can cut more than one section. The convex intersection
uses the four barycentric and six local box half-spaces. Integrate affine
motion on each clipped face and piecewise constant stress, strain and cell
thermal correction by volume. Inspect cell_overlap_m3 pairs (index, m³).
Both face and volume checks still apply. A non-overlapping valid host mesh
is required. Near-degenerate intersections may be unresolved. This does
not make a heterogeneous host resolve the actual core stiffness.

可按段指定可能切入芯区的线性四面体，允许一个单元跨段。以局部矩形的六面
和四面体半空间求交，面上积分线性位移，按交叠体积平均应力、应变和整单元
温升修正。仍检查六面与总体积，不检测宿主网格自交。tests/guide_overlap.py
对照旋转双段的仿射场与 6、48 个宿主单元，缺覆盖拒绝。

### Local cladding feedback / 分段包层热反馈

Run `python -I tests/guide_local.py` with Physics 2ff79c8 and one BLAS thread.
Add a nested `clad` law to any section material in hybrid_loop settings
or hybrid_heat.steady. It has the same form as a core law (bounded slopes
or the reference of a temperature table). Supply transverse padding.
For a single return pass `keep_weights=True, clad_weights=True` to assemble.
Each axial layer gets separate volume means in the core and padded exterior.
All contributing thermal cells must lie within the corresponding table or
slope domain. Convergence includes every enabled mean. Leads stay fixed.

每个轴向分段可在芯区材料参数中增加同格式的 clad 包层温变律。须提供非零
padding，按台架热格交叠体积分别求均温并检查各格温域，保留分段温度和
独立归档。无限包层折射率以有限窗内均温近似，窗外损耗仍另列。分段加密和
扩窗需另核，未解段内横向梯度。膨胀仍用芯区温度，外端固定。

### Retained receiver across cutoffs / 截止两侧的接收功率

In hybrid_band.solve set `retain=[1,1]` to drive and collect the first
channel on each end of the highest frequency. Counts must preserve whole
degenerate blocks. Each retained block needs a unique same-side local block
of equal size with smallest trace principal cosine at least min_overlap.
Do not combine with assignment_gap. The overlap is evidence in the chosen
basis only. Unstable counts under projection refinement stay unresolved.
See `python -I tests/guide_retained.py` for two synthetic coherent drives.

其余入射置零，保留子空间的方阵可供 port_receiver 或 Touchstone 使用。
未选导模输出不在方阵中，需保留原报告，按频点从 other_guided_W 读取两端
额外功率。归档热矩阵与辐射矩阵沿用同一输入投影。只匹配与最高频参考
同维、过阈且唯一的整组，不跨简并拆分或外推。投影加密时通道数不稳仍未决。

### Longitudinal coupling / 纵横光弹耦合

For nonzero xz or yz permittivity use both sectors in each finite section.
Let v=(-εyz,εxz) and d=εzz including the isotropic loss correction. Eliminate
Ez/Z₀=(iDH−vᵀU)/d locally. Subtract [vvᵀ/d] from Q and form C=i[v/d]D
using brackets for the core projection. Diagonalize the first-order
operator [[C,Q],[P,−Cᵀ]] acting on (H,U). Select outgoing decay or real
power separately in each direction. Match both tangential fields, keeping
distinct forward and reverse propagation and admittance matrices.
Use the reconstructed longitudinal field for isotropic Joule loss.

有限芯区纵横耦合时，两个方向分别选取衰减波或按通量选传播波。
正反向导纳与传递矩阵分开，切向场连续，芯区纵场含横向电场贡献。
运行 `python -I tests/guide_shear.py` 核对剪切反号并交换两端、分段不变性、
互易性与体积分。限实对称光弹变化与标量损耗，未证明横向投影收敛。

### Axial warping / 沿轴翘曲

Use `hybrid_solid.slices(band=band,mechanics=projection,counts=[4])`
before return_band, or set `axial_slices=[4]` in hybrid_loop.solve.
Supply one positive count per original layer. Each slice retains its
original transverse mesh and axial cell count. Each candidate host group
must cover the original layer. Clip the undeformed host independently
per slice, then average local face displacements, strain and infinitesimal
rotation (∂x uy − ∂y ux)/2. Update the footprint, tensor and heat grid at
each station. Compare several slice counts and allow space for motion.

运行 `python -I tests/guide_warp.py`，需 Physics 和单线程 BLAS。
按原层给出轴向细分数，复用同一宿主四面体及材料律。分段后分别回读局部
温度、应变、平均面位移与轴向微转角。横向弯曲及扭转近似为分段矩形，
不解析截面内的非矩形畸变或端面倾斜。固体网格和热边界仍固定。

### Independent last-step audit / 独立核算末轮

For constrained loops set `settings.save_previous_grid=true` when writing
a hybrid_loop study. Run
`python -I -S examples/read_guide_loop.py loop.zip hot --audit`.
Recompute final section means with the archived weights, and the maximum
change including the previous mechanical temperature grid. A disagreement
with the recorded residual or a change above the declared tolerance fails.
The thermal check uses the grid that drove the update. Inspect cell,
transfer, quadrature and bath differences in W against your own criteria.
Use port_receiver separately for the returned optical state.

约束联算须另存上轮温度场，旧档仍可读，但缺少该项时不能独立核对机械
迭代残差。逐格体积热源、环境散热、网格转移和积分差按瓦分别报告。
窗外吸收功率乘热化比例才是排除的热量。核算使用可信档案的权重及温度，
不重新求解固体、温度场或证明稳定性。

### Patterned sections / 非矩形芯区

Use polarization="both" and supply a finite isotropic layer with shape
[nx,ny,nz]. Optional core_mask contains ny rows of nx booleans in
increasing local y then x. True selects core, false selects cladding.
At least one core cell is required. core_nm spans the unpadded mask.
Padding is additional cladding. Center and rotation refer to the original
box. Set column_index to a flat x-fast array of [n,k] per **padded**
column to override both material indices within the window at all z.
Region names still follow the mask. The infinite exterior uses n_clad
and k_clad. Explicit pairs are constant across the band. Start thermal
feedback with the original core and cladding materials, without overrides.

The Maxwell solve projects permittivity and its reciprocal separately.
Loss is integrated with the same local materials. Refine shape for the
boundary and vary terms and scale for field resolution. The synthetic
check in `python -I tests/guide_mask.py` compares a half mask with an
offset rectangle and a rotated L with its exact subdivision. Agreement
tests representation, not convergence of the electromagnetic solution.

有限各向同性段选择双扇区。core_mask 按局部 y 递增排列，行内 x 递增，
真值选择芯区，假值选择包层，至少有一个芯格。core_nm 为未加边框的外框，
中心和转角相对于外框。column_index 可给出含边框、x 最快的逐列 [n,k]，
覆盖窗内两种材料数值，区域名称不变，整段及各频点共用；窗外仍取无限包层。
热反馈从未覆盖的冷态材料出发。介电常数与其倒数分别投影，吸收以相同材料
积分。上例核对平移矩形和旋转 L 形精确分割，仍须分别检查边界及场基加密。

### Transverse thermal return / 逐列光热反馈

With both sectors and isotropic finite sections, add transverse=True
to hybrid_loop settings or hybrid_heat.steady. For one update, assemble
with keep_weights=True, column_weights=True and clad_weights=True,
then use hybrid_heat.return_band(...,transverse=True). The x-fast
column_K arrays include padding and holes. Each entry is the intersection
volume mean on the bench over that whole column, including rotation.
Use distinct axial layers for z gradients. A nested clad law changes
cladding columns locally and uses their joint mean for the infinite
exterior. Without it the cladding stays cold. hybrid_band also accepts
material specifications as individual column_index entries and records
their per-line evaluations. For mechanics see the joint return below. Free expansion still uses the core mean.

Convergence includes full grid and column changes after the first
step. Use save_previous_grid=True for independent --audit.
With Physics 2ff79c8 and one BLAS thread run
`python -I tests/guide_gradient.py`. The synthetic L mask at fixed
311 K core and cladding means changes an S component by 0.000785
under a transverse gradient. This check also covers local dispersion,
a rotated mapping and a separate steady thermal run. Unmapped exterior
loss remains excluded.

双扇区各向同性段可按上方选项启用逐列反馈，保留含边框及孔洞的逐列温度。
按局部 x 最快排列，按旋转后与台架热格的交叠体积沿整列平均，纵向变化
须另分段。clad 温变律控制各包层列，包层整体均温控制无限外部，不给该律
时包层保持冷态。可逐列解析温变光谱并留存逐频证据。机械联算见下，
自由膨胀仍取芯区均温。第二轮起同时检查全热格与逐列残差。上述合成检查
比较同均温梯度、旋转、局部色散及稳态归档，窗外吸收仍须单列。

### Masked solid projection / 非矩形芯区位移与应变

For a finite core_mask, use hybrid_solid.project,
return_band or hybrid_loop mechanics with clip=True. Supply all candidate
host tetrahedra. Volume and six areas are checked per occupied column.
Only occupied overlaps contribute stress, strain, axial face motion and
optional spin. The transverse frame fits the mean paired column faces
after subtracting the mean displacement gradient times the mask centroid
offset. Diagonal local gradients change the spans. Spin is optional,
geometric shear and within-section warping are omitted. The full strain
tensor can still drive the common photoelastic law over the mask. Section means are the default for temperature feedback. Successive masks must
agree on mean axial face displacement within tolerance_m.

Run `python -I tests/guide_pattern_motion.py` with Physics 2ff79c8.
A synthetic L section excludes a disturbed corner, recovers its frame
and shear and returns coherent dissipation. A separate clamped thermal
solve uses a coarser host mesh. Inspect column_volume_m3 in local x-fast
order, skipping holes. Material assignment in the host is caller input.

非矩形掩膜可配合 clip=True 逐个有效芯柱与宿主四面体求交，检查每柱体积和
六面面积，孔洞不计入芯区应变、应力和位移。按各柱相对面位移均值，扣除
掩膜质心偏置与平均位移梯度的贡献，拟合统一截面平移和伸缩，可加微转角。
几何未计剪切和段内翘曲，整芯光弹仍可使用全应变张量。相邻段轴向面平均
位移须相容。逐列温度见下。上方合成脚本
检查缺角扰动、相干吸收、缺失单元拒绝及约束自热，宿主材料仍需另给。

### Coupled column return / 逐列热应变联算

For hybrid_loop set settings.transverse=True and mechanics.clip=True,
with both polarization sectors. Each iteration recomputes the current
heat footprints, solves the bench temperature grid and the linear solid,
and clips reference tetrahedra to each occupied column. column_strain
is in bench axes, x-fast skipping holes and padding. Use total strain
or elastic strain with each tetrahedron's mean free thermal strain removed.
Without clipping an unmasked guide uses a common strain.

At every wavelength, apply each core column's photoelastic change in
impermeability to its own thermal index. The resolved column_epsilon
array uses real symmetric positive tensors and null for isotropic
cladding. The scalar loss correction is local. Eliminate longitudinal E
inside each column before projecting onto the common Hermite basis.
The same local shear enters the Joule integral. Translation, stretch
and optional spin still fit a single frame per axial slice. No local
boundary warping is inferred. Cladding photoelasticity is optional below.

With Physics 07801e7 and one BLAS thread run
`python -I tests/guide_column_motion.py`. Uniform shear on a synthetic
L core reproduces the common tensor S entries within 2e−14. Opposite
normal strains on two sides give different local tensors. A separate
clamped thermal solve checks the heat balance and full-grid residual.

启用双扇区、transverse=True 及 mechanics.clip=True。每轮按当前截面
映射热源并解热格与线性固体，再按参考几何裁剪每个芯柱。column_strain
采用台架坐标，x 最快，跳过孔洞与边框。弹性应变扣除各四面体平均自由热应变。
每列用自身温变折射率叠加光弹不可透率变化，先消去纵向电场再投影，
焦耳积分使用同一局部剪切。每个轴向分段仍共用平移、伸缩和可选转角，
未模拟局部边界翘曲，包层光弹选项见下。上方合成测试核对均匀剪切、相反正应变、
约束自热平衡和全格收敛。

### Cladding strain / 包层局部光弹

Set `settings.mechanics.laws[i]["clad"]` to a second source and samples
coefficient table in the same bench convention as the core. Use
transverse=True and clip=True. This option requires holes or padding and
host tetrahedra covering the complete window. For a saved solid result
use hybrid_solid.return_band with column_index. Each cladding column
uses its own volume mean strain and optical index. Its thermal law in
settings.materials is independent and optional. The fitted section frame
still uses only core columns. The infinite exterior remains isotropic.

Read clad_strain, clad_center_local_m and clad_volume_m3 under each
solid_projection field in x-fast order skipping the core. For per-line
evidence see clad_photoelastic entries under materials. Missing spectrum
coverage makes that line unavailable. Run `python -I tests/guide_clad_motion.py`
with Physics 07801e7 and one BLAS thread to compare a synthetic uniform
hydrostatic strain to an independently adjusted scalar cladding index,
reject an incomplete host and run a clamped thermal solve.

各段 mechanics.laws 可另给 clad 系数表，沿用芯区台架坐标与应变约定。
开启 transverse 与 clip，宿主四面体须覆盖孔洞及全部边框，逐柱独立求
包层应变及折射率。包层温变律仍单独选配。截面运动只按芯区拟合，窗口
以外保持各向同性。投影结果的 clad_strain、clad_center_local_m 和
clad_volume_m3 跳过芯区，按 x 最快排列。逐频证据见 clad_photoelastic。
上例合成均匀体应变与独立标量折射率对照，另验覆盖不足及约束自热。

### Projected receiver waves / 变维导模子空间接收

Call hybrid_band.solve with e.g.
`project_waves={"left":[[0.6,0.8]],"right":[[-0.8,0.6]]}` when each end
has two guided inputs at the highest frequency. Each row specifies one
unit power-wave combination in that end's **native anchor gauge**.
Rows on each side must be orthogonal. Use [] to omit one end. Omit
assignment_gap and retain. Supply complex drives in this projected
basis. Save the anchor ports and terms, scale and local_from_reference.
The projected waves are defined at the reference planes. They can mix
different propagation constants and have no single effective index.

For each side, fit anchor H traces by least squares in the full guided
span at each other frequency. Use the polar factor of the coefficient
matrix as a power isometry U. Require full projected rank and minimum
principal trace cosine at least min_overlap. This tests the span, not
the fidelity of each channel's field. Even a changing degenerate block
can supply a smaller receiver. Unstable port counts under grid refinement
remain unresolved. Unselected input is zero. Output is Uᴴ S U and
other_guided stores (I−U Uᴴ) S U in native coordinates. Sum squared
moduli **after** coherent drive. Keep the full record for heat and
other_guided_W when exporting the reduced matrix.

`python -I tests/guide_projection.py` checks synthetic changing
multiplicity algebra, a square guide with two input polarizations per end
and a separate four-to-two port cutoff against direct native drives.
The standalone port_receiver reads the heat and the guided remainder.

在最高频两端的原生功率基内分别指定正交单位行，可留一端为空。
接收组合按参考面定义，跨传播常数时没有单一有效折射率。逐端将参考
磁场迹向局部全部导模最小二乘投影，以系数矩阵极分解得到功率等距映射。
检查秩和子空间最小主夹角余弦，不能由此保证逐通道场形。允许简并块变维，
加密时端口数不稳仍未决。未选入射置零，补空间复振幅按原生基保存，
相干叠加后再计功率。导出降维方阵时另存原报告以复核余量和热源。
上述脚本区分合成变维代数、方芯偏振对及实际求解的四端口到两端口截止。


For elliptic combinations use e.g.
`project_waves={"left":[[[0.96,0],[0,0.28]]],"right":[[[0,0.96],[0.28,0]]]}`.
Within an end supply all coefficients as [real,imag] pairs or all as
real numbers. Each launch row is transposed directly into a column of
U at the anchor. Both propagation directions use the same local
coefficients. Receive with the Hermitian adjoint Uᴴ, including for
radiation, volume loss and total absorption forms Uᴴ G U. A symmetric
native S need not appear symmetric in this convention. If either end
uses pairs, the entire local_from_reference matrix uses pairs with
local_from_reference_format = real_imag_pairs. Real inputs keep the
original real matrix format.

同一端统一使用实数或 [实部,虚部]，两端可不同。锚点行直接转置成列，
入射与出射用相同基，接收时取共轭转置，复基下散射矩阵未必对称。
只要一端用了复数对，输出映射矩阵全部使用复数对，保留格式标志。
上述脚本在合成 280、250 THz 截止算例上用独立标准库接收端核对
复出射、补空间功率、辐射、吸收及逐体素热量，数值对照为原生端口直接驱动。

### Moving the guide reference planes / 移动导波参考面

```python
from os_photonics import hybrid_band
from os_photonics.utilities import guide
args = guide("hybrid_band")["example"]
length = sum(t["length_nm"] for t in args["parameters"].get("layers", []))
report = hybrid_band.solve(**args, exterior_planes_nm=[-370, length+690])
print(report["tables"][0]["reference_planes_nm"])
```

Optional exterior_planes_nm gives absolute left and right z coordinates
in nm in the bench frame. The left facet is at zero. Place both planes
on or outside the respective facets in the uniform lossless guides.
Omit to follow the facets. Use the returned per-channel planes in
port_receiver. In a thermal return the supplied planes remain fixed and
the lead lengths change with the section lengths. Reject a plane that
would move inside a finite section. The input facet remains anchored.

For exp(−iωt) each native mode gains Dⱼ = exp(i 2π n_eff,j dⱼ / λ)
over the positive distance from reference plane to facet or vice versa.
Read native_lead_phase in original native order and facet_planes_nm
per solved frequency. U = local_from_reference maps waves at the new
planes. The guided output matrix is Uᴴ D S D U. Project the remainder
at those planes too. A mixed wave has no scalar propagation phase.
Radiation, absorption and cell heat forms transform as (D U)ᴴ G (D U).
Their spatial grid stays with the device. There is no external scatterer,
radiation collection, lead loss or evanescent input at the new planes.

可选 exterior_planes_nm 指定台架坐标中左右参考面的绝对 z 纳米值，须在
各自均匀无损引线内或端面上。入口固定于零，省略此项时参考面跟随端面。
热回算中显式指定的参考面固定，按段长更新引线距离，拒绝落入有限段内的
参考面。接收端按返回的逐通道坐标驱动。每个原生导模按自身有效折射率
及正传播距离积累相位，先传播再投影，补空间也在新平面计算。辐射与吸收
二次型只计入射传播，热网格仍在器件上。未模拟外部散射体、辐射收集、
有损引线或倏逝入射。

Run `OPENBLAS_NUM_THREADS=1 python -I tests/guide_planes.py`.
The synthetic four-to-two cutoff checks complex drives, residual outputs
and voxel heat against native facet drives. In a uniform guide the phase
over 1460 nm stays fixed when the internal section grows from 400 to
420 nm. 合成变维算例核对原生驱动与接收功率、复振幅及体素热量。
均匀波导内部分段伸长 20 nm，固定读出面之间的透射相位符合解析传播。

### Local transverse warping / 横截面局部翘曲

With NumPy, SciPy and OS Physics (tested at d63265d), run
`OPENBLAS_NUM_THREADS=1 python -I tests/guide_vertices.py`. In a hybrid_loop
case set settings.transverse, settings.mechanics.clip and
settings.mechanics.warp to true. Use both sectors. Cover every padded
lattice vertex at each reference section midpoint with the group's linear
tetrahedra. Shared vertices sample the same interpolated displacement.
The section still has one axial length. Use axial_slices to sample more
planes along z. The thermal bench and external lossless leads stay fixed.
The test sets exterior_planes_nm to [−140,750], drives both ends coherently
and lets the internal exit move while keeping those phase references.

For saved solids use hybrid_solid.return_band with clip=True, warp=True
and column_index. For independent optical solves give a sampled layer
vertices_nm[y][x] = [bench x, bench y] including padding, one more vertex
than cells along each axis, with column_index. These absolute coordinates
replace fitted transverse bounds. The mesh must be strictly monotone
in the fitted guide frame under the positive symmetric Jacobian check.
Hermite matrix elements and Joule loss use 80 × 80 Gauss integration
with the bilinear Jacobian on each quadrilateral. A warped_section grid
uses vertices_m and x-fast cell_volume_m3. Only z in origin_m and
spacing_m defines physical bounds. Use hybrid_heat.assemble for conservative
clipping to Physics cells. Do not treat the warped grid as a Cartesian grid.

开启 settings.transverse、settings.mechanics.clip 和 settings.mechanics.warp，
使用双偏振。在每段参考中面用线性四面体插值所有含外圈的网格顶点。
保存的固体结果可配 column_index 调 hybrid_solid.return_band。
独立求解也可给出含外圈、每向比单元多一点的绝对台架坐标
vertices_nm[y][x]，按拟合坐标系检查雅可比对称部分正定。
电磁投影和吸收共用四边形双线性映射与 80 × 80 高斯积分。
warped_section 用 vertices_m 与 x 快序 cell_volume_m3，原点与步长仅
z 向有效。交给 Physics 前用 hybrid_heat.assemble 保守裁切。
固定台架热边界与外引线，每段共用一个轴长，可用 axial_slices 加密。
合成双端相干例固定 −140 和 750 nm 外参考面，内部出口可动。
中面采样仍忽略段内连续弯曲及端面局部轴向起伏，未作实测验证。
Midplane sampling neglects continuous intra-section bending and local
axial end-face relief. All checks are synthetic.

### Moving thermal box / 随动热边界

In hybrid_loop settings or hybrid_heat.steady, supply follow_solid_m
as a positive tolerance in metres with mechanics. The default remains
a stationary thermal grid. Each of the six faces follows its solid node
extremum, preserving the initial margin in metres. Cell counts and face
conditions stay attached to grid indices. Each iteration assembles optical
heat on the current box and samples temperatures at the current moved
nodes. The linear solid always solves from the original reference.
Convergence also requires the largest absolute node coordinate change
(node_delta_m) within follow_solid_m, separately from tolerance_K on
like-index temperatures. next_target is the proposed box for the returned
optical state. mapping.grid is the box actually solved. Use save_previous_grid
for the independent archive audit. follow_exit still controls the optical
reference. This model fits rectangular hosts with moving baths. It cannot
follow local thermal surface relief or a stationary laboratory heat sink.

在 hybrid_loop 的 settings 或 hybrid_heat.steady 配合 mechanics 提供正的
follow_solid_m（米），六面随各向固体节点极值移动，保留初始绝对余量。
默认仍固定热网格。保持单元数，边界条件随网格索引，在当前网格重映射热源，
用当前变形节点采温，线性固体每轮均从原始构形解算。除同索引温变
tolerance_K 外，节点坐标最大分量变化 node_delta_m 也须达标。
mapping.grid 为本轮实解，next_target 对应返回光学态。归档复核需
save_previous_grid。光学参考仍由 follow_exit 控制。适于随动热浴矩形体，
不含局部热面起伏，固定台架热沉请用默认模式。

Run / 运行 `OPENBLAS_NUM_THREADS=1 python -I tests/guide_thermal_box.py`
with Physics d63265d. The synthetic 500 nm guide grows to 500.103 nm.
A tight fixed box reports incomplete / 合成波导伸长后紧贴的固定盒覆盖不足。

### Swept guide cells / 连续轴向扫掠

Use `settings.mechanics.warp="axial"` with clip and transverse feedback
in hybrid_loop. For hybrid_solid.return_band set warp="axial", clip=True
and provide column_index. For a prescribed profile in hybrid_facet or
hybrid_band, replace vertices_nm by faces_nm[z][y][x] containing
absolute bench [x,y] in nm at nz+1 equally spaced planes including both
ends. Keep the padded transverse counts, both sectors and column_index.
Linear tetrahedral displacements are sampled at those reference planes.
Each pair of transverse meshes is joined by straight lines. Positive
symmetric Jacobians at both ends also hold between them by convexity.

Each axial cell uses the first Magnus term for the projected Maxwell
system. Two Gauss points average the moving overlap matrices shared by
propagation and Joule integration. Increase nz and resample the faces to
test axial resolution separately from the field integration order nodes.
One cascade step and dense field recovery are needed per axial cell.
Material and strain remain column averages over the original section.
Use axial_slices to vary them. End faces stay planar and external leads
stay fixed. The returned swept_section grid uses faces_m, axial origin
and pitch and x-fast cell_volume_m3. Volume is exact for linear sweeps.
hybrid_heat.assemble distributes each cell's watts at uniform density,
clipping transverse polygons at six Gauss nodes per overlapping z interval.
Total power is conserved on a covering grid. Refine nz to check local
partition near moving edges.

在 hybrid_loop 中开启 clip 和 transverse，设 settings.mechanics.warp
为字符串 axial。保存的固体配合 column_index、clip=True 和 warp="axial"。
独立光学输入用 faces_nm[z][y][x] 代替 vertices_nm，含外圈和两端，
按等距 nz+1 面给出台架横坐标 [x,y]（nm），用双偏振与 column_index。
从参考面四面体插值位移，轴向以直线连接相邻网格，横向雅可比对称部分
的正定性由端面凸组合保证。每轴格用双点高斯平均重叠矩阵，传播取
Magnus 首项，焦耳积分共用该矩阵。每格均需稠密级联和场回算。
加密 nz 时重新采样各面，另用 nodes 检查场积分。段内各柱材料、应变
仍取均值，可用 axial_slices 细分。端面保持平面，外引线固定。
swept_section 以 faces_m、轴向原点和步距、x 快序 cell_volume_m3
确定位置和体积。线性扫掠体积精确，按格内均匀热密度在每个重叠轴向
区间取六点高斯横向裁切，全覆盖守恒，移动边缘局部份额需加密核对。

Run / 运行 `OPENBLAS_NUM_THREADS=1 python -BI tests/guide_sweep.py`
with OS Physics 56cec0a. Synthetic frustum and thermal loop only /
仅合成棱台和随动热盒闭环，未作实测验证。

### Local moving cooling patches / 局部随动冷却面

With follow_solid_m, supply settings.surface_patches in hybrid_loop or
surface_patches in hybrid_heat.steady. Each entry specifies triangles
(unique external triples of solid node indices), positive h_W_m2K and
ambient_K. hybrid_solid.surface_baths intersects each moving triangle
with bench cells and returns Physics convection triples [index,hA,K].
The iteration saves them and actual areas under history[].surface_baths.
These are additional cell-centred heat sinks. Omit any overlapping face
cooling. There is no face-to-centre resistance correction or reconstruction
of the bulk conductivity domain. A patch exactly on an interior grid
plane goes to the higher index. Check grid sensitivity near such crossings.

配合 follow_solid_m，在 hybrid_loop 的 settings 或 hybrid_heat.steady
提供 surface_patches。每项含外表面三角片 triangles（固体节点序号三元组，
不得重复）、正换热系数 h_W_m2K 和环境 ambient_K。hybrid_solid.surface_baths
按当前面片裁入台架单元的实际面积返回 Physics 对流项 [序号,hA,K]。
history[].surface_baths 保存各轮面积和对流项。直接作用于单元中心，
须另行去掉重合的盒面冷却。未修正到中心的热阻，未重构体导热域。
恰落在内部格面时归入高序号侧，跨面时请检查网格敏感性。

Synthetic tilt and native heat balance / 合成斜面及原生热平衡
`OPENBLAS_NUM_THREADS=1 python -BI tests/guide_baths.py` (Physics 56cec0a).

### Absorbing finite leads / 有损有限引线

In hybrid_band.solve combine exterior_planes_nm with, for example,
`exterior_leads={"left":{"k_core":0.01},"right":{"k_core":0.02,"k_clad":0.001}}`.
Each supplied side fills the positive distance from its facet to its
fixed plane, using that side's guide by default. Override guide to
change its section or use material spectra. For spectra omit the
corresponding extinction key. See lead_material_indices for the
guide_index of each lead in the material evidence.

A supplied side uses full cascade matching, including both interfaces,
standing waves and projected radiation. Its native_lead_phase is unity
because the cascade already reaches the plane. An omitted side uses
the uniform phase translation above. Semi-infinite ports beyond the
planes remain lossless orthogonal power waves. The lead_absorption
matrices yield lead_absorbed_W per side in port_receiver.solve and
heat. These watts stay outside the device thermal grid. The right
lead shortens with device growth. Lead indices stay fixed with
temperature. No heat transport to or from the leads is modelled.

在 hybrid_band.solve 同时指定 exterior_planes_nm 和上例 exterior_leads。
给出的每侧须有正间距，默认沿用该侧截面，可另给 guide 和材料光谱，
光谱已含消光时略去相应 k。lead_material_indices 对应材料证据序号。
级联计入两个界面的反射、驻波和投影辐射，该侧无需再移相，未给侧沿用
无损移相。读出面以外仍为无损正交功率波。接收端 lead_absorbed_W
逐侧列出光吸收，独立于器件热格。器件伸长会缩短右引线。引线材料
不随温度更新，未计算引线传热。

Run / 运行 `OPENBLAS_NUM_THREADS=1 python -BI tests/guide_leads.py`.
Synthetic 125 µW coherent drive, fixed 1270 nm span / 合成双向相干驱动，
固定总长，器件 400→420 nm，右引线吸收 7.445→7.039 µW，
总吸收与单段一致。Six-node Joule quadrature misses 1e−15 W, twelve
passes / 六点积分原阈值未达，十二点通过，见 #1990。

### Nonparallel core ends / 非平行芯区端面

```python
from os_photonics import hybrid_sweep, hybrid_band
from os_photonics.utilities import guide

band = guide("hybrid_loop")["example"]["band"]
p = band["parameters"]
layer = dict(p["layers"][0], shape=[2,2,2])
profile = hybrid_sweep.relief(layer=layer, entrance_nm=[[0,10]]*2,
                              exit_nm=[[500,500],[520,520]])
p["layers"] = profile["layers"]
report = hybrid_band.solve(**band)
```

Use both polarizations. Enter absolute z in nm at each unpadded
column centre [y][x] in guide-local transverse order. An optional
core_mask removes columns. Non-core cells contain cladding.
Optional snap_nm rounds both heights to multiples of that spacing
before partition. Use positive column lengths and no empty axial
interval. Each distinct interval in planes_nm produces a separate
masked section with the requested nz heat cells. Use one material law
per generated section for hybrid_heat.return_band. The optical solver
starts at zero. For a standalone profile subtract planes_nm[0] from
bench z coordinates, including receiver planes and thermal grid origin.

Alternatively call hybrid_solid.relief(layer=layer, solid=solid,
result=result, tolerance_m=1e-18, origin_nm=0, snap_nm=.001) for a
saved linear tetrahedral bench solution covering both original faces.
origin_nm locates the undeformed entrance. The maximum discarded
transverse displacement at the samples is ignored_transverse_nm.
This single geometry update holds transverse positions fixed. It does
not update the two height maps during thermal iteration or apply strain
optics. Refine column counts to check a smooth tilt. Reference ports
remain normal to z. The solver keeps one cascade block per interval.

使用双偏振，入口和出口以芯区局部横向顺序 [y][x] 给出各柱中心的
台架绝对 z（nm，略去外圈）。可用 core_mask 去掉部分柱，空位为包层。
可选 snap_nm 先将两面高度取整到指定间距的倍数。各柱厚度须为正，
轴向不能有全空区间。planes_nm 每个区间生成一个带掩膜的分段，单独
使用 nz 个热格、一个级联块和一套温变材料律。独立求解以首面为零，
须把读出面、热格原点等台架 z 坐标减去 planes_nm[0]。

也可按上式用已存线性四面体解，origin_nm 指形变前入口位置。
插值两个端面的轴向位移，忽略横向位移并报告最大值 ignored_transverse_nm。
仅单次几何更新，温变回算中不再刷新高度场，未叠加光弹效应。光滑斜面
需增加柱数验证。端口参考面仍垂直于 z 轴。

Run / 运行 `OPENBLAS_NUM_THREADS=1 python -BI tests/guide_relief.py`.
Synthetic P1 motion, thermal return and translated rectangle comparison /
合成位移、温变回算与等价平移矩形分解，S 分量最大差 4.67e−14。

### Lead heat grids / 引线热格

Supply shape, optional padding and nodes on either finite exterior_leads
entry, using the same conventions as sampled device sections. For
example, set right to `dict(k_core=.01,k_clad=.002,shape=[2,1,3],
padding=[1,1],nodes=16)`. Sample all device layers too, if any.
port_receiver.heat applies the given heat_fraction to sampled cells and
returns covered_leads keyed by sampled side. outside_W is optical
absorption beyond the transverse window. Check quadrature_delta_W
against flux loss. lead_grids is available only for fully covered
drives. Left starts at the left reference plane and right at the device
exit, both in increasing z. By default, device grids and the thermal feedback domain
still exclude lead heating.

在任一有限引线条目添加 shape，可选 padding 和 nodes，同器件段格式。
若有器件段也须全部采样。port_receiver.heat 按相同 heat_fraction 转热，
covered_leads 按采样侧列出，outside_W 是横向窗外吸收光功率。
用 quadrature_delta_W 核对通量差。仅全覆盖驱动给出 lead_grids。
左侧从左参考面起，右侧从器件出口起，均沿正 z 排列。默认引线热量独立于
器件热格和热反馈。tests/guide_leads.py 含仅引线、器件加引线和缺频例。

### Coupled leads / 引线热反馈

In hybrid_loop settings or hybrid_heat.steady, pass lead_materials
keyed by every finite side (left and/or right), using the same bounded
core and optional clad laws as a device layer. Sample every lead and
at least one device layer. Cover all windows with one bench target.
For a single update, use hybrid_heat.assemble(include_leads=True,
keep_weights=True, clad_weights=True, ...) then hybrid_heat.return_band
with lead_materials. The combined grid includes sampled heat only.
mapping.leads keeps side totals separate. Missing sides appear by
name in uncovered_sections. Each iteration recomputes the fields and
overlap weights and checks returned.lead_K in the common residual.
By default lead indices use regional means even with transverse device feedback.
Lead lengths follow facet positions, with no separate lead strain law.

在 hybrid_loop 的 settings 或 hybrid_heat.steady 传入 lead_materials，
按每个有限引线侧名填写与器件段相同的芯区及可选包层温变律。所有引线
及至少一段器件均须采样，共用覆盖所有窗口的台架热格。单次回算按上式
组装后传入同一组引线材料律。仅窗内热并入热格，mapping.leads 分侧记账，
未覆盖侧名见 uncovered_sections。每轮重算光场和交叠权重，returned.lead_K
纳入收敛判据。引线默认使用分区平均温度，长度随端面变化，未单算引线应变。

Synthetic check / 合成对照 `OPENBLAS_NUM_THREADS=1 python -BI tests/guide_lead_return.py`
with OS Physics 3b4f004. Independent series thermal resistance check /
一维独立热阻核对，左右芯区 300.29490、301.15321 K，窗内总热 164.103 nW。

### Iterated end relief / 迭代端面

For hybrid_loop with one sampled both-sector layer, use
`settings["mechanics"] = dict(solid=solid, stress_free_K=300,
tolerance_m=1e-18, relief_snap_nm=.001)`. Use one core thermal law,
a thermal grid covering the deformed section and a linear solid
covering both original faces. Keep the earliest occupied entrance at
z=0 after snapping. Each iteration resamples axial displacement from
the original solid and rebuilds the masked cascade, including the
right lead length when configured. The device core temperature uses
occupied volume over all current slabs (mapping.slabs). Convergence
requires both snapped maps to repeat in addition to thermal tests.
Inspect history[].relief and repeat with finer snapping and more
columns. This mode omits transverse motion, strain optics and
transverse or cladding temperature feedback in the device.

hybrid_loop 单段双偏振可用上式设置线性实体和端面取整间距。输入一条
芯区温变律，热格覆盖变形后的器件，实体覆盖原始两端。取整后最早的
占用入口须在 z=0。每轮从原实体重采样轴向位移，重建掩膜级联，按需
更新右引线长度。按 mapping.slabs 各段芯区实际体积合并温度。除热判据
外，两面取整高度图也须稳定。查看 history[].relief 并细化间距和柱数。
该模式略去横向位移、光弹、器件内横向和包层温变回算。

`OPENBLAS_NUM_THREADS=1 python -BI tests/guide_moving_faces.py` with
OS Physics 3b4f004. Synthetic lateral gradient, independent triangle
and occupied-volume checks / 合成横温差，三角面插值及分柱体积独立核对。

### Feed temperature gradients / 引线横向温差

Set lead_transverse=True with lead_materials for both polarization
sectors, independently of the device transverse setting. Use cold
isotropic indices. Single-update assembly also needs column_weights=True.
Each feed column uses its own axial mean over the current length.
returned.lead_column_K and the thermal grid enter the stopping test.
For a static hybrid_band solve, exterior_leads entries can instead
supply column_index directly in padded x-fast order. Outside the
window the bulk cladding model still applies.

双偏振下与 lead_materials 合用 lead_transverse=True，独立于器件横向设置。
冷态输入各向同性折射率，单次组装另设 column_weights=True。按更新后的
引线长度逐柱取轴向平均，returned.lead_column_K 和全热格参与收敛判断。
静态 hybrid_band 可直接按含外圈的 x 快序传入引线 column_index。
窗外继续采用体包层模型。

`OPENBLAS_NUM_THREADS=1 python -BI tests/guide_feed_gradient.py`
with OS Physics 3b4f004. Synthetic moving relief and right feed /
合成倾斜端面联算，右引线两柱 303.77325、311.27369 K，
与分区均温解相比 S 实虚分量最大变化 2.64e−6。

### Moving joints / 多段共面

Use the same relief_snap_nm setting with several consecutive both-sector
layers, one core thermal law per original layer. Use identical sampled
shape, padding, quadrature, lattice footprint, orientation and background
cladding throughout. Each layer may have its own nonempty core_mask,
core index, extinction and length.
For saved bench motion call hybrid_solid.relief_stack with layers, solid,
result, tolerance_m and snap_nm. Each layer must remain a connected axial
span in the sampled representation.

Both sides of each internal joint must give identical snapped heights at
every column. Partition all interfaces together. A slab crossing a joint
can now contain several materials side by side via column_index.
relief.joints_nm records the internal maps in axial order. Each row of
column_sections names the original zero-based layer for every padded
column (x fastest, −1 for cladding). For this mode mapping.sections
gives the original material temperature weights. Read power diagnostics
from mapping.slabs because flux loss across a mixed slab belongs to the
whole slab. Convergence checks all internal joints and both outer faces.
Transverse motion and photoelasticity remain excluded in this mode.

多段沿用单段配置，每段提供一条芯区温变律。双偏振，形状采样、补边、
积分阶数、网格几何、方向和背景包层需一致，非空掩膜、芯区复折射率与段长可不同。
各段取整后轴向须连通。共面两侧逐柱高度必须吻合，联合划分所有端面，
跨接面的薄片用 column_index 表示多种材料。joints_nm 顺序记录内部高度，
column_sections 每行按 x 最快给出含补边的原段编号，−1 表示包层。按
mapping.sections 读取原材料体积温度权重，功率账按 mapping.slabs 核对。
内部共面也须稳定。仍略去横移和光弹。

Run OPENBLAS_NUM_THREADS=1 python -BI tests/guide_joints.py with OS
Physics ad36bc7. Synthetic 200/300 nm sections, mixed slab from 202.529
to 202.606 nm. Independent overlap integrals give 307.51552 and
307.51868 K. 合成双段独立分柱体积核温，混合柱逐一核对复折射率，
热源与环境收支差 1.23e−19 W。

### Moving joints with transverse motion / 共面横向扫掠

Add `sweep=True` to hybrid_solid.relief_stack, or set
`settings["mechanics"]["relief_sweep"]=True` together with relief_snap_nm
in hybrid_loop. Cover all padded vertices with the registered solid.
Sample P1 motion at each reference section's nz+1 transverse faces.
Follow each vertex in increasing deformed z, linearly interpolating
bench x and y to each new slab's nz+1 faces. Hold the nearest endpoint
where a column-centre height extends beyond a vertex track. Snap
transverse offsets at the axial snap spacing. Outer ports stay fixed.

The optical cascade and thermal transfer share faces_nm. The inverse
thermal map weights each original material by actual swept column
volumes (column_volume_m3). Convergence also requires unchanged
swept_faces_nm. Check axial subdivision, snap spacing and transverse
coverage. Piecewise-linear tracks approximate the solid between
samples. This geometry option does not apply strain optics.

多段共面反馈可在 relief_snap_nm 之外启用 relief_sweep，独立几何入口用
sweep=True。四面体域须覆盖含外圈的所有顶点。逐原段采 nz+1 个面，在每条
形变后 z 严格递增的顶点轨迹上线性插值至新薄片端面与内分面。柱心高度
超出顶点轨迹时保持最近端点横坐标。横移按同一间距取整，外部端口固定。
光学、转热共用扫掠网格，按各柱实际体积回算材料均温。收敛另查横向网格
不再变化。需独立加密轨迹、横向网格与取整间距。本选项不含光弹。

Run `OPENBLAS_NUM_THREADS=1 python -BI tests/guide_joint_sweep.py`
with OS Physics 51155b9. Synthetic affine shear and independent
shoelace/Simpson volume checks / 合成仿射剪切及独立鞋带公式、辛普森体积检验。

### Strain across shared joints / 共面两侧光弹

With relief_sweep add groups, laws and strain_kind under mechanics.
Supply one tetrahedron list and one core photoelastic spectrum per
original layer, in the same bench convention as hybrid_solid.project.
Clipping is automatic. A host tetrahedron can straddle a joint.
Choose total or elastic strain and optionally zero_shear_below.
solid_projection retains the reference-column volume averages.
Each occupied column in each slab receives its owner's law and
strain in photoelastic.core_laws (x fastest, skip cladding). Material
evidence in each spectral sample includes the evaluated tensor after
temperature and dispersion. An unavailable law leaves the line uncovered.
Strain is uniform along each original column. The cladding remains
unstrained and the thermo-optic temperature is one mean per layer.

启用 relief_sweep 后，在 mechanics 提供 groups、laws 和 strain_kind。
按原始段给四面体索引、芯材光弹谱，自动裁剪跨段单元，可选总应变或弹性
应变。solid_projection 保存原始柱体积平均应变，各薄片内按材料归属携带
应变与各自系数，x 最快，跳过包层。逐谱线先算温度和色散，再计算介电张量，
系数越界保留未覆盖。原柱轴向应变均匀，每段一个热光均温，包层不计光弹。
Run / 运行 `OPENBLAS_NUM_THREADS=1 python -BI tests/guide_joint_strain.py`
with OS Physics 51155b9 for synthetic mixed laws and diagonal inverse
permittivity comparisons / 合成异材混合柱、独立对角逆介电率对照。

### Nonuniform axial stations / 非等距轴向分段

For hybrid_loop pass `axial_slices=[{"cuts_nm":[130,390]},2]` for
a first layer longer than 390 nm and a second layer split in half.
Each list of cuts increases strictly inside its own undeformed layer
from the local entrance. This also works with moving joints, with
or without core strain. Keep the original material laws and host
groups in the input. The solver repeats them for each new interval
and evaluates temperature and optional clipped strain independently.
Read section means and column_sections in the resulting expanded
order. Choose a snap spacing small enough to preserve all intervals.

hybrid_loop 的 axial_slices 可逐原段混合使用等分数和相对原入口的
cuts_nm（nm），切点需严格递增且在段内。兼容共面横移及可选光弹。
仍按原段给定材料与宿主组，内部复制后独立求均温与裁剪应变。输出
段号按细分后顺序，注意避免取整合并短段。合成例在 130、390 nm
细分，独立核对原体积及端面伸长与分段体平均轴向应变。
Run `OPENBLAS_NUM_THREADS=1 python -BI tests/guide_joint_slices.py`
with OS Physics 51155b9 for the volume and net extension checks.

### Strained cladding across joints / 跨接缝包层光弹

With relief_sweep, add a clad table (source and samples in the same
format as the core) to any entry in mechanics.laws. Cover every
hole and padded column of that section with the assigned solid group.
The solver clips strain over each reference column, samples joint
heights at cladding column centres and adds their snapped cuts inside
the occupied axial span. relief.clad_sections lists original section
indices in padded x-fast order. A −1 marks no tracked host, including
a vacated core column. A section without a clad law retains its scalar
cladding. The background index is shared. For temperature feedback see below. Check convergence
of the centre and axial approximations separately.

在 relief_sweep 的 mechanics.laws 各段中可独立添加 clad 表，来源和采样
格式同芯层。实体组需覆盖该段孔洞和填充柱。按参考柱裁剪应变，按包层
柱心的取整端高在芯层总轴向范围内分段。relief.clad_sections 按含填充
的 x 快序列原段号，−1 代表没有跟踪的宿主，含芯层让出的空位。未给表
的段保留标量包层。各段背景折射率相同，横温反馈见下节。柱心近似和轴向离散仍需单独检查。
Run `OPENBLAS_NUM_THREADS=1 python -BI tests/guide_joint_clad.py`
with OS Physics 51155b9 for synthetic volume, tensor and heat checks.

### Register two solved bases / 两份波导解之间换基

Set save_traces=True in hybrid_band.solve for both runs. Each solved
row stores aligned_H, one signed transverse H Hermite coefficient
vector per power channel as [real,imaginary] pairs. These vectors
describe the basis at the port plane. Propagation phase remains in S.
Use hybrid_band.register(report=device, reference=instrument,
tolerance=limit). The two reports need identical exterior guide
descriptions, Hermite scales, terms and polarization. For each solved
device frequency and end, fit the unitary U minimizing ‖H_device U −
H_instrument‖F. Both wave directions in this solver use the same U.
The tolerance bounds that residual divided by ‖H_instrument‖F at each
end. It does not bound the scattering or receiver error. Missing
references, changed planes or channel counts, deficient overlap rank
and excessive residuals withhold gauges. On success pass gauges to
[port_receiver](touchstone.md) together with the device report and
instrument channel order. Retain both input reports and fit checks.

两次 hybrid_band.solve 均开 save_traces。aligned_H 按每功率通道记录
参考面有符号横向磁场的 Hermite 系数，传播相位留在 S。外导波结构、
基尺度、项数和偏振须相同。hybrid_band.register 在各频率、各端独立
拟合器件基到仪器基的酉变换，返回矩阵将仪器波幅转为器件坐标。
以目标矩阵 Frobenius 范数归一的残差只衡量换基，不能当成散射误差。
缺频、面或端口数不符、重叠秩不足、超限均不给整套 gauges。保留两份
输入和检查记录，成功后配器件报告和仪器通道顺序调用接收器。
Run `python -BI tests/guide_register.py` for a displaced synthetic
absorbing section with complex left analyzers and swapped right modes.

### Transverse heat across joints / 跨接缝横向热光反馈

Set settings.transverse=true with mechanics.relief_sweep=true.
Add a clad thermal law inside each materials entry needing host
feedback, independently of strain laws. Finite columns use volume
means from the portions of swept slabs belonging to their original
section. Check returned.column_K in padded x-fast order. Every
column must retain positive mapped volume. The infinite background
and exposed spaces beyond moved ends keep the cold cladding index.
Temperatures are averaged axially per original section. Use
axial_slices to refine this approximation. band.save_traces=true
keeps aligned_H on hot returns for subsequent port registration.

在 relief_sweep 下启用 transverse，可给各段 materials 独立添加 clad
热光律。按原段归属把各跨接缝薄层体积加权回每个芯层与包层柱。
returned.column_K 含填充且 x 快变，每柱需有正映射体积。外部背景与
端面移走后的空位沿用冷态包层。原段轴向取均温，可用 axial_slices
细分。save_traces 在热态保留模态场以便端口对齐。
Run `OPENBLAS_NUM_THREADS=1 python -BI tests/guide_joint_temperature.py`
with Physics 51155b9 for a synthetic two-material host and heat balance.


### Changing core patterns at a moving joint / 共面处改变芯区掩膜

Set core_mask independently per layer on the same lattice. The partition
uses both end heights of each occupied column. When a core becomes
cladding or vice versa, both materials use exactly the same snapped
column centre height. The union of core spans must still have no empty
axial interval. Use relief_sweep and transverse for separate temperatures,
and supply clad laws for host feedback. The strain projection tagged
geometry=relief_stack reports mask averages as diagnostics only. Different
masks can average the same face differently. Use relief.joints_nm for the
geometry. The independent flat-face project path still requires matched
mean offsets.

同一网格上可逐段指定不同的 core_mask。每根有效芯柱两端均参与分段。
芯区变成包层或反向切换时共用同一取整柱心高度。所有芯柱轴向范围合并后
仍须连续。配合 relief_sweep、transverse 和包层材料律逐柱反馈。标记
geometry=relief_stack 的应变结果中，各掩膜面均值仅作诊断，真实分段看
relief.joints_nm。独立平面投影 project 仍要求相邻面均位移相容。

Run / 运行 `OPENBLAS_NUM_THREADS=1 python -BI tests/guide_joint_temperature.py`
with OS Physics 51155b9 for synthetic swapped host columns, slab ownership,
photoelastic sources, index and heat checks / 合成包层换位、逐薄片归属、
光弹来源、折射率与热平衡核对。

`python -BI tests/guide_joint_masks.py` uses an affine tilt to check the
197.5–202.5 nm mixed slab and the reversed-tilt gap without OS Physics.
无需 OS Physics 的仿射倾斜对照还检查了混合薄片和反向倾斜的轴向空隙。

### Different finite hosts and thermal cells / 异包层与分材热格

For hybrid_loop.solve add these settings to a two-section transverse
project with holes or padding in each section. Keep thermal.k_W_mK
as the positive scalar conductivity of the surrounding bench medium.

```json
{"transverse":true, "finite_clad":[[1.54,0.003],[1.61,0.005]],
 "section_k_W_mK":[[2,4],[3,5]]}
```

finite_clad supplies a cold [n,k] per original section, applied only to
finite host columns. materials[].clad can supply independent thermo-optic
slopes. For a direct geometric partition give hybrid_solid.relief_stack
the same finite_clad with sweep=True. In a moving stack use relief_sweep.
All swept sections must share guide.n_clad and k_clad for the infinite
background and exposed ends. A single axial slab has one infinite
exterior, even if its finite columns belong to several sections. Only the
occupied axial span is retained. Loss beyond the mapped grid stays separate.

The independent section_k_W_mK option gives positive scalar [core,host]
conductivities per section without thermal leads. At each iteration use
the actual column overlap volumes and fill uncovered fractions with the
background. Inspect mapping.thermal_mix for x-fast section_fractions
(section, then core or host, then cell), background_fraction and k_W_mK.
The arithmetic volume mixture approximates parallel conduction in cut
cells. Resolve interfaces on the grid for strong normal gradients.
Axial slicing repeats both inputs per slice.

在 hybrid_loop.solve 的 settings 中使用上例。各段需有孔或填充柱。
finite_clad 给每段有限包层冷态折射率和消光系数，可叠加各自的热光律。
直接分段用 hybrid_solid.relief_stack 的 finite_clad 和 sweep=True。
移动接缝用 relief_sweep。混合薄片只能有一个无限外部介质，须共用
guide.n_clad 和 k_clad，端面空位也归背景。只保留芯区占据的轴向范围。
可独立给 section_k_W_mK 每段芯、包层导热率及 thermal.k_W_mK 背景
导热率，单位 W/(m K)，不含引线反馈。每次按柱与热格交叠体积作算术
平均，适合并联近似，界面法向梯度大时需解析界面。见 mapping.thermal_mix。

Run `OPENBLAS_NUM_THREADS=1 python -BI tests/guide_finite_clad.py` with
OS Physics a403e35a8b0c92edafcd54cd4e042b11e58c1270. Synthetic swapped
hosts at 311.63852 and 303.31471 K, checked against a geometric cold
mixture and a thermal replay / 合成换位包层、冷态几何占比与热格复算。

### Lead conductivity and thermal contacts / 引线导热与接触热阻

With transverse=True and section_k_W_mK supply lead_k_W_mK keyed by
the same sides as lead_materials, each [core,clad] in W/(m K). Inspect
mapping.thermal_mix for cell fractions including lead_fractions.
Optional contact_patches lists fixed bench rectangles with xy_m
[xmin,ymin,xmax,ymax], z_m and resistance_m2K_W. They must be disjoint,
inside the window and on internal z faces at every update. Choose these
or thermal.contacts. hybrid_heat.axial_contacts(grid,conductivity,patches)
returns the effective Physics contacts. It places contact resistance
in series with both half cells and adds the covered and bare paths in
parallel by area. This assumes uniform temperatures per cell and ignores
spreading within each face. It cannot follow a tilted moving joint.

引线按侧给定芯与包层热导率，随映射更新体积分数。接触片固定在台架
热格内部 z 面，矩形可局部覆盖但不可重叠。各片和裸露部分把两侧半格
热阻与接触热阻串联后按面积并联。未解析格内扩散和倾斜移动界面。
用 OS Physics e81b41c 运行 python -BI tests/guide_contacts.py，
独立八格双引线热路得到 300.05455 至 300.58940 K。

### Moving axial contacts / 随动轴向接触

Replace z_m on a contact patch with boundary and max_shift_m.
Boundary i follows the plane after i current device sections from z=0,
including any axial subdivision. The xy rectangle stays in bench coordinates.
hybrid_heat.register_contacts maps each flat junction to the nearest
internal grid face, rejects excessive displacement from that face and
records physical_z_m and shift_m. Inspect history.contacts and next_contacts.
Convergence requires unchanged link assignment as well as thermal convergence.
Resolve motion by decreasing axial pitch. No relief or sliding-area model.

以当前前 i 段累计长度为轴向位置，按细分后的段编号。面内仍固定，
跨格即变更热连接。用 max_shift_m 限制登记误差。温度残差小但连接变化
时继续迭代。安装 Physics 87f73d4 后运行 python -BI tests/guide_moving_contact.py
复算移动引线接触和独立 160 格串联热路。合成膨胀率仅用于跨格测试。

### Projected joint resistance / 起伏接触投影

For a swept junction in hybrid_loop.solve set e.g.
`contact_patches=[dict(boundary=1,column_ji=[0,0],resistance_m2K_W=1e-7,max_shift_m=65e-9)]`.
Use transverse, section_k_W_mK, relief_snap_nm and relief_sweep.
The first material interface has boundary 1. Rows and columns exclude
padding. At that column's snapped height use its four swept vertices.
Clip the projected convex patch to each thermal face, reduce paths in
parallel, and require both face and footprint to settle. Use separate
entries for distinct columns. Fixed bench contacts can also use four
counterclockwise polygon_m points instead of xy_m. Overlap on the same
thermal face is rejected. Resistance refers to projected area. There is
no pressure, opening or tangential heat transfer law. Refine the axial
grid to check the reported shift.

按未加边列的行列指定分柱接触。按列中心起伏高度取扫掠四角投影，逐面裁剪，
热阻按投影面积并联。平面编号和横向足迹都稳定后才能收敛。静态接触也可
给逆时针凸四边形。未求压力、脱开及切向传热。检查实际吸附偏差并加密
轴向网格。tests/guide_polygon.py 在合成双段上从热阻反推投影面积，
与独立对角线行列式同为 31510.454 nm²。

### Pressure-dependent moving contacts / 随动接触压力

On a boundary contact replace resistance_m2K_W with pressure_law, e.g.

    dict(source="synthetic spring",reference_z_m=500e-9,preload_Pa=1e5,
         slope_Pa_m=1e12,tolerance_Pa=1,table=[[0,2e-7],[1e5,1.1e-7],[2e5,1e-8]])

Use the physical axial height before thermal face registration. Pressure
equals preload plus the signed slope times displacement from reference.
Interpolate resistance in m² K/W linearly against increasing Pa without
extrapolation. The next pressure must settle within tolerance_Pa as well
as meeting the previous thermal and geometric checks. This prescribed
bench response supplies no mechanical reaction or separation model.
See tests/guide_pressure.py with OS Physics.

边界接触可按物理高度变化与有符号斜率计算压力，在热网格配准前求值。
表按压力递增，线性插值面热阻，超范围拒绝。相邻迭代另查压力差。
这是给定夹具关系，未将反力送回机械求解，也不描述分离。

### Fixture reaction and release / 夹具反力和脱离

Add unilateral to pressure_law, for example

    dict(support_N_m=.125,gap_k_W_mK=.1,tolerance_m=1e-12)

Use a nonzero slope and a table starting at zero pressure. The preload
is the blocked pressure before support compliance. For projected area A,
divide positive blocked pressure by 1 + A |slope| / support_N_m. The
reaction_z_N on the guide opposes compression along the bench axis.
Negative blocked pressure opens a gap equal to its magnitude divided
by |slope|, with zero reaction. Add gap_m / gap_k_W_mK to the zero-load
resistance. Require unchanged separation state and settled gap in
addition to pressure. This is an effective gap law. Specify calibrated
coefficients for the scale studied. One support per patch. By default no reaction
fed back to solid nodes or change to optical geometry from contact force.

给定独立支座刚度、有效间隙热导率与间隙收敛容差。预压按支座锁死时
定义，接触刚度为投影面积乘压力斜率绝对值，与支座串联，反力沿台架轴
阻碍压缩。拉开后反力为零，零压面热阻另串联间隙热阻。须同时检查
开闭状态与间隙收敛。默认不将反力回施固体节点。实际间隙系数需要标定。
See tests/guide_release.py for a synthetic thermal release with OS Physics.

### Open receiver windows / 开放端面有限接收

    from os_photonics import hybrid_facet as facet
    from os_photonics.utilities import guide
    p = guide("hybrid_facet")["example"]
    window = dict(id="spot",side="right",center_nm=[80,-50],
                  width_nm=[360,250],angle_rad=.47,distance_nm=190)
    report = facet.solve(**p,windows=[window])
    trial = report["fine"]
    a = [[1,0]] + [[.3,.2]]*(len(trial["ports"])-1)
    print(report["status"],facet.drive(trial,a)["windows_W"])

Select left or right outgoing waves only. Advance H through the same
lossless exterior guide by nonnegative distance_nm from the facet,
using the outgoing modal propagator including decay. Rotate each rectangle
counterclockwise from bench x in the bench x,y plane. Its center uses the
original bench origin. Integrate Re(H†U) with 80 by 80 Gauss points.
The Hermitian forms in trial.windows act on coherent guided incident
amplitudes. drive returns signed watts for the full outgoing field,
its guided projection, the remaining field and their interference.
Residual includes evanescent waves. Negative local flux is possible.
An overlapping window is a separate observation. No receiving load is
added to the power balance. Compare all projections and vary the length
scale before use. A finite projected spectrum can recur at large distances.

单频 hybrid_facet，按端面向外量距，在相同无损外引线传播含衰减的出射场。
窗口中心沿台架 x,y 定位，宽度为全宽，正角从 x 逆时针转。复入射可离线
重算各窗有符号功率。余场含倏逝项，保留导模干涉，未加探测器回扰。
有限投影可能在远处重现，须比较基组与尺度，保留通道数不稳。
tests/guide_windows.py 核对整面极限、象限对称与旋转分窗。合成均匀出射侧
全窗约 0.860954 W，偏置斜窗约 0.239495 W，不代表辐射已收敛。

### Broadband windows / 宽带开窗

Pass the same windows list to hybrid_band.solve. Measure distance_nm
outward from the requested exterior plane, or the device facet by default.
A finite lossy lead ends at that plane. Beyond it the guide is lossless.
Bare offsets propagate the full outgoing field. For incident coordinates
the forms use L† Q L where L includes the native lead phase and tracked
or projected launch basis. The guided part includes unretained outputs.

Use port_receiver.solve on the saved JSON, optionally with gauges.
Each line reports windows_W. covered_windows_W sums available lines
incoherently. windows_W is null on incomplete coverage when some forms
are available. No window output is supplied if none are available.
S interpolation does not supply missing window forms.

宽带用同一组窗口，从外参考面（默认器件端面）向外量距。有损段到参考面
结束。热态重算沿用窗口，固定台架时需指定 exterior_planes_nm。导模项
计入未选出的导模。同频复振幅相干，跨频按瓦数相加，不计算拍频。
tests/guide_band_windows.py 用显式双引线与完整基组核对两线跨截止接收。
右引线芯消光系数从 0 改为 0.012，右窗从 113.194 变为 103.069 µW。

### Radiation cones and decay / 辐射角窗和倏逝分账

    cone = dict(id="cone", side="right", theta_rad=[0, .45],
                phi_rad=[0, 6.283185307179586], orders=[32, 96])

Include this object in windows for either solve. The selected exterior
must be homogeneous. Angles are from the outward normal and from bench x
toward y. Use increasing intervals within the outward hemisphere and up
to one azimuth turn. Orders in 1..256 select Gauss nodes in cos(theta)
and azimuth. The prescribed outgoing H at the last physical interface
(including a finite lead) is Fourier transformed analytically using
Hermite eigenphases. Translating a bare reference does not propagate
this trace a second time. For transverse wavevector q, u=cos(theta)
and index n, the power density in d²q weights radial H by 1/(nu)
for s and azimuthal H by u/n for p. The Jacobian cancels grazing
singularity. This continuous reconstruction does not update junction
matching. Compare its total against the projected flux separately.

Rectangular windows now split residual into continuum, evanescent and
continuum_decay_cross. These are projected modes, distinct from the
continuous cone. Interference with all guided fields stays separate.
Neither window adds a receiving load.

均匀外侧角窗按朝外法线极角和台架 x 向 y 的方位角给出，单位 rad。
从最后实体截面磁场作连续傅里叶重建，有限引线算入，裸参考面平移不改变角功率。
矩形窗另分离散传播余场、衰减场及两者干涉，不把任何观测功率重复计入收支。
运行 tests/guide_angles.py（另需 SciPy）核对解析高斯谱及象限。
合成全半球连续积分 0.876647 W，投影为 0.860954 W，差异未决，
不得把连续重建当作自洽边界或收敛证据。

### Nodal reactions / 节点反力

Add reaction_triangles=[[4,5,7],[4,6,7]] to a unilateral contact
in hybrid_loop settings.contact_patches with mechanics. Select indices
from the linear bench solid at the cold section boundary. Either winding
is accepted. The union of planar exterior triangles must cover the
fixed xy_m or polygon_m footprint. No column_ji. The registered pressure
uses the current optical section height. Each iteration integrates the
signed axial traction against the reference face shape functions, adds
the result to original loads_N and solves again. Inspect
mapping.thermal_mix.reactions and returned.solid.loads_N. The fixture
is external. No tangential stress, local bending-dependent pressure,
large motion or internal action-reaction pair is modeled.

在单边支座接触中指定冷态端面外三角形，节点从零编号。固定台架投影、
均布轴压、线性小位移，反力每步叠加在原始载荷上。仅外支座，不代表
内部两件接触。用 OS Physics 4acfff9 和 tests/guide_reactions.py 复算
串联柔度及偏心半面力矩。合成端面 −4.167 nN，位移约 −0.476 pm。

### Loaded steady state / 带载热平衡

Set hybrid_loop settings.modal_return to a dictionary with load,
load_source, max_condition and optional load_gauges as described in
[guided receiver returns](touchstone.md). Keep receiver.lines as fixed
source injection. At every thermal iteration and once on the final hot
report the solver closes the modal return anew. Read history[].modal_return,
returned.modal_return and the loaded output_drive. The passive load is
held fixed in the exported channel coordinates. Use fixed exterior planes
for motion. A changed plane returns moved_exit even with follow_exit.
Missing or ill-conditioned lines prevent complete thermal output.
Only guide heating enters the thermal network. Check temperature residuals
and changes in optical output separately near resonances.

固定注入和外部负载，逐热步及最终热态重解回波，输出带载入射与接收。
波导外负载的热耗不映射。合成 tests/guide_loaded_heat.py 与 OS Physics
4acfff9 联算，无回波和 0.5i 对角回波的波导热分别约 51.63 与 41.10 nW。
参考面移动须重配外路，导模基随热态变化时需另核实负载的物理配准。

## Curved multimode fiber and continuous return / 弯扭多模光纤与连续辐射回馈

Run `OPENBLAS_NUM_THREADS=1 python -BI tests/hybrid_open.py` with NumPy,
SciPy and Node. For the same synthetic junction in Python use

```python
from os_photonics import hybrid_bend, hybrid_band, hybrid_facet
g = dict(ellipse=True, core_nm=[1100,1100], n_core=1.8, n_clad=1)
case = hybrid_bend.sections(guide=g, length_nm=1100, offset_nm=[80,40],
                            slices=2, terms=5, scale_nm=[280,280])
case["layers"][0]["guide"].update(core_nm=[1150,1020],angle_rad=.43)
band = hybrid_band.solve(parameters=case, source="synthetic",
        frequencies_Hz=["193e12","194e12"], min_overlap=.9,
        subspaces=[[2,1,1,2],[2,1,1,2]])
case.update(right=dict(core_nm=[1,1], n_core=1.5, n_clad=1.5),
            radiation_load=dict(orders=[40,64],gap_nm=110,gap_n=1))
facet = hybrid_facet.solve(**case,wavelength_nm=1550)
print(band["status"], facet["status"], facet["fine"]["drives"][4])
```

With both parities, ellipse uses full projected diameters in local
axes. Equal diameters define a circle. Use the same guide with
hybrid_bend.solve and twist_rad for a smooth interpolated roll sampled
at slice midpoints. Rectangular heat grids and normal_sections exclude
ellipses. Compare axial partitions, transverse counts and scales. This
is a staircase approximation to changing cross sections. It supplies
straight lead modes and a scattering calculation through the curved
region. It does not solve for poles of an infinitely long bent fiber.

两端及每段均可设置 ellipse，core_nm 为局部双轴完整投影直径，等径为圆芯。
选 both，偏心和转角仍以共用横截面坐标表示。上例弯曲中间插入旋转椭圆段。
连续转角可改用 hybrid_bend.solve 的 twist_rad。横向加密与轴向切片要分别核对。
直引线导模沿阶梯截面全矢量匹配，未求无限恒曲率弯纤的泄漏极点。
椭圆截面不接矩形热格或法向截面生成器。

Optional subspaces lists consecutive group sizes per side in decreasing
native effective index. Include all guided channels and keep every exact
multiplet together. Each group uses orthogonal Procrustes alignment of
transverse magnetic traces to the highest frequency. n_eff_matrix
represents propagation in the mixed basis, native_ports preserves the
original indices. The refinement check also compares both alternate
projections to fine at the same frequency by Gauss-Hermite cross integrals
on the infinite plane. Read the smallest principal cosines and the
spectral norm of the aligned S change at the solved device faces before
optional reference-plane shifts. An incompatible partition or insufficient
overlap withholds S. Group assignment is explicit and does not resolve
crossings across a chosen group boundary.

subspaces 给两端按有效折射率降序的连续分组大小，需覆盖全部导模，
不可拆开严格简并组。按横向磁场对最高频率分组正交对齐，混合后用
n_eff_matrix 表示传播，原值保留在 native_ports。refinement 以无限平面
异格交叠比较 base、wide 与 fine，报告每组最小主角余弦和移动参考面前
散射矩阵差的谱范数。分组不兼容或低于 min_overlap 则不输出 S。
跨组交叉仍需用户调整分组。上例第二频率跨频最小余弦约 0.99991，
但换尺度的 S 差约 0.065。直段每端六个通道，1550 nm 对独立径向
HE₂₁ 色散根 1.103225 得 1.099808 和 1.095656，TM₀₁ 偏差约 +0.0224。
模数一致不能证明精度或简并已恢复。

For a homogeneous right exterior of real index c, radiation_load replaces
its discrete outgoing operator in the matching equations. Omit both gap
keys for direct emission. Otherwise use a positive planar gap of real
index g ≤ c and thickness d in nm. For normalized transverse wavenumber r
and outgoing b = sqrt(g²−r²), the radial and azimuthal H impedances are
1/b and b/g². For each impedance Z and corresponding substrate value Y
project Z(1−ρ)/(1+ρ) with ρ=(Z−Y)/(Z+Y) exp(2i k₀bd). This includes
evanescent feedback. The right radiation form is net power reaching
the substrate. Right windows use substrate angles, including tunneling.
Choose radial Gauss order per region and even periodic azimuth count
from 8 to 512. Beyond the substrate light line truncate axial decay at
14/min(scale_nm) in inverse nm. Increase orders independently for thick
gaps, high anisotropy of sampling or fine angular structure. The left
guide and internal continuum remain discretely projected.

右端设为均匀透明半空间，等折射率时 core_nm 仅作正占位宽度。
radiation_load 将连续角谱阻抗直接接入散射联立方程，两项间隙参数
须同时给出或同时省略。保留倏逝反馈，右端功率计透入基片的净值，
右窗只支持基片侧角窗。orders 是逐区径向阶数与偶数方位点数，
应独立加密。上例 1 W 第五通道无间隙约 0.96493 W，110 nm 空隙
约 0.94108 W。内部段和左端辐射仍用离散投影。未改默认算法或
#1990 原判据。上述均为合成算例。

### Station input and missing frequencies / 多截面输入与停模

```sh
export OPENBLAS_NUM_THREADS=1
python -BI -m os_photonics.hybrid_fiber --example | python -BI -m os_photonics.hybrid_fiber
python -BI tests/hybrid_fiber.py
```

Use `hybrid_fiber.solve(**hybrid_fiber.example())` with NumPy. Stations
give [z_nm,x_nm,y_nm,diameter_x_nm,diameter_y_nm,angle_rad] in bench
coordinates. Start at zero z, supply one positive slice count per
interval and use unwrapped roll angles. Center, diameters and angle
interpolate by 3t²−2t³ with zero slope at each station. Indices are
common to every section. For a radiating end add substrate_n and
radiation_load as above and give an empty second subspace list. The
returned hybrid_band report uses twice the requested slices. Inspect
axial on each sample for the spectral norm of the S change on identical
aligned bases. A missing comparison gives no axial error evidence.
Use port_receiver.solve on the report to preserve uncovered input power.

横截面按 z 从零严格递增，每行依次给 z、中心 x,y、局部双直径（nm）
和展开的转角（弧度），各站位置、直径和转角导数均取零。材料共用。
每段各给切片数。辐射端还需 substrate_n、radiation_load 和空右端分组。
返回双倍轴向细分的报告，逐频查看 axial，未能比较时不推断误差。
合成示例两频加密的 S 差谱范数约 0.042，不能视为收敛保证。
测试增加 130 THz 后六模分组不再适用，故三次各 1 W 入射有 1 W 未覆盖。

### Fitted fiber heat and motion / 贴合弯纤的热网与形变

With NumPy, SciPy and OS Physics installed, run this synthetic case.
The check used OS Physics 1ab9073256f35e81b9f083cf2d986b8501aeca91.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI -m os_photonics.hybrid_fiber --thermal-example | python -BI -m os_photonics.hybrid_loop > fiber.json
python -BI tests/hybrid_fiber_heat.py
```

Use a new output file. In Python call
`hybrid_loop.solve(**hybrid_fiber.thermal_example())`. To change the station
profile replace band with
`hybrid_fiber.thermal_band(fiber=profile, divisions=2, rings=1, depth_cells=1, k_core=.002, nodes=14)`.
Here profile has the same keys as hybrid_fiber.example(). Retain the
station input separately. Specify the requested axial slices directly
(no automatic doubling). Match the number of layer settings to their sum.
Use the same incoming power waves, phase and subspaces on the open ends
as above, [n,k] per finite_clad entry and [core,clad] conductivities in
W/(m K) per section_k_W_mK entry. Set transverse=True, give materials
including clad slopes, and choose a bench target covering all heated
columns and solid nodes. Update physics_source for the actual installation.

Finite layers use fitted polygons for the material, field integrals,
and bench volume fractions. Each vertex of a square lattice moves along
its radial direction from Euclidean radius r to max(|x|,|y|) before
scaling by the two radii, rolling and translating. divisions=d places 4d
edges on the inscribed core polygon. The outer diameters scale by
1+2 rings/d. Keep rings/d fixed when refining the interface. Outside
the finite host the lossless n_clad is unchanged. Check the thermal
conductivity mixture, section region_heat_W, unmapped_heat_W and
uncovered_incident_W separately. Incomplete mappings stop the loop.

For constrained motion choose mechanics.fitted=True and a registered
linear solid with fixed axial inlet. Optionally give one pair of core
and clad photoelastic laws per slice. The solid may have its own
mechanical material mesh. hybrid_solid.fitted_return interpolates P1
displacements at each vertex on depth_cells+1 planes. Least squares
on each column gives total small strain in bench coordinates (exact
for affine motion), with fit_residual_m. The solver sweeps moved x,y
faces while flattening each z interface to one plane. It averages
corner displacements weighted by column areas, then averages the two
adjacent estimates equally. Inspect flattening_max_m and the new planes.
Coverage is checked at sample points. Refine the tetrahedra, optical
basis, slices, polygon, depth and thermal grid independently. Large
distortion can violate the monotone mesh requirement.

使用新文件名，按实际安装填写 physics_source。上述合成例按给定切片数
直接生成各段，保留原截面输入。芯内每轴 d 等分，正方网格顶点径向投影，
按双半径缩放后旋转、平移，形成 4d 边内接芯和外径倍率 1+2 rings/d
的包层。加密应保持该倍率。有限包层逐段给 [n,k]，外界保持原无损
n_clad。光学采样、焦耳热和导热占比共用四边形。逐段给芯包层热光律
和两种热导率，独立指定力学网格与材料。温度在热网格上传回固体顶点，
线性四面体位移回到各轴向层面的顶点。按列拟合总小应变，芯包层可分给
光弹律。轴向入口固定，横向顶点随动，轴向接面仍取双方各自面积加权
顶点均值的平均。检查压平误差、拟合残差和实体覆盖，采样点覆盖不能
保证无内部空洞。强变形或扁率过高时网格可被拒绝。

Synthetic 194 THz channel five gives 8.44162 µW guided, 0.36570 µW
radiated and 0.19268 µW absorbed for 9 µW input. At 50% thermalization
the last grid receives 96.338 nW. Cropping the hot target in x misses
49.012 nW. The 130 THz control loses the specified port grouping and
leaves 1 W uncovered. 对独立 500 nm 长无损圆芯直段，以开口端本征值
的解析传播矩阵作对照，d 从 2 到 4 时透射差谱范数从 0.12239 到 0.03619，
尚未收敛。上述数字仅为合成对照，未验证实测精度或无限弯曲泄漏。

### Open spacers, port changes and lead motion / 开放间隙、换模与引线位移

```python
from os_photonics import hybrid_band, hybrid_fiber
fiber = dict(hybrid_fiber.example(),frequencies_Hz=["194e12","130e12"])
band = hybrid_fiber.band(**dict(fiber,retain=[2,2]))
host = dict(core_nm=[1,1],n_core=1,n_clad=1)
band["parameters"]["layers"].insert(1,dict(
    guide=host,length_nm=180,continuous_orders=[32,48]))
rows = hybrid_band.solve(**band)["samples"]
print([(r["status"],r.get("native_port_counts")) for r in rows])
left = hybrid_fiber.band(**dict(fiber,entrance_n=1.4,
    left_load=dict(orders=[48,64],gap_nm=95,gap_n=1),
    subspaces=[[],[2,1,1,2]],retain=[0,2]))
```

Use band for the stated slice counts and solve for the doubled-slice check.
left_load is the outward counterpart of radiation_load on a homogeneous
left exterior. Supply entrance_n at the station interface or supply a
uniform left guide directly to hybrid_facet. Keep a guided launch end.
Both loads support angular windows in the same transverse axes.

For a planar homogeneous lossless spacer with optical thickness below half a
vacuum wavelength, continuous_orders gives radial and even azimuthal orders.
The spacer replaces propagation through discrete cladding modes. For each
plane wave the inward E responses to the two signed H traces have diagonal
iZ cot(u) and off-diagonal −iZ csc(u), u=k₀dβ, with axial index β,
Z=1/β for radial H and β/n² for azimuthal H. Pair equal |β| across
grazing for the principal value. The outgoing residue π/(2k₀d) on the radial
H difference contributes a positive radiation form gapN (zero-based layer
index in the cascade including any finite left lead). Its absorption is
zero. This is lateral escape in a projected boundary model. It depends on
the transverse basis and need not be a separately observable detector
power. Refine both quadratures and the Hermite space. Separate spacers
with guide layers. No swept faces. Thermal footprints are described below.

With retain and subspaces together, give the complete groups at the
highest frequency. Retain a prefix of whole groups per end. Each must
match exactly one contiguous union of whole native eigenspaces within
the minimum cosine criterion, with no reuse. Inspect native_port_counts,
anchor_port_counts, other_guided and n_eff_matrix. Rejected rows stay
uncovered. This option keeps the port-count stability check across trials
but does not certify transverse convergence or perform the full untrimmed
subspaces refinement comparison.

In hybrid_loop settings, add lead_expansion_per_K keyed like lead_materials.
Each triple gives free width, height and length expansion per kelvin at
the lead core mean temperature relative to its reference. Rectangular
finite leads expand outward from the device faces on a fixed thermal grid.
Allow margin on the grid and use follow_exit only for a drive following
the moving reference planes. No simultaneous constrained mechanics or
strain-optic tensor for these leads.

band 按原切片生成请求，solve 另做加倍检查。左端给 entrance_n 与
left_load，保留另一侧导模入射。两端角窗均按向外极角与固定横轴。
平面、均匀、无损、光厚小于半波的间隙可给径向和偶数方位积分阶数。
间隙两面磁场在连续角谱中共同决定电场，掠射奇点两侧配对求主值，
出射留数按两端径向磁场差计入 gapN 侧向辐射，N 从含有限左引线的
级联第零层起算。该功率随投影基改变，不能直接当作独立探测器读数。
间隙之间需隔导波段，暂不接扫掠面。热采样见下。

同时给 retain 和 subspaces 时，以最高频的完整分组为锚，只保留各侧
前若干完整组。按最小主角余弦门限匹配本频连续完整本征空间的并集，
歧义、重复、缺组仍未覆盖。记录本频和锚点端口数、其余导模功率与
有效折射率矩阵。仍检查三次横向试算端口数，需另做保留组横向收敛检查。
引线自由热应变按芯区均温及参考温度差乘宽、高、长三个膨胀系数。
从器件两端向外移动参考面，固定热网需留余量，只有跟随移动端面的
驱动才设 follow_exit。受约束引线另见下节。

Synthetic checks / 合成检查：tests/hybrid_open_gap.py and
tests/hybrid_regroup.py. Run after installation with python -BI.

### Mounted leads and multiple open gaps / 受约束引线与多开放间隙

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI -c 'import json; from os_photonics.hybrid_leads import example; print(json.dumps(example()))' |
  python -BI -m os_photonics.hybrid_loop
```

Install NumPy, SciPy and OS Physics (tested with
4862671c18c468db0846ba8eb2bf9dbadef81f23). Use
`hybrid_loop.solve(**hybrid_leads.example())` or supply
`hybrid_heat.return_band` with a saved cold map and new cell temperatures.
For each transparent spacer add shape. Its core_nm rectangle, position
and angle define a thermal sampling volume. The volume average updates one
uniform index across the entire transverse plane. Use one temperature law
with zero extinction throughout, no separate clad. In section_k_W_mK the
core entry applies inside the rectangle. Radiation leaves laterally,
deposits no heat there and appears in port_receiver.heat under
receiver.lines[].radiation_W.gapN, counting the finite left lead.

Supply settings.lead_mechanics and lead_materials keyed by finite lead.
Each mount takes one bench solid, groups and laws for one rectangular core,
stress_free_K, strain_kind, tolerance_m and follow_port. The optional
clip and zero_shear_below work like hybrid_solid.project. Bench temperatures
are interpolated to cold nodes every iteration. Mechanics uses independent
linear tetrahedral solids, a fixed device, zero mean axial displacement
at each attachment and plane-averaged face motion. Inspect
returned.lead_solids for nodal K, displacement, stress and projected strain.
The photoelastic response applies to the finite lead. A following exterior
copies the lead geometry and mean real thermo-optic indices, staying isotropic
and lossless. Otherwise the exterior cross section remains fixed.
Use follow_exit for following axial reference planes and allow grid margin.
Do not combine this model with free expansion, moving internal solids or
modal_return. No joint stress transfer or bent lead reconstruction.

Use both polarizations, save_traces, retain and subspaces. At each frequency
the retained cold H traces anchor the hot groups directly, including the
highest frequency. Inspect cold_aligned_H, native_port_counts and min_cosines.
Missing or ambiguous groups leave the incident power uncovered. The input
uses the transported basis at each updated plane in sqrt(W), exp(−iωt).
This models a following drive. It does not propagate a lab-fixed emitter.

`tests/hybrid_leads.py` checks a synthetic 9 µW
input at 194 THz. The two gaps radiate about 60.74 and 112.67 nW.
The last thermal solve receives 122.43 nW at 50% thermalization.
A separate 330 K uniform test with exaggerated index slope changes four
modes to two per side. The constrained axial strain is 0.001, matching
αΔT(1+ν)/(1−ν) for fixed transverse dimensions and zero axial traction.
These are discrete checks. The bend convergence issue in #1990 remains.

在上例的两个无损开放间隙中，shape 与 core_nm 定义有限热采样体，
体均温更新无限横截面上的统一折射率。仅给一套透明材料律，间隙侧向辐射
不作热源。独立读出保留 gapN，编号计入有限左引线。若按区给热导率，
矩形内取芯区值。多间隙仍需逐段检查半波限制与角谱积分精度。

每条有限引线按侧给 lead_materials 和 lead_mechanics，独立的线性四面体
固体沿用单芯段投影参数。每轮按冷态节点从固定热格插值，器件侧轴向面均
位移为零，端面按平均位移更新，光弹张量仅用于有限段。follow_port 控制
外导波横截面是否跟随几何和实部热光均值，外端仍为各向同性无损导波。
follow_exit 控制入射参考面轴向跟随。不能同时叠加自由膨胀、内部结构运动
或外部模态负载。尚未考虑接头传力与引线弯曲。

保留两种偏振，给 save_traces、retain、subspaces。热态逐频按同频冷态
保留组磁场配准，缺组或歧义时保留未覆盖入射功率。驱动随基底与端面移动。
安装后运行 python -BI tests/hybrid_leads.py。合成 194 THz 热网接收约
122.43 nW。独立 330 K 对照以夸大折射率斜率使每端四模降为两模，
侧向约束下轴向应变为 0.001。弯纤收敛性仍未决。

### Bonded stack and moving gaps / 共用固体与随动间隙

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI -c 'import json; from os_photonics.hybrid_shared import example; print(json.dumps(example()))' |
  python -BI -m os_photonics.hybrid_loop
```

Use `hybrid_loop.solve(**hybrid_shared.example())` with NumPy, SciPy and
OS Physics (tested at 01b02deef90787d61f1353d2ce31da213c6e9fa1).
For one thermal return, use the same lead_mechanics, lead_materials and
materials with hybrid_heat.return_band on an assemble map made with
include_leads and keep_weights. In place of independent mounts, give
`settings.lead_mechanics.shared` with one first-order bench solid,
stress_free_K, strain_kind, tolerance_m, follow_port and optionally
zero_shear_below. Both leads are required. Retain both polarizations,
save_traces, subspaces and retain as above. Follow the moving local
drive planes with follow_exit. External modal loads are unsupported.

Order groups and laws from left lead through all internal layers to right
lead. Each solid group fills one rectangular cold core with its own
tetrahedron IDs. Adjacent groups share conforming face triangles and
transfer forces through common nodes. Use one spectral photoelastic law
per guided region. A continuous_orders spacer has null law and either
a group for a bonded transparent spacer or null group for a clear gap.
In a clear gap the two bordering faces determine the length. Supply
constraints or connected mounts for all solid pieces, leaving the gap
empty in the mesh. Thermal conduction remains the supplied grid model,
including across clear gaps. Choose that conductivity independently.
The transparent gap index uses one temperature average, with axial
motion of its sampling box and fixed transverse footprint for clear gaps.
Displacement is small, evaluated on cold material nodes. Motion is reduced
to mean face shifts, without rotation, bending, closure or contact.
The same sub-half-wave, planar and radiation limits apply as above.

Inspect returned.shared_solid for the Physics input, nodal_K, mechanical
fields, projected strains, cuts and cold and hot bench planes in nm.
Each cut reports left_N and right_N from the corresponding elements'
internal nodal forces (volume times stress times shape gradient).
These are the forces required on each piece at the joint, before
subtracting external loads. Their sum joint_load_N includes fixture
reactions and any other nodal loads or connected parts. These weak
resultants avoid interpreting a discontinuous element stress as a
pointwise traction. Optical S uses local z=0 at the hot device entrance,
with the usual exp(−iωt) and sqrt(W) convention. Add tables[0].bench_origin_nm
to local plane coordinates for bench z. Sampled volume origins and
port_receiver.heat grids already carry the bench shift.

Run `python -BI tests/hybrid_shared.py`. The synthetic 194 THz, 9 µW
case gives 91.27 nN axial compression and gaps near 79.99857 and
120.00143 nm. At uniform 330 K the independent laterally constrained
series solution uses C = E(1−ν)/((1+ν)(1−2ν)), free axial strain
b = αΔT(1+ν)/(1−ν) and stress −Σ L b / Σ(L/C) for fixed ends.
The test also removes spacer elements, checks hot reciprocity, the
full power matrix and thermal balance, and retains missing spectral
and mode coverage. These are discretized synthetic checks.

将 settings.lead_mechanics 改为仅含 shared 的对象，共用一份实验台坐标系
线性四面体固体。左右两端都要给有限引线，保留双偏振、save_traces、
subspaces、retain 及引线热光材料。groups 和 laws 依左引线、各内部段、
右引线排序。每组独占填满该矩形芯段的参考四面体，相邻承力段共用整合
三角面节点。各导波段给光弹谱，透明间隔的光弹律填 null，承力时给实体
分组，空隙则在网格留空且分组填 null，两边面均位移决定净距。提供完整
支承约束，另按热网指定间隙导热。小变形在冷节点采温，截面取平面平均，
空隙热采样横向范围固定。仍限平面、亚半波、透明均匀间隔，不含弯曲、
接触闭合及外部模态回送。

returned.shared_solid 保留固体、位移应力、面位置与接头力。cuts 中两侧
各段所需节点力由应力与形函数梯度体积分得到，合力需计及支反力、外载和
其他连接。光学参考面相对热态器件入口，换到实验台需加 bench_origin_nm，
体热源已经计入平移。上例为合成数据，热态轴向压缩力约 91.27 nN，
两间隔约 79.99857 和 120.00143 nm。另核对 330 K 串联杆解、无承力
间隙、热态互易和功率守恒、异模数及缺频。未使用实测数据。

### Axial gradients and closing gaps / 轴向温差与间隙开合

```python
from os_photonics import hybrid_contact, hybrid_loop
case = hybrid_contact.example()
out = hybrid_loop.solve(**case)
for step in out["history"]:
    print(step["returned_K"], step["next_closed_layers"], step["stops"])
```

With shared mechanics, `axial_slices` accepts a count or
`{"cuts_nm":[...]}` per internal section, measured from that section's
entrance. Use 1 for transparent gaps. Provide conforming P1 tetrahedra
at cuts. `hybrid_contact.partition(band,settings,counts)` returns expanded
band and settings with separate thermal and photoelastic averages and
a new complex propagation segment for each slice. Each exterior lead
remains a single segment.

For isolated empty gaps add `settings.lead_mechanics.shared.stops`, e.g.
`[{"layer":0,"face":3,"open_m2K_W":5e-7,"closed_m2K_W":1e-7}]`.
Use increasing zero-based unsplit internal indices. Face 3 lies between
axial thermal cells 2 and 3 and must fall inside the cold gap. Resistance
is additional to both half cells across the whole fixed grid face.
Choose effective bulk conductivities and area accordingly. At a temperature
jump, clamp nodal interpolation to the nearest cell center on its own side.
No transverse conductivity mixing, moving thermal mesh or pressure law.
Use a constant transparent gap index (zero slopes), matching cold rectangular
footprints and at least one finite guided device section. Mechanically
constrain every disconnected piece independently, including when open.

With B the area-weighted right minus left axial displacement operator,
solve OS Physics on the free assembly and under opposing face load pairs
to obtain compliance C. Nonnegative least squares using a Cholesky factor
solves for compression F with g = free gap + C F ≥ 0 and F·g = 0.
Require positive definite compliance and check the loaded residual against
tolerance_m. Inspect returned.shared_solid.stops, compliance_m_N and
contact_loads_z_N. This constrains face means only. It allows local
penetration, ignores friction and assumes small motion. On closure the
spacer disappears from S and volume grids. tables[0].cold_layer_indices
maps surviving layers to **split** cold indices. A previously closed
volume has null sampled temperature. Each step solves again from the
unloaded contact state, so cooling can restore a gap. For a prescribed
temperature field pass current=out["report"] and mapping=out["mapping"]
to hybrid_heat.return_band alongside the split cold report and laws.
Require both a settled contact set and temperature residual for convergence.
A cycling iteration remains unresolved. No dynamic impact or hysteresis.

Run `python -BI tests/hybrid_contact.py` with OS Physics 1d6bcf4.
The 9 µW synthetic example uses deliberately tiny gaps to exercise the
topology change. Neither continuum contact nor the open spacer impedance
is validated at atomic scales. At uniform 330 K the constrained rod
formula above gives compression (L b − gap) C A/L per pair, L = 499.6 nm.
Cooling to 324 K retains only the first contact, 300 K restores the cold S.
The test separately integrates thermal currents and checks S symmetry,
power closure and missing photoelastic coverage.

共固体的 axial_slices 按内部段给段数或相对入口的 cuts_nm，透明间隔填 1。
网格切面需已有共节点四面体面，左右引线各保留一段。可给 shared.stops，
按未分段的内部层序号及热网轴向面号递增，两者从 0 起。热面在冷间隙内，
给开、合两种全热面附加面热阻，固体节点在热跳变两侧分别取温。固定热网，
不混合横向导热系数。间隔均匀透明、折射率恒定，两端冷矩形重合，保留
至少一段导波器件。各块独立约束，以 OS Physics 求自由形变及面力柔度，
非负最小二乘求互补压力合力。仅限小位移、面平均、无摩擦，局部仍可能穿透。
每步从无接触力状态重算，闭合撤掉光学间隔，复开恢复，按分段后的冷序号
记录。检查温差和闭合集合，振荡保留未决。无冲击和滞回。合成例热平衡
约 179.109 nW，两导波段均温 330.809 和 331.046 K，另用均温解析杆解、
热流积分、复端口互易及功率、光弹缺频核对。亚纳米间隙仅测试拓扑切换，
无原子尺度精度或实测依据。

### Paired stops and split leads / 逐点接触与引线分段

With NumPy, SciPy and OS Physics (tested at e236c129423040cae739fb71af23bc9a31306a8c),
run the synthetic cooling series outside the checkout.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI -c 'import json; from os_photonics.hybrid_local import example; print(json.dumps(example()))' |
  python -BI -m os_photonics.hybrid_local > cooling.json
```

`hybrid_local.solve` takes the shared contact project, `lead_slices` with left
and right partitions (same syntax as axial_slices, ordered in increasing z),
and `baths`, a sequence replacing thermal.faces. The previous equilibrium
supplies S, heat mapping geometry and active contacts for the next iteration.
Inspect each step's status before using output_power. The first unresolved or
incomplete step stops continuation. Missing material or unavailable retained
modes do not contribute invented heat. This is a steady sequence without
thermal inertia. `hybrid_local.partition` promotes interior lead slices to
ordinary layers. Add bench_offset_nm to translated bench coordinates to
recover the original frame. S still refers to the reported exterior planes
relative to the hot entrance, with exp(−iωt) and square-root-watt amplitudes.

Local stops require matching P1 triangles at each cold junction. Matched
vertices carry opposite axial forces from one joint compliance solve.
The active vertices own barycentric dual areas in the mean displaced xy
footprint. Each grid face combines their closed resistance in parallel
with the open background, including two half cells on each path.
Only full closure removes the optical spacer. Partial closure uses projected
mean axial separation, with strain and eccentricity averaged per slice.
Examine shared_solid.stops[].nodes for local gaps, loads and polygons.
Fixed thermal z registration and paired nodes assume small displacement
and negligible relative slip. The example tests topology and power on
synthetic subnanometre gaps. It cannot resolve near-contact roughness,
atomic transport or optical diffraction from local wedges.

用上述命令复算合成冷却回程。左右引线分段按 z 递增，格式同内部段。
内侧引线段进入光学层序，平移后的台架坐标加 bench_offset_nm 还原。
复端口以热态入口为坐标原点，参考面随动，功率波单位为瓦平方根。
各温控平台 baths 依次替换热边界，上个平台的稳态光场响应、几何和
活动集用于下个平台的初值。首个未决、缺频或保留模组失配导致覆盖
不全时停止，逐步查看状态与未覆盖入射功率。未计热惯性。

冷态两端需匹配的一阶三角形。统一柔度矩阵求各对节点的单侧压力，
按两面位移均值更新偏心足迹，以三角形重心及边中点划分节点控制区。
闭合区与其余开路背景分别包含两侧半格热阻，按交叠面积并联。
全闭才撤去光学间隙，部分接触保留面平均间距，逐片返回平均应变与
中心偏移。逐点间隙、载荷和多边形见 shared_solid.stops[].nodes。
热格轴向位置和配对固定，限小变形与可忽略相对滑移；未解楔形缝
局部衍射、微观粗糙度与原子输运。亚纳米合成例只检验拓扑和功率。

In `tests/hybrid_local.py`, 9 µW incident at 194 THz gives 8, 2, 0 loaded
pairs at 330, 324, 300 K bath settings and about 179.20, 172.98, 147.26 nW
heat. Uniform 324 K without the optical temperature gradient loads only one
pair. Changing an inner lead's photoelastic coverage exposes a missing line.

合成 194 THz 入射 9 µW，热浴 330、324、300 K 各有 8、2、0 对受压，
热量约 179.20、172.98、147.26 nW。均温 324 K 不含光热梯度时仅一对
受压。测试另核对内引线光弹缺频、解析杆压、逐面热流与复端口功率。

### Local openings and transient cooling / 局部开口与瞬态冷却

With NumPy, SciPy, Shapely and OS Physics at
`e236c129423040cae739fb71af23bc9a31306a8c`, run after installation.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI -c 'import json,os_photonics.hybrid_wedge as h; print(json.dumps(h.example()))' |
  python -BI -m os_photonics.hybrid_wedge > cooling.json
python -BI tests/hybrid_wedge.py
```

Use `hybrid_wedge.solve(**case)` with the paired geometry above. Replace baths
with initial_K and capacity_J_K per bench cell (x fastest), and intervals of
duration_s with faces prescribing temperatures. Give scalar or cell k_W_mK.
The linear thermal network evolves by matrix exponential with frozen
interval-start optical heat, load and contact geometry. Rebuild the constrained
solid and optical band at each endpoint, sampling temperature with the
previous optical volume weights. Inspect steps[].mapping, receiver and
thermal.intervals separately. A missing frequency, material, retained port
or incomplete heat map stops continuation with incomplete. The final sample
has no outgoing time interval. Refine time, mesh and modal order separately.

Each matched vertex reports slip_m in bench xy. Intersect both displaced
dual partitions including new neighbours. Closed paths need two active nodes.
At each overlap z_m moves the resistance split between fixed cell centres.
Bulk terms (dz/2 ± displacement)/k add in series to contact resistance,
then pieces add in parallel. Unpaired area keeps open resistance at the
nominal face. Only the thermal paths slide. Linear frictionless normal
compliance retains cold node pairing, with no tangential work, large-slip
remeshing, moving masses or impact dynamics.

For an open gap, project local depth divided by mean depth onto both
Hermite blocks as D. Outside the footprint use one. The even and odd
two-trace impedances scale as depth and inverse depth in the thin limit.
Apply congruences by D^(1/2) and D^(−1/2) to those blocks of the uniform
open solution. This reciprocal small-slope approximation includes transverse
mixing and reduces to the original solution for constant depth. It requires
an electrically thin gap and is not an exact wedge Maxwell solution.
Use `hybrid_facet.solve` with both sectors and continuous layer opening
tiles (counterclockwise convex vertices_nm, gap_nm) for direct calls.
Full mechanical closure removes that layer. Reported gap_ports.gapN maps
incoming guided square-root watts at the stated reference planes to complex
grazing radiation amplitudes, exp(−iωt). N is the zero-based compact layer
including finite leads. Rows have azimuth 2πj/count from +x to +y, radial
H Fourier phase exp(−iq·x) at bench xy origin on the trace jump, with
quadrature weights included. Their squared norms already enter radiation.
No absolute free-space flight phase is included.

安装依赖后按上例复算。沿用配对模型，改给按 x 最快排列的逐格初温和
热容、每段秒数及恒温面。每段起点冻结吸热和几何，用 Physics 指数积分，
到端点按上次光学体积权重更新温度、应力、位移、光弹和端口。缺频、缺材、
保留组变化或热映射不全即停止。光功率、接触互补和热能分别核对。滑移取两侧
节点面内位移差，重新相交各自控制区，允许新邻居。双方均闭才按接触热阻处理，
随动中面改变两侧体热阻，未配准处保留原面开路热阻。热容位置及法向力配对固定，
无摩擦耗散、大滑移或碰撞。需单独加密时间、网格和模阶。

薄隙近似按局部与平均开度比的投影矩阵，对偶、奇阻抗作平方根和逆平方根
合同变换，足迹外仍用平均开度。保留横向混模，限小斜率、电薄层，未求精确楔缝
边缘场。gapN 按含有限引线的紧凑层序从零编号。随动参考面入射复功率波映到
径向磁场跳量的角谱，方位从 +x 向 +y 均分，含求积权，功率已计入侧漏；
相位以台架横向原点和 exp(−iωt) 为准，不含外部传播。

At 194 THz and 9 µW the synthetic example has 8, 1, 0, 0 closed pairs
and about 178.24, 168.93, 162.46, 148.64 nW mapped at 0, 0.2, 0.7,
4.7 µs. The bath is at 300 K and
the final peak temperature is 303.74 K. Subnanometre gaps test coupling
only. 合成冷却末时峰温 303.74 K，热浴 300 K。亚纳米空隙只用于联算测试，
未验证接近接触时的材料模型。

### Post-slide contact and edge returns / 滑移后接触与楔隙回扰

Run from a matching checkout after installation with OS Physics, SciPy,
NumPy and Shapely. Use one BLAS thread for these small matrices.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI tests/hybrid_slide.py
python -BI -c 'import json,os_photonics.hybrid_slide as m; print(json.dumps(m.example()))' |
  python -BI -m os_photonics.hybrid_slide
```

Use hybrid_slide.solve(**hybrid_slide.example()) for a synthetic 194 THz,
9 µW launch. Start with hybrid_wedge inputs and clamp every transverse
degree of freedom. Each disconnected solid from left to right takes one
bench [x,y] translation in offsets_nm. The offsets remain fixed during
cooling. The thermal window must cover all moved vertices. before_shift
and after_shift use the same cold H anchor at each frequency. Inspect
native_port_counts, native_order, min_cosines and other_guided before
using the retained S. An ambiguous or absent retained group, unstable
trial count or missing frequency cannot supply the drive. Check incomplete
and the uncovered incident power.

Overlay the two P1 triangle meshes separately at each stop. A linear
gap on each intersection attains its minimum at a vertex. The signed
barycentric row there is both the gap derivative and the load transfer.
The dual compliance may be singular. Check the original gaps after a
positive-eigenspace solve. A rigid penetration or unsupported equilibrium
returns unresolved_contact. Forces at redundant vertices need not be
unique. Closed means compression or separation within tolerance_m.
The common-footprint average sets the optical spacer length and its
barycentric dual tiles set local thickness and contact conductance.
A fully closed footprint removes the optical spacer. Overhang uses
the background thermal resistance. This small-slope approximation omits
lateral elastic freedom, friction, impact, stability of the moving mount
and exact edge currents.

In stop order give null or {amplitude:[real,imag],distance_nm:d} in
edge_returns. The reciprocal scalar load acts on the grazing radiation
of an open gap. With exp(-iωt), ρ = amplitude exp(2ik n d) for vacuum
k in rad/nm. The pole impedance factor is (1−ρ)/(1+ρ), and gap_ports
include the escaping factor sqrt(1−|ρ|²)/(1+ρ) referred to the gap.
This models a partial reflector with equal returns for opposite angles.
No returned energy is counted again as escape. A closed gap has no
radiation port. The time controller halves a proposed interval if any
endpoint temperature changes by more than max_step_K. Inspect rejected
and unresolved_step at max_halvings. This is a step-size heuristic.
It cannot certify event times or catch an interior excursion.

合成算例沿 +z 依次横移 0、82、−32 nm，两处交叠宽 168 和 136 nm。
各段固定横向自由度，滑移完成后再求法向接触和冷却。逐面求三角形交集，
用交集顶点的重心权重同时分配法向力、验算间隙。重复约束的反力分解
可能不唯一。以交叠域均隙和局部对偶片近似光学楔隙及热阻，域外用开路
背景热阻。未解摩擦、冲击、支座动态失稳或严格边缘电流。
按顺序给回扰的复磁场反射系数与单程距离，端口只计逸出功率。
用滑移前冷态各频磁场配准滑移后端口，另查未保留导模、缺频和截断。
按步内起止温差二分，超过次数或接触方程无可用平衡时返回未决。
步首冻结光热参数，无法保证捕捉步内所有开闭。
