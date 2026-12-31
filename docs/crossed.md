# Crossed rectangular gratings / 双周期矩形像素光栅

Run `node tests/crossed.cjs`. This independent layered solver uses
normal-component inverse Fourier rules along **both** lateral directions.
Compare with [lattice](lattice.md), which uses direct transverse convolution
for patterns varying in both axes. The following L-shaped cell is synthetic.

在仓库根目录运行上述测试。独立分层求解器沿两个横向方向分别对法向分量
使用逆傅里叶分解规则。可与双向图案采用直接横向卷积的 lattice 对照。
以下为合成 L 形单元。

```js
const solve = require('./os_photonics/crossed.cjs')
const input = {task:'crossed',wavelength_nm:600,period_nm:500,period_y_nm:435,
  angle_deg:19,azimuth_deg:31,thickness_nm:80,harmonics:1,
  indices:[[1,2.4,1],[1,2.4,2.4],[1,1,1]]}
const result = solve(input)
const spec = result.orders.find(o=>o.m===0 && o.n===0 && o.side==='T')
console.log(result.R,spec.jones[0][1],result.minimum_loss)
```

## Coordinates and response / 坐标与响应

Lengths in nm. Use vacuum wavelength, exp(−iωt), propagation toward +z,
incident_n and substrate_n real positive (both default one). angle_deg is
signed from +z with magnitude below 90°, azimuth_deg from +x toward +y,
both default zero. period_nm is along x, period_y_nm defaults to the same
value. Rectangular indices[y][x] in increasing y,x order tile the centered
cell with equal pixels (up to 128 per axis). Values are real n or [n,k]
for n+ik, n>0 and k≥0. Optional shift_x_nm and shift_y_nm translate the
material, leaving the phase origin fixed. Each pixel extends through
thickness_nm. Assume isotropic nonmagnetic material at one frequency.

长度用 nm，真空波长，exp(−iωt)，沿 +z 传播。两端折射率为正实数，
默认 1。angle_deg 从 +z 起有符号计，绝对值小于 90°。azimuth_deg 从
+x 朝 +y，两角默认零。y 周期默认同 x 周期。矩形 indices[y][x] 按 y、x
递增方向等分居中单元，每轴至多 128 像素。每项为 n 或 [n,k]，表示
n+ik，n>0、k≥0。可选材料平移不改变相位原点。单层内像素贯穿厚度，
单频、各向同性、非磁性。

Propagating orders (m,n) add 2π(m/Px,n/Py) to the incident lateral
wavevector. Use [vectororders](vectororders.md) power-wave Jones bases.
The returned s axis is perpendicular to the lateral wavevector and chosen
in the incident s hemisphere (incident s at normal output). p = s × direction
also for reflection. Each [real,imaginary] entry maps an incident column
p,s to an outgoing row p,s. The phase origin is x=y=0 at the first surface
for incidence/reflection, last surface for transmission. R,T,A are separate
unit p,s inputs. For a unit coherent vector v the order power is ‖Jv‖².
loss = I − Σ J†J gives the net deficit v† loss v, including numerical error.
minimum_loss is its smaller eigenvalue. Keep small signed roundoff.
Use the optional nearfield calculation below to evaluate dissipation.

传播级 (m,n) 在入射横向波矢上增加 2π(m/Px,n/Py)。采用 vectororders
功率波 Jones 约定，s 垂直于横向波矢并朝向入射 s 所在半球，法向出射
沿用入射 s。反射也取 p = s × 方向。矩阵按出射行、入射列排 p,s，
复数为 [实部,虚部]。参考点为 x=y=0，入射、反射取首面，透射取末面。
R,T,A 对应纯 p 和纯 s 入射。单位相干向量 v 的各级功率为 ‖Jv‖²，
总缺额为 v† loss v，含数值误差。minimum_loss 是 loss 的较小特征值。
保留微小带符号舍入差。局部耗散可用下述 nearfield 选项核验。

## Discretization / 离散方法

At fixed y build the truncated x convolution of 1/ε, invert the matrix
and Fourier integrate that matrix in y. This gives the operator for εEx,
whose normal displacement is continuous at vertical x walls. Exchange
x and y for εEy. Use direct convolution for εEz. Pixel integrals are
analytic. Couple all orders in the transverse Maxwell system for
[Ex,Ey,Z₀Hy,−Z₀Hx]. A short diagonal [2/2] Padé propagator gives the
sum and difference of transmission and reflection in identical auxiliary
ports. Double by scattering composition and terminate in the outgoing
admittances, including evanescent modes. Vary extra_doublings from 0
(default) to 4 to test axial step sensitivity separately.

固定 y 后对 1/ε 的 x 截断卷积矩阵求逆，再沿 y 对矩阵做傅里叶积分，
得到 εEx 算子，利用 x 方向界面的法向电位移连续性。交换 x、y 得
εEy 算子。εEz 用直接卷积。像素积分解析计算。以横向 Maxwell 方程
耦合全部谐波，用短段 [2/2] Padé 传播求对称辅助端口的透反射和差，
再级联倍增并接入含倏逝模的出射导纳。extra_doublings 可由默认 0
增至 4 来单独检查轴向步长敏感性。

Use |m|,|n| ≤ H = harmonics, 1–4 (default 1). Dense arithmetic scales
as (2H+1)⁶ per doubling. Grazing and incomplete propagating order sets
are rejected. Finite truncation can still miss resonances and corner
fields. Check H before interpreting conversion. For the L example:

截断范围 |m|,|n| ≤ H，H 为 1 至 4，默认 1。每次倍增计算量随
(2H+1)⁶ 增长。拒绝掠射和遗漏传播级。有限阶仍可能漏掉共振及角点场。
解释偏振转换前须检查 H。上例结果如下。

| H | R(p) | R(s) | t_ps (0,0) |
|---|---:|---:|---|
| 1 | 0.21875 | 0.12497 | 0.04453 + 0.01182i |
| 2 | 0.26437 | 0.14210 | 0.03932 + 0.02881i |
| 3 | 0.28511 | 0.14450 | 0.03574 + 0.03792i |

## Independent checks / 独立核验

For indices [[1,3],[3,1]] at normal incidence, take period 4 nm,
thickness 90 nm and wavelength 600 nm. In the electrostatic limit,
rotating the curl-free electric and divergence-free displacement fields
by a quarter turn and exchanging them maps ε to 1/ε. Multiplication
by ε₁ε₂ then exchanges the two phases. The checkerboard is invariant
under that exchange up to translation and has isotropic in-plane response.
Thus ε_eff² = ε₁ε₂ and the limiting slab index is √3. Independent film
recursion gives R = 0.24929. At this small finite period, lattice with
H=1 and 48 slices gives 0.33401. Crossed rules at H=1,2,3 give
0.20811, 0.22097, 0.22951. This narrows the discrepancy for this example.
The static limit does not quantify all finite-period or truncation errors.

法向入射棋盘 indices=[[1,3],[3,1]]，周期 4 nm，厚 90 nm，波长 600 nm。
静电极限下无旋电场和无散电位移旋转 90° 并交换，可将 ε 变为 1/ε，
再乘 ε₁ε₂ 对应两相互换。棋盘互换两相仅相当于平移，且面内等效响应
各向同性，故 ε_eff² = ε₁ε₂，极限均匀膜折射率为 √3。独立膜系递推
给出 R = 0.24929。小而有限的周期下，lattice 一阶 48 片得到 0.33401，
本算法一至三阶依次得到 0.20811、0.22097、0.22951。此例缩小了与
极限解的偏差，静电极限无法量化所有有限周期和截断误差。

Tests also check conical stripe reduction, signed reciprocity and a shifted
lossy pattern rotated by 90° with both periods exchanged. No measured data.
另核验锥形条纹退化、互易符号，以及错位有损图案旋转并交换两周期。
无实测数据。

## Local dissipation and truncation / 局部耗散与截断

Use the same L pattern with synthetic loss. This example requests
the optional H=1 to H=2 comparison. Omitting compare_harmonics runs
only the chosen basis. 原 L 图案加入合成损耗。下例选择一阶与二阶对照。
省略 compare_harmonics 则只计算指定阶数。

```js
const ridge = [2.4,0.1]
const device = {...input,indices:[[1,ridge,1],[1,ridge,ridge],[1,1,1]]}
const local = solve({...device,nearfield:{
  source:'synthetic',incident_W_m2:1000,jones:[1,0],
  probes:[{x_nm:80,y_nm:-68},{x_nm:0,y_nm:0}],
  subpixels:4,z_intervals:8,compare_harmonics:2
}}).nearfield
console.log(local.volume_A,local.operator_A,local.flux_A)
console.log(local.pixel_W,local.planes[4].points,local.refinement.change[4])
```

Specify source and positive irradiance I perpendicular to the incident
beam. Use a unit complex [p,s] vector jones (default pure p). For period
area S in m², incident_cell_W = I S cos θ. Each internal plane includes
Cartesian complex peak E_V_m, H_A_m and generation_W_m3 at each probe
in order. The entrance is z=0. y follows +y, including the full incident
Bloch phase. The returned pixel_xy is zero based. pixel_A[y][x] and
pixel_W[y][x] integrate all depths in the original, possibly shifted
material pixel, using periodic continuation across the cell seam.

填写来源以及垂直光束截面的正辐照度 I。jones 为单位复向量 [p,s]，
默认纯 p。周期面积 S 用 m²，单元入射功率为 I S cos θ。每个内部平面
按探针顺序输出笛卡尔复峰值 E、H 和体热源密度。入口为 z=0，横向保留
完整 Bloch 相位。pixel_xy 从零开始。pixel_A[y][x] 和 pixel_W[y][x]
按原图案材料像素对全深度积分，平移跨越周期边界时采用周期延拓。

At a pixel edge choose x_side or y_side ('-' for smaller coordinate,
'+' for larger). Apply the inverse-rule matrix of the actual row to Ex
and the actual column to Ey to synthesize Dx and Dy, then divide by the
local permittivity. The normal displacement trace is shared across each
corresponding wall. Tangential components after this reconstruction can
still differ at finite truncation. Intersections of grid edges are rejected,
even where adjoining pixels match. nearest_grid_corner_nm measures distance
to grid vertices, which need not all be material corners. Do not infer
pointwise convergence at a singularity.

像素边上须用 x_side 或 y_side 选侧，'-' 取坐标较小侧，'+' 取较大侧。
对 Ex 使用所在行、Ey 使用所在列的逆规则矩阵，合成 Dx、Dy 后除以当地
介电常数。对应界面法向电位移连续，有限截断下重建切向分量仍可能存在
差异。拒绝网格边的交点，即便相邻材料相同。nearest_grid_corner_nm
给出到网格顶点的最近距离，网格顶点未必都是材料角点。不可据此断言
奇点处的逐点收敛。

Three estimates share the same truncated solution. flux_A projects the
original port deficit onto jones. operator_A integrates Im(E†D) in the
retained basis with component-specific constitutive matrices. volume_A
uses the real-space SI density ωε₀ Im(εᵣ)|E|²/2, sampled at subpixel
midpoints. Neither deposition calculation uses output powers. Each error
subtracts flux_A. Both depth integrals use composite Simpson and fields
recovered through a separate terminated scattering sweep. load_error
compares the input reflection operators. xy_change and z_change subtract
the respective half-density integrals from volume_A.

三种估计使用同一截断解。flux_A 将原端口功率缺额投影到 jones。
operator_A 用各分量本构矩阵，在保留基内对 Im(E†D) 积分。
volume_A 对真实空间的局部体热源进行子像素中点积分。两种耗散计算
均不使用出射功率。各自误差为相应估计减 flux_A。通过单独的散射级联
恢复场，两种深度积分都用复合辛普森法。load_error 比较入口反射算子。
xy_change 和 z_change 为 volume_A 减相应方向半分辨率积分。

| H | subpixels | z_intervals | volume_A | operator_A | flux_A |
|---|---|---|---|---|---|
| 1 | 4 | 8 | 0.10153148 | 0.10075824 | 0.10075640 |
| 1 | 8 | 16 | 0.10094845 | 0.10075651 | 0.10075640 |
| 2 | 4 | 8 | 0.14125405 | 0.14012768 | 0.14012426 |

At z=40 nm the first probe lies 5.60 nm from a corner. Its heating
changes from 7.901×10⁹ to 1.091×10¹⁰ W/m³ with H. refinement reports
fine-minus-coarse pixel and probe deposition changes, absolute field
difference norms and the sum of absolute pixel changes. The local
example remains unresolved despite small operator_error.

在 z=40 nm，第一个探针距角点 5.60 nm。谐波加密后热源密度由
7.901×10⁹ 变为 1.091×10¹⁰ W/m³。refinement 报告加密后减原网格的
像素与探针热源变化、矢量场差的模和各像素绝对变化之和。尽管算子
耗散误差较小，该局部例子仍未收敛。

Nearfield limits are H=1 or 2, up to 32 probes, even subpixels p=2..32
per pixel axis (default 4) and z_intervals z=4..64 divisible by four
(default 8). For N=(2H+1)² and M input pixels require (z+1) M p² N
≤ 1500000 and z N³ ≤ 200000 on both grids.
近场限一阶或二阶，至多 32 探针。每像素每轴子分数为 2 至 32 的偶数
（默认 4），深度区间数为 4 至 64 的 4 的倍数（默认 8）。两组网格均
须满足上述联合作业预算。

## Doubly periodic thermal volume / 双周期热源

Set nearfield.volume to `{"origin_m":[0,0,0],"atol":0.004}` to receive
nearfield.heat. origin_m locates the optical (0,0,0) in bench meters.
The grid starts half a period before the pattern center along both axes.
The center includes shift_x_nm and shift_y_nm reduced by signed remainder.
Depth starts at the incident plane. Each material pixel uses subpixels²
midpoint cells. One depth cell spans two consecutive Simpson intervals,
sharing boundary weights. Power density uses SI, x varies fastest.
shift_z_m is the mapped heat centroid minus its original quadrature value.

atol gates the maximum absolute fraction among volume_error,
operator_error, xy_change and z_change. The gate does not bound harmonic
truncation. An unresolved result omits the grid. Compare harmonics
explicitly even if this test passes. The returned volume always belongs
to the requested base grid.

[联算](../examples/crossed_heat.py) 使用 periodic_tile 将两个周期方向的
对应边以导热系数乘截面积除以中心间距相连，背面定温。验证同时平移
一行一列的温度场及前表面平均温升。示例采用均匀导热率。光学谐波从
一阶到二阶时总热功率从约 2.09 变为 2.90 μW，不能据此给出可靠热点预测。

## Finite-area absorption / 有限面积吸收

Use the lossy L device above. The following rectangular partition covers
one period on each axis and crosses a material corner without evaluating
the field at that corner. 以下例子沿用有损 L 图案。分区覆盖各轴一个周期，
跨越材料角点，不在角点取场值。

```js
const partition = {x_nm:[-250,60,110,250],y_nm:[-217.5,-95,-45,217.5]}
const regions = solve({...device,nearfield:{source:'synthetic',incident_W_m2:1000,
  partition,subpixels:4,z_intervals:8,compare_harmonics:2}}).nearfield
console.log(regions.partition.power_W[1][1],regions.partition.xy_error.delta[1][1])
console.log(regions.refinement.partition.harmonic_change)
```

Specify 2–65 strictly increasing edges per axis in optical coordinates.
Each edge vector must span one period. The origin is arbitrary within
100 periods and the minimum bin width must exceed 10⁻¹⁰ periods.
The partition stays fixed in space when the material translates. Split
bins at every material pixel boundary including wrapped seams. For M split
rectangles require M (z_intervals+1) (2H+1)⁴ ≤ 4×10⁶ on each grid.

每轴给出 2 至 65 个严格递增的光学坐标边界值，首末相差一个周期。
各边界距原点至多 100 个周期，最小分区宽度须超过 10⁻¹⁰ 个周期。
材料平移时分区仍固定在空间中。按材料像素边界及周期接缝分片。
若分片后矩形数为 M，各网格须满足上式预算。

Within each piece the electric components are finite Fourier series.
For the x factor of an intensity cross term with order difference m,
fractional width b and center c, use

    b sinc(π m b) exp(i 2π m c),   sinc(t) = sin(t)/t.

Multiply by the corresponding y factor and sum the complex pair products.
The common incident phase cancels. This integrates the reconstructed
intensity analytically in x,y at the retained H. Use Simpson integration
through the full depth. Matrices are indexed [y bin][x bin]. A divides
each region's absorbed power by incident power on the **whole cell**.
power_W is the regional power. sampled_A clips the piecewise-constant
subpixel heat representation by overlap area, also when volume is omitted.
The existing volume export and acceptance gate stay unchanged.

各分片内部为有限傅里叶级数。强度交叉项的 x 向积分按上式计算，
m 为阶次差，b 和 c 分别为宽度与中心坐标除以周期。再乘对应 y 因子，
对复系数对求和。共同的入射相位抵消。给定 H 时横向解析积分重建强度，
沿全深度使用辛普森积分。矩阵按 [y 区间][x 区间] 排列。A 为分区
吸收功率除以**全单元**入射功率。power_W 为分区吸收瓦数。sampled_A
按面积裁切分片常值子网格热源，未要求导出体网格时也计算。已有体网格
导出与门槛保持不变。

Each comparison gives signed delta, summed absolute error l1 and largest
absolute error max. xy_error is sampled_A minus A. z_change subtracts
A evaluated on every other depth plane. refinement.partition repeats
the audit at higher H and adds harmonic_change (higher A minus lower A).
operator_error and sample_error are partition sums minus operator_A
and volume_A respectively. Agreement checks consistency of the same
truncated fields. None of these differences bounds the exact solution.

各项比较给出有符号差 delta、绝对差之和 l1 及最大绝对差 max。
xy_error 为 sampled_A 减 A，z_change 为 A 减深度隔点积分值。
refinement.partition 在高阶复算并给出 harmonic_change，即高阶 A 减
低阶 A。operator_error、sample_error 分别为两类分区和减 operator_A、
volume_A。吻合仅检查同一截断场下的一致性，不能界定真实解误差。

The central 50 × 50 nm region covers 1900 nm² of absorbing material.
At H=1 its A is 0.00420768 (8.6531×10⁻¹³ W). The midpoint clipping
difference is +8.58×10⁻⁵ and the depth change is −1.53×10⁻⁶.
H=2 gives 0.00603233. This region is still unresolved. Tests compare
the small-extinction slope against the illuminated area in vacuum and
independently integrate the exported SI grid.

中央 50 × 50 nm 区域覆盖 1900 nm² 吸收材料。一阶 A 为 0.00420768
（8.6531×10⁻¹³ W），中点热源裁切差 +8.58×10⁻⁵，深度变化 −1.53×10⁻⁶。
二阶 A 为 0.00603233。该区域仍未收敛。测试以真空入射的几何覆盖面积
检验弱消光极限的斜率，另独立积分导出的 SI 体网格。

## Transverse finite-difference check / 横向差分对照

Use the previous lossy L device. Keep the original harmonics for the
Fourier solution. staggered_grid adds a second transverse model with
independent x,y cell counts. It shares the axial Padé propagation,
termination algebra and port power deficit. It does not produce a second
thermal grid. 以下沿用有损 L 形器件。原谐波求解保留，另用独立网格离散
横向算子。两者共享轴向 Padé 传播、边界匹配和端口功率缺额。差分对照
不再另行导出热网格。

```js
for (const [harmonics,N] of [[1,3],[2,6]]) {
  const r = solve({...device,harmonics,staggered_grid:[N,N]})
  console.log(r.A,r.staggered.A,r.staggered.power_delta,
    r.staggered.max_direction_change,r.staggered.max_jones_change)
}
```

Specify positive integers [Nx,Ny], multiples of the corresponding pixel
counts, with Nx Ny ≤ 36. The grid translates with the material. The
staggered electric components Ex, Ey and Ez occupy (center,edge),
(edge,center) and (edge,edge) respectively. Average permittivity at each
site over its adjacent half cells before inversion. Transform this
finite-difference system to its complete discrete Bloch basis. The
dimensionless curl symbol for each transverse component u = k/k₀ at
spacing h is λ sin(π h u/λ)/(π h). Both the layer and exterior use this
symbol. Thus directions are discrete modal directions.

Nx、Ny 为正整数，分别是横向像素数的整数倍，乘积不超过 36。网格跟随
材料平移。Ex、Ey、Ez 依次位于（格心，边）、（边，格心）、（边，边）。
对相邻半格的介电常数先平均再求逆。把差分系统变换到完整离散 Bloch
基。横向无量纲波矢分量 u 按上式取差分符号，h 为网距。内外均用同一
差分符号，返回的传播方向为离散模态方向。

The two calculations must cover the same propagating orders. Incidence
outside grid Nyquist limits, missed orders and cutoff are rejected.
power_delta is staggered minus Fourier. direction_change is the Euclidean
distance between outgoing unit vectors. jones_change is the Frobenius
difference in local coordinates after aligning the simultaneous p,s sign
using comparison_sign. The returned Jones matrix itself uses its own axes.
This discrepancy includes modal direction, basis and material errors.
Inspect both sets of directions before comparing polarization. No automatic
grid-convergence threshold is implied.

两解须覆盖相同传播级。入射超出网格奈奎斯特范围、漏级、截止均拒绝。
power_delta 为交错网格减傅里叶解。direction_change 为出射单位向量的
欧氏距离。jones_change 用 comparison_sign 同时对齐 p,s 符号后计算局域
矩阵的 Frobenius 差。返回矩阵本身仍用各自基底。差异包含模态方向、
偏振基底及材料离散影响。比较偏振前须检查两解方向，无自动收敛判定。

| H | Grid / 网格 | Fourier A(p,s) | Staggered A(p,s) | max direction change |
|---|---|---|---|---|
| 1 | 3 × 3 | 0.10076, 0.05368 | 0.11294, 0.14344 | 0.21117 |
| 2 | 6 × 6 | 0.14012, 0.07084 | 0.30177, 0.12324 | 0.06360 |

The high-index L remains unresolved. The smaller directional error does
not establish absorption accuracy. The tests use a more discriminating
interface limit. For equal-width stripes of indices 1 and 3
at 8 nm period and 600 nm wavelength, normal D continuity gives effective
εx = 1.8 and tangential E continuity gives εy = 5. At 90 nm thickness the
independent film limit predicts R = 0.07476 and 0.37142. A 4 × 1 grid
gives 0.07588 and 0.37145, distinguishing the two interface treatments.
A separate conducting TM stripe compares to the fully discrete
[harmonic](harmonic.md) block solver. Halving spacing from 30 to 15 nm
reduces the reflected complex amplitude discrepancy from 0.02193 to
0.00479, including the opposite reflected p sign of tangential Ex.

高折射率 L 形结构尚未收敛。方向误差变小不能证明吸收准确。测试另用
更敏感的界面极限。折射率 1、3 各占一半的条纹周期为 8 nm，波长
600 nm。法向 D 连续给出有效 εx=1.8，切向 E 连续给出 εy=5。厚度
90 nm 时独立膜系极限反射率为 0.07476 和 0.37142，4 × 1 格得到
0.07588 和 0.37145，能区分两种界面处理。另与全离散 harmonic 分块
求解器比较有电导的 TM 条纹，按切向 Ex 反射 p 反号转换后，网距从
30 减到 15 nm，反射复振幅差由 0.02193 降至 0.00479。

## Fourth-order transverse curl / 四阶横向旋度

Use `node tests/crossed.cjs --stencil-receiver` to run only this study.
The default tests skip these detector comparisons. This revisits the
[common detector example](crossedlines.md#common-detector-under-harmonic-refinement--共用探测器的谐波对照)
with the same geometry, calibration and optical input.

仅运行本对照请使用 `node tests/crossed.cjs --stencil-receiver`。
默认测试跳过该组计算。样例沿用 crossedlines 共用探测器对照中的
几何、标定和入射参数。安装后也可逐点复算：

```python
from os_photonics import solve
for order in (2, 4):
    q = dict(task="crossed", wavelength_nm=515, period_nm=720, period_y_nm=480,
             thickness_nm=90, indices=[[2.3, 1], [1, 1]],
             receiver=dict(axis=[0, 0, 1], na=0.70),
             staggered_grid=[6, 6], staggered_order=order)
    r = solve(q)["result"]
    print(r["staggered"]["max_direction_change"], r["receiver"]["staggered"]["switches"])
```

Set staggered_order to 2 (default) or 4 with staggered_grid.
For a scalar sample f, define D_h f = [f(h/2)−f(−h/2)]/h.
The alternative (9D_h−D_3h)/8 cancels the leading second-order
truncation term. If u is the dimensionless transverse momentum and
h the spacing, multiply the original curl symbol by
1 + sin²(π h u / λ)/6. Both transverse curls and exterior admittances
use the chosen symbol. staggered.curl_order reports it. staggered_audit
also uses it on the discrete curl branch. The grid limits, dielectric
site averages and axial Padé approximation are unchanged. Fourth order
applies only to the derivative on smooth fields. Pixel discontinuities
and missing high spatial frequencies can still dominate power errors.

staggered_grid 可搭配 staggered_order=2（默认）或 4。D_h 是相距 h 的
两点中心差分。(9D_h−D_3h)/8 消去二阶截断项，等价于原离散旋度符号
乘以上述因子。两个横向旋度、外侧导纳和交错对照的离散旋度分支使用
相同符号。staggered.curl_order 返回阶数。网格上限、介电常数节点平均
及轴向帕德近似不变。四阶仅指光滑场的导数精度。像素跳变与缺失的高
空间频率仍会影响功率。

**Two different apertures.** At 515 nm and normal incidence the true
first x orders have |sin θ| = 515/720 ≈ 0.7153. The 6×6 second-order
model places both inside NA 0.70. Fourth order restores their exclusion.
On 4×6 at 515 nm, the second-order stencil opens a spurious propagation
channel. Fourth order restores the continuum propagation set there,
but this coarse x grid still switches two orders at NA 0.70.

The table uses the narrower NA 0.30, which passes only zero order in all
listed cases. The maximum direction error is the Euclidean distance
between corresponding unit directions at 515 nm. Rates include 515 nm
at 1 µW and 585 nm at 2.85 µW, unpolarized. QE intervals [0.15,0.17]
and [0.80,0.82] at 500 and 600 nm are interpolated linearly.

**两个不同孔径。** 515 nm 正入射的 x 方向正负一级满足 |sin θ|≈0.7153。
6×6 二阶模型把两级都错误地收入 NA 0.70 内，四阶恢复正确排除。
4×6 二阶在 515 nm 多出传播级，四阶恢复正确的传播级集合，但这个较粗
的 x 网格仍会在 NA 0.70 时误收两个级次。

下表改用 NA 0.30，各行都只接收零级。最大方向差为 515 nm 下对应单位
方向向量之差的欧氏范数。两条非偏振谱线分别为 515 nm、1 µW 和
585 nm、2.85 µW。量子效率在 500 nm 和 600 nm 两处的区间分别是
[0.15,0.17] 和 [0.80,0.82]，区间内按波长线性插值。

| Grid / 网格 | Curl / 阶数 | Max direction error / 最大方向差 | Rate / 电子率 (10¹²/s) |
|---|---:|---:|---:|
| 6×6 | 2 | 0.04510 | 3.657–3.792 |
| 6×6 | 4 | 0.00539 | 3.925–4.068 |
| 6×4 | 4 | 0.00539 | 4.410–4.555 |
| 4×6 | 4 | 0.02492 | 3.952–4.094 |
| 4×8 | 4 | 0.02492 | 4.061–4.207 |

At fixed Nx=6, changing Ny from 4 to 6 preserves the direction error
yet reverses the decision at 4.4×10¹² electrons/s. The held 4×8 check
also falls below that minimum. No asymptotic convergence or acceptance
claim follows. The optional test differentiates a Fourier wave directly
on half-cell sites and checks a tilted absorbing slab against film.
At other periods and incidence angles, repeat the actual order-set and
pupil tests.

固定 Nx=6，Ny 从 4 改为 6 时方向差不变，但每秒 4.4×10¹² 个电子的
门槛判定翻转。留出的 4×8 对照也低于门槛。不能据此认定收敛或通过
验收。可选测试还在半格位置对傅里叶波直接差分，并用 film 对照斜入射
吸收层。其他周期和入射方向应重新检查传播级与孔径归属。

## First evanescent orders and material sampling / 第一倏逝级与介电采样

Run only this comparison with `node tests/crossed.cjs --evanescent-receiver`.
The default suite skips it. It uses the two wavelengths, powers and
QE intervals above, with NA 0.30. The opt-in control holds Nx=4 and
changes the treatment of y in two separate ways.

仅运行本对照请用 `node tests/crossed.cjs --evanescent-receiver`。
默认测试跳过该项。沿用上节两条谱线、功率和量子效率区间，NA 为
0.30，固定 Nx=4。以下两项干预可分别选择。

```python
from os_photonics import solve
q = dict(task="crossed", wavelength_nm=515, period_nm=720, period_y_nm=480,
         thickness_nm=90, indices=[[2.3, 1], [1, 1]],
         staggered_grid=[4, 4], staggered_order=4)
for count in (4, 6):
    for exact in (False, True):
        q["staggered_probe"] = dict(axis="y", material_count=count, exact_first=exact)
        r = solve(q)["result"]["staggered"]
        zero = next(o for o in r["orders"] if o["side"] == "T" and o["m"] == o["n"] == 0)
        print(count, exact, sum(zero["power"])/2, r["probe"])
```

- For axis y, exact_first replaces the discrete y derivative symbol for
  n=±1 by ±λ/Py in units of k₀, for every m. It changes the Maxwell
  operator inside the pattern and both exterior admittances together.
  It leaves other y harmonics and all x symbols unchanged. For (0,±1)
  the continuum exterior amplitude decay constant in a medium of
  index N is 2π √(1/Py²−N²/λ²). The two decay arrays report front and
  rear values in nm⁻¹. They do not describe modes inside the patterned
  material. At 515 nm in air Ny=4 gives 0.003762 nm⁻¹ versus 0.004743
  nm⁻¹ from the analytic formula.
- material_count changes the number of dielectric sites along the
  selected axis, projecting the sampled material onto the same retained
  Fourier orders. It does not change their derivative or support.
  Default to the corresponding grid count. Use an integer from that
  count to 128 aligned to the pixels. For x exchange m and n, Px and Py.
- Require one layer, normal incidence and at least three sites along
  that axis. Both first orders must be evanescent in both exterior media
  before and after correction. Do not combine with staggered_audit.
  This hybrid operator is a diagnostic. Increasing material samples
  changes averaging and aliasing together. Even support retains only one
  sign of the Nyquist bin. The correction cannot remove all such errors.

选择 y 轴时，exact_first 仅替换 n=±1 的 y 向导数符号，对所有 m 都改为
以 k₀ 归一的 ±λ/Py。图案内麦克斯韦算子和两外侧导纳同步更新，其他 y
谐波及 x 符号保持原值。对 (0,±1) 级，上式给出外介质折射率 N 下的
连续振幅衰减常数。两组衰减数组按前侧、后侧排列，单位 nm⁻¹，不代表
图案内部的模。515 nm 空气中 Ny=4 对应 0.003762 nm⁻¹，解析值为
0.004743 nm⁻¹。

material_count 只改指定轴的介电采样点数，投影到相同的傅里叶级次，
不改变导数或截断。默认与该轴网格点数相同，可取从网格点数到 128
的整数，须对齐像素。x 轴对应交换 m、n 和 Px、Py。仅用于单层正入射，
所选轴至少三格，第一对级次在两侧外介质修正前后均须倏逝。不能同时
使用 staggered_audit。此混合算子用于诊断。增加介电节点同时改变平均与
混叠行为，偶数截断只保留奈奎斯特端点的一种符号，修正无法消除全部误差。

| Ny | Sites / 节点 | First exact / 修正 | T₀ 515 nm | T₀ 585 nm | Rate / 电子率 (10¹²/s) |
|---:|---:|:---:|---:|---:|---:|
| 4 | 4 | no | 0.49619 | 0.79385 | 4.999–5.158 |
| 4 | 4 | yes | 0.84432 | 0.62046 | 4.200–4.348 |
| 4 | 6 | no | 0.57489 | 0.66685 | 4.301–4.443 |
| 4 | 6 | yes | 0.88079 | 0.56416 | 3.892–4.032 |
| 6 | 6 | yes | 0.90119 | 0.57934 | 3.994–4.138 |
| 8 | 8 | yes | 0.87508 | 0.59549 | 4.073–4.218 |

T₀ is the unpolarized zero-order transmittance. At 515 nm the first
correction changes T₀ by +0.34813 versus +0.07869 for sites alone.
At 585 nm the changes are −0.17339 and −0.12700. The interaction
(both − first − sites + baseline) is −0.04222 and +0.07070 respectively.
The remaining Ny=4 to 6 change with six sites and first-order correction
includes both extra harmonics and different higher derivative symbols.
For both lines, correcting the first pair alone reduces the distance
from the held Ny=8 result by more than fourfold. This holdout shares the
correction. It indicates sensitivity to Ny, not a known exact solution.
The rate remains unresolved. Tests also transpose the geometry and
probe axis and compare decay against the independent exterior formula.

T₀ 是非偏振零级透射率。515 nm 时，单独修正第一对级次使 T₀ 增加
0.34813，单独增加介电节点使其增加 0.07869。585 nm 的对应变化为
−0.17339 和 −0.12700。交互项（两项同时改变减去两种单项结果再加
基准）依次为 −0.04222 和 +0.07070。修正第一对级次、固定六个介电
节点后，Ny 从 4 到 6 的变化仍包含新增谐波及高阶导数符号变化。
两条线单独修正第一对级次后，与留出的 Ny=8 结果的差距均缩小到原来
四分之一以下。留出值共用同一修正，只能说明 Ny 敏感性，电子率仍未收敛。
测试还交换几何与探测轴，并用外介质解析公式核验衰减常数。

## Thin slab mirror control / 薄层镜面对称对照

Run `node tests/crossed.cjs --mirror-receiver` separately. This synthetic
NA 0.30 axial receiver admits only transmission order (0,0) at both lines.
It uses the preceding source powers and QE intervals. To reproduce H=5
from the installed package, run

单独运行上述可选检验。合成轴向接收器 NA 为 0.30，两条谱线都只收透射
零级，功率与量子效率区间沿用上例。安装后可用下列代码复算 H=5。

```python
from os_photonics import solve
rate = [0., 0.]
for w, power_uW in [(515, 1), (585, 2.85)]:
    q = dict(task="crossed", wavelength_nm=w, period_nm=720, period_y_nm=480,
             thickness_nm=90, indices=[[2.3, 1], [1, 1]], mirror_harmonics=5)
    t = solve(q)["result"]["mirror"]["T0_unpolarized"]
    print(w, t)
    for j, qe in enumerate([.15, .17]):
        rate[j] += power_uW * w * 1e-15 * t * (qe + .0065*(w-500)) / (6.62607015e-34 * 299792458)
print(rate)
```

| H | Block / 块维数 | T₀ 515 nm | T₀ 585 nm | Rate / 电子率 (10¹²/s) |
|---|---|---|---|---|
| 1 | 5 | 0.51658 | 0.70645 | 4.497–4.642 |
| 2 | 13 | 0.70215 | 0.64130 | 4.232–4.376 |
| 3 | 25 | 0.75578 | 0.63647 | 4.238–4.384 |
| 4 | 41 | 0.76592 | 0.63222 | 4.219–4.365 |
| 5 | 61 | 0.77196 | 0.63061 | 4.214–4.359 |

H=2→3 moves the lower rate by just 0.14% because the line contributions
change by +34.41 and −28.51 billion electrons/s. H=2 through 5 and the
previous corrected Ny=8 finite difference case all miss 4.4×10¹²/s.
Yet H=5 differs from that case by −0.10312 and +0.03512 in line power
fraction. The decision agrees here, but neither the line errors nor the
continuum decision are bounded by the last H increment.

H=2 到 3 时，两条谱线对下限的贡献分别变化 +344.1、−285.1 亿电子/秒，
合计仅变 0.14%。H=2 至 5 及上节修正后的 Ny=8 差分结果都未达到
4.4×10¹²/s。H=5 与该差分结果的分谱功率占比仍差 −0.10312、+0.03512。
最后两阶的差不能界定谱线误差或保证连续问题的判定。

Set integer `mirror_harmonics` from nominal H to 5, alone. The ordinary
output remains at nominal H, which must cover all propagating orders.
Use one lossless flat profile with x and y pixel mirrors, zero incidence
and azimuth, identical exterior indices and default crossed factorization.
After translating to the mirror axes, the driven tangential component is
even in both axes and the other is odd in both. A normalized sign sum over
each orbit reduces each Maxwell block to (H+1)²+H² per polarization.
A direct Taylor expansion from the axial midpoint matches even and odd
solutions to the two ports. This changes axial propagation independently
of the usual doubling algorithm while sharing transverse Fourier operators.
Reject growing or unresolved series, large port residuals or flux defects.
Use only for thin layers away from grazing and ill-conditioned resonances.

`mirror_harmonics` 单独设置为常规 H 至 5 的整数。原输出仍按常规 H
计算，须覆盖所有传播级。限单个无损平层、两个方向都有像素镜面对称、
正入射、零方位角、两端相同介质和默认 crossed 分解。平移到对称轴后，
受驱切向分量双偶，另一个分量双奇。按符号归一合并对称级次，每个偏振
的块维数降至 (H+1)²+H²。沿厚度从中面作泰勒展开，以奇偶解匹配两端，
独立于常规倍增算法，横向算子仍共用。级数增长过大、未收敛、端口残差
或通量偏差过大时拒绝。限薄层，避开掠射和病态共振。

In `mirror.channels`, p and s have zero-order complex `r,t` at the two
slab faces in the usual local basis (reflected p points toward −x).
Translation leaves these coefficients invariant. R,T sum all open orders,
T0 is zero-order transmitted power fraction. The optional test compares
the complex coefficients and total powers at H=1,2 and checks a uniform
film. `port_residual` is the maximum port equation residual divided by
the exterior index.

`mirror.channels` 中 p、s 的复数 `r,t` 为前后表面局部基底下的零级振幅
（反射 p 朝 −x），不受平移影响。R、T 汇总所有传播级，T0 为透射零级
功率占比。可选测试对比 H=1、2 的复振幅及总功率，另核验均匀膜。
`port_residual` 为端口方程最大残差除以外部折射率。

## Transverse edge elements / 横向边元

Run `node tests/crossed.cjs --edge-receiver` separately. In the preceding
Python example replace `mirror_harmonics=5` with
`mirror_elements=dict(size=12, consistent=0.5)`. Read
`solve(q)["result"]["mirror"]["channels"]` for the p and s values of
`T0`. Keep the same axial NA, flux convention, illumination and QE.

单独运行上述可选检验。沿用上节 Python 例子的轴向 NA、功率定义、光源和
量子效率，把 `mirror_harmonics=5` 换成
`mirror_elements=dict(size=12, consistent=0.5)`，取
`solve(q)["result"]["mirror"]["channels"]` 中 p、s 各自的 `T0`。

| N | β | 515 nm p | 515 nm s | 515 nm mean / 均值 | 585 nm mean / 均值 | Rate / 电子率 (10¹²/s) |
|---|---|---|---|---|---|---|
| 8 | 1 | .37987 | .80567 | .59277 | .63829 | 4.144–4.282 |
| 8 | .5 | .83148 | .82967 | .83057 | .59606 | 4.047–4.191 |
| 12 | 1 | .55300 | .81795 | .68547 | .63194 | 4.166–4.308 |
| 12 | .5 | .76298 | .83489 | .79894 | .61168 | 4.119–4.263 |

At 515 nm the p component accounts for 92.5% of the N=12 difference.
Varying β changes the upper QE rate by 0.091×10¹²/s at N=8 and
0.044×10¹²/s at N=12. The H=5 Fourier result at 515 nm lies between
the two N=12 means but its upper QE rate exceeds both. All these trials
remain below 4.4×10¹²/s. This is a sensitivity study, with neither a
guaranteed bracket nor a continuum acceptance certificate.

515 nm 下 p 分量占 N=12 两种积分差值的 92.5%。改变 β 后，电子率上端
的变化从 N=8 的 0.091×10¹²/s 降至 N=12 的 0.044×10¹²/s。H=5 傅里叶法
的 515 nm 均值落在 N=12 两值之间，但电子率上端高于两者。各组结果均
低于 4.4×10¹²/s。此敏感性对照不能提供严格上下界或保证连续问题的判定。

Use the same mirror and thin-slab restrictions. Even `size` N from 4
to 12 divides each period into N equal intervals with all pixel boundaries
on element faces. Reject open Nyquist modes or a changed set of open orders.
The midpoint port solve is shared, but the transverse discretization uses
periodic lowest-order rectangular edge elements. Ex is constant in x and
linear in y, Ey interchanges axes, Ez is bilinear. Fourier coordinates
diagonalize the empty-cell mass. For θ = πm/N, linear interpolation
on a cell with local coordinate u ∈ [−1,1] gives cos θ + i u sin θ
apart from the cell phase. The `consistent` fraction β ∈ [0,1] sets
the mean u² to 1−2β/3 independently per axis. β=1 (default) integrates
the mass exactly, β=0 recovers the lumped staggered stencil. Use
M=1−2β sin²θ/3 to normalize the hat functions and the derivative
2 sin θ/(Δx √M) in both the slab and exterior. β=0.5 cancels the
leading smooth-wave dispersion term. It does not remove interface error.

仍限上节所述的镜面对称薄层。偶数 `size` 为 4 至 12，每个方向等分 N 份，
像素边界必须与单元边界对齐。拒绝开放的奈奎斯特级及传播级集合变化。
共用中面端口匹配，横向改用周期矩形最低阶边元。Ex 沿 x 为常数、沿 y
线性，Ey 交换方向，Ez 双线性。傅里叶坐标使空单元质量矩阵对角化。
去掉单元相位后，线性插值为 cos θ + i u sin θ，其中 θ = πm/N，
u ∈ [−1,1]。各轴独立以 `consistent` 比例 β 调节 u² 的平均值为
1−2β/3。β 默认 1 精确积分，0 退化为集总交错差分。M=1−2β sin²θ/3
用于帽函数归一，内外导数符号一致取 2 sin θ/(Δx √M)。β=0.5 消去光滑波的
最低阶色散项，界面误差仍在。

The test recovers the staggered complex zero-order transmission at β=0.
For a weak 50% stripe (δε=10⁻⁴, s incidence), projection of the uniform
source onto the first hat harmonic gives C=cot(π/N)/(N √M). The scalar
outgoing Green function then predicts the combined transmitted ±1 power
(L δε C sinc[L(1−q)/2])²/(2q), with L=k₀d, q the discrete axial wave
number divided by k₀, and sinc x=sin(x)/x. Relative differences stay
below 10⁻⁴ at N=6, 585 nm for all three quadratures.

检验在 β=0 复现交错差分的零级复透射。半占空比弱条纹（δε=10⁻⁴、s 入射）
下，均匀源到一阶帽函数的投影系数 C=cot(π/N)/(N √M)。标量出射格林函数
给出的透射 ±1 级合计功率如上式，L=k₀d，q 为离散轴向波数除以 k₀。
N=6、585 nm 时三种积分与这一阶预测的相对差均小于 10⁻⁴。

### Separating curl and material errors / 分离旋度与材料误差

Use `node tests/crossed.cjs --edge-curl`. In the same Python receiver
example choose `mirror_elements=dict(size=8, consistent=1, spectral_curl="y")`.
The optional `spectral_curl` selects `x`, `y` or `xy`. Replace the edge
derivative by the continuum symbol 2πm/period on selected axes throughout
the layer and both port loads, retaining the signed staggered Nyquist mode.
All edge shapes and normalized permittivity integrals stay fixed. This
hybrid changes homogeneous dispersion, leaving interface representation and
finite support errors. Open-order coverage checks still apply. Omitting
this option preserves the original edge discretization.

运行上述可选检验。上节 Python 例中采用
`mirror_elements=dict(size=8, consistent=1, spectral_curl="y")`。
可选 `x`、`y` 或 `xy`，仅将所选方向的导数替换为连续符号 2πm/周期，
层内与两端口同步处理并保留交错网格带符号的奈奎斯特模。边元形函数和
归一化介电积分固定。该混合方法修正均匀介质色散，界面表示和截断误差
仍在。仍检查开放级覆盖。省略此项沿用原边元方法。

At 515 nm with six elements per period, set `indices=[[2.3],[1]]`
and β=1. This stripe varies only along y, with no open nonzero y order.
Correcting x alone has no effect. Rotating to the x-periodic 1D
[conical](conical.md) solver interchanges p and s.

515 nm、每周期六个单元，取 `indices=[[2.3],[1]]`、β=1。条纹仅沿 y
变化，非零 y 级均倏逝。单改 x 不影响结果。转为一维 x 周期独立求解时
p、s 互换。表中均已换回原基底。

| Method / 方法 | T₀ p | T₀ s |
|---|---|---|
| Edge / 边元 | .58036 | .96035 |
| Spectral y / 修正 y | .91464 | .65946 |
| 1D H=4 | .92908 | .65801 |
| 1D H=6 | .93212 | .65630 |

A separate weak x stripe opens ±1. For p, the edge-normal source has
C=1/(N sin(π/N)) and its Born power uses q/2 in place of 1/(2q) in
the preceding s formula. With spectral x, q=√(1−(515/720)²). The
relative difference is below 10⁻⁴ at N=6, δε=10⁻⁴.

另用弱 x 条纹打开 ±1 级。p 的源沿介质界面法向，投影系数
C=1/(N sin(π/N))。上节 s 的一阶功率公式中将 1/(2q) 换成 q/2，
修正 x 后 q=√(1−(515/720)²)。N=6、δε=10⁻⁴ 时相对差小于 10⁻⁴。

For the original two-dimensional receiver at N=8, correcting y changes
515 nm p transmission from .37987 to .71231 (β=1) and from .83148 to
.81292 (β=.5). The two-line upper QE rates become 4.176 and 4.204
trillion electrons/s, both below the H=5 Fourier value 4.359. The
reduced spread isolates sensitivity to y dispersion. It cannot bound
the residual material and truncation bias shared by both edge runs.

恢复原二维接收器，N=8 时修正 y 使 515 nm 的 p 透射率分别从 .37987
变为 .71231（β=1）、从 .83148 变为 .81292（β=.5）。双谱线电子率
上端为 4.176、4.204 万亿/秒，均低于傅里叶 H=5 的 4.359。分歧缩小
说明结果对 y 色散敏感，仍不能界定两种边元共有的材料及截断偏差。

## Attribution on common orders / 同阶对照

```json
{"task":"crossed","indices":[[1,[2.4,0.1],1],[1,[2.4,0.1],[2.4,0.1]],[1,1,1]],"wavelength_nm":600,"angle_deg":19,"azimuth_deg":31,"period_nm":500,"period_y_nm":435,"thickness_nm":80,"staggered_audit":true,"harmonics":2,"staggered_grid":[6,6]}
```

Enable staggered_audit only if both grid dimensions cover the full
(2H+1) square. The extra solves keep exactly those Fourier orders,
using either the continuum or the staggered curl symbol (including
the exterior ports) and either factorized Fourier permittivity or
sampled staggered coefficients. In the latter case project the
permittivity matrices before inversion. The shared axial solver
does not test axial model error. These hybrid calculations isolate
discretization choices, without providing bounds on physical power.

staggered.audit lists R, T and A in p,s order. For each, reference is
the continuum Fourier calculation. curl_only and sites_only change
one choice each. both changes both. full additionally uses all grid
modes. interaction = both − curl_only − sites_only + reference.
support_delta = full − both includes the effect of inverting on a
larger space. The sum of curl_delta, sites_delta, interaction and
support_delta reproduces full − reference. Diagnostics use different
effective port directions when the curl symbol changes.

示例 p 吸收率从 0.140124 到 0.301767。单换旋度（含端口）增加
0.073134，单换材料算子增加 0.042931，交互项 0.038495，
放开剩余模态再增加 0.007082。H=1、3×3 格时交互项却为
−0.247694。两种变化不能独立相加，亦不能把差值当作误差上限。
均匀层测试中，材料切换和额外模态均不应改变结果。

## Diagonal order collection / 对角级收集

```js
const crossed = require('./os_photonics/crossed.cjs')
const a = 0.64, b = 0.62
const sample = crossed({wavelength_nm:560,period_nm:560/a,period_y_nm:560/b,
  thickness_nm:80,indices:[[1.5,1],[1,1]],staggered_grid:[6,6],
  receiver:{axis:[a,b,Math.sqrt(1-a*a-b*b)],na:0.03,
    stokes:[1,0,0,0],compare_harmonics:2}})
console.log(sample.receiver)
```

Optional receiver.axis is a fixed laboratory unit direction. Its z sign
selects the transmitted (+) or reflected (−) port. Use na = exterior
index times sine of the cone half-angle. The detector accepts an entire
plane-wave order when margin_rad (half-angle minus separation) is at
least −10⁻¹⁴ rad. Compare min_edge_distance_rad with any pointing error.
Report collected and missed on the selected side as fractions of total
incident power. Use [1,Q,U,V] in incident p,s with U+iV = 2⟨p* s⟩,
default unpolarized. Sum powers across distinct directions with no
analyzer. This infinite-array result excludes finite-aperture broadening
of the incident beam, finite device edges and coherent image formation.

可选 receiver.axis 是实验室固定单位方向。z 分量正负分别选择透射和
反射侧。na 等于出射介质折射率乘接收半角的正弦。margin_rad 为半角
减方向夹角，至少 −10⁻¹⁴ rad 时收取整个平面波级次。可用最小边界距离
min_edge_distance_rad 与指向误差比较。collected、missed 分别为所选
侧接收及漏收的功率占总入射功率之比。按入射 p,s 基给出 [1,Q,U,V]，
符号见上式，默认非偏振。无检偏器，各不同方向按功率求和。无限阵列
模型不含入射束有限孔径展宽、器件边缘或相干成像。

Optional compare_harmonics:2 compares H=1 with H=2. With staggered_grid,
the discrete curl also changes outgoing directions. For either comparison
let A be the continuum aperture mask and B the comparison mask. For
order powers P and P′ the signed change splits as

    power_delta     = Σ A (P′ − P)
    direction_delta = Σ (B − A) P′.

absolute_power_change sums A |P′ − P| without cancellation. switches
lists orders that cross the edge using the comparison direction and
power. The staggered comparison includes its own incident and output
port bases. At oblique incidence the same Stokes numbers refer to those
local bases. A mask switch measures numerical sensitivity.

compare_harmonics:2 可比较 H=1 与 H=2。交错网格还会改变出射方向。
设 A 为连续波矢的孔径选择，B 为对照选择，P、P′ 为对应级次功率。
上式先固定 A 比较功率，再按对照功率计算方向改变的贡献。
absolute_power_change 在 A 内逐级取绝对差后求和，switches 列出跨界
级次在对照计算中的角裕量与功率。交错网格采用自身的入射及出射端口基，
斜入射时同一组 Stokes 数值相对于各自局域基。跨界是数值敏感性证据。

Only (+1,+1) enters this synthetic aperture. H=1 gives 0.00264753 and
H=2 gives 0.00265482. The staggered grid predicts 0.00188928 using the
continuum mask but zero using its own directions. Both transverse
components shrink by sinc(π/6), putting the order 0.05198 rad beyond
the edge. This is numerical dispersion. The two Fourier cutoffs alone
do not establish accuracy.

合成例仅收 (+1,+1)，H=1 与 H=2 分别得 0.00264753、0.00265482。
交错网格按连续掩模得 0.00188928，按自身方向得零。两个横向分量均
乘以 sinc(π/6)，数值色散导致越界 0.05198 rad。两个谐波截断值不足以
确定绝对精度。

### Independent weak-contrast limit / 独立弱对比极限

In air replace the filled quadrant by n = √(1+δ). Its mixed (1,1)
permittivity Fourier coefficient has magnitude δ/π² from the two half
period integrals. For normal incidence let q = √(1−a²−b²), D = 2πd/λ,
σ = +1 for T and −1 for R. The outgoing Green function contributes
iD/(2q), the depth integral gives sinc(v) with v = D(1−σq)/2, and
outgoing flux supplies q. Projecting the electric drive (1,U,0)/√2
perpendicular to (a,b,σq) gives the first Born power for U = ±1

    P = (D δ sinc(v)/(2π²))² [1 − (a+U b)²/2] / q + O(δ³).

Here sinc(v) = sin(v)/v. Tests at δ = 10⁻⁵ agree within 10⁻⁵ relative
for both sides and both U signs. The mixed ab term vanishes for either
one-dimensional reduction. A separate elliptic test directly evaluates
the Jones response to (1,i)/√2.

将四分之一单元改为空气中的弱介质，两个半周期积分给出混合级介电
常数系数幅值 δ/π²。格林函数、深度积分和出射通量因子如上。把入射
电场投影至垂直出射方向的平面即得一阶玻恩功率式。取 δ = 10⁻⁵，
透射、反射及两种 U 符号的相对误差均小于 10⁻⁵。任一维退化都会使
交叉项 ab 消失。另用 (1,i)/√2 的 Jones 直接计算检查圆偏振符号。

## Stacked patterns / 多层图案

```js
const crossed = require('./os_photonics/crossed.cjs')
const stack = {wavelength_nm:560,period_nm:875,period_y_nm:560/0.62,
  layers:[
    {indices:[[1.5,1],[1,1]],thickness_nm:60},
    {indices:[[1,[1.7,0.02]],[1,1.1]],shift_x_nm:50,shift_y_nm:-90,thickness_nm:35}
  ]}
for (const harmonics of [1,2]) {
  const r = crossed({...stack,harmonics})
  console.log(r.layer_absorption,r.layer_balance_norm,
    r.orders.find(o=>o.m===1 && o.n===1 && o.side==='T').power)
}
```

List layers from entrance to exit, sharing periods and lateral origin.
Each supplies a rectangular indices array and thickness_nm. Optional
shift_x_nm and shift_y_nm are absolute translations from the common
origin. Pixel counts can differ. Use a one-pixel layer for a uniform gap.
Set 1 to 12 layers with layer count × (2H+1)⁶ ≤ 600000. A staggered grid
must resolve every pixel and every relative shift by integer cell counts.
The Fourier calculation permits arbitrary resolved shifts. For multilayer
nearfield, see the layer coordinates and limits below.

layers 从入射到出射排列，周期和横向原点共用。每层给出 indices 和
thickness_nm，可用不同像素数。shift_x_nm、shift_y_nm 是相对共同原点
的绝对位移。均匀间隙可用单像素层。允许 1 至 12 层且层数乘 (2H+1)⁶
不超过 600000。交错网格须用整数网格步长表示每层像素尺寸及层间相对
位移，傅里叶计算可用任意可分辨位移。多层 nearfield 的坐标与预算
见下节。

Use the same auxiliary amplitudes f,b at every interface. Starting from
the substrate load L, solve P = (I−rL)⁻¹t and replace L by r+tLP for each
slab in reverse. Forward substitution then gives the next f as Pf, with
backward field from the saved lower load. The Hermitian axial flux
(f†f−b†b)/q₀ includes interference of evanescent components through the
auxiliary fields. Subtract successive forms to obtain layer_loss in the
same p,s basis as loss. layer_absorption contains the two diagonal entries
per slab. layer_balance_norm checks the Frobenius residual between summed
forms and far-field loss. layer_doublings lists axial refinements and
doublings gives their maximum. The flux check alone cannot establish
accuracy of spatial heating or harmonic convergence.

所有界面共用辅助振幅 f、b。从基底负载 L 开始，逆序求各层 P 并更新
负载，再正向代入界面振幅。上式通量通过辅助场保留倏逝分量干涉。
相邻界面通量之差给出入射 p,s 基下的 layer_loss 厄米矩阵，两个对角元
即各层 layer_absorption。layer_balance_norm 为各层之和与远场损耗矩阵
之差的 Frobenius 范数。layer_doublings 记录各层倍增次数，doublings
取最大值。通量闭合无法证明局域热源精度或谐波收敛。

In this synthetic example, the second layer absorbs 0.0043822 then
0.0045785 for p incidence. Transmitted (+1,+1) power changes from
0.0004950 to 0.0005117. Treat these changes as unresolved truncation.
Tests recover a split L shape and independent oblique film absorption.
For two weak quadrants with center spacing D and relative translations
x,y, the mixed-order power ratio to a single quadrant tends to

    2 + 2 cos(2π [(1−σq) D/λ − x/Px − y/Py]).

The test checks both polarizations and both ports at D = 170 nm using
the preceding Born geometry. The phase combines incident propagation,
outgoing propagation and both Fourier translation phases.

本合成例 p 入射时，第二层吸收由 0.0043822 变为 0.0045785，透射
(+1,+1) 级功率由 0.0004950 变为 0.0005117。截断误差仍待收敛。
测试核对切分 L 形层前后的一致性与斜入射独立膜系逐层吸收。另沿用
上节玻恩几何，以中心间距 D = 170 nm 的两个弱象限图案检查上式两端口、
两偏振的干涉功率比，同时检验入射和出射传播相位及双向平移相位。

## Layer fields and interface residuals / 逐层场和界面误差

Reuse the synthetic stack from the previous section.

```js
const py = stack.period_y_nm
const fields = crossed({...stack,nearfield:{
  source:'synthetic',incident_W_m2:1000,probes:[{x_nm:175,y_nm:-120}],
  subpixels:4,z_intervals:4,compare_harmonics:2,
  partition:{x_nm:[-437.5,0,437.5],y_nm:[-py/2,0,py/2]}
}}).nearfield
console.log(fields.layers.map(l=>[l.flux_A,l.operator_A,l.volume_A]),
  fields.interfaces,fields.refinement)
```

With layers, each nearfield.layers entry has the single-layer diagnostics,
top_nm and bottom_nm. Probe x,y coordinates are common to all layers.
Each probe must be valid in every layer. All z coordinates start at the
stack entrance. Rebuild fields in each slab from its saved entrance
amplitudes and the reflection of **all** downstream structure. Keep both
one-sided limits at a shared plane. interfaces reports Euclidean norms
of the complex tangential differences. Avoid corners and intersections
of vertical walls with horizontal interfaces when interpreting these
differences. Physical normal E may jump even in a converged solution.

沿用上节合成 stack。nearfield.layers 各项保留单层诊断并给出 top_nm、
bottom_nm。探点横坐标全层共用，每层须合法。z 坐标统一从膜堆入口算起。
各层由已保存的入口振幅和全部下游结构的反射重建场。在共享界面保留
上下两个单侧值，interfaces 给出复切向差的欧氏范数。解释时避开角点
及侧壁与层面的交线。即使已收敛，法向 E 仍可能发生物理跳变。

Compare the flux deficit for the complete Jones excitation with layer
flux differences, operator dissipation and real-space midpoint integration.
The suffix _l1 sums absolute layer errors before cancellation. For
partition, beat integrals keep the same x,y bins across layers. Optional
volume emits **separate** maps with bench origins including layer depth
and lateral shifts. Translate periodic images and conservatively remap
before combining different lateral grids. Each map's original tolerance
gate checks its own loss and quadrature. Check harmonic changes separately.
No map gate certifies local field convergence.

对完整 Jones 激励，分别核对总通量缺额、逐层通量差、材料算符耗散和
实空间中点积分。后缀 _l1 表示逐层先取绝对值再相加。partition 拍频
积分各层使用共同的 x,y 分区。volume 逐层输出独立热源网格，台架原点
含该层深度和横向平移。合并不同横向网格前应按周期平移并保守重映射。
各图的容差检查限于本层损耗和求积，仍须独立检查谐波误差，不能据此
判定局部场已收敛。

Here p denotes subpixels per pixel edge, nz the number of intervals
**per layer**, N = (2H+1)², L the layer count and C the total number
of material pixels over all layers. Require nz N³ L ≤ 200000 and
(nz+1) p² N C ≤ 1500000 at each requested harmonic cutoff. Use nz=4
for this H=1 to H=2 comparison. To isolate quadrature error, separately
run H=1 with nz=8 and p=8, omitting compare_harmonics.

这里 p 为像素每边细分数，nz 为每层纵向区间数，N 为保留的二维级次数，
L 为层数，C 为全堆材料像素总数。每次谐波截断均须满足上述预算。本例
H=1 到 H=2 取 nz=4。单独核验求积时去掉 compare_harmonics，取 H=1、
nz=8、p=8。

| Absolute residual / 绝对残差 | H=1, p=nz=4 | H=1, p=nz=8 |
|---|---:|---:|
| Operator vs layer flux / 算符与逐层通量 | 4.27×10⁻⁸ | 2.65×10⁻⁹ |
| Sampled volume vs layer flux / 体积分与逐层通量 | 3.05×10⁻⁵ | 7.55×10⁻⁶ |
| Tangential E gap / 切向电场差 (V/m) | 100.90 | 100.90 |

At H=2 the electric gap falls to 53.75 V/m. Reconstructing E from D
and the local permittivity on each side can leave a jump even when
truncated tangential Fourier coefficients match. Pixel absorption changes
by 0.000188 in L1. The interface remains unresolved. Tests independently
compare a lossy oblique film's complex transmitted tangential field at
an internal boundary and cut a shifted patterned slab into equal halves
under elliptic excitation.

H=2 时电场差降至 53.75 V/m。即使切向傅里叶系数连续，界面两侧
分别按 D 与局域介电常数重建的 E 仍可能有跳差。像素吸收变化的 L1
为 0.000188。该界面仍未解析。测试独立核对有损斜入射膜内界面的复
切向场，并在椭圆偏振下比较错位图案层等分前后的场。

## Registered heat grid / 周期配准热源网格

```js
const crossed = require('./os_photonics/crossed.cjs')
const device = {wavelength_nm:560,period_nm:875,period_y_nm:560/0.62,
  layers:[{indices:[[[1.5,0.01],1],[1,1]],shift_x_nm:-130,shift_y_nm:-210,thickness_nm:60},
    {indices:[[1,[1.7,0.02]],[1,1.1]],shift_x_nm:50,shift_y_nm:-90,thickness_nm:35}]}
for (const nz of [3,19]) {
  const heat = crossed({...device,nearfield:{source:'synthetic',incident_W_m2:1000,
    z_intervals:4,volume:{origin_m:[1e-6,2e-6,3e-6],atol:0.001,
      stack_shape:[2,2,nz]}}}).nearfield.heat
  console.log(heat.status,heat.total_W,heat.balance_error_W,heat.spill_W)
}
```

On a layers input, add volume.stack_shape = [X,Y,Z] for a single bench
grid covering one x,y period and the full stack depth. Optional corner_nm
sets the lateral lower corner in optical coordinates and defaults to
[−Px/2,−Py/2]. origin_m locates optical zero in the bench frame. Returned
grid.origin_m is the lower corner in meters. Use x-fastest layout with
generation_W_m3 averaged over the entire receiving voxel. Limit the
result to 100000 cells and 3000000 overlap contributions. Any unresolved
layer suppresses the common grid and returns zero-based failed indices.

在 layers 的 volume 中指定 stack_shape = [X,Y,Z]，得到横向覆盖一个
周期、纵向覆盖整堆的统一台架网格。可选 corner_nm 为光学坐标下的
横向下角，默认 [−Px/2,−Py/2]。origin_m 指定光学零点的台架位置，
输出 grid.origin_m 为网格下角，单位 m。x 最快，generation_W_m3 为
整个目标体素的平均值。至多 100000 个目标格、3000000 项交叠。任一
层未通过原有损耗检查时，统一网格为 null，failed 给出从零起的层号。

Unlike the finite supports in [volumegrid](volumegrid.md), each optical
layer is periodic in x,y. Clip its piecewise constant heat cells against
the target grid, wrapping lateral indices only. Each overlap contributes
density times overlap volume. layer reports retain z_power_W **before**
the last target-cell average. shift_m is the change in power centroid
from that layer's piecewise constant source to destination centers, using
the local periodic image per overlap. Near a seam this may differ by a
period from a centroid calculated after wrapping. balance_error_W checks
the mapping. flux_error_W includes the upstream optical quadrature error.

这里的横向边界按周期处理。逐层以原热网格内分片常数密度乘以交叠体积，
仅横向索引周期折回。layers 各项保留最后体素平均前贡献到各 z 行的
z_power_W。shift_m 是该层分片常数热源到目标格中心的功率质心变化，
每一交叠采用相应局部周期副本。跨缝处不能直接用折回后的质心相减。
balance_error_W 检查重映射，flux_error_W 还包含上游光学求积误差。

spill_W counts power attributed to one layer that uniform target cells
redistribute outside its depth interval. For a z bin receiving P from
that layer and a fractional depth overlap f it contributes P(1−f).
The sum is a gross mixing diagnostic. It does not represent lost energy
or a temperature error. Lateral averaging still smears material walls.
Align the grid and refine it for spatial use. Optical convergence and
thermal boundary conditions require separate checks.

spill_W 统计目标体素平均使各层功率分配到本层深度之外的量。若某层
贡献 P 到一个纵向格，层与格的重叠占该格厚度比例 f，计 P(1−f)。
这是双向混合的合计量，不能解释为功率损失或温度误差。横向平均也会
模糊材料边缘，空间使用前应对齐并细化网格，另查光学收敛及热边界条件。

Synthetic total 5.75513×10⁻¹² W. At Z=3 the mapping residual is below
10⁻²⁵ W but 4.06517×10⁻¹³ W is mixed across the interface. At Z=19 the
60 nm interface lies on a bin face, removing axial mixing. Tests compare
all coarse voxels with explicit box intersections across nine translated
images, check lateral partition sums and translate the output by whole
periods.

合成样例总功率 5.75513×10⁻¹² W。Z=3 的重映射残差小于 10⁻²⁵ W，
跨层混合却达 4.06517×10⁻¹³ W。Z=19 时 60 nm 界面与格面对齐，
消除轴向混合。测试逐格独立裁切九个周期副本，核对横向分区总量，
并检查目标网格整体平移整数周期。

## Finite spot on an infinite array / 有限光斑照射无限周期阵列

```js
const crossed = require('./os_photonics/crossed.cjs')
const device = {wavelength_nm:560,period_nm:420,period_y_nm:395,
  indices:[[1.5,1],[1,[1.7,0.03]]],thickness_nm:110}
const beam = {source:'synthetic',power_W:0.05,na:0.22,pupil_na:0.12}
const r = crossed({...device,beam}).beam
console.log(r.powers_W,r.layer_W,r.angular_correction,r.radial,r.azimuthal)
```

beam describes a normally centered monochromatic angular spectrum.
In u = (kx,ky)/k₀, incident **power** per area is constant on |u| ≤ na
and zero elsewhere. A flat phase gives a finite diffraction spot with
tails. In the scalar paraxial limit its first dark radius is about
0.61 λ/na, here 1.55 µm or 3.7 x periods. power_W is total incident
power, with normal flux already in the power waves. It is not irradiance
or a per-cell power. pupil_na from zero to na selects the central disk
of the transmitted zero order. Omit it for full zero-order collection.

beam 表示以法向为中心的单色角谱。在归一横向波矢 u 平面，半径 na
的圆盘内单位面积功率均匀，盘外为零。等相位产生带旁瓣的有限光斑。
标量近轴极限下第一暗环半径约 0.61 λ/na，本例约 1.55 µm，相当于
3.7 个 x 周期。power_W 为整束入射功率，功率波已含法向通量权重。
pupil_na 在零到 na 之间选择透射零级中心圆盘，默认收全零级。

Set the central angles to zero. Both na and pupil_na use n sin θ in
their respective media. Use unit complex jones in laboratory x,y,
default [1,0]. For each ray, rotate the reference frame by the smallest
rotation taking +z to its direction. This yields local p,s coefficients
(cX+sY,−sX+cY), c=cos φ, s=sin φ. Undo the rotation on the transmitted
zero order. cross_T00 is power in the orthogonal Jones state after this
ideal recollimation. collected_T00 and collected_cross_T00 apply the
smaller pupil. All these fractions divide by total incident power.
orders follows order_labels. layers gives integrated loss fractions.

中心角均为零。两个 NA 均取各自介质中的 n sin θ。单位复 jones 采用
实验室 x,y 基，默认 x 线偏振。每个方向取从 +z 到该方向的最小旋转，
局域 p,s 分量如上。透射零级经逆旋转理想准直，cross_T00 为正交
Jones 分量功率占比。collected_T00 与 collected_cross_T00 再施加接收
瞳。所有比例均相对总入射功率。orders 按 order_labels 排列，layers
给出各层积分吸收比例。

For all-space powers, Parseval removes interference between different
transverse wavevectors. A sufficient condition for disjoint diffraction
disks is 2 na < min(λ/Px,λ/Py). For periodic loss the same condition
prevents distinct incident waves from coupling in the integrated
quadratic form. Require all disks clear of both port cutoffs and include
every open order. Reject overlapping supports, partial cutoff disks,
staggered_grid, receiver and nearfield. This cannot predict edge scattering
from a finite device, a local heat map, pupil phase effects on the spot
or an image. Do not multiply a crossedgrid cell by the illuminated area
to infer the local deposition.

全平面积分时，帕塞瓦尔关系消去不同横向波矢间的干涉。要求 2 na 小于
两个归一倒格矢长度中的较小者，保证衍射盘互不重叠，同时使周期损耗
积分中不同入射分量的交叉项消失。所有盘须避开两端口截止，包含全部
开放级。与 staggered_grid、receiver 和 nearfield 互斥。未模拟器件边缘
散射、局域热源、瞳相位对焦斑的影响或成像。不能将 crossedgrid 单元
按照明面积简单倍乘来推断局域沉积。

frozen uses the normal response throughout the disk, with the geometric
pupil fraction. angular_correction is fine minus frozen. Split at the
collection radius, compare one and two Gauss nodes in |u|² and M and
2M equally spaced azimuths (azimuths M defaults to 4, multiples of four
through 32). radial and azimuthal report signed changes. Require
8 M × radial regions × layers × (2H+1)⁶ ≤ 1000000. Compare harmonics
separately where feasible. The parent result remains the central solve.

frozen 将中心响应用于全盘，并保留几何瞳面积比。angular_correction
为细网格减去该近似。按收集半径分段，比较半径平方的一点和两点高斯
求积，以及 M 与 2M 等距方位角。azimuths M 默认 4，可取 4 至 32
的四倍数。radial 和 azimuthal 给出有符号变化。计算预算见上式。
返回顶层仍为中心解，须另查谐波截断。

The synthetic H=1 example absorbs 0.91306 mW versus 0.89663 mW frozen.
Four axial azimuths miss cross_T00. Eight give 9.84×10⁻⁷ and sixteen
give 9.79×10⁻⁷ at two radial nodes per region. Sampling changes are
diagnostics only. An independent air/glass Fresnel integral at na=0.4
checks transmission to 5×10⁻⁸ and crossed power to 10⁻⁹ by averaging
|tp−ts|²/8 over squared radius.

本例 H=1 吸收 0.91306 mW，中心近似为 0.89663 mW。四个轴向样点
漏掉了交叉偏振。各径向区间采用两点时，八个方位角得到 9.84×10⁻⁷，
十六个为 9.79×10⁻⁷，仍须核对求积误差。独立空气与玻璃界面测试按
半径平方积分菲涅耳功率，透射比例误差小于 5×10⁻⁸，正交比例误差小于
10⁻⁹。

## Two coherent incident orders / 双级相干入射

```js
const crossed = require('./os_photonics/crossed.cjs')
const panel = {wavelength_nm:560,period_nm:875,period_y_nm:560/0.62,
  thickness_nm:80,indices:[[[1.5,0.02],1],[1,1]],
  azimuth_deg:Math.atan2(0.62,0.64)*180/Math.PI}
const port = (m,a) => ({m,n:m,jones:[[0,0],[1,0]],amplitude_sqrt_W:a})
const r = crossed({...panel,coherent:{source:'synthetic',
  inputs:[port(0,[1e-5,0]),port(1,[0,1e-5])]}}).coherent
console.log(r.orders.find(o=>o.m===0 && o.n===0 && o.side==='T'),
  r.incident_W,r.absorbed_W,r.balance_W)
```

Specify two distinct propagating **front** orders of the same Bloch
problem. Each incident transverse wavevector adds 2π(m/Px,n/Py) to
the carrier set by angle_deg and azimuth_deg. The inputs use the same
lateral phase origin x=y=0 at the first surface and exp(−iωt). Supply
a unit complex p,s Jones pair and one nonzero complex amplitude_sqrt_W
per order. Its squared modulus is incident watts **per periodic cell**
normal to z. The two modes are orthogonal under integration over the
cell. Read p_axis and s_axis in coherent.inputs, including sign choices
for opposite transverse directions. Use a common harmonic square covering
both drives. Compare increasing truncations, especially near its edges.

两束同频相干波从前侧入射，选取同一布洛赫问题中两个不同传播级。
入射横向波矢为 angle_deg、azimuth_deg 指定的载波加上对应倒格矢。
统一相位原点在首面 x=y=0，取 exp(−iωt)。各级指定 p,s 基下单位复
Jones 向量和非零复振幅 amplitude_sqrt_W，其模方为每个周期单元沿 z
穿过的入射瓦数。单元积分下两模式正交。基向量和符号见 coherent.inputs。
两束共用同一谐波方形截断，靠近截断边缘时尤其需要加密检查。

The same scattering factors solve both right-hand sides. For axial
wavenumbers qⱼ in vacuum units, scale the jth tangential electric drive
by √(q₀/qⱼ) to preserve flux normalization. In each coherent.orders entry,
columns maps the two complex incident amplitudes to the output p,s pair
field_sqrt_W. Both contributions share that mode and interfere. Sum powers
only **after** this projection. incoherent_W drops the cross term.
phase_range_W is the minimum and maximum over one relative phase scan,
at fixed incident powers and polarizations. Different orders can reach
their extrema at different phases. layer_loss and loss in coherent use
the incident order pair as basis. layer_W uses the actual relative phase.
The top-level single-order result retains its original p,s basis.
Do not combine coherent with receiver, nearfield, beam or staggered_grid.

在同一散射系统内求两列，按轴向波数比的平方根归一切向电场。每个
coherent.orders 的 columns 将两路复输入振幅映射到同一出射级的 p,s
振幅 field_sqrt_W。先叠加同级复场，再对不同级求功率和。incoherent_W
略去交叉项。phase_range_W 为固定功率和偏振、改变相对相位时的功率
范围，各级不一定同时达到极值。coherent 内 layer_loss 和 loss 按两路
入射级为基，layer_W 包含实际相位。顶层仍是单级 p,s 结果。与 receiver、
nearfield、beam、staggered_grid 互斥。

The synthetic H=1 example puts 100 pW into each input. At relative phases
0, π/2 and π, transmitted (0,0) carries 95.96, 105.54 and 91.01 pW.
The incoherent sum is 93.49 pW. Shifting x and y by respective eighth
periods reproduces the π/2 power in every outgoing order.

For an independent check, set n = 1+iδ/2 in the negative quadrant and
air elsewhere. Both s axes coincide. Integrate the two unperturbed waves
over the absorbing quadrant and depth. Let q be the diagonal order's
positive axial component, D = 2πd/λ and v = (q−1)D/2. At equal incident
power P per input and relative phase φ, to first order,

    absorbed_W / P = δD [(1+1/q)/4 − 2 sinc(v) cos(φ+v)/(π²√q)].

The factor −1/π² comes from the product of both half-period integrals.
At δ=10⁻⁶ the flux calculation agrees within 3×10⁻⁶ relative for all
three phases. These checks do not bound high-contrast truncation error.

合成 H=1 算例每束 100 pW，相对相位 0、π/2、π 时透射零级依次为
95.96、105.54、91.01 pW，非相干和为 93.49 pW。沿 x、y 各移八分之一
周期复现 π/2 的各级功率。独立检验将负象限设为弱吸收 n = 1+iδ/2，
其余为空气。此处两束 s 方向一致，可直接对未扰动干涉场作体积分。
横向两个半周期积分给出 −1/π²，纵向积分给出上式的 sinc 和相位。
δ=10⁻⁶ 时三相位下通量解与解析式的相对差均小于 3×10⁻⁶，不能由此
界定高反差结构的截断误差。

## Static dielectric tensor bounds / 静态介电张量上下界

```js
const crossed = require('./os_photonics/crossed.cjs')
const cell = {wavelength_nm:600,period_nm:4,thickness_nm:90,
  indices:[[1,3,1],[1,3,3],[1,1,1]],static_cell:{subdivisions:8}}
for (const harmonics of [1,2]) {
  const r = crossed({...cell,harmonics})
  console.log(r.R,r.static_cell.uniform,r.static_cell.graded)
}
```

This independent periodic electrostatic solve accepts a single real
dielectric layer, air on both sides, normal incidence, azimuth zero.
Only compare a sufficiently subwavelength cell with its homogeneous
slab limit. Inspect max_index_period_over_wavelength. Static bounds
apply to the infinite material's in-plane tensor. They give no error
bound for dynamic diffraction, end effects, reflection or local fields.

独立静电解限单层、正实折射率、两侧空气、正入射和零方位角。只在
深亚波长时将器件与均匀层极限比较，须检查最大折射率乘周期与波长
之比。静态上下界适用于无限材料面内张量，不能界定动态衍射、端面
效应、反射率或局域场的误差。

Subdivide each material pixel into k×k continuous bilinear elements,
2 ≤ k ≤ 32, at most 4096 periodic nodes. Compare uniform edges j/k to
graded edges (1−cos(πj/k))/2. The latter concentrates cells near walls
and corners. Fix one potential value and minimize the mean energy
⟨ε |e−∇φ|²⟩ for each Cartesian drive e by diagonally preconditioned
conjugate gradients. Integrate the resulting bilinear trials exactly,
including the variance of the mixed term. Any such conforming trial
gives an upper bound U as a quadratic form. Repeat for 1/ε to obtain D.
Exchanging curl-free field and divergence-free displacement after a
quarter turn gives the complementary lower bound B = D/det(D).

每个像素用 k×k 双线性连续单元，2 至 32 等分，周期节点总数不超过
4096。uniform 使用等距节点，graded 用余弦分布向边界和角点加密。
固定一点电势，以对角预条件共轭梯度分别求两种笛卡尔驱动的能量极小。
对试函数能量精确积分，保留混合项的方差。连续周期试函数给出二次型
上界 U。对倒介电常数重复计算得 D。将无旋电场和无散电位移旋转
90° 后交换，得到互补下界 B = D/det(D)。

width is the largest eigenvalue of U−B. midpoint is (U+B)/2. For
C = (U−B)/2 the entrywise radius is √(Cᵢᵢ Cⱼⱼ), including off-diagonal
entries. Bounds assume exact arithmetic, without directed rounding.
solves lists iterations and residual norms divided by max(1, initial
norm), capped at 400 iterations. Early termination can loosen the bounds.
estimate is the positive matrix geometric mean of B and U. Calculate
slab_R by rotating the two principal-axis Airy amplitudes back to x,y.
cross_R is its reflected x-to-y power fraction and crossed_cross_R the
corresponding specular Fourier result. Compare total power separately.
These optical estimates are nonlinear functions of the static tensor.

width 为 U−B 的最大特征值，midpoint 为两界算术平均。令 C 为半差，
各分量误差半径为 √(Cᵢᵢ Cⱼⱼ)。界限假设精确算术，未作定向舍入。solves
给出迭代步数和残差范数除以初始范数与 1 中较大者，最多迭代 400 次，
提前结束可能使界限变宽。estimate 为正定矩阵几何平均。将两主轴的
艾里振幅旋回实验室基得到 slab_R。cross_R 是 x 到 y 的反射功率比例，
crossed_cross_R 是傅里叶解对应的镜面分量。光学量对张量的依赖是非线性的。

| Synthetic case / 合成例 | Uniform width | Graded width |
|---|---:|---:|
| Checkerboard / 棋盘 16×16 | 0.43421 | 0.21279 |
| L shape / L 形 24×24 | 0.01004 | 0.00597 |

At k=8, the L cell gives εxx = 1.84965 ± 0.00285 and εxy = 0.09282
± 0.00285. Relative uncertainty is about 0.15% versus 3.1%. The static
slab estimate gives total x-input R = 0.082472 and cross_R = 0.0006967.
H=1 gives 0.079797 and 0.0011097. H=2 gives 0.081532 and 0.0006423.
The relative gaps at H=2 are 1.1% and 7.8%. Tests also recover the
exact harmonic/arithmetic stripe limits and self-dual checkerboard,
and reverse the sign of the mixed term under mirroring.

L 形例 k=8 时，对角项与混合项静态相对半径分别约 0.15% 和 3.1%。
H=2 与静态板估计的总反射和交叉反射相对差分别约 1.1% 和 7.8%。
差异含有限周期和截断贡献。测试另核验条纹调和及算术极限、棋盘自对偶
关系和镜像后混合项变号。

## Dual transverse factorization / 横向对偶分解

```js
const solve = require('./os_photonics/crossed.cjs')
const checker = {wavelength_nm:600,period_nm:4,thickness_nm:90,
  indices:[[1,3],[3,1]],static_cell:{subdivisions:8}}
for (const factorization of ['crossed','dual_mean']) {
  const r = solve({...checker,factorization})
  console.log(r.R,r.static_cell.graded.crossed_minus_slab_R)
}
```

The default remains crossed. Use dual_mean as an optional dynamic
discretization for positive real dielectric layers. It supports far
fields only. The existing near-field reconstruction relies on the
individual normal-component inverse blocks. Their product with a local
permittivity no longer represents the modified operator. Loss and
nearfield inputs are rejected in this mode.

默认仍为 crossed。可选 dual_mean 改变动态求解的横向材料离散，只支持
无损正实介电层和远场。原近场重建依赖逐行、逐列的法向逆矩阵，修改
后的算子不再对应相同的局部重建，故拒绝有损材料和 nearfield。

Write X(ε), Y(ε) for the normal-component operators defined above.
For x set A = X(ε), B = Y(1/ε)⁻¹. For y interchange x and y. Both
choices represent multiplication by ε in the complete basis and
coincide for invariant stripes. For a finite basis combine them with
the positive matrix geometric mean G. The paired arithmetic/harmonic
iteration is

    A′ = (A+B)/2
    B′ = 2 (A⁻¹+B⁻¹)⁻¹.

Check convergence and G A⁻¹ G = B using the original pair. Exchanging
the axes and inverting the medium inverts the resulting operator. This
preserves the transverse dielectric duality used in the static check.
The full Maxwell propagator, longitudinal permittivity, diffraction
angles and layer matching are unchanged. No static result is fitted or
fed back to the solver. A finite-frequency duality theorem is not assumed.

沿用前文 X、Y 法向算子。x 向取 X(ε) 与 Y(1/ε) 的逆，y 向交换坐标。
无限基下都表示乘以介电常数，一维条纹时二者也一致。用上式算术与调和
迭代求正定矩阵几何平均，检查迭代收敛及原矩阵对的残差。交换两轴并取
介电常数倒数时，所得算子也取逆，保留静电检验用的横向对偶关系。轴向
介电算子、全波传播、出射角与界面匹配不变。静态解只作独立参照，不参与
拟合或修正，也不假设有限频率满足静电对偶定理。

Absolute differences in x-input reflectance from the static slab
reference at 4 nm period, 600 nm wavelength and 90 nm thickness follow.
Use the L pattern of the preceding example and a single post [[1,3],[1,1]].
The checkerboard static tensor is exact by symmetry. The other two
references use the graded eight-subdivision estimate.

| Pattern / 图案 | H | crossed | dual_mean |
|---|---:|---:|---:|
| Checkerboard / 棋盘 | 1 | 0.04118 | 0.0000381 |
| Checkerboard / 棋盘 | 2 | 0.02832 | 0.0000485 |
| L | 1 | 0.002675 | 0.001431 |
| L | 2 | 0.000940 | 0.000775 |
| Post / 单柱 | 1 | 0.000607 | 0.001039 |
| Post / 单柱 | 2 | 0.000596 | 0.000289 |

At H=1 the checkerboard dual_mean discrepancy falls from 0.000116
to 0.0000381 as the period drops from 16 to 4 nm. The post at H=1
moves farther from its static estimate. For L at H=2 the absolute
cross-polarized discrepancies remain about 0.0000544 and 0.0000551.
Check the actual observable under refinement. These differences include
finite-period effects. Tests compare all propagating Jones blocks after
a 90° rotation, the full loss matrix, reciprocal specular amplitudes,
and an oblique invariant stripe against the independent conical solver.

表中取周期 4 nm、真空波长 600 nm、厚 90 nm，列出 x 偏振反射率与
静态板参照的绝对差。棋盘用精确静态张量，另两例用上节八细分加密
估计。棋盘在 H=1、周期从 16 降至 4 nm 时，对偶法差异由 0.000116
降至 0.0000381。单柱 H=1 反而偏离更多。L 形 H=2 的交叉偏振差异
仍约为 0.0000544 和 0.0000551。差异含有限周期效应，须对实际观测量
单独加密检验。测试核对旋转 90° 后各传播级复矩阵、完整损耗矩阵、
镜面互易振幅，以及斜入射一维条纹与 conical 解的一致性。

## Longitudinal harmonic enrichment / 高阶纵向场补偿

```js
const solve = require('./os_photonics/crossed.cjs')
const cell = {wavelength_nm:600,period_nm:75,thickness_nm:90,
  indices:[[1,3,1],[1,3,3],[1,1,1]]}
for (const options of [{harmonics:1},
    {harmonics:1,longitudinal_harmonics:2},{harmonics:2}]) {
  const r = solve({...cell,...options})
  const J = r.orders.find(o=>o.side==='R' && !o.m && !o.n).jones
  console.log(r.R[0],Math.hypot(...J[1][0])**2,r.longitudinal)
}
```

For a single real dielectric layer, choose H < longitudinal_harmonics ≤ 4.
Keep the H square for the dynamic Maxwell state, exterior modes and
axial dielectric operator. Construct the transverse permittivity M with
the larger square, using either crossed or dual_mean. Split the transverse
field into retained and additional harmonics L and H′. On each added
order the unit transverse wavevector is a column of U, supported only
on that order. Approximate the electric field there by U a and enforce
U† D_H′ = 0. Eliminating a replaces the retained dielectric by

    M_LL − M_LH′ U (U† M_H′H′ U)⁻¹ U† M_H′L.

This Hermitian Schur complement couples x and y. It accounts for rapid
in-plane charge redistribution without propagating extra axial waves.
For H=1 and longitudinal_harmonics=4, eliminate 72 scalar components
once and keep 18 tangential electric components per scattering block.
Full H=4 uses 162 tangential components per block. These are dimensions,
not timing measurements.

单层实介电结构可选 H < longitudinal_harmonics ≤ 4。动态 Maxwell 状态、
外部端口及轴向介电算子保持 H 阶。横向介电矩阵 M 在更大方形截断上
按 crossed 或 dual_mean 构建。L 表示保留级，H′ 表示新增级，U 的每列
只在对应新增级上取横向单位波矢。用 U a 近似高阶横向电场，施加
U† D_H′ = 0 并消去 a，所得厄米舒尔补保留 x、y 耦合。H=1 补至 4 阶时，
一次消去 72 个标量，每个散射块保留 18 个切向电场分量。完整 H=4
每块有 162 个分量。这是维度比较，未测运行时间。

longitudinal.min_k_over_material_k gives the smallest added transverse
wavevector magnitude divided by the largest material wavenumber. Require
it above one. A large ratio favors the approximation, but does not bound
the influence of axial variation or interface boundary layers. The
reported residual checks only the eliminated linear system. Excludes
nearfield, staggered_grid, beam, lossy profiles and multiple layers.
Keep the default unmodified solve for comparison. When increasing H
at fixed enrichment, keep it below the enrichment cutoff or remove the
option for the full comparison.

min_k_over_material_k 为新增级最小横向波数与最大材料波数之比，要求
大于一。比值大时更符合准静态假设，仍未界定轴向变化或端面边界层的
影响。residual 只检验消元线性系统。与近场、交错网格、有限光束、
有损材料及多层互斥。加密动态级次时须低于补偿阶，或去掉补偿选项
直接比较完整高阶结果。

The table gives absolute differences from full **dynamic H=2** for
x-polarized incidence on the L above. The added cutoff is 2. The final
column is the enriched error relative to that reference in the sense of
an absolute power-fraction difference for the orthogonal component.

| Period nm / 周期 | min k ratio | H=1 ΔR | Enriched ΔR | Enriched Δcross_R |
|---|---:|---:|---:|---:|
| 20 | 20 | 0.00184 | 0.000128 | <0.000001 |
| 75 | 5.33 | 0.00211 | 0.000473 | 0.00000487 |
| 150 | 2.67 | 0.00205 | 0.00067 | 0.0000186 |
| 300 | 1.33 | 0.00251 | 0.00199 | 0.000113 |

For a separate static check at 4 nm, the single-post array [[1,3],[1,1]]
has reflectance 0.0369523 with H=1 enriched to 4. Its difference from
the independent graded slab estimate falls from 0.000607 to 0.0000668.
The L difference falls from 0.002675 to 0.000215. The H=2 reference in
the table is itself truncated. Neither comparison is a convergence guarantee.

表内为与完整动态 H=2 的功率比例绝对差，补偿阶取 2。周期增大时
低阶补偿相对完整解的差异增大。另取 4 nm 周期，单柱 H=1 补至 4 阶
得反射率 0.0369523，与独立加密静态板估计的差从 0.000607 降至
0.0000668。L 形差从 0.002675 降至 0.000215。动态 H=2 本身也有截断，
两种对照均不能保证收敛。

### Unequal rectangles / 非等宽矩形

For Fourier far fields set widths_x_nm and/or widths_y_nm on each profile.
Each list gives one positive width per column or row summing to its period.
Start at minus half the period before applying the layer shift. Omit an
axis for equal spacing. The code integrates the indicator of each rectangle
in the direct and inverse rules. Staggered, static, longitudinal enrichment,
mirror diagnostics and near fields require uniform pixels.

傅里叶远场可逐层指定正列宽与行高，分别加和为周期。平移前从负半周期起算。
直接和逆规则都按矩形积分，不做像素取整。近场与专用对照仍需等宽像素。

For outgoing complex fields including evanescent orders set exterior_fields
to true. See [exact-node tables](order_bank.md#exterior-near-fields--外域近场).
双侧外域切向电场可含倏逝级，归一化和坐标见表格说明。

### Tangential spectral excitation / 切向单谱激励

Replace the angles by incident_K=[kx/k0,ky/k0] with real entries,
k0 the vacuum wavenumber. Supply the stack and Fourier cutoff alone.
The outgoing tangential_fields use xy_xy in place of xy_ps with unit
entrance Ex,Ey columns. incident_q is the positive real or positive
imaginary longitudinal root. For evanescent incidence the wave decays
towards the device from a finite source. Specify its value at the front.
No incident-power ratios are defined here. Check harmonic convergence
at each K and avoid grazing orders.

实数横波矢按真空波数归一，入射倏逝场自有限距离源向前衰减，在前界面指定
切向电场。输出两列为单位 Ex、Ey 的出射切向场，不给功率比。需逐点检查
谐波收敛。node tests/crossed_weyl.cjs 对照玻璃界面双偏振及透射传播相位。
