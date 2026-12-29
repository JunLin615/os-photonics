# Rayleigh edges and finite bandwidth / 衍射级截止与有限谱宽

Run `node tests/rayleighband.cjs`. This synthetic example spans the
opening of the first diffraction orders on both sides of a binary grating.
在仓库根目录运行上述测试。合成算例跨过二元光栅两侧的一级衍射截止。

```js
const solve = require('./os_photonics/rayleighband.cjs')
const input = {task:'rayleighband',source:'synthetic',
  device:{period_nm:600,thickness_nm:80,fill:0.5,ridge_n:1.5,groove_n:1},
  spectrum:[[570,1],[630,1]],harmonics:[1,2],atol:0.01}
const result = solve(input)
console.log(result.status,result.quadrature,result.cutoffs[0])
const refined = solve({...input,panels:2})
console.log(refined.R,refined.T,refined.orders)
```

## Input and interpretation / 输入与物理量

Provide a single [conical](conical.md) device or its layered form.
Use positive real constant ports. Ridge and groove indices can also use
[materials](materials.md) tables or analytic models covering the entire
band. Geometry, incidence and incident polarization remain fixed.
Use a source label and 2–64 increasing spectrum knots [vacuum wavelength
in nm, nonnegative relative power per nm]. Linearly interpolate the
power density, zero outside the specified band, and normalize the area.
This is an incoherent wavelength average. For discrete lines with angular spread see the section below.
Temporal phase is excluded.

device 使用 conical 的单层或多层剖面，端口折射率为正常数。脊、槽也可
用覆盖全谱段的材料表或解析模型。几何、入射方向及入射偏振固定。
提供来源和 2 至 64 个波长递增的 [真空波长 nm, 每 nm 相对功率] 节点。
功率谱密度非负，区间内线性插值，区间外为零，面积归一。跨波长作
非相干平均。离散谱线和发散角的用法见下文，未含时域相位。

Use the incident transverse p,s basis with stokes = [1,Q,U,V],
U+iV = 2⟨conj(p) s⟩, default unpolarized. cone.axis is a unit vector
with a nonzero z sign selecting the outgoing side. cone.na sets the
half angle asin(NA/index). Default collection is the entire transmitted
hemisphere. R,T,A,layer_A and collected are fractions of **all** incident
band power. For each side and m, orders reports power, collected and
open_weight (fraction of the spectrum for which the order propagates).
A closed order contributes zero. No coherent Jones matrix is assigned
to directions or wavelengths averaged together.

入射基为横向 p,s，stokes=[1,Q,U,V]，U+iV 约定见上，默认非偏振。
cone.axis 为单位矢量，非零 z 分量符号决定收集侧，半角由 cone.na 除以
介质折射率后取反正弦。默认收集整个透射半球。R、T、A、layer_A、
collected 均按全谱入射功率归一。各侧与级次 m 返回平均功率、收集功率和
开放谱权重 open_weight。关闭级贡献零。不把不同方向或波长的相干矩阵
直接平均。

## Edge handling / 截止处理

Let sx,sy be incident transverse wavevector components divided by k₀.
The m order has x=sx+m λ/P. For exterior index n the propagating
root q = √(n²−sy²−x²) reaches zero at a Rayleigh edge. Split at every
edge, each spectral or material knot and the ideal collection aperture
crossings. Find aperture crossings by solving axis_x x + |axis_z| q =
n cos(half angle) − axis_y sy and rejecting extraneous squared roots.
No complex interpolation is performed through an edge.

sx、sy 为入射横向波矢除以 k₀。各级 x=sx+m λ/P，在折射率 n 的端口中
传播根 q 为零时到达 Rayleigh 截止。按截止波长、谱密度及材料节点、
理想收集锥边界切分积分区间。按上式求锥边并排除平方产生的伪根。
不跨截止点插值复振幅。

On [a,b] use λ=a+(b−a)u²(3−2u). This flattens square-root endpoints.
Four-point Gauss–Legendre in each uniform u panel avoids exact grazing.
cutoffs includes one-sided interior probes at two detunings separated
by a factor of four when the corresponding interval exists. power_over_q
is a diagnostic on the propagating side. It is null on the closed side.
A finite ratio can indicate ordinary square-root onset. The test case
gives reflected −1 powers 0.002613 and 0.001325 at 599.94 and 599.985 nm.
A resonance can change the behavior. No exact grazing value is returned.
A stationary grazing zero order or numerically inseparable events are
rejected.

按上述三次换元平滑平方根端点。每个等长 u 子区间内用四点高斯求积，
不求精确掠射。每个截止点在存在相邻区间的各侧取两处探测，波长偏移
相差四倍。传播侧 power_over_q 用于观察平方根开启，关闭侧为 null。
示例在 599.94 和 599.985 nm 的反射 −1 级功率约为 0.002613 和
0.001325。共振可能改变该趋势。不返回精确掠射值。拒绝始终处于掠射的
零级及数值上无法区分的边界。

## Resolution / 分辨率

harmonics selects two increasing truncations from 1 to 6. Both must
cover all open orders. panels is 1–16 per segment. The solver also
limits combined depth, order and spectral work. Results use the higher
H and twice the specified panels. quadrature compares the two panel
counts at higher H. fourier compares both H at the finer panel count.
Each max includes totals, collection, layer absorption and per-order
powers. Band status is sampled only when both changes and the maximum
fine-grid matrix balance residual meet absolute atol. Each cutoff has
its own status based on probe Fourier changes. Neither proves a global
error bound. Narrow resonances may escape both meshes.

harmonics 给出 1 至 6 之间递增的两个截断阶，两者均须覆盖全部传播级。
每段 panels 取 1 至 16，总计算预算还约束层数、阶数与谱积分规模。
结果取高阶及两倍子区间数。quadrature 在高阶比较积分加密前后，
fourier 在细谱网格比较两阶。各自最大差涵盖总量、收集、分层损耗与
逐级功率。两项变化和细网格最大矩阵闭合差都满足绝对容差 atol 时，
全谱状态为 sampled。每个截止点另按探测位置的阶数变化给状态。
均不保证全域精度，两组网格可能同时漏掉窄共振。

| panels | R | quadrature.max | fourier.max |
|---:|---:|---:|---:|
| 1 | 0.143065 | 0.032135 | 0.000884 |
| 2 | 0.142159 | 0.000906 | 0.000863 |
| 4 | 0.142288 | 0.000129 | 0.000874 |
| 8 | 0.142260 | 0.000027 | 0.000922 |

Independent tests compare coplanar TE/TM on both sides of the cutoff,
an aperture edge at 585 nm and a triangular spectrum against midpoint
integration of a lossy uniform film. These are synthetic checks only.
独立检验覆盖截止两侧的共面 TE/TM、585 nm 收集锥边界及三角谱有损
均匀膜的中点积分。均为合成算例。

## Discrete lines with a divergent source / 有限发散锥与分立谱线

Choose lines and divergence together in place of spectrum. The example
uses a matched incident layer at a glass-to-air boundary. Each line
has a positive power weight. The cone extends beyond the critical angle.
同时使用 lines 与 divergence，省略 spectrum。下例为入射层折射率匹配的
玻璃到空气界面，各谱线按正功率加权，发散锥跨过临界角。

```js
const divergent = solve({task:'rayleighband',source:'synthetic',
  device:{period_nm:180,thickness_nm:80,fill:1,ridge_n:1.5,groove_n:1,
    incident_n:1.5,substrate_n:1},
  lines:[[500,1],[630,2]],divergence:{half_angle_deg:50,azimuths:4},
  cone:{axis:[0,0,1],na:0.9},panels:2})
console.log(divergent.T,divergent.collected,divergent.missed,
  divergent.above_critical_R,divergent.by_line[0].segments_deg)
```

Use 1–16 [vacuum wavelength nm, relative power] pairs. Normalize line
weights by their sum. Each line fills a circular cone centered on +z
with uniform **incident power per solid angle**, already intercepted by
the device. No extra projected-area weighting is applied. The same Stokes
vector is defined in the rotating local incident p,s basis of each ray.
This is an incoherent ray ensemble. Set device angle and azimuth to zero
or omit them. Require a positive half angle below 90°. The receiver
axis can tilt on either side. A tilted source chief ray, fixed laboratory
polarization and continuous spectral density with divergence are outside
this mode.

输入 1 至 16 个 [真空波长 nm, 相对功率] 对，权重按总和归一。每条谱线
在 +z 轴圆锥内按器件已截获的单位立体角功率均匀分布，不另乘投影因子。
每条光线各自旋转的局域 p,s 基内采用相同 Stokes 向量，各光线非相干。
器件角度和方位为零或省略，半角大于 0°、小于 90°，接收轴可在两侧偏转。
不覆盖倾斜主光线、实验室固定偏振和连续谱同时发散。

For each azimuth φ and line λ solve the following equation for positive
ρ = n_in sin θ inside the cone.

    (ρ cos φ + m λ/P)² + (ρ sin φ)² = r²

Use each exterior index for r. For coaxial collection also use NA. Split at those
angles and integrate in 1−cos θ, using the same cubic map as above.
For gratings, split each initial azimuth bin (azimuths even from 2–32,
default 4) when the radial sequence of open or accepted orders changes.
Use at least 1024 midpoint probes per turn for geometry only and double
that count on refinement, bisecting each sector. Fold y by symmetry for
axis[1] = U = V = 0. Each radial interval uses its integrated solid angle
and the probe nearest its weighted mean azimuth. segments_deg records the
fine representatives and normalized weights. Compare embedded 3/7 point
Gauss–Kronrod radial rules per panel and two harmonic cutoffs. Uniform
reduction retains four-point Gauss with panel doubling. Zero is allowed
as the lower cutoff only with no nonzero propagating order. If all fills
are 0 or 1 and only the zero order can propagate, homogeneous_reduction
uses rotational invariance and the uncoupled zero harmonic. Combined
work is limited to 65000 layer-weighted (2H+1)³ evaluations.

对每个方位角和波长，按上式求发散锥内 ρ 的正根，r 分别取两端折射率
，同轴收集时还取 NA。按角度分段后对 1−cos θ 作上述三次换元积分。segments_deg
记录细网格代表方向、径向区间与归一权重。方位初分 azimuths 为 2 至 32
的偶数，默认 4。光栅每周先用至少 1024 个方位中点检查几何，按各径向
区间的传播和接收级次变化分区，细化时探点加倍并二分各区。接收轴 y
分量与 U、V 同为零时利用镜面对称减半。各区间按积分立体角加权，取
最靠近加权平均方位角的探点。每面板比较嵌套 3/7 点高斯–克朗罗德
径向积分，均匀简化仍用四点高斯加倍面板。仅零级传播时允许低阶取 0。
若所有占空比均为 0 或 1 且仅零级传播，homogeneous_reduction 利用
旋转对称性与零级解耦。按层数和 (2H+1)³ 加权的总求解预算为 65000。

missed is power leaving the selected side outside the receiver.
above_critical_R and above_critical_T integrate rays where the transmitted
zero order is closed. Other grating orders can still transmit in that
region. All fractions use incident power as denominator. by_line reports
each conditional line result before weighting. open_weight and
accepted_weight are angular power fractions of the incident rays for
which an order propagates and reaches the aperture, independent of its
diffraction efficiency. For coaxial collection, geometry integrates allowed azimuth length
analytically first, then uses a separate radial quadrature. This checks
for sectors missed on both azimuth grids. status requires every line's
radial, azimuthal, harmonic, geometric and balance checks to meet atol.
This cannot exclude narrow optical resonances within the open sector.

missed 是选定侧落在接收锥外的功率。above_critical_R、above_critical_T
仅积分透射零级已关闭的入射方向，此时其他光栅级仍可能透射。各比例
以入射功率归一，by_line 给出各谱线加权前的结果。open_weight 与
accepted_weight 表示该级能够传播和进入孔径的入射方向权重，与实际
衍射效率分开。同轴时 geometry 先解析积分允许的方位角长度，再独立作径向
积分，可检出两组方位角网格均漏采的区域。各线的径向、方位、谐波、
几何与闭合差均须满足 atol。仍无法排除开放区域内的窄共振漏采。

At 50° half angle the receiver edge occurs at 36.86990° and the
critical angle at 41.81031°. Independent Fresnel integration checks
T ≈ 0.642940, collected ≈ 0.529212 and missed ≈ 0.113729. The
supercritical fraction 0.287136 reflects completely. In a second test
the initial binary grating at 630 nm with a 10° source cone has an open
fraction of 0.30403 for +1. Sector integration gives 0.30402585, compared
with 0.41321 from four unsplit azimuth midpoints.

半锥角 50° 时收集边界为 36.86990°，临界角为 41.81031°。独立菲涅耳
积分核对 T 约 0.642940、收集约 0.529212、漏收约 0.113729。超临界
部分占 0.287136，全部反射。另一测试在 630 nm 下用首例二元光栅和
10° 发散锥，+1 级几何开放比例为 0.30403，分区积分得 0.30402585。
原先未分区的四个方位角中点得 0.41321。

## Fixed off-axis receiver / 实验室固定偏轴接收

Use a unit cone.axis with nonzero z. The sign of z selects the output
side even if the receiver extends beyond that hemisphere. In lines mode
the aperture stays fixed as the source azimuth changes. collected and
missed divide by total incident power. receiver_fraction divides collected
by power leaving the selected side and is null at zero side power. Check
absolute powers and their errors when the side is weak.

cone.axis 是实验室单位向量。非零 z 分量的符号选择接收侧，锥口越过
半球边界时仍只收该侧。lines 模式下改变光源方位时接收轴保持固定。
collected 和 missed 均按总入射功率归一。receiver_fraction 是收集功率
占该出射侧功率的比例，该侧无功率时为 null。弱出射时应检查绝对功率
及其误差。

```js
const rad = Math.PI/180
const receiver = solve({task:'rayleighband',source:'synthetic',
  device:{period_nm:180,thickness_nm:80,fill:1,ridge_n:1,groove_n:1},
  lines:[[500,1]],divergence:{half_angle_deg:30},panels:8,
  cone:{axis:[Math.sin(20*rad),0,Math.cos(20*rad)],na:Math.sin(18*rad)}})
console.log(receiver.collected,receiver.missed,receiver.by_line[0].geometry)
```

Let a be the fixed receiver axis, β its half angle, N the receiver
medium index, and (x,y)=(ρ cos φ + m λ/P, ρ sin φ). At fixed φ the
edge satisfies

    aₓ x + aᵧ y + |a_z| √(N² − x² − y²) = N cos β.

Solve the quadratic in ρ, retaining only roots consistent with the
positive square root. Evaluate the actual direction against a at each
quadrature node. In the homogeneous reduction the admitted azimuth
fraction is analytic on each outgoing ring. The recorded angular splits
in that case are tangencies between rings and the receiver.

令 a 为固定接收轴、β 为半锥角、N 为接收介质折射率，x、y 如上。
固定方位角后，解关于 ρ 的二次方程并舍去平方产生的伪根。每个积分
节点均用实际出射方向检查孔径。均匀层简化时解析计算各出射圆环的
接收方位比例，记录的角度分割点对应圆环与接收锥相切。

Independently, geometry clips strips at fixed x against the source disk,
outgoing propagation disk and receiver. With u=x−m λ/P, integrate
dy / [n_in √(n_in²−u²−y²)] analytically, then integrate in x.
receiver_change compares 64 and 128 panels. geometry_error includes
both this change and the discrepancy with the optical quadrature.
These are checks of angular weights. They do not bound diffraction
efficiency errors within a narrow lobe.

geometry 独立按固定 x 的条带裁切光源区域、传播区域和接收锥。取
u=x−m λ/P，沿 y 解析积分上式的立体角权重，再沿 x 求积。
receiver_change 比较 64、128 段，geometry_error 同时检查该变化与
光学求积给出的接收权重偏差。几何检查无法界定窄瓣内的衍射效率误差。

In the matched example, the analytic overlap of two spherical caps
gives 0.2879117132 of incident power. Compute it by subtracting two
spherical triangle excesses from the two sectors. The optical result
is 0.2879117185. Tests also rotate the receiver by 57° in azimuth,
check containment and disjoint caps, and check full reflected-side
coverage. The 630 nm grating test with receiver tilt 60° and half angle
20° collects only the +1 transmitted order. With azimuths = 2, the
accepted weight improves from 0.34441 to 0.24666831 against independent
strip integration at 0.24666842.

折射率匹配例中，由两个球面扇区面积减去两个球面三角形超额，得到
重叠立体角占比 0.2879117132，光学计算为 0.2879117185。测试还检查
接收轴方位旋转 57°、完全包含、完全分离与反射侧全收集。630 nm 光栅
测试中，接收轴偏 60°，半锥角 20°，只收到透射 +1 级。azimuths = 2 时
接收权重由 0.34441 改善至 0.24666831，独立条带积分为 0.24666842。

For this case the test integrates power in Cartesian momentum coordinates
using a 5×5 Gauss rule on each side of the source/receiver intersection.
It obtains 0.00461560 against 0.00461724 from sectors. Both use the same
H=2 Maxwell solver. The largest absolute change in collected power
(collection_change) is 0.000229 from harmonic refinement. Inspect
radial, azimuthal and fourier for collected and missed power separately.
The case stays unresolved. Narrow angular features can evade both grids,
and many sector changes may exhaust the optical budget.

该例按光源与接收边界交点分两段，在直角动量坐标各作 5×5 高斯
积分得到收集功率 0.00461560，分区法为 0.00461724。两者共用 H=2
电磁求解器。收集功率绝对变化最大值 collection_change 为 0.000229，
来自谐波细化。可分别查看 radial、azimuthal 和 fourier 的收集与漏收
功率变化。该例仍未解析，过窄的角结构可能被两组采样同时遗漏，分区
变化太多也可能超出光学计算预算。

## Receiver harmonic audit / 接收功率的谐波截断检查

```js
const check = solve({task:'rayleighband',source:'synthetic',
  device:{period_nm:600,thickness_nm:80,fill:0.5,ridge_n:1.5,groove_n:1},
  lines:[[630,1]],divergence:{half_angle_deg:10,azimuths:2},
  cone:{axis:[Math.sqrt(3)/2,0,0.5],na:Math.sin(Math.PI/9)},
  harmonics:[1,2],receiver_harmonics:[3,4]})
console.log(check.collected,check.receiver_steps,check.by_line[0].receiver_audit)
```

In lines mode, specify two increasing cutoffs above the base pair through
12. Recompute only fine nodes with an accepted propagating order, even
when that order carries zero base power. The base cutoff must already
include all propagating orders. The 65000 work cap covers both grids and
these additional evaluations. In the uniform reduction only harmonic zero
couples, so the audit reuses the cached analytic reduction.

lines 模式可在基础两阶之上再指定两个递增截断值，最高 12。仅在细网格中
有传播级进入孔径的节点重算，基础级次功率为零也要检查。基础截断仍须
包含全部传播级。额外计算计入原有 65000 预算。均匀层简化时只有零级
耦合，复用已有零级解。

receiver_steps integrates over the weighted lines. Each step compares
with the preceding cutoff, starting with the finer base solve. Powers
are fractions of incident power. signed_change preserves sign and
absolute_change sums absolute differences before averaging over orders,
rays and lines. radial_change compares the signed correction on embedded
radial grids per line, then averages magnitudes. Inspect receiver_audit
per line for order totals, work and net correction. These checks can
flag status as unresolved. The main collected, missed, R, T and A all
retain the original common cutoff. No higher-order azimuth refinement
is implied. Narrow lobes and oscillatory harmonic tails remain possible.

receiver_steps 对谱线加权，每步从上一个截断值比较，起点为基础细阶。
功率均按入射功率归一。signed_change 保留正负号，absolute_change 在按
级次、方向和谱线求和前先取绝对值。radial_change 比较嵌套径向积分给出
的修正差，再按谱线加权其绝对值。逐线 receiver_audit 给出各级收集功率、
成本和总修正。这些检查可使状态变为 unresolved。主结果 collected、
missed、R、T、A 保持同阶。高阶未重新细化方位角，窄瓣与截断振荡
仍可能影响结果。

At H = 2, 3, 4, collected power is 0.00461724, 0.00460625, 0.00459669.
The 14 accepted nodes require 28 extra solves (15008 work units).
Independent paired 3×3 Cartesian quadrature per region gives H4 minus
H2 of −0.00002066, versus −0.00002056 from sectors. Both use conical.
The last step changes power by 0.00000956 and gives no tail bound.

该例 H = 2、3、4 的收集功率为 0.00461724、0.00460625、0.00459669。
14 个接收节点增加 28 次求解，成本 15008。独立直角坐标分区各用 3×3
配对积分，H4 与 H2 之差为 −0.00002066，分区法为 −0.00002056。两者
共用 conical。末步仍变化 0.00000956，无法由此界定剩余截断误差。
