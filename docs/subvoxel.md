# Small voxel structures above glass / 透明基底上方的小型体素结构

```js
const solve=require("./os_photonics/subvoxel.cjs")
const sphere={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"sphere":{"center_nm":[0,0,90],"radius_nm":60,"diameter_cells":3,"n":[1.5,0.02]}}
const pair={task:"subvoxel",wavelength_nm:532,substrate_n:1.5,pitch_nm:20,
  origin_nm:[0,0,32],cells:[{ijk:[0,0,0],n:[1.5,.02]},{ijk:[2,1,1],n:1.7}]}
for (const input of [pair,sphere]) {
  const r=solve(input)
  console.log(r.status,r.diagnostics,r.history,r.scattering_nm2)
}
```

Use [voxeliter](voxeliter.md) cubic cells, or its partial-volume sphere
grid with center_nm. All lengths including vacuum wavelength are in nm.
Transparent background_n defaults to 1. The half-space z≤0 has real
substrate_n from one to four times the host index. Cube faces can touch the interface. Spheres
require positive clearance. Use passive absolute indices n or [n,κ].
Default incidence from above along −z, polarization "x" (default),
"y" or a complex Jones pair, unit field referenced to z=0, exp(−iωt). Cross sections refer to
incident irradiance. Multiply by irradiance in W/m² and 10⁻¹⁸ for W.
Scattered channels exclude the specular beam. Per-site absorption and
moments follow voxeliter. Shift the incident phase when comparing with
[interfacebody](interfacebody.md), which uses the center as origin.

采用 voxeliter 的整立方体列表或含 center_nm 的部分体积球网格。长度与真空波长均用
nm。上方折射率默认 1，下方透明半空间占 z≤0，折射率为上方的 1 至 4 倍。立方体可贴面，
球体须留正间隙。材料用被动绝对折射率 n 或 [n,κ]。默认入射沿 −z，偏振 x、
y 或复 Jones 矢量，界面原点处入射前向场为单位幅值。截面乘入射辐照度和 10⁻¹⁸ 得 W。散射通道
不含镜面背景。与 interfacebody 对照复场时注意该模块以粒子中心为相位参考点。

## Feedback and far powers / 反馈与远场功率

Use the free-space GMRES solve with the incident plus Fresnel-reflected
drive. At each further step add the field of the previous moments
reflected from the interface, including self reflection. The host
wavenumber is k, index ratio m, q is transverse wavenumber in units k,
w=√(1−q²) and v=√(m²−q²) use outgoing roots. For source j, target i
put H=k(z_i+z_j) and r=k times their lateral distance. With u the
transverse propagation unit vector at azimuth φ relative to that
lateral displacement, s=ẑ×u, p±=∓w u+q ẑ, the reflected dyad is

```
Gij = i k³ ∫ dw exp(i w H) ⟨exp(i q r cos φ)
      [rs s sᵀ + rp p+ p−ᵀ]⟩φ
rs=(w−v)/(w+v)       rp=(m²w−v)/(m²w+v)
```

Integrate from i∞ through zero to one with a split at v=0. Pair
opposite azimuths and average the constant, cosine and cosine-squared
terms. The symmetry-reduced midpoint count is 8 ceil((qr+30)/16).
Cache by (r,H) before rotating the radial, transverse and normal
components into xyz. The off-diagonal radial-normal terms have opposite
signs. Stop the evanescent tail at H(Im w−√(m²−1))=40.

先在入射及镜面反射背景中用 GMRES 求自由空间体素问题。之后每轮在背景上加入上一轮
所有偶极经界面返回的场，含自反射。按上式在两个光线边界分段积分，角平均后按
横向间距和高度和缓存，转回 xyz 基。径向与法向的两个交叉项符号相反。高空间频率尾部
按上式截断，角平均节点随横向相位增长。

Independently sum moment spectra over sites for each direction. Integrate
upper direct plus reflected intensity coherently, and transmitted intensity
weighted by v/|w| over ordinary and supercritical channels. Work uses only
the original background, 4π k Im Σ E_bg*·p. The free-space far integral
inside voxeliter is discarded. Compare work against total radiated and
absorbed power. Modes still use point samples of the reflected kernel
within a cell. Partial volume improves curved geometry but cannot resolve
all near-surface gradients.

另按方向求和偶极谱，上方直接与反射散射相干叠加，下方按 v/|w| 加权分普通与超临界
辐射。做功只使用原始背景场，并与总散射加吸收核对。每格反射核仍采用点采样。部分
体积改善了曲面几何，靠近表面的强梯度仍需检查格距。

## Numerical limits / 数值限制

max_cells defaults to 64 occupied sites. Cubes allow up to 256,
spheres up to 64. Above a budget of 64, store the reciprocal reflected
dyadic once per unordered pair. Apply its transpose in the reverse
direction without conjugation. diagnostics.packed_bytes counts only
this array, 72 n(n+1) bytes for n sites. Work remains quadratic. Require 0.01≤H≤24, r≤6, r/H≤4 for all pairs.
The inner solve accepts rtol, max_iterations, restart as in voxeliter.
feedback_steps defaults to 12 (24 with sphere_gradient, range 0–32). Stop when the largest site norm of
the change in feedback field is ≤feedback_rtol (default 10⁻⁷ in incident
amplitude units). Inspect history. Strong feedback may fail to converge.

Base panels 1–8 (default 3), azimuth_nodes 6–48 (default 12). Double
radial panels and far azimuth counts. green_change measures changes in
cylindrical dyad components divided by 1+norm in units k³. angular_change
uses far channel changes divided by total scattering. balance normalizes
work mismatch by scattering plus absorption. quadrature_rtol (default
10⁻⁵) tests all three. These estimates exclude grid bias, error from
the fixed azimuth rule in G, truncation of the high-q tail, and possible
amplification by ill-conditioned feedback. Check all statuses, including
over_budget, inner_unresolved, feedback_unresolved, quadrature_unresolved
and power_unresolved. A computed result never certifies grid convergence.

max_cells 默认 64，球体最多 64，立方格最多 256。预算超过 64 时，
每对格点只存一个反射张量，反向用转置，不共轭。packed_bytes 仅计
该数组字节数，非内存峰值。所有格点对满足上述几何范围。内层容差沿用 voxeliter。
外层监测每点返回场变化的最大范数，强反馈可能不收敛。径向面板、远场方位节点加倍，
检查格林张量变化、辐射积分变化与做功闭合。误差估计不覆盖格距、反馈核固定方位规则、
高频截断和病态放大。须查看状态和迭代历史，computed 也不保证网格收敛。

## Synthetic checks / 合成检验

Run `node tests/subvoxel.cjs`. The single-cell volume-equivalent dipole
agrees with interfacebody. A noncoplanar pair tests rotations. Forced
iteration and quadrature failures retain warnings. The example sphere's
independent [submie](submie.md) reference is 836.370877 nm² scattering
and 486.482526 nm² absorption. Differences below are numerical minus
reference in nm². All partial grids reproduce the volume 904778.684 nm³.
At diameter 3, setting feedback_rtol to 10⁻¹⁰, panels to 4 and
azimuth_nodes to 18 changed scattering by 0.000003 nm².

| diameter cells / 直径格数 | partial Δsca | partial Δabs | full cube volume shift Δsca | full cube remainder Δsca |
|---|---:|---:|---:|---:|
| 2 | −6.952746 | −6.442565 | — | — |
| 3 | −2.742901 | −3.346929 | +664.289471 | −15.138289 |
| 4 | −1.674075 | −2.051275 | −73.218799 | −1.759538 |

For the separate full-cube raster put material wherever the cell center
falls inside the sphere. Volume shift is the exact equal-raster-volume
sphere minus target at fixed center. Remainder is raster minus that
equal-volume sphere. The gap changes with radius, so this sensitivity
cannot uniquely separate geometry from discretization.

单格与等体积偶极对照，非共面双格核对旋转对称性。表中偏差均为数值减独立球体
多极解，单位 nm²。部分体积球保持总体积。另用格心法生成整格球，体积项为等网格
体积球与目标球的多极解差，剩余项为整格结果减等体积球解。球心固定，半径变化也会
改变间隙，故该敏感性不能唯一分离几何误差与离散误差。


## Annular and sector collection / 环带与扇区收集

```js
const run=require("./os_photonics/subvoxel.cjs")
const two={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,80],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[8,2,1],"n":1.7}],"collection":{"inner_na":1.1,"na":1.4,"analyzer":[0,0,1],"span_deg":60,"azimuth_deg":0}}
const r=run(two)
console.log(r.status,r.collection)
```

Optional collection uses the same fixed lab x,y frame as
[submie](submie.md). side defaults to "substrate", or use "upper".
The accepted transverse NA is inner_na (default zero) through na.
The azimuthal sector has center azimuth_deg (default 0, ±360°)
and full width span_deg in (0,360°], default 360°. Azimuth runs from
+x toward +y on **both** sides and wraps across zero. The top-level
polarization sets the incident Jones state. Explicit collection.stokes must
match that pure input. The analyzer, if given, is a unit 3-vector on
the Poincaré sphere, e.g. [−1,0,0] selects y, [0,0,1] selects (1,i)/√2.

可选 collection 沿用 submie 的固定实验室 x,y 基。side 默认 substrate，亦可取 upper。
横向 NA 从 inner_na（默认零）到 na。扇区中心 azimuth_deg 默认 0，宽度 span_deg
默认 360°，允许跨零点。两侧均从 +x 向 +y 计角。顶层 polarization 指定 Jones 态，
显式入射 stokes 只能与之相同。可选 analyzer 为庞加莱球单位方向，
[−1,0,0] 选 y，[0,0,1] 选 (1,i)/√2。

We coherently sum all dipole contributions **within** a direction,
rotate each ray to the objective axis keeping its local azimuthal basis
fixed, then sum powers across directions. This reverses the upper-side
p component before mapping radial and azimuthal components into lab x,y.
s_nm2 and p_nm2 are local polarization powers. stokes_nm2=[I,Q,U,V] uses
Q=|Ex|²−|Ey|² and U+iV=2 Ex* Ey after transport and integration.
selected_nm2 integrates the squared analyzer projection, or equals
collected_nm2 without an analyzer. fraction divides collected_nm2 by all
scattering, null when total scattering vanishes. No background or detector
loss is included. Multiply nm² by 10⁻¹⁸ and incident W/m² for W.

每个方向内相干求和。理想物镜保持局部方位基不变，把各光线转向光轴，上方 p 分量
先反号。各方向之间按功率积分。s_nm2、p_nm2 为局部偏振截面，实验室基 Stokes
按上式计算。selected_nm2 为检偏后截面，未检偏时与 collected_nm2 相同。
fraction 为检偏前收集量占全部散射的比例。未计背景和探测器损耗。

Check collection.status in addition to the source status. Split the
radial quadrature at the critical circle and integrate in host w or
Im w. Use periodic azimuth nodes with a shifted coarse grid for the
full circle, Gauss nodes over the exact angular interval for sectors.
Halve radial panels and angular count separately at fixed moments.
The largest Stokes or channel changes divided by collected_nm2 are
tested against quadrature_rtol. A weak selected channel may need more
accuracy. A failing source gives source_unresolved when moments exist.
These checks do not bound spatial or material errors.

独立检查 collection.status。径向在临界圆处分段，整圈用错开粗细网格的周期积分，
扇区用实际角区间上的高斯积分。在固定偶极矩下分别减半径向面板和方位节点。
按收集总量归一化各分量变化，同 quadrature_rtol 比较。弱检偏通道需另行加密。
上游未收敛但已返回偶极矩时标为 source_unresolved。该检查不包含空间离散与材料误差。

### Synthetic checks / 合成对照

Use the sphere above with collection
`{"inner_na":1.1,"na":1.4,"analyzer":[-1,0,0]}`. At 90 nm center
height, submie yields 91.872667 nm² collected and 14.613595 nm² selected.
The voxel differences below have opposite signs in these two channels.

对上节球体加此环带与正交线检偏，球心高度 90 nm。多极参考解的收集与检偏截面
分别为 91.872667 和 14.613595 nm²。下表为体素减多极解，两路偏差符号相反。

| diameter cells / 直径格数 | Δ collected nm² / 收集 | Δ selected nm² / 检偏 |
|---|---:|---:|
| 2 | −0.506950 | +0.435565 |
| 3 | −0.389614 | +0.226136 |
| 4 | −0.264936 | +0.144285 |

For the two-site example the circular analyzer selects 0.000213452 nm²
at sector center 0° and 0.003129635 nm² at 90°. This compares the same
fixed input with different angular stops. Rotating sites, input and
sector together preserves circular power and reverses Q,U at 90°.
Changing span_deg to 360 gives quadrature_unresolved at azimuth_nodes=12
despite a passing source. Set azimuth_nodes=24 for the full annulus.
Its 0.009806930 nm² selected power agrees with six disjoint 60° sectors
within 10⁻¹² nm². The tests separately check a narrow-sector circular
sign against the transmitted x dipole at 45° azimuth.

双格样例在扇区中心 0° 和 90° 时，圆检偏截面分别为 0.000213452 与 0.003129635 nm²。
保持输入不变，只改变角窗。若将结构、入射偏振和扇区同步转动 90°，圆检偏功率不变，
Q 和 U 反号。整环时默认 12 个基础方位节点仍提示未收敛，改为 24 后与六个扇区
之和相差不到 10⁻¹² nm²。另以单偶极窄扇区解析极限核对圆偏振符号。


## Coherent receive mode / 相干接收模式

```js
const solve=require("./os_photonics/subvoxel.cjs")
const input={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,80],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[8,2,1],"n":1.7}],"collection":{"inner_na":1.1,"na":1.4,"analyzer":[0,0,1],"span_deg":60,"azimuth_deg":0,"receive":{"source":"synthetic","irradiance_W_m2":1000000,"reference_sqrt_W":[1e-8,2e-8],"phase_rad":[0,1.5707963267948966,3.141592653589793,4.71238898038469]}}}
console.log(solve(input).collection.receive)
```

Add collection.receive with an explicit analyzer, a source label, positive
incident irradiance_W_m2, complex reference_sqrt_W as [real,imaginary]
and 1–48 phase_rad settings. The receive port accepts one ideal mode
uniform per square root of solid angle over this sector after polarization
transport. Orthogonal spatial modes do not reach the balanced detector.
The reference is a separate mutually coherent wave at the same wavelength,
in the same output mode. No incident or specular wave enters the signal.
No detector gain, exposure, noise or saturation is assumed.

在 collection 内提供 receive，并显式设置 analyzer。参数包括来源、垂直于光束的辐照度、
参考振幅 [实部,虚部]（√W）及 1 至 48 个弧度相位。理想接收端口只取偏振传输后
在该扇区内按立体角归一化的均匀模式。正交空间模式不进入平衡探测器。参考光独立、
同波长、互相干并与输出模式重合。信号不含入射与镜面光，未模拟增益、曝光、噪声或饱和。

### Phase convention / 相位约定

The incident Jones state is specified at z=0 before reflection. Strip the common outgoing
spherical propagation factor exp(i k_side r)/r. Define the receive phase
origin at (origin_xy_nm,0), lateral coordinates default [0,0]. A source at
(x,y,z) contributes exp(−i k q [(x−X) cos φ + (y−Y) sin φ]). The downward
spectrum includes exp(i k w z). In the host the direct upward path has
exp(−i k w z) and the specular return has exp(i k w z). Moving both object
and receive origin by the same lateral shift preserves the complex port.

For analyzer [Q,U,V] use a Jones ket with its larger component real
positive, choosing x at a tie. For Q≥0 it is (c,(U+iV)/(2c)) with
c=√((1+|Q|)/2). Otherwise it is ((U−iV)/(2c),c). Project by its conjugate
transpose. Calibrate the reference to that gauge if changing analyzer.

界面 z=0 处指定反射前入射 Jones 态。去除接收侧公共球面传播因子，接收相位原点为
(X,Y,0)，横坐标 origin_xy_nm 默认 [0,0]。取上述横向相位和上下行纵向相位。
物体与接收原点同步横移，复振幅不变。检偏 Jones 矢量以较大分量为正实数，
等幅时选 x，取共轭转置投影。改变检偏器时应按此相位约定重新标定参考臂。

Write F for the analyzer-projected field including the Fresnel factors
in the existing power integral, before its k⁴ scaling. With Ω the accepted
solid angle, integrate k² F dΩ/√Ω on the upper side. On the substrate
side use k² √m (v/w) F dΩ/√Ω. Here dΩ=|w| |dw| dφ/(m v) below.
This retains the factor |w|/w=−i above critical NA, invisible to an
intensity-only measurement. amplitude_nm is the resulting complex
overlap, coupled_nm2 its squared modulus, and efficiency is the fraction
of selected_nm2 coupled (null at zero selected power).

取功率积分中含菲涅耳项且未经 k⁴ 缩放的检偏复场 F，按上述公式作相干积分。
基底侧换元留下 |w|/w，超临界时为 −i，单看强度无法判别该相位。
amplitude_nm 为复重叠，模平方是耦合截面。efficiency 为其占检偏截面的比例，
检偏功率为零时返回 null。

The signal A in √W equals amplitude_nm times 10⁻⁹ √irradiance_W_m2.
For complex reference B, phase t, use |A±B exp(it)|²/2 in W. The
difference is 2 Re(cross_W exp(−it)) with cross_W=A B*. To compare
with [phasefit](phasefit.md), supply separate uncertainty, saturation,
stationarity and cross-power bounds. Check receive.status independently.
Refinement compares complex changes with √selected_nm2. fringe_change_W
propagates the larger change through the balanced response at worst
reference phase. It excludes grid and calibration errors and does not
certify phase near a null.

平衡输出功率分别为 |A±B exp(it)|²/2，差值沿用 phasefit 符号。反演时另需完整的
误差、饱和、稳定性和交叉项上界信息。单独检查 receive.status。复振幅变化以检偏
截面平方根归一，fringe_change_W 将较大变化按最不利参考相位传至差分功率。
不包含网格与标定误差，零点附近相位无保证。要求各格点到接收原点的横向距离
乘 k 和最大 q 不超过 24。The same lateral phase limit is 24 radians per site.

The synthetic example gives A ≈ (−6.87533−9.70777i)×10⁻⁹ √W, efficiency 0.662963,
balanced power −5.25817×10⁻¹⁶ W at t=0. Tests cover a matched empty host,
four-step recovery, phasefit bounds, translations and site-order changes.
At n=1+10⁻⁷ the weak single-cell volume response is compared with the exact
forward cone integral of (1+w) exp(i k z(w−1)) and a narrow supercritical
s-sector with analytic factor 2v/(v+i u), u=Im w.

样例耦合比例约 0.662963，零步进平衡功率约 −5.25817×10⁻¹⁶ W。检验包括无散射、
四步相移、独立 phasefit 约束、同步平移和格点重排。另用弱反差单格前向圆锥解析
积分及超临界窄扇区透射相位复核。


## Jones excitation and absorbed heat / Jones 激励与逐格吸收热源

```js
const solve=require("./os_photonics/subvoxel.cjs")
const q={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,32],"cells":[{"ijk":[0,0,0],"n":[1.8,0.08]},{"ijk":[1,0,1],"n":[2,0.1]},{"ijk":[0,1,1],"n":[1.3,0.06]}],"collection":{"inner_na":1.1,"na":1.4,"analyzer":[0,0,1],"span_deg":60,"azimuth_deg":0,"receive":{"source":"synthetic","irradiance_W_m2":1000000,"reference_sqrt_W":[1e-8,2e-8],"phase_rad":[0,1.5707963267948966,3.141592653589793,4.71238898038469]}},"polarization":[[1,0],[0,1]],"basis":true,"heat":{"source":"synthetic","irradiance_W_m2":1000000}}
const result=solve(q)
console.log(result.jones,result.basis,result.heat)
```

Supply polarization [[Re Ex, Im Ex],[Re Ey, Im Ey]] in the lab frame
at z=0. A nonzero pair is divided by its positive norm and reported as
jones=[a,b]. Overall phase is preserved in the receive port. Supply
incident irradiance separately to set the power. The example has
V=2 Im(a* b)=+1 at propagation along −z. No assumption about the name
of a handedness convention is needed. Only pure states are solved.

polarization 采用界面原点处实验室 x,y 基的复数对。以正范数归一化非零输入，
返回 jones=[a,b]，接收端保留整体相位。另给辐照度决定绝对功率。沿 −z 传播时
上例按 V=2 Im(a* b) 取 +1。只解纯偏振态。

Optional basis=true adds two solves on the same geometry, sharing
the reflected dyadic with the direct Jones solve. For each cell use
the x and y exciting vectors F and G and the scalar loss factor C:

```
Hxx = C |F|²      Hyy = C |G|²      Hxy = C F† G
A = |a|² Hxx + |b|² Hyy + 2 Re(a* b Hxy)
```

basis.matrices stores xx_nm2, yy_nm2, xy_nm2 (the upper-right entry),
the signed interference term, predicted A and its difference from the
direct local absorption. The calculation recovers C through the two
diagonal powers and normalized vector overlap. Lossless sites give zero.
l1_error_nm2 sums absolute local discrepancies, compared with total
direct absorption using quadrature_rtol. If a receiver is present,
basis.receive also checks the complex port against a A_x + b A_y,
normalized by the two-channel amplitude norm. Inspect basis.status
and basis.receive.status separately. This checks linearity and numerical
consistency with the same discrete operator. It cannot assess grid bias.

可选 basis=true 额外求解 x 和 y 两次，共用直接 Jones 求解的反射张量。各格激励向量
分别为 F、G，C 为各向同性局部损耗因子。由对角吸收量和归一化矢量内积重建右上角
复交叉项。无损格各项均为零。逐格预测值同直接解之差取绝对值再求和，以直接总吸收
归一，用 quadrature_rtol 检查。若配置接收端口，另检验复振幅的线性叠加，分别检查
两个状态。相同离散算子的结果一致不能说明网格误差已足够小。

Optional heat requires source and irradiance_W_m2, the latter matching
receive.irradiance_W_m2 if supplied. It assumes all absorbed power becomes
heat at that site. Use the direct solution for power_W = A I ×10⁻¹⁸.
interference_W is a signed part of this total, never a second heat source.
Use volume_m3 of the occupied material and its centroid center_m in the
interface coordinates. For a partial sphere these differ from a full
voxel and the shifted field sample. The cell-average density_W_m3
integrates to integrated_W. This is a source map only, without thermal
diffusion, boundary transfer, fluorescence or index feedback. An unresolved
direct solve withholds the map. A failed basis check withholds the signed
decomposition but does not change the direct power.

可选 heat 需提供来源与辐照度，若同时配置接收端，两者辐照度须相同。假设吸收能量
全部在局部转热。用直接解计算 W，带符号 interference_W 已计入总量，不可重复相加。
体积取实际材料占用量，center_m 取界面坐标下的材料质心。部分体积球采用材料质心，
与移位场采样点有区别。密度为格内材料平均值。未包含热扩散、边界传热、荧光或折射率
反馈。直接解未收敛时不返回热图，基底矢量重建未通过时保留直接解功率并省略交叉分解。

### Independent weak pair / 独立弱反差双格极限

Two equal cells in a matched host lie at equal height with displacement
(pitch,pitch,0). Let r be separation, t=kr and Vc the cube volume.
For n=1+η+iη and host index one, leading terms are

```
Hxx ≈ 2η k Vc
Hxy ≈ Hxx 2 Re[2η(1+i) Vc Gxy / (4π)]
Gxy = exp(it) (3−t²−3it) / (2r³)
```

At η=10⁻⁵ and 20 nm pitch, Hxy agrees within 5×10⁻⁶ relative.
The three-cell synthetic example instead has total absorbed power
24.587093 pW. Local interference contributions are approximately
−1.539, +0.361 and +0.907 fW. Tests check the sign by mirroring the
structure and reversing V, plus global phase, partial volume and failures.

匹配背景下相距一个 x 格距和一个 y 格距的两个同高弱反差格，按上式独立计算。
η=10⁻⁵、格距 20 nm 时，交叉项相对差小于 5×10⁻⁶。上方三格合成样例总吸收
24.587093 pW，局部干涉项约 −1.539、+0.361、+0.907 fW。测试通过结构镜像与反转
V 核对符号，另查整体相位、部分体积及未收敛状态。

## Equal heat, opposite thermal contrast / 同功率相反温差

With both packages installed run `python examples/odd_heat.py`.
Use [Physics c02eef5](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2).
Synthetic 20 nm cubes, normal incidence from +z toward the substrate,
532 nm, Jones (1,±1)/√2. Two outer cubes at z=50 nm exchange their
absorptions, while the center cube at z=30 nm stays unchanged. Each
case generates 2.39373 nW. The outer power difference is ±60.98 pW.
Do not add the interference term to the already combined density.

Use a homogeneous conductor with k=1 W/(m K), minimum corner
(−30,−10,0) nm and dimensions (60,40,60) nm. The z=0 face is at
300 K. The other faces are insulated. Transfer watts by integrating
constant densities over aligned subcells. Test both total heat removal
and top mean rise, ΣPᵢ zᵢ/(k area).

For x measured from the left edge and a=π/(60 nm), project the top
rise onto −cos(ax) using area **average**. In depth, the first lateral
mode has Green factor sinh(az)/(k a cosh(aH)) at the top. Averaging
over each outer source cube multiplies its depth factor by ±sin(ad)/(ad)
for cube side d. The center has zero lateral moment. This independent
continuum solution gives ±0.246947 mK. Refinement tests the heat
transfer and conduction of the assumed volume sources. It does not
validate the optical voxel model or continuum conduction at nanoscales.

同一合成结构的两种线偏振产生相同总热量和顶面平均温升，但左右两格
热源互换，顶面的第一横向余弦矩反号。横坐标从左边界起算，取负余弦，
正值表示右侧较热。每个光学立方体按 1、2、4 倍分辨率保守传给热学网格。
用深度一阶矩和独立格林函数同时核对，另查边界排热。只验证给定分片热源
和均匀热导的合成数值模型，不能据此推断纳米尺度实际导热或光学收敛。


## Uniform sphere source correction / 均匀球源反馈修正

```js
const solve=require("./os_photonics/subvoxel.cjs")
const closeSphere={"task":"subvoxel","wavelength_nm":27000,"substrate_n":1.5,"sphere":{"center_nm":[0,0,102],"radius_nm":100,"n":[2.5,0.12],"diameter_cells":3},"feedback_steps":32,"feedback_rtol":1e-9,"sphere_feedback":"uniform","heat":{"source":"synthetic","irradiance_W_m2":1000000}}
for (const sphere_feedback of ["point","uniform"]) {
  const r=solve({...closeSphere,sphere_feedback})
  console.log(r.status,r.diagnostics.consistency,r.absorption_nm2,r.scattering_nm2)
}
```

The default sphere_feedback "point" keeps the point-sampled reflected
Green tensor. Optional "uniform" requires a sphere grid. It corrects the
**real** part of the reflected operator for the field of a uniform source
throughout the ball. It does not constrain the computed polarization to
be uniform. The existing free-space operator, imaginary part, radiation
and material losses are unchanged.

默认 point 保留逐点反射格林张量。可选 uniform 仅用于球网格，校正反射算子实部，
使其对均匀球源复现体积平均场。求解时各处极化仍可不同。自由空间算子、反射虚部、
辐射和材料损耗计算不变。

For fixed target i, each reflected dyadic component satisfies the host
Helmholtz equation throughout the source ball. Its average for a uniform
polarization density equals the center response times
F=3(sin x−x cos x)/x³, x=kR. This follows by integrating each plane wave
over the ball, including evanescent waves with the same squared wavevector.
For real dimensionless blocks G and normalized occupied volumes w_j, use

```
D_i = F G(i,center) − Σ_j w_j G_ij
B = Σ_i w_i (D_i + D_iᵀ)/2
ΔG_ij = D_i + D_jᵀ − B
```

The correction is reciprocal under site exchange and transpose, hence
it contributes zero imaginary work. By mirror symmetry the weighted mean
of D is symmetric. Summing the corrected blocks over source volumes thus
restores the required response at every target. diagnostics.consistency
reports the largest row residual before and after correction, divided
per row by one plus the target Frobenius norm in units k³. The post-check
also participates in quadrature_rtol. This identity checks one spatial
source pattern. It cannot establish grid convergence for nonuniform fields.

固定目标点后，反射核在整个源球内满足上方介质的亥姆霍兹方程。将每个平面波在球内
积分可得上式形状因子 F，倏逝波同样满足色散关系。用材料占用体积归一化得到 w_j。
校正保持交换格点并转置的互易性，不改变虚功。由几何镜像对称性，D 的体积均值为
对称矩阵，故校正后对均匀球源的加权行和恢复目标。consistency 给出校正前后最大
行残差，逐行以 1 加目标无量纲张量的 Frobenius 范数归一化。校正后残差参与容差检查。
该恒等式只验证一种空间源型，不能保证非均匀场网格收敛。

### Close-gap stress test / 小间隙压力测试

Synthetic sphere radius 100 nm, gap 2 nm, index 2.5+0.12i, substrate
index 1.5, air host, three cells across. Repeat at 5320 nm with the
same synthetic indices. Compare against [submie](submie.md) order 14
with five base panels. Entries are signed (voxel/reference−1) in percent.

合成球半径 100 nm，间隙 2 nm，折射率 2.5+0.12i，空气背景，基底折射率 1.5，
直径三格。两波长沿用相同合成折射率。参考为 14 阶、基础面板数 5 的 submie。
表内为体素解除以参考解减一，单位百分比。

| λ nm | feedback | scattering / 散射 | upper / 上方 | supercritical / 超临界 | absorption / 吸收 |
|---|---|---:|---:|---:|---:|
| 27000 | point | +0.1490 | +0.1584 | +0.1519 | +0.1232 |
| 27000 | uniform | −0.0378 | −0.0271 | −0.0356 | −0.0744 |
| 5320 | point | +0.1435 | +0.4633 | +0.1595 | −0.6892 |
| 5320 | uniform | −0.0406 | +0.2863 | −0.0288 | −0.8721 |

The shorter wavelength loses absorption accuracy even while all listed
radiation errors shrink. The L1 difference of the local absorption maps
is about 0.42% of the point model total at either wavelength. Only
integrated observables have a multipole reference here. No independent
local heat accuracy or applicability of bulk materials at 2 nm is implied.
Run `node tests/subvoxel.cjs` to reproduce the improvement and counterexample.

较短波长下列出的辐射误差虽减小，吸收误差却增大。两种波长下，逐格吸收变化的
绝对值之和约为 point 总吸收的 0.42%。只有积分量与多极解独立核对。未验证局部热源
精度或 2 nm 间隙下体材料模型的适用性。测试保留了改善与反例。


## Linear polarization density inside a sphere / 球内极化密度梯度

```js
const run=require("./os_photonics/subvoxel.cjs")
const q={"task":"subvoxel","wavelength_nm":5320,"substrate_n":1.5,"sphere":{"center_nm":[0,0,102],"radius_nm":100,"n":[2.5,0.12],"diameter_cells":3},"feedback_steps":32,"feedback_rtol":1e-9,"sphere_feedback":"uniform","heat":{"source":"synthetic","irradiance_W_m2":1000000},"sphere_gradient":true}
const r=run(q)
console.log(r.status,r.heat.centroid_m,r.diagnostics.gradient)
```

Optional sphere_gradient=true (default false) changes the **direct**
free-space interaction for a partial sphere grid at kR≤2. It works
independently of the uniform reflected correction above. The two
corrections can be combined. The implementation applies the additional
real interaction through the outer iteration, sharing the same matrix
for all polarizations. Default feedback_steps rises to 24. A strong
response may still return feedback_unresolved. The original emission
and material-loss equations are unchanged.

可选 sphere_gradient=true 用于 kR≤2 的部分体积球网格，默认关闭。它修正自由空间
直接相互作用，独立于上节的均匀源反射修正，两项可同时使用。新增实部作用与界面反馈
一起外迭代，各偏振共用同一矩阵。开启后默认最多 24 次反馈更新，强反馈仍可能不收敛。
辐射和损耗公式不变。

### Construction / 构造

For X=(r−center)/R, K=kR, q=K|X| the real scalar Helmholtz convolution
with source X_d in the ball is

```
4π/k² X_d [(cos K + K sin K − K² cos K/3) 3j₁(q)/q − 1].
```

The term proportional to X_d alone solves the inhomogeneous equation.
The remaining regular l=1 solution matches the outgoing exterior at R.
Apply k² I plus the Hessian, then restore the spherical contact term.
Subtract X_d times the existing constant-density result. This cancels
the contact term and leaves a nonsingular discrete sum over differences
X_jd−X_id. D_id denotes the exact minus discrete action at site i.

对球内线性源 X_d，标量亥姆霍兹核卷积实部如上式。线性特解与一阶正则球波叠加，
在边界匹配出射波。施加 k² I 加 Hessian，恢复球形主值接触项。减去 X_d 倍的
常量源结果后接触项抵消。余下的离散求和使用源坐标差。记精确作用减离散作用为 D。

With material volume fractions w_i normalized to sum to one, the field
sites obey Σ w_i X_i=0 and Σ w_i X_i X_iᵀ=I/5. In units of inverse ball
volume the reciprocal update to each pair block is

```
B_de = Σ_i w_i (X_id D_ie + X_ie D_idᵀ)/2
ΔG_ij = 5 Σ_d (D_id X_jd + X_id D_jdᵀ) − 25 Σ_de X_id B_de X_je.
```

The last term removes the double projection. The correction preserves
the constant response by inversion symmetry. diagnostics.gradient reports
maximum unnormalized row residuals (Frobenius norm over all three test
gradients) before and after correction. A residual above quadrature_rtol
returns gradient_unresolved. It does not measure higher-order density errors.

利用场采样点的零一阶矩与各向同性二阶矩构造互易校正，末项消去重复投影。
反演对称性使常量源作用保持不变。diagnostics.gradient 为三个测试梯度合并后的
无量纲最大行残差，修正后超差返回 gradient_unresolved。该指标不约束高阶源误差。

### Axial shift and limits / 轴向偏移与限制

heat.centroid_m weights material centroids by absorbed power. For sphere
grids heat.field_site_centroid_m applies the same powers to the field
sample positions as a sensitivity check. Both are null at zero absorption.
Neither estimates a spatially varying density inside each occupied cell.

下表给出上节球体的 z 质心，单位 nm。heat.centroid_m 以材料质心按功率加权。
球网格另给 heat.field_site_centroid_m，使用相同功率与场采样位置作敏感性对照，
不更改热图。零吸收时质心为空。两者均未解析单格内部的吸收梯度。

| λ nm | submie | uniform, 3 cells | uniform + gradient, 3 | field sites, 3 | uniform + gradient, 4 |
|---|---:|---:|---:|---:|---:|
| 5320 | 102.172302 | 101.550688 | 102.245989 | 102.265465 | 102.238623 |
| 27000 | 100.503088 | 100.409465 | 100.698252 | 100.589599 | 100.644181 |

At 5320 nm the correction restores the shift toward +z relative to the
102 nm center. Changing deposition locations alone would miss the field
error. The three-cell absorption cross section changes from 279.221 to
281.542 nm² against 281.678 nm² from submie. At 27000 nm the centroid
error grows from 0.094 to 0.195 nm. Four cells still give a 0.141 nm
error there. These are synthetic comparisons, not a universal error bound.
The multipole reference passes the integrated moment check only.

5320 nm 下修正后的偏移方向与多极解一致，三格吸收截面从 279.221 变为 281.542 nm²，
多极解为 281.678 nm²。27000 nm 下三格质心偏差从 0.094 增至 0.195 nm，四格仍有
0.141 nm 偏差。结果仅限合成对照，参考多极解只通过了积分矩检查。

Run `node tests/subvoxel.cjs`. In an independent long-wavelength test with
matched substrate, the incident x field has gradient along z. Its symmetric
trace-free part is screened by the static quadrupole factor 5/(2ε+3)
while the antisymmetric part is unscreened. For relative permittivity ε,
the internal xz and zx gradient coefficients normalized by the incident
xz gradient are [5/(2ε+3) ± 1]/2. At kR≈0.001257 both complex values
agree within 10⁻⁶.

独立长波检验在匹配基底下分解线性场。对称无迹部分由静电四极响应屏蔽，反对称
部分不受屏蔽。按入射梯度归一后，两项复梯度与解析极限相差均小于 10⁻⁶。

## Full-circle angular error / 整周方位积分误差

For fixed solved moments and fixed polar nodes, diagnostics.azimuth_error_nm2
bounds the absolute error from the fine periodic azimuth sum in each
scattered power cross section. diagnostics.polar_increment_nm2 gives a
signed interval for fine minus coarse polar quadrature with exact
azimuth integrals. It cannot bound the remaining polar error. These
fields supplement the refinement status. They exclude restricted pupils,
moment error, Green integration, voxel discretization and floating point.
A zero or tiny estimate can fall below roundoff.

Each dipole pair contributes a trigonometric polynomial of degree at
most two times exp(i t cos(φ−α)), with |t| ≤ k q D. D is the diagonal of
the lateral bounding box. At M periodic azimuth nodes use n=M−2
Chebyshev roots to interpolate the exponential as a polynomial of degree
n−1 in the cosine. The resulting product has harmonics below M. The
unit-interval variable here spans [−1,1]. The nodal polynomial has norm
2^(1−n), and the nth derivative has modulus |t|ⁿ. Apply the real
remainder theorem after rotating the complex error onto the real axis
at the evaluation point. Bound the quadrature discrepancy by twice
the uniform remainder or twice the original magnitude, whichever is
smaller. Sum pair amplitudes using the squared sum of dipole norms
including evanescent decay, the s projection norm 1 and the p projection
norm √(|w|²+q²). Propagate both polar rules' bounds into their difference.

运行 `node tests/subvoxel.cjs`。两个体素横向相隔 (400,20) nm，
固定极角节点时，12 与 48 个方位节点所得总散射截面相差约
1.14×10⁻⁴ nm²。24 节点方位误差界约 6.57×10⁻¹¹ nm²，
但粗细差检查仍可能未通过。误差界只针对固定偶极矩的整周积分。

## Analyzer and coherent port / 检偏与相干接收

For the collection pupil read collection.diagnostics.azimuth_bound.
power_nm2 applies separately to each Stokes component, s, p, total and
selected powers as cross sections. With a coherent receive port,
amplitude_nm bounds the complex amplitude error in modulus and balanced_W
bounds each signed complementary power difference. Hold the dipoles,
polar nodes and all reference settings fixed. No error bound for
ratios, combined solver error, or actual hardware.

After rotation to global axes each site's polarization factor has degree
at most two. Power products have degree at most four. Use the bounding
box diagonal for pair separations and the farthest distance from the
specified phase origin for coherent amplitudes. Bound the projected
field norm by the quadrature sum of s and p envelopes. Each normalized
Stokes matrix and ideal analyzer has operator norm one.

On a full turn substitute n=M−d in the periodic argument above for
degree d. For a sector of angular width L radians, map [−1,1] to the
sector. A Bernstein ellipse of parameter exp(β) reaches imaginary
angle h=(L/2)sinh β. A degree-d trigonometric polynomial bounded by one
on the real axis grows by at most exp(d h), by applying the maximum
modulus principle to the associated Laurent polynomial times z^d on
the disk and reversing for the exterior. The plane-wave factor grows
by at most exp(t sinh h). Sum the Chebyshev coefficient bounds from
degree 2M, since M-point Gauss-Legendre integrates through 2M−1.
Positivity of weights gives the normalized angular error factor

    min(2, 4 exp(d h + t sinh h − 2Mβ)/(1−exp(−β))).

Minimize over sampled β. These are exact-arithmetic estimates.
The regression includes 68° and 165° sectors and a full turn.

整周算例中，接收相位原点相对首个体素偏移 (−200,32) nm。12 个
方位节点的零相移差分约 10.25 pW，48 点约 0.449 pW。24 点的
方位误差界已低于 0.003 pW。积分误差应与接收信号本身比较，
散射总功率收敛不足以判断暗端读数。

## Oblique illumination / 斜入射

```python
from os_photonics import solve
q = dict(task="subvoxel", wavelength_nm=532, substrate_n=1.5,
         origin_nm=[0,0,32], pitch_nm=20, angle_deg=56,
         cells=[dict(ijk=[0,0,0], n=[1.5,.02])])
for pol in ["x","y"]:
    v = solve(dict(q,polarization=pol))["result"]
    print(v["illumination"], v["absorption_nm2"])
```

Take θ=angle_deg in [0,90), measured from −z, and
φ=incident_azimuth_deg in [−360,360], from x toward y. Both default
to zero. For a=cos φ, b=sin φ, use unit direction
(sin θ a,sin θ b,−cos θ) and unit incident p=(cos θ a,cos θ b,sin θ),
s=(−b,a,0). Rotate the input Jones pair (X,Y) from the normal frame to
p,s coefficients (aX+bY,−bX+aY). Thus x means p only at φ=0 modulo a
sign. Use these same transported input axes for basis and incident Stokes.
Output analyzer axes and azimuth sectors keep their previous definitions.
Reflected p reverses both transverse components and retains its z component.
illumination.rs and rp use this vector basis. Field phase zero at (0,0,0).
Use irradiance perpendicular to propagation for heat and coherent receive.

上述合成单体素在 56°、方位角零时，x、y 偏振的吸收截面分别约
2.840625、1.271343 nm²。与等体积独立点偶极模型核对时，需换算中心
相位。试样及接收参考点同时横向平移 Δ 时，复接收振幅仍应乘以
exp(i k∥·Δ)。此处未验证有限光束或真实颗粒离散精度。

## Excitation through glass / 玻璃侧全反射照明

Add `incident_side="substrate"` to the Python request above. Default
"upper" retains illumination from the host. For substrate incidence
measure θ from +z in the glass, using the same incident_azimuth_deg.
The incident p vector now has z component −sin θ. Let m be the ratio
of substrate to host index, k the host wavenumber, Q=m sin θ, V=m cos θ.
The outgoing W=√(1−Q²) has nonnegative real and imaginary parts. The
host driving field at height z contains exp(i k W z) times the lateral
phase with in-plane wave vector kQ(a,b). Its s and p factors are

    ts = 2V/(V+W)
    tp = 2mV/(V+m²W),   p_host=(W a,W b,−Q).

Divide both by √m to keep the same incident irradiance as for unit host
illumination. illumination.ts and tp are electric ratios before this
factor. The returned direction is that of the incident wave in glass.
For Q>1 the drive decays into the host. Cross sections still refer to
beam-normal irradiance **in glass**. No division by evanescent normal
flux. The specular beam is excluded. For substrate drive use
feedback_rtol times the largest background drive norm at a site as
the stopping threshold. The last iteration change is a diagnostic.

合成单体素与上例相同，改从玻璃侧 56° 入射。x、y 偏振吸收截面
约 4.127870、2.428951 nm²。取上侧独立点偶极的响应张量，另按
切向电磁场连续求驱动，在正入射、30°、临界角及 56° 分别核对
三个复偶极分量。临界角附近需检查角度与折射率误差。这里没有
模拟真实棱镜、有限光斑或界面粗糙度。

## Coherent annular illumination through glass / 玻璃侧相干环形照明

```python
from os_photonics import solve
q = {"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,32],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[2,1,1],"n":[1.7,0.03]}],"feedback_rtol":1e-10,"glass_pupil":{"na":1.4,"inner_na":0.8,"source":"synthetic","power_W":0.001,"origin_xy_nm":[9,15]},"collection":{"na":1.4,"inner_na":0.8,"analyzer":[1,0,0],"receive":{"source":"synthetic","origin_xy_nm":[9,15],"phase_rad":[0,1.57],"reference_sqrt_W":[0.0001,0]}}}
r = solve(q)["result"]
print(r["status"],r["illumination"],r["heat"],r["collection"]["receive"])
```

Supply glass_pupil instead of the plane-wave incidence parameters and
heat. Specify the input NA limits in the glass, an origin_xy_nm in the
interface plane (default [0,0]), source label and total power_W.
Use a full annulus with constant complex Jones coefficients in the
transported frame per unit solid angle. All phases coincide at the
given interface point before refraction. Set collection independently.
Omit receive.irradiance_W_m2. The reference irradiance is power_W
divided by the **glass wavelength squared** by Parseval. The angular
field amplitude is 1/√Ω over Ω sr. Integrate over glass solid angle,
including the electric transmission factors and 1/√m of the glass
plane-wave model. Thus heat.power_W is absolute. The normalized nm²
quantities refer to this reference irradiance. The receive channel
excludes specular reflection and uses its own coherent reference.

Use radial (4–32, default 10) and azimuth (6–48, default 16) as base
orders. Split μ=cos θ at the critical value and integrate in
√|μ−μcritical|. Fine orders double both counts. Compare fields separately
with halved radial and shifted halved azimuth rules. Scale maximum site
differences by √Ω. Exceeding quadrature_rtol returns illumination_unresolved
and blocks heat conversion. These are diagnostics, not error bounds.
The phase variation from the lateral offset must be under 32 rad.

For equal illumination and collection annuli with x input and x analyzer,
compare amplitude_nm with m k² Σ pⱼ·Eⱼ, using dimensionless incident
background fields at each site and **no conjugation**. Change the far
azimuth by π, use the glass solid angle element |W| d|W| dφ/(mV)
and substitute the two interface transmission coefficients. The identity
includes the −i phase of supercritical collection. Run
`node tests/glasspupil.cjs` for subcritical, mixed and supercritical checks.

上述合成例在玻璃中输入 1 mW，NA 为 0.8–1.4，约 79.35% 入射功率
在临界角以上，两个体素合计吸收约 62.084 nW。折射率匹配且 NA 为
0–0.85 时，独立 voxfocus 积分与本模型均得约 52.450 nW。未验证
实际物镜的切趾、透过率、像差或体素材料的适用性。

### Both outgoing hemispheres / 两侧总功率

With glass_pupil, inspect `r["beam"]` from the same example.
reflected_W covers the lower glass and transmitted_W the upper host.
Each adds the empty-interface background, all scattered power in its
hemisphere and the signed cross term with the background. The collection
receiver still sees scattered light alone. Integrate the cross terms
over the incident annulus with the illumination origin and phases.
Positive cross power on one side is possible.

Let λg be the wavelength in glass in nm and k the host wavenumber in
rad/nm. For unit-normalized incident angular amplitudes, the outgoing
scattered term contains i k²/λg times the radiating dipole sum. Express
both overlap integrals per unit glass solid angle. Below the interface
the scattered s,p sums carry √m times ts,tp of the upward drive, including
for evanescent host waves. The background reflection coefficients in
the downward radial and azimuthal bases are 1−tp/m and ts−1. Above
the interface the background carries W/(√m V) times ts,tp and the
solid angle ratio is mV/W. Only propagating host directions contribute
to this background. interference_error_W checks the sum of the two
cross terms plus the independently computed work on the dipoles.

Check beam.status in addition to the source. Radial and azimuth changes
compare the empty backgrounds and interference terms separately, using
the same dipoles. The threshold uses quadrature_rtol times input power.
This check can miss errors comparable to the change caused by a weak
scatterer. Compare absolute diagnostics with your intended signal.

混合光瞳例中，玻璃侧干涉项约 −231.48 nW，空气侧约 +166.72 nW。
忽略干涉会同时误判两侧的通量变化。将照明与接收 NA 都设为
1.1–1.45，空界面上方无传播功率，加入两个体素后上方约 0.335 nW。
匹配介质时，用 voxfocus 独立核对反射和透射。结果只适用于给定
合成离散模型，未计弱信号探测噪声。

### Coherent receiver with the empty-interface field / 镜面背景与相干读数

Print `r["beam"]["receive"]` in the annulus example. Use this channel
when the interface background and scattered light both reach the
specified analyzer and uniform single mode. collection.receive still
reports the isolated scattered field. Both use the same complex external
reference and the same far-field phase convention.

Clip the glass illumination to the common NA range with the receiver.
Integrate only its angular sector, using the phase difference between
the two lateral origins. Weight glass reflection by the radial and
azimuthal coefficients above. Weight upward transmission by √m times
tp and ts in glass solid angle. Divide by the geometric mean of the
two **original** solid angles. Convert the empty angular spectrum into
the receiver's outgoing spherical-wave convention with −i, then add
the scattered amplitude before forming watts and phase-stepped frames.

change_W sums interference_W and scattered_W, avoiding subtraction
of nearly equal total powers. amplitude_change_sqrt_W adds the two
amplitude refinement changes. Compare that diagnostic with the weak
signal scale. The status tests the incident amplitude scale and the
underlying beam and port checks. No shot noise or reference drift.

上例空背景模式约 73.5943 µW，散射单独耦合约 0.7411 nW，干涉项
约 −30.5966 nW，合成变化约 −29.8555 nW。改接收 NA 至 0–0.7
后与照明环带不重叠，理想空背景为零。匹配介质、接收模式完全
匹配入射模式时，单模干涉项应等于整个透射半球干涉项。

## Did the specimen change? / 参考通道与复增益漂移

Run `python examples/coherent_pilot.py`. Pass the printed request field
to `python -m os_photonics.coherent_pilot` or call
`os_photonics.coherent_pilot.infer(**request)`. Supply two stationary
states blank and sample. Each has simultaneous science and pilot
[phase stepping](phasefit.md) frames on the named clock. Give matched
window_s in seconds and calibrated complementary plus_W and minus_W.
error_W bounds the difference error after dark correction. Keep a
fixed reference convention across the two states in each channel.
Each sequence may have a different constant offset. Stationarity and
the calibrated upper bound cross_limit_W must be supplied independently.

Assume a common nonzero complex transfer per state affecting both
cross terms. Fixed channel-specific scale factors cancel. The four
cross terms B,U,S,V (blank science and pilot, sample science and pilot)
obey

    1 + contrast = (S/B)(U/V)(1 + ε),

where contrast is the relative complex science field change and ε the
fractional change of the pilot field before the common transfer.
pilot_change_radius bounds |ε|. The example uses ε=0. Enclose each
phasefit rectangle in a complex disk. For numerator x±r, denominator
y±s use center x/y and radius (r+|x/y|s)/(|y|−s). Multiply disks with
all first and second order terms. A disk containing zero cannot serve
as a divisor. Unverified transfer sharing, unsynchronized windows,
saturation and unknown pilot drift leave the inference unresolved.
The relative power interval concerns the coupled signal before reference
interference. No resolution claim if the contrast disk includes zero.

合成照明模型给出相对场变化约 −0.000208+0.003167i，功率相对变化
约 −0.000406。样品阶段另乘 1.003 exp(0.007i)。没有同步参考时，
完全不变的样品只需改变复增益便可产生相同的两路科学读数。稳定
参考可区分这两种解释。允许参考自身相对复场变化 0.004 时区间又
包含零。这里未用真实漂移或噪声数据，独立通道增益变化会破坏模型。

## Equal power and depth centroid / 同功率同重心的瞬态区别

With [OS Physics at c02eef56](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
and this package installed, run `python examples/transient_depth.py`.
Use 532 nm steady absorption rates for a 5 ns rectangular drive. In
a synthetic conducting column 20 nm square and 180 nm high, three 20 nm
absorbers have centers z=30,90,150 nm. The glass surface is z=0.
Compare a glass annulus of NA 1.02–1.15 with a mutually incoherent
mixture of NA 0–0.55 and 1.37–1.49. Adjust incident powers to match
10 nW total heat and its first depth moment. The incident powers
differ. Absorption is converted to heat instantly in each full cube.
Use 1 W/(m K), 2×10⁶ J/(m³ K), an ideal 300 K bath at z=0,
initial equilibrium and all other faces insulated.

Map density times volume to watts. Split each slab uniformly over
1, 2 or 4 thermal cells with links kA/h and boundary link 2kA/h.
Check 5×10⁻¹⁷ J delivered. Under continuous drive both profiles give
the same steady surface rise Σ Pᵢ zᵢ/(kA). Compare transient mean
temperature rise over 160–180 nm to an independent sine expansion.
With b=(j+1/2)π/H, project the source and sensor using exact slab
averages of sin(bz). Multiply their product by 2/(H A k b²). The
temporal factor rises as 1−exp(−k b² t/C) then decays with the
same rate after shutoff. Compare 256 and 512 terms.

吸收重心约 67.86 nm。稳态顶面温升相同，5 ns 末端上层平均温升
解析值约 0.20061 和 0.20995 K，15 ns 时两者顺序反转。只区分
这两个设定的来源。热网格加密没有验证光学离散、材料数据、纳米
尺度傅里叶传热或传感器带宽。未采用实测数据。

### Finite thermal exposures / 有限时间温度读数

The same script exercises `python -m os_photonics.thermal_gates`
and `os_photonics.thermal_gates.bound(**request)`. Use the script's
settings and a profile's power_W in W per slab, indexed from the bath.
All slabs have the same thickness d_m and cross-section area_m2.
The sensor averages the final slab. Two rectangular windows_s in
seconds can straddle switch-off. Offset is added to both intervals.
Gain is a common positive scale on temperature rise. Independent
residual errors are bounded by error_K after baseline subtraction.

Average each temporal exponential exactly, splitting at switching
times. The tail after N modes is bounded by

    8 P H³ / (3 π⁴ A k d² N³),

since each slab projection is at most 2/(bd) in magnitude, each
temporal factor lies in [0,1], and the sum of (j+1/2)⁻⁴ for j≥N
is bounded by the integral of x⁻⁴ from N by convexity. For each clock
subinterval bound the average change per mode by half the interval
width divided by gate duration, using the difference of its endpoint
values. Sum with absolute modal coefficients. Form early/late ratios
inside each clock panel after dividing out gain and inflating errors
by the reciprocal minimum gain. Null ratio indicates insufficient
positivity. These are numerical enclosures without directed rounding.

合成窗口为 3–5、13–17 ns，共同增益 ±5%，每个读数误差限 0.2 mK。
时钟偏移 ±50 ps 时，各窗口单独的区间均有重叠，联合比值区分两种
指定分布。允许 ±200 ps 时，第二种分布取 −192.601 ps、增益
1.000214，即可在给定误差内匹配第一种分布的标称两次读数。
此歧义允许两种解释对应不同的未知时钟和增益。不能外推到已知
同一时钟的配对实验。脚本用均匀加热的稳态抛物线作独立检查。

## Several objectives / 多个物镜

For one incident plane wave set collections to 1–16 collection
objects in place of collection. The returned collections are in
request order. They reuse the same dipoles, interface feedback and
far-field spectrum evaluator. Inspect status on each collection and
its optional receive port. Use one irradiance across all receive
ports and heat. Use separate solves for basis.
Overlap is allowed, so never assume that reported powers partition
the scattered light. See [array patch](array_patch.md) for a two-sided
example with a periodic comparison.

单平面波可将 collection 改为含 1 至 16 项的 collections，复用偶极、
界面反馈与远场谱求值器，结果与请求同序。逐项检查收集及可选接收
端口的状态。各端口与热源共用辐照度。基矢检验另算。
孔径可能重叠，功率不一定可加。

### Focused receiver bank / 聚焦照明的多路接收

With the earlier glass_pupil example q, use

```python
from os_photonics import solve
first = q.pop("collection")
q["collections"] = [first, dict(side="upper",na=1),
                    dict(first,side="upper",na=.98)]
r = solve(q)["result"]
if r["status"] == "computed" and r["beam"]["status"] == "computed":
    for c,p in zip(r["collections"],r["beam"]["receivers"]):
        print(c["status"], c["collected_nm2"], None if p is None else p["status"])
```

For focused input omit heat and every receive.irradiance_W_m2.
The input pupil supplies the common normalization. collections reports
scattered light. Each corresponding beam.receivers entry contains the
coherent total mode including the empty interface, or null when no
receive was requested. A failed source or flux check invalidates
the total-field ports. The ports can overlap, so their powers do
not in general sum to the outgoing flux.

聚焦输入由照明孔径统一归一化，省略 heat 和各端口的辐照度。
collections 仅含散射光，beam.receivers 同序给出含空界面背景的相干
总模式，未指定 receive 处为 null。光源或通量检查未过时总场端口
不可用。端口可能重叠，功率不一定能相加。
