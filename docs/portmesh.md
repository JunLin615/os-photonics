# Staggered-grid port transfer / 交错网格端口场传递

```js
const vectorchannel=require('./os_photonics/vectorchannel.cjs');
const portmesh=require('./os_photonics/portmesh.cjs');
function guide(k) {
  return {wavelength_nm:1000,spacing_nm:500/k,
    index_grid:Array.from({length:2*k},()=>Array(3*k).fill(1.5))};
}
const fields=vectorchannel(guide(4)).modes[0].fields;
const input={...guide(3),source:'synthetic TE10',field_spacing_nm:125,fields};
const r=portmesh(input);
console.log(r.before.net_W,r.residual.net_W,r.launch.forward_W,r.launch.backward_W,
  r.launch.residual_net_W,r.total_balance_error_W);
```

## English

Use the explicit transverse fields path of [vectorlaunch](vectorlaunch.md).
Provide source, vacuum wavelength_nm, optional z_nm, source fields and
their pitch field_spacing_nm. Supply the receiving [vectorchannel](vectorchannel.md)
input including index_grid and spacing_nm. By default the aligned rectangular
windows must have the same center, axes and dimensions. See coverage
below for a smaller source window. The code checks
each extent to relative tolerance 10⁻¹², using the receiving extent in
the integration. The source may have up to 65536 square cells. Record
physical registration and field normalization with source. All fields
refer to one plane and frequency, exp(−iωt), +z forward. Complex
Cartesian peak fields are in V/m and A/m. The result fields can be
passed directly to vectorlaunch on the target mesh.

**Area projection.** Reconstruct a constant field on each sample's
rectangular control area. For Ex and Hy, there are Nx intervals in x
and Ny+1 nodal supports in y, including half intervals at the walls.
Ey and Hx use the transposed layout. Along an axis with s source and t
target cells, use integer coordinates from 0 to 2st. The dual-cell edges
of both grids then fall at integers, even for non-nested grids. Integrate
each source value over its intersection with a target support, divide
by that support's area and do this separately for E and H. No local
rescaling or impedance assumption is applied.

The averages give the L² orthogonal projection P onto target constants.
For the signed axial power B(E,H) = Re ∫ (Ex Hy* − Ey Hx*) dA / 2,

    B(E,H) = B(PE,PH) + B(E−PE,H−PH).

The cross terms vanish by zero mean over each target support. before,
after and residual report these three net_W terms and the integrated
squared transverse norms E2_V2 and H2_A2. flux_bound_W is
√(E2_V2 H2_A2)/2 by Cauchy–Schwarz. The code integrates residuals
directly on the intersections. unresolved_E_fraction and
unresolved_H_fraction are the respective lost squared-norm fractions,
null for zero input norm. Signed power can vanish while a norm is large.
These identities hold for the specified reconstruction only. Source
aliasing, sub-cell features and errors in the assumed area profiles
are outside this calculation.

**Readout.** launch holds the complete modal decomposition on the
receiving mesh. mesh_balance_error_W compares original flux against
the mesh residual plus launch.input_net_W. total_balance_error_W also
separates launch.projected_net_W from launch.residual_net_W, and is
null if there are no resolved modes. The latter residual belongs to
the modal projection and is distinct from the grid transfer residual.
Neither gives absorption or radiation by itself. This is a prescribed
trace comparison. It does not solve an interface or convert the mesh
impedance mismatch into a physical reflection. The projected fields
need not be orthogonal, unit-power port bases. Do not treat them as
such without checking independently.

In the synthetic example the input is 1 W. The grid residual is
0.015373 W, the projected forward power 0.983621 W, the backward power
3.23×10⁻⁹ W and the modal residual 0.001006 W. Run
`node tests/portmesh.cjs` for TE10 discrete admittance and an independent
72-bin overlap, grid reversal, complex counterpropagation, half weights
and complete cancellation of 1 W of alternating fine stripes.

## 中文

沿用 vectorlaunch 的显式横向场接口。给出来源 source、真空波长、可选
z_nm、源 fields 及其间距 field_spacing_nm。目标端采用 vectorchannel 的
index_grid 和 spacing_nm。默认两个矩形窗口须同心、同轴、物理尺寸相同（小窗口见下文），
尺寸相对容差 10⁻¹²，积分按目标尺寸。源截面最多 65536 个方格。
来源中应记录配准和归一方式。采用同一频率、同一平面、+z 向前、
exp(−iωt) 复峰值场，单位 V/m 和 A/m。输出 fields 可直接用于目标网格
的 vectorlaunch。

每个场值在对应控制面积内按常数重建。Ex 与 Hy 在 x 方向取整格，
在 y 方向取结点控制区，两端半宽，Ey 与 Hx 相反。轴上源和目标分别有
s、t 格时，以 2st 为全长的整数坐标即可精确定位两组分界。对相交面积
求加权平均，分别处理电磁场，不做局部功率归一或阻抗假设。

这是目标分片常数空间的 L² 正交投影。目标控制区内残差平均为零，
故上述有符号通量分解的交叉项消失。before、after、residual 分别报告
源场、目标平均场和网格遗漏场的净功率、电磁场模方积分及柯西上界。
残差按相交面积直接积分。两种 unresolved 比例分别表示遗漏的模方占比，
原场对应范数为零时返回 null。即使净功率为零，也可能遗漏很强的场。
等式只对所选重建成立，无法恢复源网格混叠或格内未知细节。

launch 给出目标端完整模态分解。mesh_balance_error_W 检查网格传递，
total_balance_error_W 进一步包含模态分解，没有可用模式时后者为空。
网格遗漏和模态遗漏需分开，都不能直接判为吸收或辐射。本方法比较指定端面场，
不求解界面散射。网格阻抗差导致的反向分量不代表物理反射。映射场不保证
仍是正交归一的端口基。

合成例输入 1 W，网格遗漏 0.015373 W，目标前向 0.983621 W、
后向 3.23×10⁻⁹ W，模态余量 0.001006 W。测试用 TE10 的离散导纳和
独立 72 格积分对照，并核验网格互换、复数双向场、边界半权及 1 W 交替
细条纹在粗网格上完全抵消的情形。

## Partial coverage / 局部覆盖

```js
const portmesh=require('./os_photonics/portmesh.cjs');
const grid=(w,h,a)=>Array.from({length:h},()=>Array.from({length:w},()=>[a,0]));
const p={source:'synthetic half core',wavelength_nm:1000,spacing_nm:250,field_spacing_nm:250,
  index_grid:Array.from({length:4},()=>Array(6).fill(1.5)),
  fields:{Ex_V_m:grid(3,5,0),Hy_A_m:grid(3,5,0),Ey_V_m:grid(4,4,1e7),Hx_A_m:grid(4,4,-4e4)},
  coverage:{center_nm:[-375,0],exterior_norm_limit_W:0.05,source:'synthetic budget'}};
const r=portmesh(p);
console.log(r.coverage);
```

For a smaller axis-aligned source window use coverage.center_nm=[x,y],
the center in target coordinates. The entire source rectangle must lie
within the target, allowing 10⁻¹² relative roundoff at the walls. Use
the original source edge layout at the boundary of this smaller window.
Intersection lengths are evaluated in target-cell units, including
partial control areas. No renormalization by measured fraction is used.
The example covers the left half of a 1500 × 1000 nm receiver.

**All ordinary outputs, including launch, are for the zero extension
of the measured field.** Inspect coverage for the effect of the unknown
part U. Its absence from the data does not imply a physical zero field.
For each transverse component the model permits any square-integrable
completion over U, with a common upper limit B in W on

    ∫ᵁ ( |Eₜ|²/Z₀ + Z₀ |Hₜ|² ) dA / 4 ≤ B .

Provide exterior_norm_limit_W and its source inside coverage, using
vacuum impedance Z₀ and complex peak fields. Net flux or the mapped
field norm cannot establish this bound. Without B a partial window
returns missing_exterior_limit and withholds intervals. Other statuses
are complete, conditional and no_resolved_modes. The intervals exclude
reconstruction and modal solver errors. Position and measurement errors
require explicit bounds as described below.

Let w=(Hy,−Hx). Use the target real modes and power Gram matrix G of
vectorlaunch. For mode i take the electric dual eᵢ from row i of G⁻¹
applied to the modal E fields and the magnetic dual wᵢ from column i
applied to the modal w fields. Integrate their piecewise constant target
reconstructions on uncovered area only. The missing amplitude is

    δaᵢ± = ∫ᵁ (δE · wᵢ ± eᵢ · δw) dA / 4
    Kᵢⱼ = ∫ᵁ (Z₀ wᵢ · wⱼ + eᵢ · eⱼ / Z₀) dA / 4 .

The result sensitivity_gram is K. By Cauchy–Schwarz each per_mode
amplitude lies in a disk of radius √(B Kᵢᵢ) around the returned
forward or backward complex center. The radius is attainable for one
coefficient in this model, by a scaled field proportional to
(Z₀ wᵢ, ±eᵢ/Z₀) in (E,w) coordinates. The individual forward_W and
backward_W intervals use squared distances of that disk from zero.
The extremes need not be jointly attainable or solve Maxwell boundary
conditions for a particular source.

For coherent total directional power, use M=(G+Gᵀ)/2. When strict
diagonal dominance certifies positive definiteness, tr(M K) bounds
the squared operator norm in this power metric. Apply the triangle
inequality to the square root of each measured directional power with
radius √(B tr(M K)). Otherwise joint intervals are null. These bounds
cover the retained modes only and give no missing-radiation estimate.

The synthetic example with B=0.05 W gives a radius of 0.163811 √W and
forward interval [0.005947,0.163814] W. The test uses the analytic
half-plane TE10 result K₀₀=(η+1/η)/4, η=Z₀ times modal admittance,
and constructs a field reaching its bound. Another completion has
zero signed flux yet projects about 0.134 W in each direction.

小窗口通过 coverage.center_nm 指定源矩形中心在目标坐标系中的 [x,y]，
单位 nm。源矩形须同轴并完全位于目标内。按实际相交面积积分，含截断的
边缘控制区，不按覆盖率重归一。示例覆盖 1500 × 1000 nm 接收面的左半边。

**包括 launch 在内的常规输出均对应实测区域之外补零的场。** 未测区 U
的影响见 coverage。用 exterior_norm_limit_W 和 source 给出上式中正定
横向电磁场范数的独立上限 B。净通量或已测场本身不能提供这个上限。
部分覆盖且缺少 B 时返回 missing_exterior_limit，不给出区间。
其余状态为 complete、conditional 和 no_resolved_modes。区间不包含重建及模式求解误差。
配准和测量误差需另给上限，见下文。

沿用目标模式功率矩阵 G，分别用逆矩阵第 i 行组合电场、第 i 列组合磁场。
在未测区按上式积分得到 sensitivity_gram。单模正反向振幅各落在以补零
投影为圆心、半径 √(B Kᵢᵢ) 的复平面圆盘内。每个系数可单独达到边界，
但不同分量不一定能同时达到各自极值。仅假定窗外场平方可积，特定光源的
麦克斯韦边界条件可能进一步限制结果。

总功率采用对称功率矩阵 M。严格对角占优且对角元为正时，用 √(B tr(M K))
约束功率平方根的变化，否则联合区间为空。仅覆盖保留模式，不估计辐射损耗。
合成例 B=0.05 W 时振幅半径约 0.163811 √W，正向区间
[0.005947,0.163814] W。测试另用 TE10 半面解析极限及达到边界的场核验，
并构造了净功率为零、双向各投影约 0.134 W 的反例。

## Bounded translation / 有界平移误差

```js
const portmesh=require('./os_photonics/portmesh.cjs');
const grid=(w,h,a)=>Array.from({length:h},()=>Array.from({length:w},()=>[a,0]));
const p={source:'synthetic strip',wavelength_nm:1000,spacing_nm:250,field_spacing_nm:250,
  index_grid:Array.from({length:4},()=>Array(6).fill(1.5)),
  fields:{Ex_V_m:grid(1,5,0),Hy_A_m:grid(1,5,0),Ey_V_m:grid(2,4,1e7),Hx_A_m:grid(2,4,-4e4)},
  coverage:{center_nm:[-125,0],center_error_nm:[375,0],exterior_norm_limit_W:0.001,source:'synthetic budget'}};
const r=portmesh(p);
console.log(r.coverage.forward_W,r.coverage.registration.forward.max_measured_W[0]);
```

In coverage, center_error_nm=[dx,dy] gives independent nonnegative
absolute position limits about center_nm on the target x and y axes.
Supply coverage.source for the limits and any exterior norm budget.
The entire window must stay inside the receiver at every allowed
position. Omission means a fixed specified position. When there is no
credible position limit, do not interpret the fixed-position result as
a bound on the physical signal. Translations move all measured complex
fields rigidly. This model excludes rotation, scale and axial phase changes.
For measured field errors use measurement_error below.

A source control edge meeting a target control edge changes the overlap
formula. In each axis partition the entire error interval at all such
events, including both staggered families. With s and t source and target
cell counts and pitches h and d the candidate centers are

    ((j−t)d − (i−s)h)/2     for i=0,…,2s and j=0,…,2t.

Within a partition rectangle every overlap area is bilinear in center
coordinates. The measured modal amplitude vector and missing sensitivity
Gram are therefore convex combinations of their values at the four
vertices, using the same bilinear interpolation weights. A convex norm
of the measured amplitudes, their change from nominal, or a linear
functional of the Gram attains its maximum at a partition vertex.
Evaluating the four corners of the original box alone can miss a peak.
The solver rejects partitions exceeding 4096 vertices or 2,000,000
estimated mode and fragment products. No sparse fallback is used.

The regular launch and sensitivity_gram refer to the nominal center.
registration.forward and .backward report the maximum zero-extended
power and maximum complex amplitude **change** from nominal, with
witness centers. max_diagonal and max_trace bound the missing-region
sensitivity across the box. Without an exterior budget these measured
diagnostics remain available but the full signal stays unresolved.

With a common budget B valid at every allowed pose, let D be the maximum
measured amplitude change for one direction, A the largest measured
amplitude magnitude and T the exterior radius from the worst sensitivity.
The reported power interval for nominal amplitude z is

    [max(0, |z|−D−T)², (A+T)²].

The same formula uses the coherent power norm for joint bounds.
radius_sqrt_W covers both directions with the larger change plus T.
exterior_radius_sqrt_W gives T separately. The center maximizing
sensitivity need not maximize signal, so these are conservative bounds.
No probability distribution for placement is assumed.

The synthetic strip above spans x centers from −500 to 250 nm. Its
zero-extended forward power peaks at 0.0166703 W at x=0, compared with
0.00416756 and 0.0125027 W at the two endpoints. Including the 0.001 W
exterior norm limit gives [0.00110153,0.0257541] W. The test checks
this against the discrete TE10 sine and independently evaluates complex
two-mode fields at off-vertex translations.

在 coverage 内指定 center_error_nm=[dx,dy]，分别给出相对 center_nm 的
横向绝对误差上限。coverage.source 记录位置界及窗外范数界的依据。
全部允许位置都必须使源矩形留在接收面内。省略时按固定位置处理；
若位置误差未知，不能将固定位置结果当作实际读数的保证。只考虑复场整体
刚性平移，不含旋转、尺度、轴向相位变化。测量误差另见下节。

在两个方向分别用源和目标控制区边缘对齐的位置切分误差范围。上述候选
坐标同时覆盖两族交错网格。每个小矩形内相交面积为双线性函数，故测量
投影和未测区灵敏度矩阵都是四顶点值的凸组合。对振幅及相对名义变化量
取范数，或对灵敏度矩阵取线性函数，其最大值必在某个分区顶点达到。
只看原误差框四角可能漏峰。超过 4096 个顶点或估算的模式与相交块乘积数
超过 200 万时拒绝计算。

launch 与 sensitivity_gram 保持名义中心结果。registration 分方向给出
补零场最大功率、相对名义振幅的最大变化及其位置。未给窗外范数界时保留
这些诊断，不报完整信号区间。有适用于所有位置的共同上限 B 时，将最大
配准振幅变化 D 和最坏窗外半径 T 一起计入上式。radius_sqrt_W 同时覆盖
两个方向，exterior_radius_sqrt_W 单列 T。最坏位置未必相同，结果为保守界。

合成窄条例的 x 中心范围为 −500 至 250 nm，补零场正向功率在内部 x=0
达到 0.0166703 W，两端分别为 0.00416756 和 0.0125027 W。计入 0.001 W
窗外范数界后，正向区间为 [0.00110153,0.0257541] W。测试用离散 TE10
解析场及二维误差范围内非顶点位置的双模复场另行核验。

## Bounded complex sample errors / 复场采样误差界

```js
const portmesh=require('./os_photonics/portmesh.cjs');
const grid=(w,h,a)=>Array.from({length:h},()=>Array.from({length:w},()=>[a,0]));
const p={source:'synthetic strip',wavelength_nm:1000,spacing_nm:250,field_spacing_nm:250,
  index_grid:Array.from({length:4},()=>Array(6).fill(1.5)),
  fields:{Ex_V_m:grid(1,5,0),Hy_A_m:grid(1,5,0),Ey_V_m:grid(2,4,1e7),Hx_A_m:grid(2,4,-4e4)},
  coverage:{center_nm:[-125,0],center_error_nm:[375,0],exterior_norm_limit_W:0.001,registration_source:'synthetic stage',
    exterior_source:'synthetic exterior',measurement_error:{norm_limit_W:0.001,source:'synthetic sample error'}}};
const r=portmesh(p);
console.log(r.coverage.measurement_error,r.coverage.forward_W);
```

Use coverage.measurement_error for a deterministic bound on additive
errors of the original complex samples. This also works on a full grid
with center_nm=[0,0]. Supply its own source and norm_limit_W = Bₘ.
Use the original transverse peak phasors and control areas Aₛ in m²
including boundary half widths. Sum over both staggered families with
(E,w) = (Ex,Hy) or (Ey,−Hx) and vacuum impedance Z₀.

    Σₛ Aₛ (|δEₛ|²/Z₀ + Z₀ |δwₛ|²) / 4 ≤ Bₘ .

This limits the combined complex error, including phase and amplitude.
It is a squared-norm budget in W. A noise RMS or a measured flux alone
does not establish this limit. Errors can be correlated. If omitted,
the intervals condition on exact reported samples. Keep the trace source
at top level. Within coverage, registration_source and exterior_source
can identify separate evidence for position and exterior bounds. Each
falls back to coverage.source when omitted.

A single sample value is used over its whole control area. For each
receiver dual eᵢ,wᵢ from the partial-coverage calculation, average its
piecewise constant values over that source support to obtain ēᵢₛ,w̄ᵢₛ.
This is the adjoint of the area transfer under the area-weighted norms.
The measurement sensitivity matrix is

    Jᵢⱼ = Σₛ Aₛ (ēᵢₛ ēⱼₛ/Z₀ + Z₀ w̄ᵢₛ w̄ⱼₛ) / 4 .

Averaging before squaring retains cancellation across receiver cells
covered by the same sample. For fixed registration the single-mode error
radius √(Bₘ Jᵢᵢ) is attainable by errors proportional to these averaged
duals with appropriate impedance factors. Under translation the averages
are bilinear on each partition rectangle. Jᵢᵢ and tr(M J) are convex
quadratic forms of those averages for a positive power metric M. Their
maxima therefore occur at partition vertices. measurement_error lists
the worst diagonal and trace with locations and gives per-mode and
joint amplitude radii. The joint trace estimate can be conservative.

Add the measurement radius to T in the translation formulas above.
The worst registration change, exterior sensitivity and sample error
sensitivity need not occur at the same pose. The resulting sum is a
safe enclosure for the stated model without assuming independent noise.
The nominal launch remains unchanged. On a partial window with missing
exterior evidence, the sample-error diagnostics remain available and
the full signal stays unresolved. The reconstruction does not address
unknown variations within one sample area.

The synthetic strip has a sample error radius of 0.0189152 √W at
Bₘ=0.001 W. Its combined forward interval is approximately
[0.000203749,0.0321829] W. The test independently averages the TE10
sine over 500 nm source supports on a 250 nm receiver and constructs a
purely imaginary error reaching the predicted bound. It also checks
both field families with two modes and two-axis registration errors.

在 coverage 内提供 measurement_error，给出原始复场样本的加性误差上限
norm_limit_W 及独立来源 source。完整网格可设置 center_nm=[0,0]。
按上式在两族交错控制区上联合计算，面积单位 m²，边缘取半宽。此量是以 W
计的确定性范数平方界，允许相关的幅度和相位误差。仅有均方根噪声或净通量
不能确定它。省略时以所报样本准确为条件。顶层 source 保留场数据来源，
coverage 内的 registration_source 和 exterior_source 分别标注配准与窗外界
依据，省略时沿用 coverage.source。

一个样本覆盖多个接收网格时，共享同一复数误差。因此先在源控制区上平均
接收对偶，再按上式求 J。先平均再平方可以保留相消。固定位置下单模半径
√(Bₘ Jᵢᵢ) 可达到。平移时，对偶平均量在每个分区内为双线性，所需对角元和
正功率度量下的迹都是这些量的凸二次型，故在分区顶点取最大值。结果保留各项
最坏位置、逐模及联合振幅半径。将采样半径加到上一节公式的 T 上即可得到
联合区间。各项最坏位置不必相同，不假定误差统计独立。

名义 launch 不变。部分覆盖缺少窗外依据时，仍报告采样误差贡献，不给出完整
信号区间。不包含采样控制区内部的未知细节。合成窄条例的测量误差上限为
0.001 W，振幅半径约 0.0189152 √W，联合正向区间约为
[0.000203749,0.0321829] W。测试另按 TE10 正弦场独立计算粗网格控制区
平均值，构造达到上界的纯虚数误差，并核对双模与二维配准误差。
