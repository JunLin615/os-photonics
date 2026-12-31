# Independent phase records / 独立相位记录

After installation with Node, run

    python -I -m os_photonics.supplier_phase --example | python -I -m os_photonics.supplier_phase

Use supplier_phase.records(**supplier_phase.example()) for the same synthetic CSV pair.
Keep both texts in the workflow request for replay. Power follows [spectra](spectra.md)
with absolute limits. The example assumes diagonal specular reflection and transmission.
For conversion, register(spectrum=..., phase=...) accepts resolved_outputs=true with
R_s, R_p, T_s and T_p intervals as in supplier_receiver. Each resolved input needs a
unique row without common_scale. Minima reserve passive headroom. The diagonal reader
uses beam for passive constraints including mean records. Only explicitly supplied
polarized channels enter the table. An unpolarized average cannot define a field.

安装 Node 后可按上例生成两份合成 CSV。功率使用硬误差，默认同偏振镜面通道。
偏振转换须按 supplier_receiver 给出分偏振功率区间，每个输入一行，不含共同
倍率。对角情形保留均值约束，只有明列的偏振通道才参与配对。请另存原文和标定。

Both datasets name source, kind, instrument, specimen, side, basis (including signs)
and target planes. Use distinct observations and the same illuminated footprint and
conditions. The caller verifies independence and metadata. Match vacuum nm, signed
degrees, incident s/p, outgoing s/p and R/T exactly. Phase is in radians, error_rad
is an absolute half-width including calibration. Reverse the sign for +iwt and
subtract 2π extra_opl_nm / wavelength_nm for extra optical path in the recorded
coefficient. The result uses exp(−iωt) at the named planes. Inspect unused_phase_rows
(zero-based), phase=null and the original records. No interpolation or phase inference.

两份数据须同样品、同侧、同偏振基及符号、同目标参考面。使用者核实足迹、独立性
和其他工况。按真空波长 nm、有符号角度、输入输出偏振和反透方向精确配准。
+iwt 先反号，再扣除记录额外光程相位。弧度半宽须含标定误差，未配对记录保留。

Call receive(table=table,rays=rays) with independent exposures in the table frame.
Each ray has the five channel keys plus power_W and reference_sqrt_W=[real,imag].
Use effective powers after known combiner factors and take the input phase as zero.
For signal amplitude x the readout is |reference + x exp(iφ)|². The cosine endpoints
include stationary angles and the lower power may occur at an interior x.
Unknown phase spans the full circle and absent power uses [0,1]. Sums are outer
ranges, ignoring shared constraints across exposures and floating point roundoff.
These are single-channel projections, without a joint Jones passivity test.

逐次曝光独立相加，功率按合束器系数折算，输入相位取零，参考振幅单位 √W。
缺相位取整圆，缺功率取无源全域。总范围未利用跨曝光相关性，未计舍入，
未验证整体 Jones 无源性。解析消光、缺测和转换见 tests/supplier_phase.py。

## Coherent input / 相干双偏振输入

For resolved outputs call the installed workflow operation
`supplier_phase.joint` or use the Python interface below. Use a registered
table for one incident side, power-normalized orthogonal ports, a common
phase origin and a coherent, nondepolarizing device.

```python
from os_photonics import supplier_phase
result = supplier_phase.joint(table=table, wavelength_nm=532, angle_deg=45,
                              incident_sqrt_W={"s":[1,0], "p":[0,1]})
```

Stack reflected and transmitted s,p amplitudes in two input columns u,v.
A passive response requires both squared norms ≤ 1 and
|u†v|² ≤ (1−‖u‖²)(1−‖v‖²). For exact powers with fixed or freely rotating
relative phases the free products sum to an annulus by the polygon inequality.
Compare its distance from the negative fixed sum with the passive radius.
Compatible means some assignment exists. It does not identify the phases.
Incompatible withholds output. Near tangency can remain unresolved.
Missing power uses [0,1], absent phase a full circle. Missing labels use
quantity_output_input. For uncertain observations, relax arc widths and
magnitudes for exclusion and bound the coherent cross term by projection of
each arc and the passive disk minus the other outputs. Reflected, transmitted
and total W are separate outer bounds conditional on feasibility. No certified
rounding, correlations between calibration errors, or joint realizability across
wavelengths. See tests/supplier_joint.py for synthetic matrices.

仅用于已配准、同侧同相位原点、正交单位功率基、非退偏的分偏振数据。给入射
s、p 复振幅实虚对，单位 √W。反透共四行，两列内积模平方不能超过两列剩余
功率的乘积。功率精确且各相对相位固定或独立自由时，用多边形不等式计算可达
圆环。compatible 表示存在一种取值，不能据此恢复相位。incompatible 不给读数。
缺功率取 [0,1]，缺相位取整圆，标识依次为反透、输出和输入。区间观测和近相切
可返回 unresolved，按相位弧投影与无源圆盘给出条件外界，各端点未必同时可达。
未计浮点舍入、共同标定相关性和跨波长可实现性。

## Shared calibration / 跨谱角共同标定

    python -I -m os_photonics.workflow --example supplier_band | python -I -m os_photonics.workflow

Use supplier_band.solve with a resolved table from register. The original
spectrum and phase rows are authoritative. Give absolute prior intervals,
including [0,1] for a channel constrained only by mixtures. Each observation
requires a positive weighted sum of named channel power fractions to lie in
reading multiplied by its named positive correction factor from gains.
Weights include illumination and instrument response. For an average they
should sum to one. Independent errors belong in reading. Gain names can
repeat across instruments only when the same physical calibration applies.

Each ray uses joint's coherent inputs in √W. Sum statistically independent
rays in each band at a common detector with R_A_W and T_A_W in A/W.
Charge sums each contribution times its own duration_s. Optional meters
entries {band, gain, reading_A} constrain summed current using that same
multiplicative convention. Use reading_C instead for charge. Optional gate_s gives the
overlap seconds per ray in input order (other bands ignored). Shared ray
currents propagate restrictions between gates, current and calibration.

Interval propagation (passes sweeps) and joint passivity screen each box.
Bisect the largest relative gain width breadth first up to blocks terminal
boxes, counting rejected boxes too. Save the JSON result with the input.
Each surviving block retains gains, fractions in channel_keys order
(nm, signed deg, input, output, arm), missing data per ray and band bounds.
Compatible requires a feasible point with fixed powers and gains.
Unresolved boxes can contain no solution. The outer hull can bridge gaps.
No directed rounding, phase recovery, coherent cross-ray
terms, continuous spectrum guarantee or measured validation.

按上例生成合成输入，原始功率和相位记录优先。每条观测用正权加和多个已登记的
谱角分偏振功率通道，落在原读数区间乘共同修正倍率内。仅有混合读数时各基础
区间填 [0,1]。同束双偏振相干，异束按带非相干累加，反透响应单位 A/W，
分别按秒积分电荷。整机 reading_A 或 reading_C 联立各束电流和倍率，
gate_s 按原序给每束在门内的秒数，忽略其他带。
按相对宽度二分增益，按块保存外界、缺测和未决范围。上限含排除块。
未决不保证存在解，未覆盖连续谱及舍入认证。独立合成对照见 tests/supplier_band.py。

## Partitioned inverse gates / 分区反推曝光

Set refine=True to bisect the widest gain (relative), fraction or registered
phase interval (turns) after contraction. phase_rad in each block gives
unwrapped bounds in channel order or null if unsplit/unavailable. Missing
phase remains unknown. Gate clipping propagates to individual ray current
bounds, then to other sums. Optical bounds are screened by box rejection.

Optional patches give one channel (polarization, output, quantity) per
rectangle wavelength_nm=[low,high], angle_deg=[low,high]. Supply source
and an absolute error_fraction bound versus bilinear power. Four registered
corners required. For phase supply error_rad and turns, integer lifts of
registered phases in low-low, low-high, high-low, high-high order after
conversion to -iwt. Exact records take precedence. Disjoint requested
interiors only. Inspect interpolated and no_power/no_phase. These are
conditional bounds at arbitrary ray coordinates, without extrapolation
or automatic certification of the supplied errors or quadrature.

    from os_photonics import supplier_band, supplier_blocks
    job = dict(directory="scan", case=dict(supplier_band.example(),refine=True), depth=2)
    supplier_blocks.resume(**job, indices=[0,2])
    supplier_blocks.resume(**job)
    print(supplier_blocks.read(**job,index=2)["prefix"])
    print(supplier_blocks.collect(**job))

Each prefix first splits the uncontracted prior (must admit depth splits),
then spends blocks locally. Keep the ordered request and same installed
source alongside a trusted hard-link capable directory. Resume checks
existing parts, collect requires every part, holds one result at a time.
Digests detect accidental changes only. Use a fresh directory for changes.

refine=True 以倍率相对宽、功率区间宽和已登记相位弧圈数择宽二分。
门约束回传到逐束电流，光学量用排除子块收紧。patches 逐通道给波长和
角度上下限、来源及双线性功率绝对误差。相位另给弧度误差及四角在
-iwt 配准后的整圈数，先变角后变波长。原点优先，缺测不外推，检查
interpolated 及缺口。仅限给定误差成立时的点值，未认证积分。
上例按未收缩先验二分两层，每块独立预算，需先验可分、同序请求与同版
源码、可信硬链接目录。续算核已有块，汇总逐块读取，缺块拒报全局界。

### Continuous illumination / 连续谱角积分

    python -BI -m os_photonics.workflow --example supplier_area | python -BI -m os_photonics.workflow

Use supplier_area.solve with NumPy and SciPy. Supply the registered resolved
table and power patches above. Only power data enter. Each incoherent beam
gives an increasing wavelength_nm × angle_deg rectangle, polarization s or p,
density_W_nm_deg at the four corners in the same order as turns (include any
pupil Jacobian), duration_s and constant response_A_W by output R_s, R_p,
T_s or T_p. Unlisted responses are zero. Patches of one channel may touch
but cannot overlap inside illumination. Point samples alone cover zero area.

Named gates give gate_s per beam, optionally reading_C with an optional
shared gain. gains and observations use the supplier_band convention.
contrasts map names to signed gate weights. All extrema use the same
constraints, but may require different solutions. Each cell shares one
output fraction per channel across every gate. Two-point Gauss on each
axis integrates bilinear density times bilinear power exactly before
roundoff. The LP constrains cell means to passive sums with independent
surface residuals. It relaxes pointwise feasibility and correlations of
residuals between beams. Inspect uncovered_receiver_W (union), surface_error_A
and midpoint_difference_A (sum of worst absolute midpoint changes on covered
channels over corner priors). The last is a comparison, never added as model
error. No bound on how well the supplied illumination fits a real beam.
Scaled floating LP results including infeasibility are numerical, not certified.

按上述顺序给每束四角每纳米每度功率密度、单入射偏振、各输出响应度和时长。
按谱角矩形切分，缺角不外推，点记录不覆盖面积。门时长逐束给，读数可共用
标定，差分按有符号权重直接优化。各门共用每格输出，跨束仅共用角点与标定。
双线性乘积的双轴二点高斯求积在实数下精确。分列缺测并集入射瓦数、给定
曲面余量与中点离散差，后者不计入模型误差。只约束格均无源性，浮点线性规划
不给严格可行性、舍入或实测光束误差保证。合成缺角与线性谱见 tests/supplier_area.py。

## Continuous Jones projections / 连续谱角相干检偏

With NumPy and SciPy use the synthetic input below. Replace the registered
table and patches together. Keep the source records with the result.

    from os_photonics import supplier_fringe as f
    job = f.example()
    print(f.solve(**job)["beams"][0]["detected_W"])

Use supplier_area rectangles and density corner order. Within each spectral
and angular point compute |analyzer† J incident|² for one R or T port.
Both vectors are unit flux s,p pairs of [real,imag], exp(−iωt), in the
registered bases at the declared faces. Different points add in power.
Each patch interpolates **amplitude magnitude** from square roots of
corner power fractions with an absolute amplitude_error. An optional
phase_law starts at the independently registered low-low corner plus
rad_nm and rad_deg slopes times coordinate increments. Its error_rad adds
to the anchor error. These are supplied continuous assumptions. Other
phase samples do not define slopes or constrain this model between corners.

每束单独积分。矩形密度单位 W/(nm·度)，顺序为波长外层、角度内层。
给定复入射与检偏向量，检偏取共轭。相位按左下角独立记录及外给斜率展开，
其余相位记录仅参与点值无源必要检查。缺相位律按整圆，缺面按未知振幅，
分别列出涉及的入射瓦数，可能重叠。幅度双线性，不能套用功率插值余量。

Density times two bilinear magnitudes has degree ≤3 per axis. Integrate
each affine phase difference using Legendre moments and spherical Bessel
functions. Bound perturbations and unphased components by weighted L²
triangle inequalities and passive incident watts. Bounds assume feasibility,
without a joint continuous passivity proof or rounding enclosure. Check
cancellation and very large phase arguments independently. tests/supplier_fringe.py
compares an oblique fringe against direct numerical integration.
合成圆检偏条纹为 ½+1/π W。区间以存在无源响应为前提，未证全域可行性，
未计浮点误差、跨点相干、共用标定或门间关联。
