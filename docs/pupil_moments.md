# What can finite spectral moments identify? / 有限谱矩的可辨识性

```sh
python -I -m os_photonics --python-example pupil_moments | python -I -m os_photonics.pupil_moments
python -I -m os_photonics --python-guide pupil_moments
```

Use pupil_moments.enclose with 2–4 offsets_nm in increasing order,
positive scale_nm and two laboratory mixture_axes in normalized Q,U,V.
knot_fractions are known integrated power fractions in unit-area
triangular hats. They sum to one in decimal arithmetic. Each knot
splits between its two polarization states. These are incoherent
mixtures. Use the same [normalized core Stokes moment conventions](pupil_spectrometer.md)
for limits. Include a source description identifying the assumed
calibration and signed response.

Give response_W in knot-major order, first state then second. Each
coefficient gives the signed response in watts for all the available
core power on one pure hat and state. fixed_W adds a known constant
such as an outside line or a threshold. Use one fixed linear readout
throughout, at a common reference plane, with uncertainty in the
response assessed separately. The solver bounds this affine functional
on the exact rational power polytope for the supplied decimal inputs.
It does not impose additional count measurements or optimize the pupil
mask. For those use pupil_joint.solve.

The installed synthetic example has zero Q moments of orders 0–2
and equal knot powers. The minimum splits the first knot as
(1/14, 5/28), the second as (1/4, 0), the third as (0, 1/4), and
the fourth as (5/28, 1/14). Swapping the two polarizations at every
knot gives the maximum. Both reproduce all three moments exactly
but yield opposite differential powers ±23/28000 W. The endpoint
records are rational strings. A zero width identifies the response,
which need not identify the underlying mixture. Inspect vertices for
uniqueness of the mixture. Incompatible limits produce no interval.

## Independent optical example / 独立光学算例

Run `python benchmarks/pupil_null.py` for the [registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226100593).
Reuse the synthetic high-NA film, pupil and .95 throughput of
[the three-instrument case](pupil_spectrometer.md). The 532 nm
anchor has offsets −24,−8,8,24 nm. Add 0, .25%, .5% or 1% power
at 690 nm within a 1 W budget. Only power and Q moments constrain
the core here. The independently integrated matrix responses are
fixed numerical inputs. Gaussian replay of every endpoint and a
floating-point linear program agree within 1e−10 W.

| Q orders centered on zero | Radius | Opposite signs | Width below .1 mW |
|---|---:|---:|---:|
| 0 | 0 | 4/4 | 0/4 |
| 0–1 | 0 | 3/4 | 0/4 |
| 0–2 | 0 | 1/4 | 0/4 |
| 0–3 | 0 | 0/4 | 4/4 |
| 0–3 | .002 | 0/4 | 0/4 |

With no red line, identical Q moments through order two admit
[−1.772,+.091] mW. Exact order three leaves −.84043 mW. These are
hypothetical calibration limits on a finite basis.

给定 2 至 4 个递增相对波长、归一尺度和实验室两种偏振态。各三角基
面积归一，结点功率份额十进制和须为一。每个结点的两种偏振非相干
混合，分配未知。谱矩沿用[带内功率约定](pupil_spectrometer.md)。
response_W 按结点和两偏振的顺序给出所有可用带内功率集中于该分量时
的有符号响应，fixed_W 表示固定贡献。线性响应系数假定已知，同一参考
面下另行评估响应误差。本入口只约束功率和谱矩，不附加计数或遮挡优化。

安装算例中，Q 零至二阶矩均为零，四个结点总功率相同。交换两偏振
可使差分响应从 −23/28000 W 变为 +23/28000 W。端点分配和矩均以有理数
字符串返回。零宽只表示读出唯一，需查看顶点数判断混合是否唯一。
独立膜系算例中，无红线时前三个矩相同仍可反号。加入精确三阶矩后
四例均满足 .1 mW 宽度要求。若四个矩各容许 .002 误差，四例仍能判号，
但宽度全部失败。此为有限基与假想先验下的合成比较。

## Photon counting / 光子计数

```sh
python benchmarks/pupil_meter.py
python benchmarks/pupil_meter.py --export | python -I -m os_photonics.pupil_meter
```

pupil_meter.compare replaces exact moment limits with fit and held
two-port counts. Supply known knot fractions and states as above.
Set anchor_nm and a scale giving |x| ≤ 1 throughout the core. Require
stationary, core_only, independent_poisson, stable_dark, simultaneous,
unsaturated and balanced_gain. Give kind, source and total risk.
Each of 2–32 frames needs a distinct id, split, raw T,C and its
own dark pair with id,T,C,duration_ratio, plus component, order and
a calibrated visibility interval in (0,1]. The visibility may vary
independently per frame.

Assume passive efficiencies η(λ)(1 ± v xᵏ S)/2 where S is the
selected normalized Stokes component, T uses + and C uses −.
compensation_nm sets η(λ) to that constant divided by λ in nm.
This cancels the photon conversion factor. For null use flat total
efficiency. Then a count difference divided by the sum measures
v times (anchor_nm Mₖ + scale_nm Mₖ₊₁)/(anchor_nm + scale_nm I₁)
in expectation at the level of mean signals. M denotes the requested
power moment. Orders 0–4 work with compensation, 0–3 with flat response.
The denominator is known at fixed knot powers. Brightness can vary
by exposure. These idealized spectral responses require independent
validation. No filtering of outside light is inferred from counts.

Use fit.residual_W and fit.width_W only after checking status.
not_excluded requires the same power allocation across all frames.
The replay gives rational values for a possible visibility, net T
share and total expected net counts. A failed held frame has no effect
on the fit-only interval. Held predictions include visibility bounds.

[The synthetic replay](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226198317)
uses the two endpoint spectra above, the film readout and no red
line. At 10⁸ and 10⁹ expected net counts, fitting orders 0–2 never
resolves sign. Adding order three resolves all four signs and gives
3/4 complete passes. The negative case at 10⁸ misses .1 mW with
width .10402 mW. Assuming flat efficiency on compensated data permits
both lower-count four-order fits but **misses both true optical
responses**. At higher counts it rejects both. A compatible held
repeat alone cannot establish the detector response.

以双端原始计数代替精确谱矩。要求稳定、仅带内光、独立泊松、暗场稳定、
双端同步、无饱和、增益平衡。各帧独立暗场，给出偏振分量、阶次和
可见度区间。确保带内 |x|≤1。假设端口效率为 η(λ)(1 ± v xᵏ S)/2，
S 为归一斯托克斯分量。η 等于 compensation_nm 除以波长时抵消光子
换算，可用 0 至 4 阶。给 null 则总效率平坦，须保留高一阶功率矩，
支持 0 至 3 阶。需要独立标定和带外排除依据。

先检查联合状态，再解释 fit 的响应。须同一组功率同时解释拟合和留出。
replay 提供可见度、净 T 份额与总净计数期望见证。合成试验只用前三矩
判号 0/4，加三阶后判号 4/4，完整通过 3/4。负余量低计数例宽度
.10402 mW 超限。强制平坦效率时，低计数两例四阶次均相容却漏掉真实
光学响应，高计数两例均被拒绝。单个重复留出无法确认真实探测响应。

### Independent slope calibration / 独立谱响应斜率标定

```sh
python benchmarks/pupil_standard.py
python benchmarks/pupil_standard.py --export | python -I -m os_photonics.pupil_standard
```

pupil_standard.solve takes a meter request with non-null
compensation_nm, orders 0–3, positive panels and an independent
calibration. Assume total efficiency (compensation_nm/λ)(1+d x)
for both science and reference. Require positive passive response
on |x| ≤ 1. For known monochromatic lines with normalized offset x,
record T for total signal and C for a simultaneous monitor proportional
to optical power, plus blocked T,C. The expected net ratio is A(1+d x).
Provide positive amplitude bounds, slope bounds strictly inside
(−1,1), source, matching kind, independent, stable_response,
power_monitor, stable_dark, simultaneous, unsaturated,
independent_poisson and separate risk. Use distinct fit and holdout
line records with id, x, split, raw T,C and dark as above.

Fit a polygon in A and A d. Project to d by vertex ratios. Only
fit standards narrow science predictions. For each slope panel, the
normalized detected difference before visibility is
(Mₖ+d Mₖ₊₁)/(1+d I₁). Enclose changes from the midpoint by the largest
endpoint coefficient changes weighted by knot powers. Take the
union of all surviving panel predictions. Acceptance requires a
single slope in the joint polygon, a common amplitude and one
power mixture. Missing a trial without proving exclusion is unresolved.
The two family risks add. Neither covers departures from this
assumed response function, such as spectral curvature.

In the [synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226268304)
the fitted range [−.000836,.000838] excludes flat efficiency at
d=24/532. A 12001-point independent check intersects the amplitude
ranges directly. The held ratio .8 lies in [.79928,.80063].
One and eight panels give all four signs but only 2/4 complete
passes each. At eight panels the two lower-count widths .10578
and .11376 mW exceed .1 mW. Changing the held standard rejects
without changing the predicted film intervals.

以单色标准光配独立功率监控，T 为总信号，C 与光功率成正比。假定
总效率为 (compensation_nm/λ)(1+d x)，净比值 A(1+d x)。给出 A 与 d
的硬界和独立暗场。拟合 A、A d 的多边形，按顶点比值投影到 d。只用
拟合标准约束科学预测，在每段以端点相对中点的系数差及结点功率给出
外包。须同一斜率、幅度和功率分配兼容全部读数。找不到试点不等于失配。
两组风险相加，不含响应曲率等模型偏差。合成标定排除了平坦效率。
单段和八段判号均 4/4，完整通过均 2/4，低计数两例宽度仍超限。篡改
标准留出会拒绝联合试验，光学预测区间不变。

### Reference-band curvature / 标定带内曲率

Optionally give calibration.curvature as an interval for c in
1+d x+c x². Omission fixes c to zero. The total efficiency is
compensation_nm times this polynomial divided by wavelength in nm.
The power-monitor ratio is A times the polynomial. Check both endpoints
and any interior minimum of the positivity and passivity inequalities
at every parameter corner.

Use coordinates A, A d, A c. Project each vertex back to A,d,c.
fit_vertices and joint_vertices give those triples as rational strings.
Subdivide the fit projection along both axes with panels per nonconstant
coordinate. Clip the polytope again within each cell to keep correlations.
For the measured order k use moments k through k+2 over the corresponding
I normalization. The denominator is positive and affine in the projected
parameters. The normalized coefficient vector is therefore a convex
combination of normalized vertex vectors. Bound changes from the
projected vertex mean by a power-weighted sum of maximum coefficient
changes. Round the joint vertex mean for trial witnesses only after
checking all constraints exactly. Fall back to a joint vertex if needed.
The response family and unchanged reference transfer are assumptions.

Run `python benchmarks/pupil_curve.py` for the [synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226344621).
At d=.012, c=−.025 the two end standards leave c in [−.04,.04].
The predicted reference holdout width is .04820. Both science cases
miss .1 mW. Adding one central standard bounds c in
[−.026874,−.023541]. At one panel the two widths drop below .096 mW,
and at 3×3 below .061 mW, passing 2/2 at both resolutions. A forced
linear response fails the held reference with two fit standards and
fails fitting with three. The projected calibration agrees with
direct brightness constraints on 121×81 samples.

可选 calibration.curvature 约束 1+d x+c x² 的 c，缺省为零。检查参数
角点对应的全带被动性和正性，含区间内部极小值。以 A、A d、A c 拟合
多面体，输出顶点转换为 A、d、c 的有理数。按每个非常量参数分段，
在网格内重新裁剪多面体。k 阶读出使用 k 至 k+2 阶矩，分母对响应参数
仿射且为正，故归一系数向量落在归一顶点的凸包中。由此给外界，联合
顶点均值取短小数并精确复核所有约束，必要时改用联合顶点。

合成对照仅用两端标准线时曲率无法缩窄，完整通过 0/2。增加中心标准
线后单段和 3×3 各通过 2/2。强制线性在两端标定时未过留出，加入中心
后拟合即失败。121×81 点直接亮度消元与标定投影一致。

### Infer knot powers / 推断结点功率

For pupil_meter.compare or pupil_standard.solve, set knot_fractions
to null to let both polarization fractions at every knot vary subject
to nonnegativity and total weight one. knot_bounds reports the
marginal intervals of the **sums** of the two fractions at each knot.
These endpoints need not occur together. Add calibrated component I
frames to measure intensity moments, each with its own blocked pair.
The paired settings for I are intensity filters with conditional
transmission (1 ± v xᵏ)/2. Q readings alone need not localize power.

With free total powers the photon normalization is unknown. Keep a
numerator and positive denominator vector for each calibration vertex.
Cross-multiply each count inequality before clipping the power simplex.
At fixed response these are linear conditions. Across a cell, use the
smallest signed coefficient per component for a necessary condition.
For held frames use extreme ratios over power and calibration vertices.
This is conservative because the joint maximizers may be different.
Still require a single shared calibration and power witness.

将 knot_fractions 设为 null，两种偏振在各结点的份额均未知，仅要求
非负且总和为一。knot_bounds 返回各结点两偏振份额之和的边际区间，
不同结点端点不一定能同时实现。用 component 为 I 的滤光设置测量强度
矩，每帧配独立暗场。仅 Q 读数可能无法确定光谱总功率分布。

归一分母随未知功率改变。每个标定顶点保留分子和正分母系数，交叉
相乘后裁剪功率单纯形。已知响应时条件为线性，不确定标定时逐分量
取有符号系数最小值作必要条件。留出预测遍历标定和功率顶点上比值
的极值。此为保守外包，须另有单组公共标定和功率见证。

Run `python benchmarks/pupil_free.py` for [the synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226412880).
The Q-only cases both cross zero, even at exact calibration. With
three added intensity settings the exact-response intervals are
[.058,.119] and [−1.803,−1.739] mW. Both pass. With the three
calibrated standards and 3×3 cells, the two widths grow to .15709
and .15621 mW. Both signs resolve but neither passes .1 mW.
At one cell the positive case still crosses zero. At exact detector
response the signed and individual knot extrema agree with a separate
floating linear program within 1e−9.

合成试验中仅 Q 两例均跨零。加三种强度设置后，已知响应时两例通过，
各结点极值及有符号功率与独立浮点线性规划差小于 1e−9。采用三条拟合
标定线时单格正例仍跨零，3×3 两例能判号，宽度均超过 .1 mW。

### Outside lines with independent counts / 带外谱线与独立监控

```sh
python -I -m os_photonics --python-example pupil_standard | python -I -m os_photonics.pupil_standard
python benchmarks/pupil_meter_lines.py
python benchmarks/pupil_meter_lines.py --export | python -I -m os_photonics.pupil_standard
```

In the installed two-knot example, the out-of-band signal has the
same differential share as one core state. Only the independent
guard directly constrains the red power to [.00958,.01043]. The
signed response is [3.704,4.449] mW.

For monitored lines set core_only to false, knot_fractions to null
and use a positive compensation_nm. Supply meter.outside with
same_distribution, [guard paired counts](pupil_spectrometer.md),
guard_risk, lines and responses. Use 1–3 distinct known wavelengths
strictly outside the core. Map every noncore guard band to a line
with wavelength_nm and signed response_W for **all** incident
power on that line. Likewise each core response now refers to all
incident power. For each science frame ID list every line as
[total detection efficiency, signed contrast before visibility].
The T and C probabilities are efficiency times (1 ± visibility ×
contrast)/2. Multiply by line wavelength and divide by compensation_nm
to express the two contributions on the core photon scale. These line
responses must be calibrated separately. Do not extrapolate the core
quadratic or apply this discrete model to an unknown continuum.

The guard acts on the same power fractions. Its reference response
must have a positive lower bound in every band. Keep guard_holdout
separate from meter shares. In the witness, powers list core states
then outside lines in guard band order. knot_bounds and outside_bounds
are shares of total power. Add guard_risk to both other risks.

In the [synthetic test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226493822)
the 690 nm line carries .05% or .2%. At known detector response the
two intervals in mW are [.4848,.5555] and [−.0801,−.0055]. Ignoring
the line still gives the expected signs but misses both references
(+.52256 and −.03782 mW). With one fitted calibration cell and guard,
the bounds widen to [.4033,.6370] and [−.1629,.0739]. Both exceed
the .1 mW budget and the latter crosses zero.

使用安装样例的两结点算例中，带外光与一个带内态的差分份额相同。
独立监控将红光功率份额约束到 [.00958,.01043]。令 core_only 为假、
knot_fractions 为 null，设正的 compensation_nm。给出一至三条已知
带外谱线、独立监控计数和额外风险，声明共同入射分布。所有响应系数
均按全部入射功率集中于单个分量定义。逐帧逐线给出总效率和可见度
作用前的有符号对比度，乘谱线波长并除以 compensation_nm 后与带内
光子响应同尺度。谱线须单独标定，不能外推带内二次曲线。该离散模型
不覆盖未知连续谱。见证先列带内各态，随后按监控带顺序列带外功率。

合成算例中已知探测响应时两例均通过。若忽略红线，虽仍能判对符号，
两例均漏掉真实余量。用单格拟合探测响应并保留独立监控时两例均覆盖，
但宽度超限，第二例跨零。

### Response model for a finite band / 有限带宽的响应模型

```sh
python benchmarks/pupil_band.py
python benchmarks/pupil_band.py --export | python -I -m os_photonics.pupil_standard
```

For a known outside shape in pupil_standard or pupil_meter, use
wavelength_nm and density_nm arrays in that lines entry. Give increasing
vacuum wavelengths in nm and relative incident **power per nm** on that
grid. Keep supports disjoint, including their edges. Each frame supplies
[efficiency array, contrast array] on the same grid. Interpolate density,
efficiency and contrast separately and linearly. For unit power, integrate
the product of density, wavelength and efficiency, then divide by integrated
density and compensation_nm. Include contrast inside the integral for the
signed difference before visibility. These polynomial integrals use rational
arithmetic. response_W and both guard channels must describe this same
shape averaged by incident power. The frame efficiencies and contrasts
must be calibrated independently. The shape and these curves are treated
as fixed. Independent guard counts constrain the total band fraction.

已知带外功率谱形时，lines 条目可给递增真空波长数组 wavelength_nm
和同网格相对功率密度 density_nm（每纳米）。各带支撑含端点须互不
相交。逐帧给同一网格上的效率数组和对比度数组。功率密度、效率和
对比度分别线性插值。总计数响应按密度、波长、效率的乘积积分，再除以
密度积分和 compensation_nm。差分响应另在积分内乘对比度，随后施加
可见度。多项式积分用有理数。光学余量 response_W 与监控两路响应均
按该谱形的入射功率加权。效率与对比度需要独立标定。这里假定谱形及
带外标定曲线固定，独立监控计数约束该带总功率份额。

In the [synthetic finite-band test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226874331)
the references are +.48864 and −.17353 mW. At known core response both
pass. Substituting the old 690 nm line misses both references. With
fitted core calibration the finite-band signs hold, but widths .23030
and .23757 mW exceed .1 mW. These results use supplied film responses.

有限带宽合成算例给定膜系响应，参考值为 +.48864、−.17353 mW。
已知带内探测响应时均通过。错用旧 690 nm 单线，两例均漏真值。
拟合带内响应时有限谱带仍能判号，但区间宽 .23030、.23757 mW，
均超过 .1 mW。

### Replaying exact held ratios / 精确复算留出比值

For free powers the meter and guard clear denominators separately
on each power vertex and on each pair of response curves. Both
scales cancel before the final rational division. The simplex and
all count cuts are unchanged. `python -I tests/pupil_clip.py`
compares independent intersections and direct rational predictions.
`python benchmarks/pupil_clip.py > fit.jsonl` emits two complete
synthetic fit reports and sorted vertex lists. CPU times go to
stderr. To compare installed revisions, use the same benchmark
directory with each environment and compare the two JSONL files.

自由功率模型逐顶点通分，每对响应曲线也分别通分。整数点积之比中
两个公共因子相消，最后只需一次有理数除法。单纯形与计数约束不变。
测试独立枚举交点并直接复核比值。脚本把两组合成拟合报告及排序后的
顶点写入标准输出，CPU 时间写入标准错误。可在同一脚本目录切换两个
安装环境，逐字节比较输出。

### From photon counts to an angular film / 从计数到角度分布膜系

```sh
python benchmarks/pupil_radiometry.py
python benchmarks/pupil_radiometry.py --export | python -I -m os_photonics.pupil_radiometry
```

pupil_radiometry.solve accepts meter and calibration as above,
without response_W or fixed_W. Outside line entries contain
wavelength_nm only. Add design, assessment and pilot observation
from [the shared pupil model](pupil_spectrometer.md), a separate
pilot_risk and common_geometry. Match the film target wavelength
and the source anchor. Keep the same angular distribution and
mask for every component. Each spectral and polarization mixture
is spatially uniform before masking. Give panels for detector
calibration, segments for spectral subdivision and subtiles for
pupil subdivision. The incident watts come from design.target.

The internal fit retains every outer power vertex. At each vertex
combine the spectral and polarization components before optimizing
the common stop. For outside lines use the envelope over s and p.
The returned spectrum.fit_vertices, endpoints and vertex_residual_W
support [ordered attribution](pupil_spectrometer.md). Reported
residuals compare transmitted power against design.limit times the
surviving incident power. Conditional optical signs alone do not
establish joint count compatibility.

调用时去掉手工响应系数与固定偏置，带外条目只给波长。按公共瞳模型
提供膜系设计、评估条件、辅助光读数及单独风险，确认几何共用。膜系
目标波长与光源锚点一致。遮挡前各处谱形与偏振混合一致，各分量共用
角度分布和遮挡。输入功率由 design.target 给定。逐个拟合外包顶点先混合
各分量，再优化同一个光阑。带外取 s、p 包络。余量为透射功率相对存活
入射功率乘限值的差。仅条件符号正确不能确认计数联合相容。

In the [synthetic transfer](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226619654)
492 and 456 vertices cover the independent references. Both cases
cross zero at both resolutions. With 2×2 subtile and eight spectral
subdivisions the two intervals are [−.223,1.199] and [−.695,.558]
mW. Ordered in-band response increments on the two lower endpoints
are −.545 and −.491 mW. Angle and spectrum were refined together.
合成试验两例均覆盖参考，粗细两档仍全部跨零。细档下界分解中带内
响应项约 −.545 与 −.491 mW。两档同时细化角度和谱积分，不能将改善
单独归于其中之一。

### One-factor checks / 单因素对照

`pupil_radiometry.solve` accepts an optional positive integer
`core_angle_panels`. It defaults to design.angle_panels. Override
it to refine the in-band angle calculation while preserving the
physical pilot codes and the outside-line angular subdivision.
`python benchmarks/pupil_isolate.py` checks unchanged codes and
fitted power vertices, reference coverage and held predictions.
The [registered synthetic controls](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226842141)
use the #1242 data with one detector calibration cell. Widths are
in mW. Zero shift is a diagnostic assumption.

可用正整数 core_angle_panels 单独加密带内角度积分，默认沿用设计的
角度分段数。辅助光指令与带外积分设置保持不变。脚本复核指令和拟合
功率顶点不变、覆盖独立参考和各项留出。沿用 #1242 合成输入及单格
探测器标定。表中为余量区间宽度（mW），零平移仅用于诊断。

| Change / 改动 | .05% red | .2% red |
|---|---:|---:|
| 2×2 subtiles, 8 spectral, 4 angular / 基准 | 1.42057 | 1.25175 |
| 4×2 subtiles / 子格 | 1.28320 | 1.10295 |
| 16 spectral / 光谱 | .82903 | .72907 |
| 8 angular / 带内角度 | 1.40958 | 1.24057 |
| Zero shift / 零平移 | 1.34581 | 1.23827 |

Only the first case at 16 spectral subdivisions resolves the sign
[.07614,.90517] mW. Its lower in-band increment changes from
−.54526 to −.23208 mW. All ten intervals exceed .1 mW.
仅第一例光谱 16 分时判正，下界带内响应分项由 −.54526 变为
−.23208 mW。十项区间宽度均超过 .1 mW。

### Joint angle and detuning / 角度与波长联合展开

Use `core_order=2` in pupil_radiometry.solve for a fixed, common
thickness scale and fixed source anchor. The default 1 retains the
first-order method with scale uncertainty. For standalone normalized
hat responses run `python -I -m os_photonics.pupil_quadratic` with
JSON on stdin or call enclose with the same keyword arguments.

```json
{"source":"interface","kind":"synthetic","offsets_nm":[-5,2,9],
 "anchor_nm":500,"segments":4,"stack":{"substrate_n":1.5},
 "angle_deg":[0,0],"polarization":"p","panels":4}
```

Output pairs bound the mean power transmittance for each unit-area
hat in order (.96 at this interface). Use air incidence, real constant
indices and a semi-infinite substrate. Each local s or p expansion
uses normalized sin²(angle) and wavelength displacement from the
subsegment's power centroid. Retain total degree two, propagate
absolute truncation errors through the matrix product and bound
composition remainders with third derivatives. The linear and mixed
detuning terms integrate to zero. Multiply the quadratic detuning
term by the normalized variance, then sum angular polynomials before
bounding the common angle. A failed expansion gives [0,1]. Floating
point arithmetic uses numerical safety margins without formal
roundoff certification.

固定光源锚点和共同膜厚比例时，给 pupil_radiometry.solve 传入
core_order=2。默认一阶可含膜厚比例不确定度。也可将上例送入独立
模块，依次输出各单位面积三角基的平均功率透射率区间。空气入射，
折射率为实常数，基底半无限，偏振为局部 s 或 p。采用归一化入射角
正弦平方与相对各段功率重心的波长偏移，保留总次数二次项。矩阵乘法
传递绝对余项，复合函数用三阶导数界。积分后波长一次项与交叉项消失，
平方项乘归一化方差，角度多项式相加后再取界。展开失效退回 [0,1]，
浮点裕量未经严格舍入认证。

Run `python -I tests/pupil_quadratic.py` and
`python benchmarks/pupil_quadratic.py`. The [component study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226964257)
covers all five angle samples in each of 64 columns per resolution.
Median width ratios to first order are .155 and .309 with four
and eight subdivisions. Separate 12- and 20-node quadratures agree
within 3.1e−16 at the samples.
每档 64 个分量各抽查五个角度，均覆盖参考，独立两档谱积分最大差
3.1e−16 以内。四分与八分的宽度相对一阶中位比为 .155、.309。

In the [full-angle synthetic rerun](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227028396)
with eight subdivisions, [.14197,.84534] and [−.35338,.28589] mW
cover the two references. Only one sign resolves. Neither meets
the .1 mW width budget.
全角合成复算八分时两例均覆盖参考，只有一例判号，均超 .1 mW。

### Angular transfer of a finite tail / 有限带宽的角度传递

```sh
python -I tests/pupil_finite.py
python benchmarks/pupil_finite.py
python benchmarks/pupil_finite.py --export | python -I -m os_photonics.pupil_radiometry
```

With finite outside bands retain the wavelength and density arrays
and omit response_W. The default outside_segments=null uses the
whole support envelope for each band. For a positive integer n,
divide each knot interval into n equal parts and weight each power
envelope by the exact trapezoidal mass. Compute the envelope over
both s and p before averaging so the outside polarization may vary
with wavelength. The detector and guard must remain calibrated for
that illumination. The pupil, common stop and known power density
assumptions still apply.

有限带外谱保留波长与功率密度数组，省去 response_W。默认
outside_segments=null 时整带取包络。给定正整数 n 时，每个结点间隔
等分为 n 段，按梯形精确面积加权各段功率包络。先对两偏振取包络再
平均，允许带外偏振随波长改变。探测器与独立监控须适用于这些照明条件，
仍假定共用瞳面、光阑和给定功率谱形。

The [synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227059299)
keeps the same counts and quadratic core transfer for each row.
All residuals in mW cover the two independent references. Only one
sign resolves. All widths exceed .1 mW. The lower endpoint's outside
contribution falls in magnitude from .4225 to .0361 mW in the first
case and 1.6763 to .1448 mW in the second.
合成对照固定计数与二阶带内传递。余量均覆盖参考，仅一项判号，
宽度全部超限。下界分解中带外项绝对值分别从 .4225、1.6763 mW
降至 .0361、.1448 mW。

| Segments / 段数 | .05% tail (mW) | .2% tail (mW) |
|---|---:|---:|
| Whole / 整带 | [−.27236,.87041] | [−2.21767,.36226] |
| 4 | [−.11675,.87041] | [−1.47255,.36226] |
| 16 | [.08061,.84224] | [−.61743,.27834] |

### One independently calibrated outside gain / 独立带外倍率

```sh
python -I tests/pupil_tail.py
python benchmarks/pupil_tail.py
python benchmarks/pupil_tail.py --export | python -I -m os_photonics.pupil_standard
```

With exactly one outside line or finite band, pupil_standard.solve
and pupil_radiometry.solve accept an optional tail_standard. This
models a positive multiplier g on all outside detection efficiencies.
Keep contrasts, spectral shape and guard calibration fixed. Use
the calibration metadata, independent power monitor, assumption
flags and dark-pair format of the core standard. Supply a separate
risk and amplitude interval for g. Require passive efficiencies at
both ends across the whole band. Omit slope and curvature. In each
standard frame replace x with ratio, the known positive signal to
reference ratio at g=1. Net means obey T=g×ratio×C, including
the actual exposure normalization. Use one stable scale across
both the independent standards and all science settings.

Intersect raw-count bounds on g for fit frames. At endpoints l,h
split outside power f into nonnegative p,q with p+q=f and
lp+hq=gf. This represents the product exactly for one common
scale. The guard sees p+q, the science meter sees lp+hq. Holdout
scale cuts constrain the latter against the former only in the
joint feasibility check. If the standard alone is incompatible,
zero outside power cannot restore compatibility. Project back to
one band before optical transfer. The witness reports tail_scale
as an exact fraction. Compare against joint_exact for rational
endpoint checks. Reported fit_scale and joint_scale refer only to
the standards. A standard fit does not imply joint feasibility.

仅有一个带外单线或连续谱带时，可用 tail_standard 指定独立标定。
所有带外探测效率共用正倍率 g，对比度、谱形及独立监控响应仍给定。
沿用带内标定元数据、独立功率监控、假设声明及暗场格式。另给风险与
倍率区间 amplitude，要求整个先验内各波长效率被动。省略斜率和曲率，
逐帧用 ratio 代替 x，表示 g=1 时已计入曝光归一化的正信号参考比。
净均值满足 T=g×ratio×C。标定与全部科学读出共用同一稳定倍率。

拟合帧得到倍率区间 l、h。带外功率 f 精确分解为非负 p、q，满足
p+q=f 与 lp+hq=gf。独立监控用前者，科学读数用后者。留出约束只进入
联合可行性。若标准本身不相容，零带外功率也无法恢复。传给膜系前
合并为一个物理谱带。见证 tail_scale 与 joint_exact 可作有理数端点
核对。fit_scale、joint_scale 仅反映标定自身约束。

The [synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227237519)
with supplied optical coefficients resolves all eight signs. With
known core response, 3/4 pass jointly. At one million reference
counts in the second case the outside holdout width .010084
exceeds .01. With fitted core response all four power widths
exceed .1 mW. Corrupting the held standard excludes all eight
without changing their fitted residual intervals.
给定光学系数时合成八例均能判号。已知带内响应完整通过 3/4，第二组
百万参考计数时带外留出宽 .010084 超过 .01。拟合带内响应四例余量
宽均超 .1 mW。篡改带外留出后八例均排除且拟合余量区间不变。

### Compatible endpoints and an unresolved stop / 相容端点与光阑歧义

Call pupil_standard.solve with joint_extrema=true to get
joint_at_witness when a common witness exists. The two records
minimize and maximize the supplied signed power functional at
the witness's **fixed** core calibration, using all fit and held
frames. Each record carries its own exact power fractions, replay,
residual_W and, when used, outside scale. These are attainable
points conditional on the count model. Varying the calibration
can give further possibilities. Continue to use residual_W and
holdout at top level for fit-only predictions.

```sh
python -I tests/pupil_tail.py
python benchmarks/pupil_extrema.py
python benchmarks/pupil_extrema.py --export | python -I -m os_photonics.pupil_standard
python benchmarks/pupil_extrema.py --witness > pair.json
```

The last command exports one sign reversal with its complete meter
request, pilot, optical design and upper endpoint. Its request and
witness use uniform survival for the objective. The outer residual_W
array gives independent replays with the two binary shutters.
Illumination is uniform on u=.734–.736, v=−.001–.001. In **each**
of the 2×2 pilot tiles block the first or last 5% of its u range
across all v. Both shutters give .95 survival in every tile and
therefore the same reading with any existing constant tile codes.
Use a common achromatic shutter with no displacement, and a tail
detector indifferent to polarization.

The [uniform study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227334383)
finds no reversal in four synthetic cases, but both finite bands
admit separations over .1 mW. The [binary study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227367763)
retains each endpoint's powers. For the second 690 nm case the
upper endpoint with local p tail gives +12.807 and −13.400 µW.
Local s at its own upper endpoint gives +2.194 and −24.024 µW.
The signs differ at fixed data even with perfect registration.
Independent 8/12-node characteristic matrices and reflection recursion
agree within 1e−9 W. This assumes local s or p at every ray, with
power readout independent of phase. No measured data are used.

给 pupil_standard.solve 传 joint_extrema=true。若有共同见证，
joint_at_witness 返回固定在该见证带内标定处、使用所有拟合与留出帧
时的余量最小与最大见证，逐项列出精确功率、回放、余量及可选带外
倍率。其他标定可能允许更多结果。原顶层余量及留出预测仍只用拟合帧。

末条命令导出一组反号算例。request 及见证按均匀存活目标求出，外层
residual_W 列出二值遮挡复算。均匀照明方向余弦 u=.734–.736、
v=−.001–.001，在 2×2 辅助光格内各自沿 u 低端或高端遮去 5%，
贯穿该格全部 v。每格均存活 .95，格内恒定的任意辅助光编码均给相同
读数。各波长共用光阑，无平移，带外探测器不区分偏振。

均匀存活时四组合成数据未发现反号，两组连续谱均有相距超过 .1 mW
的相容见证。固定各自的上端点功率，只改变二值遮挡位置，第二组
690 nm 局部 p 尾光余量为 +12.807 与 −13.400 µW，局部 s 为
+2.194 与 −24.024 µW。逐射线采用局部 s 或 p，功率读出无相位依赖。
8、12 阶积分与两种独立算法差在 1e−9 W 内。未用实测。

### Pilot registration of two periodic shutters / 两种周期光阑的辅助光配准

```sh
python -I tests/pupil_registration.py
python benchmarks/pupil_registration.py
python benchmarks/pupil_registration.py --export | python -I -m os_photonics.pupil_registration
```

pupil_registration.solve tests the preceding two hypotheses. A
periodic mask blocks [0,w] (low) or [−w,0] (high), modulo period
p. Set period_u=p and blocked_u=w in direction cosine units.
The target origin is the low-u edge of a tile. The pilot sees
the opaque stripe translated by a common shift_u. Give a shift
interval within [−p,p]. A rectangular pilot probe repeats at
probe_u=[a,b] in [0,p] with uniform illumination on the interval.
Use probe_u=null for the unmasked clear frame. Give all rows
paired signal and reference counts and separate blocked frames,
one shared unit_ratio gain interval and a simultaneous family
risk alpha. Nominal probe weight is one inside and zero outside.
weight_error bounds its pointwise absolute change within [0,1].
chromatic_error bounds an additional mean survival discrepancy.

The overlap is piecewise affine between edge crossings. Clip
each shift interval jointly against all readings in shift and
reciprocal gain coordinates. Returned cells list exact rational
vertices in that order. compatible lists hypotheses surviving a
relaxation with independent mean errors for each probe. No claim
of general mask recovery follows. A geometric_alias exists when
the allowed shift span is at least min(w,p−w). Two unknown shifts
then give identical translated images for **all** pilot patterns.
Particular count data can still exclude one of the two hypotheses.

In the [synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227431823)
all four single probes and their combination keep both hypotheses
at ±100×10⁻⁶. At ±25, ±10 and zero (same units), all select only
the generating shutter for the simulated zero shifts. Yet low
at −25 and high at +25 give exactly the same image. Each comparison
uses its own .02 family risk. This is a diagnostic comparison,
without a simultaneous guarantee across post-hoc selections.

模块比较上述两种周期遮挡。方向余弦坐标原点设在格低端，周期 p、
遮挡宽 w，低端遮 [0,w] 或高端遮 [−w,0]，按周期延拓。辅助光看到
光阑整体加上共同位移 shift_u，其区间在 [−p,p] 内。矩形探针在
[0,p] 内按 probe_u=[a,b] 均匀照明并周期重复，null 表示移走光阑
的明场。逐帧提供信号、参考及各自暗场，声明共用增益区间、家族风险。
标称矩形内外权重分别为 1、0，逐点绝对误差受限，另给色差均值误差。

边缘交点间重叠量分段仿射，联合裁剪位移与增益倒数平面，按此顺序
输出有理数顶点。compatible 仅列逐探针均值误差放宽后未排除的假设。
若位移区间宽度达到 min(w,p−w)，两种位移可使任意探针图像相同。
具体读数仍可能排除其一。合成零位移时 ±100×10⁻⁶ 下四种单探针或
联合均保留两解。±25、±10 或零时均仅保留生成态。但 −25 的低端
与 +25 的高端图像完全相同。每项分别使用 .02 风险，未作事后选取
的整体保证，也未覆盖任意光阑。

### Independent edge reference / 独立直边标记

```sh
python benchmarks/pupil_fiducial.py
python benchmarks/pupil_fiducial.py --export | python -I -m os_photonics.pupil_registration
```

Optional fiducial supplies one clear and one edge frame (pattern
field), each with its own reference and dark pair. Supply the same
source metadata, fixed family count flags, a separate unit_ratio
gain interval and alpha. Confirm same_translation. The independent
straight edge moves with the shutter. Under a uniform rectangular
probe of width width_u its survival is 1/2+(shift+zero)/width_u.
Provide a calibrated interval zero_u, with the sign as in this
formula. The ramp must hold over the entire input range. Use the
projection of the two readings with their own shared gain to narrow
the pilot shift. original_alias describes the prior, geometric_alias
the narrowed range. The two family risks add.

In the [synthetic test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227499973)
the two pilot images are identical. All twelve cases retain the
generating shutter. Ten exclude the other. Both 10⁴ reference-count
cases with ±25×10⁻⁶ zero error keep both. Only four narrowed shift
intervals rule out every geometric alias, all at 10⁶ counts with
zero errors bounded by 10×10⁻⁶ or less.

可选 fiducial 为独立通道，pattern 分别为 clear、edge，逐帧给参考和
暗场。沿用计数元数据及固定采样假设，另给标记通道的增益区间与风险，
确认与光阑同位移。在均匀矩形探针下，直边存活比例为
1/2+(位移+零偏)/width_u。零偏区间 zero_u 按此式取符号，全范围内
须满足线性关系。标记两帧共用其自身增益。投影所得位移与原区间相交，
original_alias、geometric_alias 分别描述收缩前后的几何重合可能性。
两组风险相加。

两种合成辅助光图像完全相同。加入标记后 12 例均保留生成态，10 例
排除另一态。仅参考计数 10⁴ 且零偏 ±25×10⁻⁶ 的两例仍保留双解。
只有参考计数 10⁶ 且零偏界不超过 10×10⁻⁶ 的四例排除一切几何重合。

### Signed power after registration / 配准后的功率余量

```sh
python -I tests/pupil_registration.py
python benchmarks/pupil_shutter.py
python benchmarks/pupil_shutter.py --export | python -I -m os_photonics.pupil_shutter
```

Use pupil_shutter.solve with registration, meter, calibration and
optics. Confirm common_geometry and common_distribution. The pilot
shift describes only the relative readout. Each hypothesized stripe
stays fixed in the science pupil. Use the same source kind in the
pilot and meter. Use free powers and remove all meter response_W
and fixed_W fields. Optional panels and tail_standard are passed
to the calibrated meter. Provide the following in optics.

* source and kind identify the independent optical responses.
* period_u and blocked_u must match the pilot geometry.
* response_W maps low and high to signed watts for the respective
  physical shutter, including masking and the decision threshold.
  Each column uses all incident power on one state. List knot states
  first, then outside bands in guard order.
* error_W bounds the absolute error of **each** column. This is a
  caller assumption. It enters only once since powers sum to one.

Study caches both fits for repeated assess calls on new pilot data.
The interval spans all surviving options and fit-only powers. Inspect
options for held predictions and joint_at_witness for compatible
powers at one core calibration. The risk is per pilot scenario.

使用 pupil_shutter.solve 传入 registration、meter、calibration、optics，
确认几何与照明分布共用。位移只影响辅助光读出。各候选光阑在科学瞳面
固定。两类读数来源类型须一致。采用自由功率并移除手工余量和偏置。
optics 给出来源、类型及同一周期与遮挡宽。response_W 依 low、high
分别列出全部功率位于某一分量时的余量，含实际遮挡与阈值。先列结点态，
再按监控顺序列带外分量。error_W 是调用方给出的逐列绝对误差界，
因功率份额和为一，只加一次。Study 可对不同辅助光数据重复调用 assess。
区间覆盖未排除遮挡与仅用拟合帧得到的功率。逐项查看留出及特定标定处
的联合极值见证，风险按单次场景计。

The [synthetic transfer](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227554331)
uses the p-tail sign reversal, fixed calibration and a 1 nW per-column
allowance. Without the marker the interval is [−87.94,12.81] µW.
Marker counts isolate one shutter in 10/12 trials. In the low shutter
case even the joint endpoints span [−60.84,12.81] µW. The five
isolated high cases meet both sign and .1 mW width gates. All twelve
include the original witness. No measured result is implied.
合成反号例取局部 p 尾光、固定标定与逐列 1 nW 裕量。无标记区间为
[−87.94,12.81] µW。标记在 12 例中辨别 10 例，但低端遮挡的联合见证
仍跨零。仅辨别出的 5 个高端遮挡同时通过判号与宽度门槛，12 例均覆盖
原见证。

### Complementary spectral analyzer / 互补光谱分析器

```sh
python -I tests/pupil_contrast.py
python benchmarks/pupil_contrast.py
python benchmarks/pupil_contrast.py --select | python -I -m os_photonics.pupil_contrast
python benchmarks/pupil_contrast.py --export | python -I -m os_photonics.pupil_standard
```

For two antipodal pure Stokes axes with free knot powers, set
component="contrast", order=0 and provide contrast in the meter
frame. Use a flat array of two values per knot in mixture axis
order, each in [−1,1]. Interpolate linearly within each state.
The T,C fractions are (1±visibility×contrast)/2 of the detected
photons. Integrate density, contrast and total efficiency jointly.
Supply the usual separate outside responses. This ideal diagonal
model assumes calibration of the entire curve.

pupil_contrast.select takes offsets_nm, scale_nm, mixture_axes,
fixed slope and curvature, two unit-sum power vectors in points
and optional outside_totals in the same normalized photon units
as the core. Exact fractions can be strings in the last two fields.
For **zero** outside contrast it maximizes the signed share gap
(first minus second) at unit visibility. Each denominator is
fixed at its own power vector. Set each knot sign according to
its linear coefficient in that gap. This only separates the two
specified hypotheses.

两基态须为斯托克斯球面上的对跖点，结点功率自由。帧中指定
component="contrast" 与 order=0，contrast 按结点和基态次序展开，
各值在 [−1,1] 内，逐态线性插值。探测光子两路份额为
(1±可见度×对比度)/2。联合积分功率密度、对比度及总效率。带外
响应另给。假定整个对角分析器已标定。select 输入两组归一化功率、
已知带内曲线和带外总响应，带外对比度为零时，按份额差的线性系数
逐项选符号，使理想可见度下第一组减第二组的份额差最大。

The [synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227622578)
holds the selected positive witness fixed. Exhaustive enumeration of
256 patterns verifies the maximum .00047843. The outer knots select
−1 and the inner two +1 on both axes. At 10¹⁰ counts this narrows
the fit to [−49.54,13.19] µW. All six new holdouts cover their
targets. None of the six fitted ranges resolves the sign.
合成试验冻结正余量见证，枚举 256 个图案核实最大份额差 .00047843。
两基态均为外侧结点 −1、内侧 +1。百亿计数时区间为 [−49.54,13.19] µW，
六例新留出均覆盖，仍无一判号。

### Matching a signed optical response / 匹配带符号光学响应

```sh
python benchmarks/pupil_contrast.py --matched --design | python -I -m os_photonics.pupil_contrast --match
python benchmarks/pupil_contrast.py --matched
```

pupil_contrast.match replaces the two points in select with a
nonzero response_W vector. Set an optional absolute contrast limit
in (0,1]. Use one common scale for all channels. The core response
matrix integrates products of adjacent hats against the positive
detector weight and divides each row by its hat area. Solve for
the contrasts with rational arithmetic. For each outside band use
its signed response divided by its positive normalized photon total.
Set the largest magnitude to limit. The resulting differential
numerator before visibility equals scale_per_W times signed power,
up to rounding_W in equivalent watts. This estimate covers command
rounding only. Feed the returned floating values back to the meter.
For finite bands with constant contrast, repeat each returned
outside_contrast across all of that band's knots.

match 将 select 的两组功率换成非零余量向量。可给对比度绝对上限
limit，取值 (0,1]。逐行积分两个三角基和正探测权重的乘积，再除以
对应基面积，以有理数求解对比度。各带外余量除以该带归一化光子总量。
全通道统一缩放至最大幅值为 limit。施加可见度前，差分分子与带符号
功率成正比。rounding_W 仅估算指令舍入，实际反演使用舍入后数值。
有限带中若对比度恒定，将该带对比度逐结点重复。

In the [synthetic retest](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227690877)
one of nine settings resolves the positive margin. Full matching
at 10¹² expected total counts per extra frame gives [6.439,13.189]
µW. Both lower counts and all endpoint and core-only controls
span zero. The red contrast reaches +1. This assumes perfectly
calibrated spectral responses, balanced gain and unsaturated
Poisson counts. It provides no detector feasibility evidence.
九组合成补测仅一组判正。全匹配且每个新增帧期望总计数 10¹² 时为
[6.439,13.189] µW。两档低计数和全部端点、仅带内对照均跨零。
红线对比度达到 +1，假定响应精确标定、增益平衡、计数泊松且不饱和。
未证实实际探测器能满足这些条件。

### Matched power from exchanged outputs / 交换两路后的匹配功率读出

```sh
python -I tests/pupil_swap_power.py
python benchmarks/pupil_swap_box.py
python benchmarks/pupil_swap_power.py
python benchmarks/pupil_swap_power.py --export | python -I -m os_photonics.pupil_swap_power
```

pupil_swap_power.solve is a standalone check on a stationary matched
analyzer. Exchange its two optical outputs before the same detectors.
Supply both signs (+1 normal, −1 exchanged) in fit and holdout. Each
frame needs a unique id, split, sign, raw T,C, separate dark pair
and a positive multiplicative drift interval on the common gain_ratio.
Use independent fixed count windows with strictly positive net
intervals. Declare simultaneous paired counts, stable backgrounds,
unsaturated response, stationary illumination and symmetric_swap.
The visibility interval is common. Supply scale_per_W from match,
a positive normalized photon_total interval and a signed-power error
allowance error_W including analyzer rounding and model error.
Add separate calibration risks externally if needed.

For ideal optical odds u and gain g the forward and swapped net
ratios before drift are x=g u and y=g/u. Intersect the count rectangle
with bounds on xy (gain squared) and x/y (odds squared, limited by
visibility). The joint_odds_endpoints include exact squared values,
drift and net reference means for replay. These are count witnesses.
No particular spectrum is reconstructed. Convert (u−1)/(u+1) to
watts using the supplied scale, visibility and photon bounds. Use
fit-only data to predict the observed held shares after gain.

同一对探测器前交换光学输出。拟合和留出均给正向 +1、交换 −1
两种帧，逐帧给编号、分组、T/C 原始计数、独立暗场及相对公共增益
的乘性漂移区间。采用固定独立计数窗，净计数下界须为正。声明同步、
暗场稳定、不饱和、照明稳定与对称交换，给出共同可见度区间、匹配比例
scale_per_W、归一化总光子响应区间 photon_total 及含舍入和模型误差
的功率裕量 error_W。独立标定风险另计。

去漂移后两比值 x=g u、y=g/u，其中 g 是增益，u 是光学功率比。
用增益平方与光学比平方的约束裁剪矩形，后者受可见度限制。联合端点
给出精确平方值、漂移和净参考均值用于复算计数，未重建具体谱形。
按 (u−1)/(u+1) 和给定标定换算瓦特。仅拟合帧参与留出预测。

In the [synthetic swap](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227748246)
with unknown gain 1.03, only the stable 10¹² case resolves the
positive sign [1.66,27.27] µW. At the same budget with reverse
drift up to 40 ppm, [−12.95,26.57] µW includes zero. Ignoring the
drift gives an upper endpoint of 11.42 µW, missing 12.81 µW. Both
10¹⁰ cases remain unresolved. These totals are simulated.
未知增益 1.03 的合成交换仅稳定 10¹² 计数例判正。反向漂移上界
40 ppm 时区间跨零。忽略漂移后上界 11.42 µW，漏掉参考 12.81 µW。
两组 10¹⁰ 均未判号。

### Passive attenuation at fixed difference / 固定差分下的被动衰减

```sh
python -I tests/pupil_contrast.py
python benchmarks/pupil_attenuation.py
python benchmarks/pupil_attenuation.py --design | python -I -m os_photonics.pupil_attenuation
```

pupil_attenuation.design takes the same inputs as match and an
optional normalized throughput floor (default zero). At each knot
or outside component set the sum S=max(floor,|d|) at the fixed
matched difference d. The ideal complementary channel weights
are (S±d)/2. This is the smallest passive sum at the knots.
Interpolate the weights separately, multiply by the calibrated
detector efficiency, and apply visibility to the difference
only. Do not use d as a contrast with unchanged total efficiency.
The module reports rational per-state photon totals and intervals
for arbitrary nonnegative unit-sum powers. A zero lower endpoint
admits darkness and requires more evidence for the swap reader.

输入与 match 相同，可加归一化总响应下限 floor，默认零。匹配差分 d
不变，逐结点或带外分量取总量 S=max(floor,|d|)，理想两路权重为
(S±d)/2。这是结点上满足非负性的最小总量。分别插值两个权重并乘
标定效率，可见度仅作用于差分。不能在保持总效率不变时把 d 当成
对比度。输出各态精确光子总量和任意归一化功率的包络。下界为零时
尚不能排除暗态，交换读出需要另给依据。

In the [synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227829601)
the attenuator retains 2.809% of the nominal detected flux. Each
incident budget is unchanged between designs. At 10¹² both
attenuated cases resolve positive signs with the full power-set
bounds, but widths exceed .1 mW. Only the stable unattenuated
case passes all gates (1/12). Supplying the true photon total
would give 3/12, a diagnostic using unavailable information.
合成对照固定入射预算，衰减后探测总量保留 2.809%。10¹² 档两个衰减例
能判正但宽度超限。仅稳定且未衰减的一例完整通过（1/12）。代入真实
光子总量可到 3/12，仅作诊断。

### Detector calibration in the matched readout / 匹配读出的探测器标定

```sh
python -I tests/pupil_swap_power.py
python benchmarks/pupil_conditioned.py
python benchmarks/pupil_conditioned.py --export | python -I -m os_photonics.pupil_conditioned
```

pupil_conditioned.solve takes the calibrated free-power meter and
calibration inputs without externally assigned responses. Provide
analyzer with the attenuation design parameters except offsets_nm,
scale_nm and mixture_axes, inherited from meter. The design slope
and curvature define fixed commands. The reference counts constrain
the actual detector. Supply swap as in pupil_swap_power without
photon_total or scale_per_W and with only **additional** error_W.
Confirm common_distribution and common_response. The outside
responses must already be calibrated on the same photon scale.
Study reuses the spectral fit for multiple designs and readouts.

At every fit-only outer power vertex and every projected calibration
vertex, evaluate the detected total and differential error relative
to the supplied optical target. The product of both sets is an
outer bound, since we drop their correlation. The swap converts
its counts using the resulting ranges. The combined risk includes
the spectral meter, guard, core standards and swap. The assumed
shutter is fixed here. Add other risks separately. Individual
count witnesses need not share the same spectrum. Check
common_witness_checked before interpreting a sign as joint evidence.

输入自由功率计与标定数据，去掉外部余量。analyzer 沿用衰减设计，
结点、尺度与偏振轴从 meter 继承。设计斜率和曲率只确定固定指令，
实际探测器受独立标定计数约束。swap 中省去总响应和比例，error_W
仅给附加误差。确认共同光源与探测响应。带外响应仍需按同一光子尺度
独立标定。逐拟合功率顶点与标定顶点组合计算总响应、差分相对目标的
误差，忽略两集合的相关性给出外包。风险包含光谱计、监控、带内标准
及交换读数。这里假定光阑已知。分开可行不保证两组读数共享同一光谱，
解释符号时须检查 common_witness_checked。

The [synthetic repeat](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227873933)
uses the same 12 readings. With known calibration, 408 fit vertices
recover three sign and width passes without the true photon total.
Fitting calibration leaves 456 vertices and an equivalent mismatch
[−10.94,12.15] µW. None passes. The earlier unrestricted-mixture
control remains 1/12.
同一组 12 个合成读数中，已知标定的 408 个拟合顶点给出 3 次判号
及宽度通过，无需代入真实总量。拟合标定后 456 个顶点，等效误差
[−10.94,12.15] µW，0/12。原任意混合对照仍为 1/12。

### Shared spectrum after holdouts / 留出后共同谱

```sh
python benchmarks/pupil_common.py
python benchmarks/pupil_common.py --export | python -I -m os_photonics.pupil_common
```

Use pupil_common.solve with the same inputs as pupil_conditioned.
The unchanged fit-only report is under prediction. For the joint
check, let u be intrinsic port odds after visibility k. Then
(u−1)/(u+1) = k D/S where D and S are the difference and sum
of the two analyzer photon responses. Bound square roots of the
joint squared odds by decimal rationals 10⁻³⁰ apart. Intersect the
inner ratio interval with every meter and guard constraint at
the spectral witness calibration, using linear cuts on D and S.
The powers sum to one, with the same ordering as response_W.

witnessed returns two attainable edges of this inner set in
joint_at_witness, including the swap and meter replays. Use the
amplitude, slope and curvature from prediction.spectrum.witness.
The edge residual_W uses the supplied optical weights directly,
before any extra allowance. error_W applies only to prediction.
A fixed empty outer slice leaves other calibrations unresolved.
common_mismatch requires either a unique response and empty outer
slice or separation even over the product of the fit power hull
and jointly admissible calibration vertices. The latter test works
because S is positive and the ratio is fractional linear in each
argument separately. Treat unresolved results as inconclusive.

同 pupil_conditioned 输入，prediction 保留原拟合外包。将交换赔率
平方的根作有理内外包，以光子差与和之比在同一谱上施加线性约束。
固定原光谱见证的标定，输出内集两端可行功率及读数回放，余量直接用
给定光学权重计算，额外误差只计入预测。固定点外包为空仍可能有其他
可行标定。唯一响应下外包为空或拟合谱与联合标定的笛卡尔积也无法
覆盖所需比值时才判共同冲突。未决不能当作可行。

The [registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227947103)
finds 8/8 synthetic witnesses at 10¹² and rejects 8/8 internally
consistent controls with 5% differential response. Independent
quadrature and linear programming agree within 10⁻¹⁰ W. At full
throughput and 40 ppm drift, the two edges have opposite signs
for both calibrations (known −13.08 to +12.81 µW, fitted witness
−12.29 to +13.65 µW). No change to the 0/12 fitted prediction.
合成 8 组均有共同谱，交换读数改为 5% 差分的 8 组负控均排除。
独立求积和线性规划复核到 10⁻¹⁰ W。无衰减、漂移 40 ppm 时两类标定
均有异号见证。使用留出后的见证不改变拟合预测 0/12。

### Outer bounds across calibrations / 跨标定外包

```sh
python benchmarks/pupil_outer.py
python benchmarks/pupil_outer.py --export | python -I -m os_photonics.pupil_outer
```

pupil_outer.solve adds outer to the common report for at least
five free components. Requires NumPy and SciPy for multiplier
selection. All meter, guard and swap cuts include holdouts.
separate minimizes each signed coefficient independently over
joint calibration vertices. shared takes all pairs of a fit power
vertex and a joint calibration vertex. For one common spectrum
and response, products of their convex coordinates give feasible
pair weights because every cut is bilinear in the two coordinates.
Allowing any mixture of pairs gives an outer bound.

For minimization of c·p under cuts A p ≤ 0, any nonnegative λ
gives a lower bound from the smallest component of c + Aᵀλ
on the pair simplex. Evaluate exactly with rational multipliers
and repeat for −c. Keep the strongest bounds so far, including
the fit hull alone if no multipliers are available. residual_W
uses the declared response weights, excluding additional errors.
A zero crossing in the enclosure does not prove a sign reversal.

至少五个自由功率分量，使用 NumPy 和 SciPy 选择乘子。所有留出参与
联合约束。基准逐系数独立放宽，共享模型则枚举拟合功率顶点与联合
标定顶点的组合。同一光谱与标定的凸坐标乘积必在该单纯形中。
允许任意组合形成外包。用非负乘子对约束加权，逐顶点作有理复核，
正反向保留已有最紧界。未取到乘子时保留先前外包。余量只用光学
权重，不含附加误差。外包跨零不足以判定存在异号见证。

The [synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228214992)
covers all 16 fixed witness ends. Known calibration agrees within
2×10⁻¹⁸ W on this run (3/4 positive). Fitted calibration widths
drop from 69.7–102.8 to 24.4–48.8 µW. All four still include zero.
The attenuated lower bounds are −0.695 and −1.306 µW, about
12.84 µW below the respective fixed witness minima.
合成 16 个固定见证端点均被覆盖。已知标定 3/4 判正。拟合标定
4 例宽度均缩小，外包仍全部跨零，衰减例下端比固定点内界低约
12.84 µW。此为联合诊断，不改变独立预测。

### Opposite power deviations / 功率偏差异号

```sh
python benchmarks/pupil_signs.py
python benchmarks/pupil_signs.py --export | python -I -m os_photonics.pupil_signs
```

pupil_signs.solve uses pupil_outer inputs. It ranks joint calibration
vertices by a floating power LP in each direction, then checks the
top feasible choices with rational cuts and meter and swap replays.
The fixed anchor remains among samples if feasible. Each sample
has its own calibration and two spectral edges. signs=opposite
requires sampled extrema on both sides of zero by more than
swap.error_W. A search miss leaves signs unresolved. Even when
both signs occur, intermediate powers need not be attainable.

同 pupil_outer 输入。用浮点线性规划对联合标定顶点按正反方向分别
排序，再用有理约束与光谱计、交换读数回放核对候选。每个样本有一组
标定和两端的光谱。正负偏差均超过附加误差才报告异号。未找到不等于
排除，也未证明中间每一值都能达到。

In the [synthetic fitted study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228268053)
all four settings admit opposite signs. With stable and 40 ppm
drifting gains respectively, the minima are −9.268 and −25.133 µW
at full throughput, −0.695 and −1.306 µW after attenuation. The
maximum is +23.690 µW in each case. All eight observed ends are
within 2×10⁻¹⁷ W of the rational outer bounds here, far below the
1 nW optical allowance. These are compatible mean counts inside
confidence intervals. Distinct witnesses need not assign identical
means to every exposure.
合成拟合标定 4 例均有异号见证。稳定与漂移 40 ppm 的最小偏差在
无衰减时为 −9.268 和 −25.133 µW，衰减时为 −0.695 和 −1.306 µW，
最大偏差均为 +23.690 µW。8 个端点与外界的差小于 2×10⁻¹⁷ W。
各见证与同一组计数区间相容，未要求每帧期望计数完全相同。

### Calibration count budget / 标准计数预算

Run `python benchmarks/pupil_calibration_budget.py` with NumPy and
SciPy. The [three fixed exposures](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228373122)
reuse the same synthetic meter, guard and 10¹² incident swap
settings. Only the independent standard changes. Accumulate
independent Poisson increments in both channels and both darks
on four lines, with one line held out. The background-free
reference expectations per line are 10⁸, 10⁹ and 10¹⁰, so total
reference counts alone cost four times each number. The runs
share observations. The .04 combined risk applies separately
to each setting. No optional stopping or independent replication
is assumed.

在四个标准波长上对两路计数及各自暗场累积独立泊松增量，其中一线
留出。每线参考净计数期望为 10⁸、10⁹、10¹⁰，单参考路共需四倍。
原谱仪、监控及 10¹² 入射档的交换读数不变。各级共用部分观测，
0.04 联合风险只适用于单项，未按结果提前停止。

Positive fit-only intervals narrower than .1 mW rise from 0/4 to
2/4 and 3/4. The tightened joint intervals classify the same cases.
Every remaining case has two replayable signs. At 10¹⁰ only full
throughput with 40 ppm drift fails. The fit interval is −14.88 to
24.81 µW. All synthetic truths are covered and the 24 held swap
shares fall inside predicted intervals no wider than .01. This
assumes the quadratic response model between standards.

拟合预测判正且宽度小于 0.1 mW 的例数依次为 0/4、2/4、3/4，
留出后联合诊断分类相同。其他案例均有异号见证。10¹⁰ 档仍有
无衰减、漂移 40 ppm 一例失败，拟合预测 −14.88 至 24.81 µW。
合成真值均覆盖，24 个留出交换份额预测宽不超过 0.01。这里假设
标准之间的响应满足二次模型。

### Detector shape between standards / 标准点之间的响应形状

```sh
python benchmarks/pupil_shape.py
python benchmarks/pupil_shape.py --example | python -I -m os_photonics.pupil_shape
```

Add point (amplitude, slope and curvature) and coefficients to
pupil_common inputs. The latter are in ascending powers of normalized
wavelength offset x. Add this polynomial of degree 2–8 (allowing
leading zeros) to the quadratic photon response. The correction
must vanish at **every** standard including holdouts. The code
checks passivity over |x| ≤ 1 with a derivative bound between 65
sample points. It integrates the perturbed response against the
meter and swap kernels, then tests joint counts at this one point.
The outside response and analyzer commands stay fixed. A supported
nominal readout is required. An empty slice or unresolved result
cannot exclude other shapes.

在共同谱输入上增加 point（幅度、斜率、曲率）和 coefficients
（归一化波长偏移 x 的幂次升序，3–9 项）。扰动需在所有标准点
含留出上为零，用导数界和 65 个点验证被动性。扰动同时进入谱仪
与交换响应积分，保持带外响应和指令固定。需先有可计算的标称读出。
空切片或未决只针对指定候选。

The [synthetic shape challenge](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228404593)
retains the 10¹⁰ reference exposures. At the true quadratic point
add 0.032 x(x−½)(x²−1). The four standards have identical ideal
responses. In each of the four swap settings we now find a joint
power deviation of −85.17 µW while the unperturbed spectrum allows
+12.81 µW. The original quadratic prediction passes three of those
settings. These alternate shapes fall outside its assumptions.
Independent quadrature and floating LP screening find 24, 25, 21,
21 possible shapes out of 25 (full then attenuated, stable then
drifting). Only the baseline and selected extreme candidates are
replayed with rational cuts. A screening failure is inconclusive.

在每线参考期望 10¹⁰ 下加入 0.032 x(x−½)(x²−1)。四个标准读数的
理论响应均不变。四组设置都可找到 −85.17 µW 的联合见证，而原模型
允许 +12.81 µW。原来通过的三项依赖二次模型。独立求积和浮点线性
规划筛选各 25 个形状，依次有 24、25、21、21 个候选。只对零扰动和
选中的极值候选作有理回放，筛选未通过不代表已严格排除。

### Two extra reference wavelengths / 两个附加标准波长

Run `python benchmarks/pupil_shape_line.py` with NumPy and SciPy.
pupil_shape_line.solve extends the fixed shape input with a signed
scale interval multiplying coefficients and optional lines. Use
at least five free spectral powers. lines uses the same independent
standard schema as calibration, omitting amplitude, slope and
curvature priors. The point specifies these exactly for this study.
The additional fit predicts a held ratio before intersecting it.
Its calibration, dark and noise assumptions must hold independently.

At both ends of the joint scalar range build all signed inequalities
from meter, guard and swap. A physical solution is contained in
the simplex cut by componentwise minima. Pair those power vertices
with both shape endpoints and check rational supports as above.
The cuts are affine in shape at fixed power. outer_only does not
guarantee feasibility. The returned residual_W excludes extra errors.
Use the fixed probe separately to demonstrate feasibility.

固定已知的幅度、斜率和曲率。给定有符号范围 scale 乘以扰动系数，
附加 lines 用原独立标准格式去掉上述三组先验。至少五个自由功率。
先用拟合线预测留出比值再交叠。联合范围两端的约束逐系数放宽得到
功率外包，再组合功率顶点和两端响应求有理支撑界。outer_only 不保证
存在共同谱，余量未计附加误差。可用固定点接口另求可行见证。

The [synthetic scalar study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228521047)
uses x = −.5 for fitting and −.75 for testing the quartic correction.
Without extra lines and with 10⁶, 10⁸, 10¹⁰ net reference counts
expected per extra line, the joint power bounds give 0, 0, 2 and
3 positive intervals out of four, including a 1 nW allowance and
.1 mW width test. The last scalar range is [−.0001680,.0001519]
rounded outward. This uses holdouts and one specific shape family.
四次联合诊断依次 0、0、2、3 例判正且满足宽度（各四例），并已
加入 1 nW 余量。最高档仍有全通量漂移一例跨零。结果使用了留出，
只支持所设一维四次响应族。

### Fitted baseline and shape / 同时拟合背景与形状

Run `python benchmarks/pupil_shape_fit.py`. Pass the pupil_shape_line
inputs to pupil_shape_fit.solve, omitting point and requiring lines.
The shape must vanish at every original standard. Extra lines
can be anywhere on the same calibrated interval. Both groups must
use the same reference scale. The returned fit_vertices and
joint_vertices under lines have coordinates (1/A,d,c,t) with
amplitude A, slope d, curvature c and shape scale t. For each
ratio interval [l,h] at x impose

    l/A ≤ 1 + d x + c x² + t f(x) ≤ h/A.

Clip a four-dimensional box by these linear constraints with exact
rationals. Evaluate passivity at joint vertices using wavelength
derivative bounds. Pair the calibration vertices with a separately
relaxed power hull as in the fixed study. The extra held line ratio
uses calibration fit counts alone. Power bounds include all held
counts and exclude additional optical allowances.

原标准线上的扰动函数必须为零。附加标准需与原标准共用参考尺度。
输入与固定形状族相同，去掉已知点并要求附加读数。用幅度倒数、
斜率、曲率和形状系数建立四维线性约束，有理数裁剪。逐顶点检查
被动性，结合放宽的功率集合求外包。新增留出标准预测只用标定拟合
计数。功率外包包含全部留出，不含额外光学误差。

With the [registered synthetic lines](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228588321)
at 10⁸ and 10¹⁰ each, the joint hulls have 20 and 27 vertices.
The scale spans widen to [−.002118,.002271] and [−.000433,.000391].
Both fit and joint coordinate extrema agree with independent LPs
in (A,Ad,Ac,At) within 10⁻¹⁰. Positive and narrow power bounds
remain 2/4 and 3/4, respectively. The original fitted quadratic
study with 10¹⁰ primary counts alone had 3/4. Full throughput
with drift still admits both signs. At 10⁸ the full throughput
stable case crosses zero in the outer bound only in this check.
拟合背景后两档联合多面体有 20 和 27 个顶点。独立线性规划换用
(A,Ad,Ac,At) 坐标复核各轴极值。功率诊断仍为 2/4、3/4。
原纯二次模型只用主标准每线 10¹⁰ 时为 3/4。全通量有漂移仍有
异号见证，10⁸ 档全通量稳定例则只见外包跨零，未决。

### Identical ideal count means / 理想计数均值完全相同

```sh
python -I tests/pupil_gauge.py
python benchmarks/pupil_gauge.py
python benchmarks/pupil_gauge.py --export | python -I -m os_photonics.pupil_gauge
```

pupil_gauge.solve constructs a different source and detector with
exactly the same expected counts. Its starting core spectrum is
a sum of unit-area triangular hats, with one integrated power per
knot in core_powers (sum over polarizations, optionally rational
strings). x is offset from anchor_nm divided by scale_nm. The
starting detector efficiency is compensation_nm times
(1 + slope x + curvature x²) divided by vacuum wavelength in nm.
The returned coefficients are ascending rational powers of x for
a real modulation f. For either sign, multiply all core Stokes
densities by 1 ± f and divide detector efficiency by the same
factor, keeping outside light, gains, exposure and dark means fixed.

Let h be the product of x minus each standard position. Let u and
v be the exact integrals of h and xᵏh against total incident core
power density. Use f proportional to h(u xᵏ − v), or to h if both
moments vanish. Thus every reference response and integrated core
power stay fixed. Subdivided Bernstein coefficients bound |f| by
maximum and check passivity over |x| ≤ 1. All count kernels sharing
this detector retain the identical density times efficiency, even
under ideal wavelength resolution. The independent guard in this
example sees only total core and outside powers. A spectrally resolved
independent reference could distinguish the sources. The changed
density and detector generally leave the original linear hat and
polynomial detector families. This does not change those conditional
inferences.

光源由单位面积三角帽组成，每个结点给出偏振求和后的积分功率。
x 为相对中心的波长偏移除以尺度。以所有标准点为根构造 h，分别对
入射谱积分 h 与 xᵏh 得到 u 和 v，取扰动 f 正比于 h(u xᵏ−v)，
两者同时为零时直接用 h。用分段 Bernstein 系数限制扰动及检查被动性。
输出为 x 升幂有理系数。所有斯托克斯密度同乘 1 ± f，效率除以同一
因子。带外、增益、曝光和暗场不变。原标准点响应、总功率以及共用
效率的每一点期望计数均不变。独立监控只看带内外各自总量。独立的
分光参考可能打破简并。扰动后的光谱和效率一般已超出旧模型范围。

The [synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228647480)
uses the low-edge shutter, 690 nm p tail, six standard offsets
(−1, −.75, −.5, 0, .5, 1) and the same 1 W input. Power deviations
in µW from the 4% limit are checked with characteristic matrices
and recursive scattering at orders 10 and 14 (spread below 1 nW).

| k | cap | +f (µW) | −f (µW) |
|---|---|---:|---:|
| 1 | 1% | 92.548 | −66.935 |
| 1 | 5% | 411.514 | −385.900 |
| 2 | 1% | 33.394 | −7.781 |
| 2 | 5% | 115.744 | −90.131 |

By linearity the numerical zero crossings along these directions
require modulation caps about 0.161% and 0.622%. These are sufficient
caps along two examples, with no claim of minimality. This is an
analytic ambiguity in expected counts and a numerical optical
comparison. No measured detector variation is implied.

同一 1 W 输入、低端遮光与 690 nm 局部 p 尾光。特征矩阵与递推散射
两法、10 和 14 阶求积，偏差差异小于 1 nW。沿两种方向跨零的扰动
上限约为 0.161% 和 0.622%，未求全局最小。计数简并为解析结果，
功率偏差为数值结果，不能推断实测探测器变化。

### Independent polarization moments / 独立偏振矩

Run `python benchmarks/pupil_gauge_moments.py` or pipe its
`--export` output to `python -I -m os_photonics.pupil_gauge_moments`.
Replace core_powers with powers_by_state (two knot-power rows).
Preserve all normalized offset moments from zero through order
(0–4), separately for both states. After factoring out all standard
roots, form the exact matrix of moment changes. Eliminate in order
of increasing polynomial degree. The first dependent column gives
a nonzero modulation of lowest possible degree. The measured
products remain fixed for every shared efficiency kernel, while
an ideal independent monitor also sees identical moments.

[Same synthetic source](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228728023)
and shutter as above. Power deviations for opposite signs of the
modulation in µW, checked with both optical methods at orders 12
and 16 within 1 nW. Independent quadrature reproduces the per-state
moments within 10⁻¹¹ of unit power.

| Highest preserved order | Degree | 1% cap | 5% cap |
|---|---|---|---|
| 0 | 8 | +75.375, −49.761 | +325.646, −300.032 |
| 1 | 10 | +8.630, +16.984 | −8.077, +33.691 |
| 2 | 12 | +12.995, +12.618 | +13.750, +11.863 |
| 3 | 14 | +12.732, +12.882 | +12.433, +13.180 |

Orders 0 and 1 reach zero near 0.205% and 3.066% along these
directions. The two higher orders retain positive signs here.
Neither the search nor extrapolating its linear slope excludes
other directions.

输入两态分别给出的结点积分功率，独立保留各态零阶到指定阶的
归一化偏移幂矩。先提出所有标准点的根，再依幂次递增做有理消元，
第一个线性相关列给出最低次数非零扰动。两种光学算法及 12、16 阶
积分在 1 nW 内一致，独立求积复核偏振矩至 10⁻¹¹。前两行约在
0.205% 和 3.066% 跨零，后两行本方向未跨零，不排除其他方向。

### Extremal spline modulation / 样条扰动极值

Run `python benchmarks/pupil_gauge_spline.py` (NumPy and SciPy).
Use `--export` and pipe into `python -I -m os_photonics.pupil_gauge_spline`.
Replace panels by response_W, one signed change per unit modulation
hat in watts on the uniform grid from −1 to 1, including endpoints.
All standards must be grid nodes. The response multiplies incident
spectral density, so these columns already include source powers.
The tail stays fixed. Compute per-state moment constraints exactly
on the union of source and modulation knots. A floating LP chooses
a candidate. Rational elimination restores the equalities and one
rescaling enforces the amplitude cap. Its opposite is also feasible.
Subtract a linear combination of moment rows from the response.
The remaining one-norm times the cap bounds any feasible change
on this grid. change_W reports an attained lower bound on the
maximum absolute change and a dual upper bound for the input columns.

用等距网格含两端，response_W 给每个单位扰动帽产生的功率偏差，
已含原光谱功率。所有标准必须落在网格结点。带外固定，在源谱与
扰动网格的并集上精确求矩。浮点规划选择候选，有理消元恢复等式，
整体缩放满足幅度限制。原候选和反号均可行。从响应向量减去矩约束
的线性组合后，一范数乘以上限给出对偶外界。change_W 给定该网格
和响应列上的最大绝对变化内外界。

[Same synthetic setting](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228774397).
At the 5% cap the maximum changes in µW are

| Panels | Order 0 | Through 1 | Through 2 | Through 3 |
|---|---:|---:|---:|---:|
| 24 | 675.749 | 91.145 | 8.630 | 1.115 |
| 48 | 784.897 | 104.961 | 10.888 | 1.682 |
| 96 | 837.962 | 111.166 | 12.023 | 1.941 |

For a 1% cap all changes divide by five. The nominal +12.807 µW
can switch sign through first moments at either cap. The second
moment case leaves only +0.783 µW on the finest grid at 5%.
The gap below 10⁻¹⁸ W concerns optimization alone. Input columns
from order 8 transfer matrices and order 12 recursive scattering
differ in one-norm by less than 1 nW. This numerical agreement does
not enclose optical discretization or unrestricted functions.

1% 上限时各变化量除以五。基线 +12.807 µW，保留至一阶时两档
仍均可反号。保留至二阶时 5% 最细网格余量只剩 +0.783 µW。
优化间隙小于 10⁻¹⁸ W。8 阶特征矩阵与 12 阶散射递推输入列的一范数
差小于 1 nW，不提供光学离散误差或任意函数的严格保证。

### Transition widths at the standards / 标准点附近的过渡宽度

Pass grid_x to pupil_gauge_spline.solve to replace the uniform grid
by strictly increasing normalized offsets from −1 to 1. Rational
strings are accepted. Include each standard exactly. The result
max_slope_per_nm concerns the source multiplier. It does not bound
the derivative of the reciprocal detector efficiency.

The [nonuniform study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228825988)
runs with `python benchmarks/pupil_gauge_knots.py`. For the same 5%
cap and exact independent moments through second order, place knots
either 0.025 or 0.0025 nm away from each standard on both sides
where possible. At 192 uniform panels the lowest deviation shifts
from +0.275 to −0.153 and −0.196 µW respectively. Maximum absolute
slopes change from 0.4 to 2 and 20 per nm. Narrow spectral features
can reverse the sign even with exact second moments.

For any moment multipliers, subtract the corresponding combination
of incident density times xᵏ from the signed power response density.
The integral of the absolute residual times the cap bounds a change
even for nonspline modulations. At 192 panels with narrow transitions
the two numerical estimates of this bound are about 13.03 µW
through second moments and 2.17 µW through third. The latter would
leave positive margin but the quadrature is not a verified enclosure.
The finite-grid dual remains conditional on its numerical columns.

grid_x 可改为严格递增、包含全部标准及两端的非均匀结点。返回的最大
斜率指光源乘子。192 格、5% 幅度、精确保留至二阶偏振矩，距标准
0.025 或 0.0025 nm 加点可使最坏偏差从 +0.275 变为 −0.153 或
−0.196 µW，最大斜率从每 nm 0.4 变为 2 或 20。对偶残差绝对值的
连续积分乘以幅度上限可约束任意扰动。二、三阶的数值估计分别约
13.03、2.17 µW，尚无严格求积保证。

### Continuous optical bound / 连续光学界

Run `python benchmarks/pupil_gauge_enclosure.py` with python-flint
0.9.0, NumPy and SciPy. The [Arb study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228879216)
uses 112 bits and the same rational powers. The air-side stack
is eight (2.15, 1.45) pairs on index 1.52 glass, lossless and
nondispersive. Each thickness is 125/√(n²−½) nm. Integrate over
u = [.73405,.735] and [.73505,.736], v = [−.001,.001], with
uniform incident power per du dv. Use the two fixed source
polarizations projected onto local s,p, and pure local p at 690 nm.
The signed kernel is 0.95 times the open-area mean transmission
minus 0.95 times 4%. No reflection phase enters this power test.

For normalized coordinates on [−1,1] the mean squared monic
three-node Gauss polynomial is 4/175. Multiply this by a uniform
bound on the absolute sixth Taylor coefficient in each angular
coordinate and sum the two errors (tensor weights are positive).
At quadrature nodes use degree five in wavelength with the sixth
coefficient enclosed across each spectral and angular box. The
lossless period matrix has determinant one, so three trace-based
squarings give the eight pairs. Multiply the wavelength polynomial
by each linear density. For witnesses split again at modulation
knots. Only constant odd-term midpoints cancel in integration.
Variable coefficient errors use absolute integrals throughout.

At 192 spectral panels the nominal deviation is +12.80681 µW and
the narrow transition witness preserving both states through
second moments gives −0.19600 µW (both within .00001 µW).
With exact moments through third order subtract the moment
combination from the optical density and bound the absolute
residual by the sum of absolute coefficient integrals. Multiplying
by 5% gives a change below **2.274 µW** (96 panels, 2.376 µW).
Thus the sign stays positive for any measurable common source
multiplier within 5% of one preserving these moments. No spline
restriction or smoothness prior is needed for this last bound.
The result requires the fixed nominal densities, geometry and
outside tail. It does not cover uncertain moment measurements,
arbitrary polarization changes or different coatings.

使用精确设计式、112 位 Arb 球算术、原有理功率和固定 690 nm 局部
p 尾光。两段开放光阑按方向余弦面积均匀积分。角向三点 Gauss 用
六阶泰勒系数上界乘 4/175，两个方向相加。谱向五次展开并在整个
盒上包住六阶余项。见证另按扰动结点拆分。只有奇次系数的固定中点
可抵消，随波长变化的误差按绝对积分处理。

192 谱段时名义 +12.80681 µW，保持两态至二阶矩的窄过渡见证
−0.19600 µW，数值均在 0.00001 µW 内。精确保留至三阶时，对偶
残差绝对积分乘 5% 后小于 2.274 µW（96 段小于 2.376 µW）。
因此在固定原始光谱、光阑、尾谱和材料下，任意共同可测乘子偏离
不超过 5% 且保留各态这些矩时都不会反号。该结论不含实测矩的
误差、任意偏振变化或其他膜系。

### Independent moment counts / 独立矩计数

```sh
python -I tests/pupil_moment_counts.py
python benchmarks/pupil_moment_counts.py
python benchmarks/pupil_moment_counts.py --export | python -I -m os_photonics.pupil_moment_counts
```

Each independent balanced measurement has ideal port fractions
(1 ± M)/2. M is the moment of one core state divided by incident
power including the tail. Within that state the signed contrast
is xᵏ. Other light splits equally. This assumes an independently
calibrated, power-compensated response across the entire band.
One ratio gain interval per frame multiplies the first port odds.
Both ports have blocked counts under the same background means
scaled by duration_ratio. The family risk covers this acquisition
only. The Poisson mean interval inversion uses floating point.

Give both state blocks in increasing order starting at zero.
model supplies reference moments, signed coefficients in watts
per normalized moment, nominal power bounds and a uniform residual
in watts. This evidence must match the same source family and
aperture. Keep total core power fixed. The solver projects the
intervals under that equality and the state-power bounds on each
moment. It relaxes other moment correlations. A zero crossing
does not demonstrate feasible opposite signs.

独立平衡读出两端理论份额为 (1 ± M)/2。M 为该态带内幂矩除以
含尾谱的总入射功率。该态使用 xᵏ 对比度，其余光等分。需独立
标定的功率补偿响应。逐帧给增益比与暗场，分态由零阶升序排列。
风险只含本组计数，泊松区间用浮点反演。model 中名义功率、矩、
系数和残差须共同对应同一光源族与光阑。固定带内总功率，约束各矩
不超过该态功率，其他矩相关性放宽。跨零不证明异号可行。

The [synthetic eight frames](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228957844)
reuse the 192-panel multipliers. Exact moments give 10.5328–15.08082
µW. With 10⁶, 10⁸ or 10¹⁰ expected net counts per frame, neither
known gain nor independent ±10 ppm bounds determine the sign
on these draws. At 10¹² both pass. The latter gives 8.61–16.75 µW.
All eight settings cover the true moments. No budget guarantee
or absolute instrument accuracy is inferred.
八帧合成测量，每帧 10⁶、10⁸ 和 10¹⁰ 净期望时两档增益条件均
无法判号。每帧 10¹² 时两档均通过，±10 ppm 下为 8.61–16.75 µW。
八组均覆盖真实矩，不能据此保证实验所需光子数。

### Conditional count intervals / 条件计数区间

In pupil_moment_counts, conditional=true allocates half the frame
risk to the raw binomial share conditional on total count, a quarter
to the total Poisson mean and a quarter to the two bright and two
blocked means. Intersect the original net share box at that smaller
risk budget with the corrected interval. For raw share p, mean m,
dark means a and b, the net share is (pm−a)/(m−a−b). Use all corners
when the denominator is positive throughout. Otherwise retain
the separately bounded net share.

Run `python benchmarks/pupil_moment_design.py` for the
[fixed comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229006979).
Using the same eight synthetic acquisitions with the previous
multipliers, conditional intervals give 4/8 positive narrow bounds.
At 10¹⁰ counts per frame and ±10 ppm the result is 2.16–21.58 µW.
The previous method remains 2/8. Three alternatives optimize the
discretized dual with design moment radii .0001, .0002 and .001
before seeing counts. With continuous Arb residuals their conditional
results are 4/8, 4/8 and 3/8. The two risk allocations are separate
procedures. Do not select one after seeing data and claim its
individual risk.

conditional=true 时单帧风险一半用于给定总计数的原始份额，四分之一
用于总期望，四分之一用于明暗四个均值。先扣暗场再与分路界求交。
同八组合成读数，原乘子由 2/8 到 4/8。每帧 10¹⁰、±10 ppm 得
2.16–21.58 µW。另按三档设计矩误差优化并用 Arb 校验连续残差，
条件法各 4、4、3 例通过。两种风险分配分别适用，不能看完数据后
任选一种仍按其单独风险计算。

### A single dual channel / 一路对偶读出

```sh
python benchmarks/pupil_moment_channel.py
python benchmarks/pupil_moment_channel.py --export | python -I -m os_photonics.pupil_moment_channel
```

pupil_moment_channel.design uses the same model as pupil_moment_counts.
Combine each state’s moment coefficients into a polynomial of x.
Use their joint Bernstein hull over 64 panels to subtract one
offset and divide by one positive scale. Send light to complementary
ports with fractions (1 ± polynomial)/2, splitting the tail equally.
The removed offset contributes no change because core power stays
fixed. The calibrated response must be independent of the detector
whose uncertainty motivated the ambiguity. This setting targets
one optical functional. The individual moments are no longer read.

Record 1–32 independent stationary pairs at this setting, each
with its own blocked pair and the same duration ratio. Pool counts
and use the conditional calculation with half the risk allocated
to the share, a quarter to the total and a quarter to both darks.
gain bounds the T/C gain ratio, contrast_error bounds the absolute
error of the incident-power normalized contrast including the tail.
The model allowance and the channel error add in watts.

共用上节 model。两态的矩系数组成多项式，按共同 Bernstein 包络
平移、缩放后作为两端对比度，尾谱等分。因带内总量固定，平移不改变
差分。需要独立标定的功率补偿响应，只读一个系统量，无法恢复各矩。
同一设置的 1–32 帧配独立暗场，明暗时长比一致，合池计算。gain 为
T/C 增益比，contrast_error 为含尾谱总入射功率归一化的绝对对比误差。

The [equal-budget synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229047818)
keeps eight exposures. With contrast allowances 0, 10⁻⁴ and 10⁻³
the sign and width test passes in 4, 4 and 0 of eight settings.
At 10¹⁰ expected counts per frame, 10 ppm gain tolerance and
10⁻⁴ contrast allowance, the lower bound is only +0.436 µW.
The ideal case ties the four passes of the separate conditional
moment instrument. The two instruments use different Poisson draws.
相同八次曝光预算下三档对比度误差分别 4、4、0 例通过（各八例）。
理想条件未超过分路条件法。两路仪器的泊松样本不同。

### Calibrating the dedicated channel / 专用通道标定

Run `python benchmarks/pupil_channel_lines.py`. With
pupil_channel_lines.solve give four fit lines and one held line
per known state (0, 1) at distinct normalized offsets x, plus
a single fit with state="tail" and x=null. Each row carries its
own bright and blocked pair as for the matched channel. Use the
same optical model, normalized reference moments and maximum
source modulation. Confirm independent calibration, known input
states, balanced total throughput and an actual cubic contrast
per state. These assumptions require evidence beyond this test.
A held point alone cannot establish a cubic over the band.

Interpolate all corners of the four fitted intervals. Convexity
bounds the worst deviation at these corners. uniform uses the
largest Bernstein coefficient error or tail contrast. weighted
uses each error polynomial’s nominal integral plus its uniform
bound times maximum times nominal state power, and adds the
fixed tail allowance. Both omit held data from fitting. Require
outer_only before using either as contrast_error. Add the two
risk budgets. A held conflict is diagnostic. Compatible boxes
do not demonstrate one passive instrument or a shared gain.

每态四条拟合线与一条留出线，另给一条尾谱标定。模型、名义矩及
最大调制上限需一致。需另证总通量补偿、标定独立、偏振已知、实际
对比响应为三次式。留出点不足以证明整个波段的函数族。逐角点插值，
按凸性取 Bernstein 上界。加权界用各偏差多项式的名义积分绝对值，
加最大调制乘该态功率和峰值误差，再加尾光误差。只有 outer_only
时才传递误差，两个风险相加。未证明所有区间有同一被动仪器见证。

Run `python benchmarks/pupil_channel_lines.py` for [the frozen study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229094888).
The 10⁸, 10¹⁰ and 10¹² expected net counts per standard yielded
uniform errors 703, 80.6, 12.3 ppm and weighted errors 332, 33.9,
5.39 ppm. Both methods resolved 4/6 synthetic cases under the
original sign and width criteria. The lowest calibration budget
failed at both science levels. The extra headroom for line counts
(2×10¹² per port) accommodates random fluctuations near saturation
of the contrast. The science input limit stays at 10¹² per port.

三档独立标定计数下，全域误差约 703、80.6、12.3 ppm，加权误差
约 332、33.9、5.39 ppm。两法均 4/6，最低标定档两种科学曝光
均跨零。单端标定计数允许至 2×10¹²，以容纳接近单位对比度时
的随机波动。科学帧仍限 10¹²。仅合成数据，未实测。

### Five-line blind response / 五线盲区

Run `python benchmarks/pupil_channel_blind.py` for the
[registered counterexample](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229206167).
Keep the nominal 1 W source and balanced tail. For each state's
designed contrast q use q + a(1−q²)h² with h = x(x²−1)(x²−1/4)
and x = (wavelength_nm−532)/24. All five core standards stay
identical, including the holdout. The Bernstein check gives |q|≤1.
Since |h|≤1 and |a|≤1/2, the change is bounded by 1−|q| throughout
the core. Compare exact rational hat moments against ten-node
Gauss integration per segment. The science contrast shifts by
about 1770.37 a ppm. Only the analyzer changes.

Use the preceding line and science generators at 10¹² per frame,
10 ppm gain allowance and risk 0.005 each. Deliberately ignore
the noncubic term during inference. Both methods cover the
+12.80681 µW nominal residual for the control and ±0.01 and miss
it for ±0.1 and ±0.5. At −0.1 both intervals cross zero. At −0.5
the weighted result is −64.11 to −57.90 µW. The wrong sign despite
a narrow interval invalidates reliance on these lines alone.
The risk interpretation assumes a correct model.

两态在每条标定和留出线上与名义三次响应完全一致，带内其余位置可有
被动偏差。用精确多项式矩及逐段独立数值积分核对合成科学帧。沿用原
计数生成规则、种子和最高曝光档，忽略失配时两法均只在对照和 ±0.01
覆盖原真值，±0.1 与 ±0.5 全漏。−0.1 跨零，−0.5 全域法给出
−64.69 至 −57.33 µW，加权法给出 −64.11 至 −57.90 µW，均与
实际合成残差 +12.81 µW 反号。失配时原风险预算失效。没有实测。

### Calibrating smooth errors / 平滑失配标定

```sh
python benchmarks/pupil_channel_smooth.py --export | python -m os_photonics.pupil_channel_smooth
python benchmarks/pupil_channel_smooth.py
```

Use the line format above without cubic. Give at least two fit points
spanning [−1,1] and one distinct interior holdout per state, plus a
tail fit. curvature is a common upper bound M on the absolute second
derivative of **actual minus designed contrast** per unit x², independently
justified across the core. Null leaves the result unresolved. Supply
knots spanning [−1,1] and powers as two rows of normalized hat masses
(including tail in the normalization, excluding it from the rows).
Use rational strings where needed for exact agreement with model
moments. Confirm the same reference spectra and pointwise modulation
limit maximum as for the optical residual bound. Counts use the
preceding assumptions and a family risk divided among all frames.

The chord through adjacent error intervals at u,v has pointwise
remainder at most M(x−u)(v−x)/2. Check consecutive triples and
the held points for conflicts. Integrate fitted chords against the
nominal density by exact piecewise Simpson quadrature. Add M times
the largest squared spacing divided by eight times core mass.
For modulation, add maximum times this same remainder and the
integrated absolute endpoint envelope multiplied by maximum. Include
the fixed tail's own contrast interval. Only for outer_only pass
contrast_error to pupil_moment_channel.solve using the same model.
A pair [L,U] subtracts [L,U] from observed contrast. Scalar radii
still mean [−r,r]. Add calibration and science risks. Count inversion
remains numerical. Passing local checks cannot establish joint
consistency, smoothness or physical feasibility.

[Registered synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229419291)
uses M=1.25 from the entire blind family, 10 ppm gain allowance, 10¹²
per science frame, a in {0,−0.1,−0.5,0.5}. Exact contrast shifts
and nominal power were enclosed in 24/24 cases. At 10⁸ per reference
every interval crossed zero. At 10¹² per reference, 16 panels failed
all four, 128 and 256 passed all four each. For −0.5 with 128 panels
the interval is +2.68 to +22.95 µW. More panels cost more photons.
With the false M=0 assumption, only 10/18 nonzero cases raised conflicts.

沿用独立线计数格式，去掉 cubic。每态拟合线覆盖两端，另留一个内点，
尾光单独标定。curvature 是实际与设计对比度之差对 x 的二阶导绝对值上界，
必须另证。knots 覆盖 [−1,1]，powers 两行给出按含尾总功率归一的核心
帽函数质量，需与模型名义矩严格相符。逐段积分有符号误差，另计插值余项、
光源调制和尾光。只有 outer_only 时才将 contrast_error 区间传给同模型的
科学读出，从观测值减去该区间。标定和科学风险相加。

合成盲族给定 M=1.25 后，24 项均覆盖精确偏差和名义功率。每线 10⁸ 全跨零。
每线 10¹² 时，16 格 0/4，128 和 256 格各 4/4 判正且宽度低于 0.1 mW。
加线增加总计数。误设 M=0 仅发现 10/18 失配，不能由局部检查推出曲率界、
联合可行性或真实仪器能力。

### Fixed calibration counts / 固定标定总计数

Run `python benchmarks/pupil_channel_budget.py` with mpmath 1.3.0
and the preceding dependencies for the [registered study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229589833).
Allocate each budget evenly over 2n+5 reference pairs including
two held lines and the tail. This fixes expected net counts.
Background and blocked frames cost extra. Keep science at 10¹²
per frame. With M=1.25 and a=0,−0.5,+0.5, all 45 power intervals
contain the nominal truth. Counts passing positive sign and width
below 0.1 mW out of three per cell follow.

| Expected counts / 期望计数 | n=16 | 32 | 64 | 128 | 256 |
|---|---:|---:|---:|---:|---:|
| 10¹⁰ | 0 | 0 | 0 | 0 | 0 |
| 10¹² | 0 | 0 | 0 | 1 | 1 |
| 10¹³ | 0 | 0 | 0 | 3 | 3 |

At 10¹⁰ the nominal interval widens from 91.16 to 130.24 µW
between 64 and 256 panels despite a sixteenfold drop in chord
remainder. With the false M=0 for a=±0.5, local checks detect
20/30 conflicts. Testing every line against the chord spanning
the entire band detects 30/30. Both keep all 15 nominal controls.

Now inject −0.002(1−q²)sin²(512πx) on each core state. This is
passive by the same inequality as above and vanishes on every
tested line including x=33/512. At zero the error curvature
magnitude is 0.001(1−q(0)²)(1024π)², above the assumed 1.25.
Integration by parts at 60 decimal digits and 16-node Gauss
quadrature per period split at density knots agree within 1e−13
per state. The contrast shift is −444.354 ppm. All calibration
data match the control. Six of 15 power intervals miss and give
a wrong negative sign (both higher budgets with n≥64). The rest
span zero. Numerical synthetic tests only.

总期望净计数均分给每态 n+1 个端点、各一条留出线和一条尾线。
暗计数与遮光帧另计。科学帧固定 10¹²。满足曲率假设时 45 组都
覆盖真值，表中是每三组过正号和宽度的数量。最低档从 64 加至 256
格，插值余项降至 1/16，名义区间却从 91.16 增至 130.24 µW。
误设零曲率，局部验出 20/30，全域弦验出 30/30，两法均保留
15 项名义对照。另设周期偏差，在所有标定和留出线恰为零，却违反
1.25 的曲率上界。两种积分核对偏移 −444.354 ppm，较高两档
n≥64 时共 6/15 反号，其余跨零。合成反例，未证仪器曲率或曝光可行性。

### Independent finite bandwidth / 独立有限带宽标定

```sh
python benchmarks/pupil_channel_band.py
python benchmarks/pupil_channel_band.py --export | python -m os_photonics.pupil_channel_hats
```

The [registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229726419)
uses the same synthetic periodic error and science counts as above.
One experiment measures rectangular line averages over widths
of 1/16, 1/2, 1 and 4 periods (one period is 0.046875 nm). For each
state center seven lines on multiples of 1/4 from −0.75 to 0.75,
and keep x=33/512 separate. A conflict means a marginal count
interval excludes the nominal **band average**. This test can
reject a specified response without estimating a correction.
For both experiments check 16-node Gauss quadrature on panels
at most one period long against integration by parts at 60 digits.

The second experiment uses four known hat spectra on each state,
spanning 16 nm at the ends and 32 nm inside, plus a tail standard.
Each experiment divides its own expected net calibration budget
evenly among its pairs. Use pupil_channel_hats.solve with the smooth
input format, omitting curvature. Set matched_hats only for known
normalized piecewise linear hats on the given knots after throughput
compensation. Replace x and split by hat (zero-based knot index or
null for the fixed tail). Supply peak_error as an independent bound
on absolute core contrast error or null for the passive limit 2.
The nominal source is exactly a weighted sum of the standards.
Weight their count intervals by the corresponding nominal masses,
subtract the designed nominal contrast, and allow maximum times
peak_error times core mass for source modulation. No curvature
bound enters. Use contrast_error only for outer_only and add the
two risks. A consistent average cannot establish a peak bound.

At 10⁸ total none of the rectangular standards detected the comb.
At 10¹⁰ the four widths gave 0, 10, 15, 15 conflicts out of 16
core lines including 0, 1, 2, 2 of two held. At 10¹² these became
0, 16, 16, 16 with 0, 2, 2, 2 held. All nominal controls remained
compatible. All 12 hat intervals covered the true synthetic error
and power. Only 10¹² with the 0.002 peak assumption resolved both
signs correctly (positive for both nominal and comb cases). The
comb result was +1.04 to +24.70 µW. With only passivity, all
intervals crossed zero. Ideal independent spectra, accurate
wavelengths and known compensation remain unverified.

沿用周期盲区合成例。矩形线按 1/16、1/2、1、4 个周期的满宽积分，
一周期 0.046875 nm。与名义带内平均值冲突的核心线共 16 条中，
总净计数 10⁸ 全部未检出，10¹⁰ 各 0、10、15、15 条，10¹² 各
0、16、16、16 条。名义对照均未误报。这一步仅检验失配。

另用两态各四条已知归一帽形谱和一条尾线。沿用平滑输入，删除
curvature，以 hat 取代 x 和 split，填从零计的结点索引，尾线为 null。
确认独立补偿后与名义帽函数匹配才给 matched_hats=true。按名义质量
加权对比度区间，减去设计对比度，加上最大调制乘核心质量乘峰值偏差。
peak_error 未知时给 null，采用被动上限 2。仅在 outer_only 时传递
有符号偏差并累加两项风险。12 项全覆盖，只有 10¹² 且另证 0.002
峰值界时两组均判正，周期例约 +1.04 至 +24.70 µW。仅被动时全跨零。
未验证实际谱形、波长、补偿和峰值上限。

### Normalized spectral tilt / 谱形倾斜与归一

Optionally set slope=[low,high] strictly inside (−1,1) in
pupil_channel_hats. Then matched_hats confirms that each realized
core spectrum has density H(x)(1+s x)/(1+s μ), with H the nominal
unit hat and μ its mean. Leave the tail fixed. By default s may
vary independently by line. Set shared_slope=true only with evidence
that one s applies across all core lines and states. The code
subdivides its range into panels (default 128, up to 1024).

For actual contrast y, the tilted mean equals the H mean plus
s/(1+s μ) times the H covariance of x with y. Integrate the designed
part of that covariance exactly. The remaining magnitude is at most
peak_error times the largest |x−μ| on the support. Take endpoint
products over each slope interval and reject it if any corrected
mean cannot match the peak or passivity constraints. Add weighted
intervals within each remaining panel before taking the hull.
slope_hull may include excluded gaps. Neither it nor the contrast
bounds prove one consistent response. No surviving panel yields
slope_mismatch. This test uses the same numerical count intervals.

Run `python benchmarks/pupil_channel_tilt.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229854650).
Use the nominal and periodic detectors, peak_error 0.002, and both
endpoints of ±0.001, ±0.01 and ±0.05. Independent and shared
(128 and 256 panels) bounds each cover all 24 synthetic cases.
At 10⁸ none resolves the sign and width, at 10¹² each resolves
4/12. For the 10¹² periodic +0.05 example, sharing tightens the
lower power residual from −98.42 to −76.89 µW at 256 panels, still
crossing zero. Omitting tilt gives seven conflicts, five misses
and twelve intervals covering the truth. One miss reverses sign
(10⁸, periodic +0.05). These slope and peak limits are hypothetical.

可选 slope=[下界,上界] 严格位于 (−1,1) 内。此时 matched_hats
确认每条实际核心谱均为名义帽谱 H 乘 1+s x，再除以 1+s μ，μ 为
该帽谱均值。尾谱不变。默认各线独立，仅在两态各线确实共用同一
斜率时设置 shared_slope=true。按 panels 等分，逐格用协方差修正，
排除与峰值界或被动条件冲突的格，格内加权后再取包络。斜率包络
可能包含空隙，不保证存在共同响应。无格保留时给 slope_mismatch。

名义和周期两组、三档斜率上限、正负两端、两档总净计数。独立及
共用 128、256 格均覆盖 24/24。低档均 0/12，高档均 4/12 通过
原正号和宽度判据。忽略倾斜时有 7 项冲突、5 项漏界、12 项覆盖，
其中 10⁸ 周期组 +0.05 误报负号。仅合成谱形族，实际偏差峰限和
斜率仍需独立依据。

### Paired raw counts / 原始计数联读

```sh
python -m os_photonics --python-example pupil_channel_pair | python -m os_photonics.pupil_channel_pair
```

Use pupil_channel_pair.solve with calibration (hat count input) and
science (pooled input **without** contrast_error). Supply the same
response record in both. Give a configuration ID, ordered state
labels, anchor_nm, positive scale_nm for x=(wavelength_nm−anchor_nm)/
scale_nm, tail_nm outside the core, and maximum equal to the source
modulation cap used in calibration. Keep bright and dark IDs distinct
across both files. Both records must use the same kind and identical
model. Preserve their separate source descriptions. Set
stable_transfer only with evidence the compensated response applies
to both acquisitions. Confirm the design, geometry, gain bounds,
normalization, source envelope and model residual independently.
Matching labels and IDs cannot establish those facts or detect
relabeled copies of frames. No instrument is accessed.

Reserve frame_risk for checking the common science contrast. Allocate
it equally over science frames and intersect their individual count
intervals with the pooled interval before reporting power. Require
risk to cover that allocation plus both input risks. An empty
intersection yields frame_contrast_mismatch. Otherwise the science
object retains the original pooled estimate. common_contrast is
before calibration correction. Agreement is necessary, insufficient
for a single joint witness. Use science.power_W only for outer_only.

The [registered check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230052955)
uses `python benchmarks/pupil_channel_tilt.py --paired` for two JSON
lines, one per calibration budget. The installed example is the
10¹² case. For the +0.05 periodic response, 256 panels and total
risk 0.015, 10⁸ and 10¹² give about [−120.51,87.80] and
[−76.89,29.33] µW. Both remain unresolved in sign. Transferring
10⁹ counts from C to T on one science frame and the reverse on
another leaves pooled output identical but fails both frame checks.

联读入口给出独立标定与科学原始计数，科学输入不得预填偏差。两份
response 给出一致配置号、顺序态标签、中心与尺度波长、带外尾波长
和源调制上限。两份模型和数据类别需相同，保留各自来源，所有亮暗帧
编号不得复用。只有另证补偿响应可迁移时才设 stable_transfer=true。
标签一致不能证明仪器、几何、响应、计数独立性或模型误差正确。
frame_risk 等分给科学帧，总风险须涵盖标定、汇总和逐帧三项。
逐帧区间与汇总无交集则拒绝。交集为标定修正前的必要条件，不能
证明联合可行。仅在 outer_only 时取 science.power_W。两档合成复算
仍跨零，等量反向调换两帧端口计数后汇总不变，联读两档都检出矛盾。

### Independent tilt counts / 独立谱形计数

Run `python benchmarks/pupil_channel_spectrum.py --export | python -I -m os_photonics.pupil_channel_spectrum`
after installation. For each state (0 or 1) and hat (zero-based),
provide paired T,C and dark counts for two independent splitter
settings. For moment k=1,2 their normalized signed responses must
be x and x² respectively, with flat total efficiency. Use the same
normalized hats and coordinate x as above. Set verified_split only
with independent evidence for these responses and matched_hats
only for a common tilt in prior, strictly inside (−1,1). The model
excludes wavelength-dependent total efficiency and differential drift.

For nominal hat moments m, the predicted count contrast is
(m_k+s m_{k+1})/(1+s m_1). The positive denominator turns both count
limits into linear constraints. Intersect all k=1 constraints to fit s,
then require the fitted interval to intersect the joint k=2 interval.
A holdout_mismatch suppresses slope. With outer_only, pass slope
to pupil_channel_hats with shared_slope=true if unchanged between
runs. The holdout never tightens that interval. Include the monitor
risk in the joint budget. The fit uses numerical count intervals and
cannot exclude shapes preserving both moments.

两态各帽谱独立测量 x 和 x² 两种分光对比度，要求总效率平坦，归一帽谱
共用倾斜，坐标与标定一致。第一矩拟合，第二矩只检验共同交集。
仅在 outer_only 且转移条件成立时将 slope 作为公共斜率输入帽谱标定。
总风险须另计监测分配。保持这两个矩的其他谱形无法排除。

The [registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230473227)
without --export adds 16 independent exposures with total expected
signal matching the hat budget (additional risk 0.005, total 0.015
per case). Both ±0.1 and count-constrained results cover all 24.
The latter passes 0/12 at 10⁸ and 4/12 at 10¹² versus zero for the
prior. At 10¹², periodic +0.05 narrows to [−4.05,29.91] µW
(rounded out), still crossing zero. Adding 0.15 x² to 1+s x before
normalization conflicts already at the first moment in all 12
unique monitor trials. The same monitor is reused across detectors.
This retains the hypothetical peak bound 0.002.

新增同预算独立监测，逐例总风险 .015。两种区间均覆盖全部 24 项，
按原正号及宽度门槛，先验全部未过，计数约束低档 0/12、高档 4/12。
归一前加 .15 x² 的 12 个独立设置均在第一矩冲突，两种探测器复用
相同监测。仍假定 .002 峰限，保留旧低计数反号及盲区。

### Peak bounds from lines / 点线峰限

With outer_only, pupil_channel_smooth now returns peak_error, a
conditional upper bound on absolute core contrast deviation over
both states. It uses the same line intervals and curvature M of the
**deviation**, in normalized x. For each sign take endpoint upper
bounds u,v on that signed error, then maximize
u+(v−u)t+M(b−a)²t(1−t)/2 on 0≤t≤1 by clipping the vertex.
Take the maximum across fit intervals [a,b] and signs, capped at 2
for passive normalized ports. Holdout lines only check consistency.
Transferring peak_error to pupil_channel_hats requires an unchanged
response and optical model. Include the independent line risk.

Run `python benchmarks/pupil_channel_peak.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230560349).
At ±0.05 use independent tilt, hat, line and science data (risk
0.005 each). The first three each receive the indicated budget,
science retains the original counts. Of 32 supported comparisons
all cover, only two resolve positive power within 100 µW width.
Both use the nominal detector, 10¹² and 128 intervals (M=1.25).
At +0.05 this gives 7.89–17.92 µW rounded out. At 10⁸ more
intervals worsen the peak bound from 0.00630 to 0.01188 rounded up.
For the periodic detector all point means including the held line
equal nominal. Deliberately reusing M=1.25 gives two broad
incompatibilities (128, 10¹²) and six undetected assumption failures.
With w=512π and derivative bounds A,B on design q, the second
derivative magnitude of −(1−q²)sin²(wx)/500 is at most
[2(A²+B)+4Aw+2w²]/500. Using M=20000 covers but never resolves.

点线模块在 outer_only 下给出两态核心偏差的绝对峰值上界。在每格
分别对正负偏差取端点上界的弦，加曲率余项，取格内最大值。留出
只查冲突。迁移须另证响应与模型未变，联合风险包括独立点线。
32 项条件有效比较全覆盖，仅名义响应高档 128 格的两项过原判据。
周期扰动对全部点线不可见，误用 1.25 曲率时宽谱只查出 2/8，
其余六项仍不能据此确认曲率。用 20000 后均覆盖且未能判正并满足宽度。

### Independent uniform windows / 独立均匀谱窗

Run `python benchmarks/pupil_channel_windows.py --export | python -I -m os_photonics.pupil_channel_smooth`.
Optional bands takes up to 1024 additional frames with id, state,
T, C, dark and window=[a,b] in normalized x. Both endpoints must
be fit lines in the same state. Confirm uniform_windows only for
uniform detected weight per x, identical compensated response and
independent acquisitions under the same gain bounds. Divide risk
equally among all point and window frames. Count intervals remain
numerical. Integrate the design polynomial exactly over the window.
For deviation from design, a twice differentiable function bounded
in absolute second derivative by M, its mean differs from the mean
of its endpoint values by at most M(b−a)²/12. Divide the gap between
endpoint and observed mean intervals by (b−a)²/12 for curvature_min.
This lower bound only uses window and endpoint data. A conflict
yields window_mismatch if point checks pass, suppressing peak and
contrast outputs. Overlap cannot establish smoothness.

The [registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230631964)
without --export splits the same expected net counts over 4n+5
frames versus 2n+5 for points only. All point-only cases miss the
periodic violation of M=1.25. Only n=128 at 10¹² finds it with
windows (181/256 conflicts, lower bound 38.4848). At n=16 the
high-budget bound is just 0.6936. Both 10⁸ bounds are zero.
The nominal control and periodic M=20000 give no conflicts.

A passive counterexample adds 20 t³(1−t)³(2t−1) to state zero on
[−1/64,0], with t=64x+1. This perturbation and its first two
derivatives vanish at both joins. Every point is outside the open
support and each window contains either all or none of the bump.
Antisymmetry preserves every uniform window mean, hence all
calibration count distributions at any budget. The sloping source
density changes the signed contrast by 1.086525×10⁻⁶ (exact
integration and independent Gauss quadrature). This example makes
no small curvature assumption and establishes no power sign reversal.

可选 bands 给额外独立计数，window 两端必须是同态拟合点。只有同响应、
相同增益界且探测权重按 x 均匀时才确认 uniform_windows。全部点线
与窗帧平分风险。用实测偏差均值与端点偏差均值区间的距离除以
(b−a)²/12 得曲率下界。冲突时不交付峰限或对比偏差，相交不能证明光滑。
同预算下仅 128 格、10¹² 检出周期曲率失配，低档下界为零。
反对称反例保持全部校准帧分布，却改变源加权对比度，不能据此推断功率反号。

### Tilted finite windows / 偏心谱窗

Run `python benchmarks/pupil_channel_ramps.py --export | python -I -m os_photonics.pupil_channel_smooth`.
Set affine_windows=true in place of uniform_windows only with
independent evidence for the declared normalized detected densities.
Give each window a tilt s in [−1,1], default zero. With local
u=(x−a)/(b−a) the weight is (1+s(2u−1)) du. Its centroid is
1/2+s/6. Use that coordinate for the endpoint chord and integrate
the weighted design exactly. The curvature allowance stays unchanged
because the linear tilt is odd about the center. This assumes
known weights and no drift between acquisitions.

The [registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230850655)
without --export uses 4n+5 frames with uniform or rising windows,
6n+5 with both ramps, sharing the same total expected signal.
In the affected window the previous antisymmetric bump shifts
contrast by s/(63(64(b−a))²). At n=128 both ramp protocols exclude
zero deviation at 10⁸ and 10¹². Only 10¹² contradicts M=1.25
(lower bounds 768.84 rising alone and 767.98 with both).
At n=16 only 10¹² excludes zero and neither contradicts M.
Uniform windows see no change. All nominal controls remain compatible.
The example does not establish an advantage for doubling the windows.

On [21/64,22/64] add 20 t³(1−t)³((2t−1)²−1/9) in state 0,
t=64x−21. Both zeroth and first moments vanish, so every tested
ramp integral and every point reading is unchanged for any count
budget. The nominal source has a slope change at x=1/3 inside
this cell. Exact integration and split Gauss quadrature give
a signed contrast change of −9.39968×10⁻⁸. Neither bump assumes
small curvature. This ambiguity refers to these calibration data.

确认独立校验的仿射探测权重后可设 affine_windows，逐窗给 tilt。
按局部质心 1/2+s/6 加权端点，曲率余项不变。原反对称扰动在
128 格两档计数下均由斜坡检出，仅高档能排除 M=1.25。16 格仅
高档能排除名义值，均不能排除此曲率。新增跨源谱折点反例同时
保持全部点线和仿射谱窗计数分布，源加权对比仍偏移约 −9.40×10⁻⁸。

### Splitting the blind window / 跨折点分窗

Run `python benchmarks/pupil_channel_knot.py` with NumPy and the
dependencies of pupil_channel_ramps.py. This [frozen synthetic test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232060030)
puts the entire bright budget in state 0 on [21/64,22/64].
Use two opposite normalized ramps on each subinterval. On [a,b] in
local t, the rising ramp is 2(t−a)/(b−a)² and the falling one is its
reflection. Split at t=1/3 to put the change of source slope exactly
on a boundary. Weight each mean by (b−a)/128 times the source
density at its peak endpoint. The two weighted ramps then sum to
the source density including dx/dt. This identity holds for arbitrary
integrable responses. Only changes on this support are included.

Use seed 615103, equal shares, dark means 300 and 500 with tenfold
blocked time, gain range 0.99999–1.00001 and family risk 0.005 per
trial. All 512 sets of simultaneous intervals cover the generating
means. No nominal control rejects. The table counts trials excluding
the nominal mean of at least one ramp, out of 16 per entry.

| Split | 10⁶ | 10⁸ | 10¹⁰ | 10¹² |
|---|---:|---:|---:|---:|
| none | 0 | 0 | 0 | 0 |
| 1/3 | 16 | 16 | 16 | 16 |
| 1/2 held | 10 | 16 | 16 | 16 |
| 2/3 held | 16 | 16 | 16 | 16 |

Only the 1/3 split reports an interval for the integrated change.
It excludes zero 0, 0, 0 and 16 times. Raw and blocked counts are
included per row. This test assumes a known nominal source density
and exactly placed edges. It leaves the earlier low-count reversals
and the public ReS₂ holdout unchanged.

仅对原精确盲区重分配合成标定预算。按源谱折点分窗后，四档均能
检出局部扰动，却只有最高一档 16/16 排除整体对比变化为零。
其他分点未提供该积分区间。结论依赖已知权重和其余区域不变。

### Uncertain split location / 分点位置不确定

Run `python -I tests/ramp_edge.py` and `python benchmarks/pupil_edge.py`.
Use `os_photonics.ramp_edge.bound` with exact rational inputs.
Provide density at 0, knot k and 1, and a symmetric uncertainty
half_width h for the shared physical split s around k. The two
outer endpoints are fixed. Supply four normalized mean intervals,
left falling then rising, right falling then rising. The response
must lie in [−1,1]. Set width to dx/dt (1/64 in this example).

Extend each affine piece of the source to s. For each ramp its
weight is half its subinterval length times the extended density
at the peak endpoint, times width. Require nonnegative weights.
Extremize the quadratic weighted sum over s including its vertex.
The source mismatch is triangular, with absolute integral at most
width times the absolute slope jump times h²/2. Add this amount
on each side. shared=False bounds each contribution separately
as a conservative comparison for the same physical split.

[Registered counts](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232112733)
use seed 615104, offsets −h, 0, h and held h/3. With h = 0, .001,
.01, .02, .05 the shared bound excludes zero in 32, 8, 7, 0, 0 of
32 perturbed trials at 10¹². The separate bound gives 32, 0, 0, 0, 0.
Neither excludes zero at 10⁸. Both cover 640/640 and reject no
control. Pretending the split is exact covers 496/640 and rejects
72/320 controls. Only the source knot is fixed, not the window split.

固定源谱折点，允许左右斜窗共用的实际分点偏移。延长两段源谱后，
用斜率跳变与偏移平方限制遗漏三角形积分。共用分点比逐项放宽更能
保留判号能力。误当精确位置会误报 72 个无扰动对照。以上不含
外端点偏移或源谱本身的误差。

### Independent split and gain standards / 独立分点和增益标准

Use `os_photonics.ramp_edge.calibrate` with positive relative T/C
gain limits, an interior split interval and two independent intervals
of dark-subtracted contrast before gain correction. The balanced
standard has equal physical powers, so its observed contrast c implies
gain (1+c)/(1−c). For the rising standard, response 2t−1 averaged
with density 2t/s² on [0,s] is 4s/3−1. Invert this after correcting
the gain and expand by the absolute split mismatch allowance. None
denotes inconsistent calibration. Apply correct to each sample interval
using the returned gain, then pass the returned split as split_range
to bound. It restricts the quadratic extrema and the maximum triangle
area. The method loses dependence between the inferred split and gain.

Run `python -I tests/ramp_edge.py` and
`python benchmarks/pupil_split_standard.py` with the knot dependencies.
[Registration](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233025999).
The four science windows and two references each use a sixth of the
pre-gain budget. T gain is .998 or 1.002, bracketed by [.997,1.003].
Each exposure has its own blocked counts. Divide risk .005 equally.
The sample split lies within .05 of 1/3. Test offsets −.04, 0, .04
and held 1/60 with the same or a .001 higher standard split.

Of 384 sets all cover the synthetic integrated change, even without
calibration. No empty intersections or false rejections. No prior-only
or balance-only case excludes zero. With both standards and no mismatch
only 1/32 perturbed sets at 10¹² excludes zero. With mismatch allowance
none do. Both lower budgets (10⁸ and 10¹⁰) remain unresolved. Ignoring
the .001 discrepancy misses the actual split in 159/192 sets despite
covering the integrated change. Coverage alone conceals calibration
errors in these broad intervals.

独立等分标准约束相对增益，左升斜窗标准利用已知线性响应约束分点。
允许标定与样品分点不同，须提供绝对偏移上限。忽略 .001 偏移会漏掉
159/192 个真实分点，尽管最终积分区间都覆盖。正确联合标定也仅在
无偏移最高档排零 1/32。各档均保留未决，不能推断实测可辨。

### Predict the other two windows / 右窗留出

Run `python -I tests/ramp_shape.py`, then

```sh
python benchmarks/pupil_split_standard.py > standards.jsonl
python benchmarks/pupil_ramp_holdout.py < standards.jsonl
```

The [conditional study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233087203)
uses the previous 384 sets. Assume the local response is p(t)+αq(t)+r(t)
with the nominal p, the original hidden polynomial q, −2 ≤ α ≤ 2
and |r| ≤ e. No such prior was used in the preceding study.

Pass ascending power coefficients and split limits to ramp_shape.ramps.
After t=su on the left or t=1−(1−s)u on the right, the falling and
rising moments of u^j are 2/((j+1)(j+2)) and 2/(j+2). Swap directions
on the right. Enclose each polynomial in split by its Bernstein hull.
Call infer with these two four-row tables, the two left measurement
intervals, amplitude limits and residual e. It intersects linear
inequalities separately for positive and negative amplitudes. None
means infeasible. The returned hull and right windows may be loose.
For the source integral multiply the amplitude by the exact integral
of q against the source and pad by e times the source mass.

At each e all 384 generating amplitudes and shifts are covered, no
empty fits, no false rejections. All 768 right means are covered and
their predicted intervals intersect their respective measurement
intervals. At e=0, 1e−6 and 1e−5, 64/64 perturbed sets exclude zero
at each budget. At 1e−4 all are unresolved. A separate step of .001
on t≥1/2 leaves the left data identical. Both right means reject this
model at both exact splits and both amplitudes for all four tolerances.
The step check uses exact means. It does not establish rejection power
with counting noise.

这里只用两标准及左窗约束已知形状的幅度，右窗单独留出。每档右窗
768 项均覆盖。余项上界 1e−5 时各预算均可排零，放至 1e−4 即全未决。
额外右半区阶跃的精确读数均能揭示失配。上述可辨结论依赖形状先验，
不取代任意有界响应的结果。

### Exact ambiguity with known split / 已知分点的精确歧义

Use ramp_extrema.extrema with exact rational means ordered as in
ramp_edge.bound and the actual split. Each result includes the
integral value and a list of (left, right, sign) segments on [0,1].
The width parameter scales only the integral. Endpoints of measure
zero do not matter. This allows any measurable response in [−1,1].

On either side rescale the coordinate to u in [0,1]. For response y
write f=(1+y)/2. From falling and rising means A,B we know its mass
M=(2+A+B)/4 and first moment J=(1+B)/4. Since 0≤f≤1 the leftmost
and rightmost placements require M²≤2J≤M(2−M). Conversely the
interval of length M centered at J/M realizes both moments, with
the empty interval for zero mass. For a convex source this interval
minimizes the integral. Subtract the secant through its two ends.
The residual is nonpositive inside, nonnegative outside, and the
secant contribution is fixed. Filling the interval therefore attains
the lower bound. To maximize, minimize for 1−f. Reverse the roles for
a concave source. The single change in slope determines which rule
applies. The affine case gives identical values.

Run `python -I tests/ramp_extrema.py` and
`python benchmarks/pupil_ramp_extrema.py` for the
[registered study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233141701).
Independent trapezoids reproduce all four means and the integral
of each of 52 extremizers exactly. All 26 generating integrals are
covered. Zero remains possible in all 13 controls. The negative
change is determined at 9/13 splits including both held offsets ±1/60.
At ±.04 and ±.05 the exact same four readings admit both signs. At
+.04 the shift spans about [−2.6712e−7,4.5096e−8].

四个均值完全准确且实际分点已知时，左右各段的两项矩仍不能确定跨
折点加权积分。用取值 ±1 的分段常数实现严格上下端点，分段梯形
积分独立复算。偏移 ±.04 和 ±.05 时存在反号见证，即使增加计数也
无法消除此歧义。此处不要求连续光滑，支撑外响应固定。

### Continuous split tolerance / 连续分点偏移限度

For a specified generating polynomial y and negative integral change D,
use ramp_threshold.threshold with ascending power coefficients, the
source data above, direction ±1, maximum distance and absolute tolerance.
The caller supplies D relative to the chosen nominal integral. All
four exact means change with the split. Competing responses are still
arbitrary bounded functions.

Let k be the knot, J the right slope minus the left slope, w the width
and d the split distance in local coordinates. Extend each affine
piece up to the split. Its integral against the response is determined
by the four means. The mismatch to the actual density is a triangle
between the split and knot. The largest possible shift therefore obeys

    U(d) = D + w ∫₀ᵈ z (|J| − J y(k ± z)) dz

as an upper bound. To attain equality the competing response must equal
sign(J) throughout the triangle. In the crossing window measure distance
from the split in units of window length. Form the block for
(1−sign(J)y)/2. Bound its minimum near edge by a lower first moment
divided by an upper mass, minus half that upper mass. Use Bernstein
hulls of the two ramp means over the whole split range. When this
edge clears the largest relative triangle length, that block gives
equality everywhere. Failure to prove clearance returns unresolved.
For nonzero J and |y|<1 the expression increases strictly for d>0.

[Registered calculation](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233182981).
Run `python -I tests/ramp_threshold.py` and
`python benchmarks/pupil_ramp_threshold.py`. Within ±.05 the negative
direction reaches zero at distance about .03264068426, the positive
at .03285741745. Rational brackets have width below 1e−10. Both ends
of both brackets reproduce the independent trapezoid calculation
exactly. All 13 discrete perturbed cases agree with the classification.

本例限定生成多项式、固定源谱、精确分点及无噪读数。候选响应仍只要求
有界。对整个偏移区间验证极值响应在折点与分点间可以饱和，再对严格
单调的上界求零点。向左、向右临界距离略有不同。超过相应距离但仍在
研究范围内时，两种符号均可实现。未证明真实高数值孔径仪器的容差。

### Whole-core exact ramp limits / 带内全部斜窗的极值

Run `python -I tests/ramp_partition.py` and
`python -I benchmarks/pupil_partition.py` for
[registration R](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233884005).
The input is the installed synthetic two-state calibration model from
pupil_channel_pair_example.json. Its 690 nm tail stays balanced.
Use ramp_partition.integrate once per state with increasing edges,
exact falling and rising means per cell, and piecewise affine source
values density at knots. No window may contain more than one knot
in its interior. The one-knot extremizers apply independently in
each cell, so the summed limits are attained simultaneously. The
benchmark replays every mean and weighted integral by rational
midpoint integration on common subintervals.

| Cells | Minimum contrast shift, ppm | Maximum, ppm | Apparent residual at minimum, µW |
|---|---|---|---|
| 8 | −5264.26 | 6151.63 | −428.46 to −423.91 |
| 16 | −1272.82 | 1577.94 | −95.61 to −91.06 |
| 32 | −324.08 | 389.59 | −16.49 to −11.94 |
| 64 | −80.31 | 98.02 | 3.84 to 8.38 |
| 128 | −20.17 | 24.43 | 8.85 to 13.40 |
| 12 and 24 held | 0 | 0 | 10.53 to 15.08 |
| 20 held | −832.40 | 994.77 | −58.88 to −54.33 |
| 40 held | −205.21 | 251.24 | −6.58 to −2.03 |

The last column applies the nominal decoder to an unmodeled analyzer
change, including the original residual allowance. The synthetic
optical residual stays positive near 12.81 µW. Five partitions admit
a strictly wrong inferred sign even at exact ramp means. Placing
both knots on cell boundaries removes this ambiguity for the given
source. Any finite set of point values can be restored on isolated
points without changing the integrals. These measurable ±1 responses
have no prescribed continuity, curvature or peak deviation. The
result does not establish physical realizability or count precision.

两态全带逐格计算精确均值约束下的联合极值。8、16、32 及留出的
20、40 格均可让误用标称分析器的推断反号，实际合成光学残差仍正。
12 和 24 格的边界包含两个源谱折点，故加权偏移严格为零。有限个
孤立点值可另行赋值。未要求连续、光滑或峰值偏差上限，也未包含
计数误差。这些反例不能替代实际分析器的可实现性检验。

### Smooth response uncertainty / 光滑响应不确定度

For normalized cell coordinate t, the two measured means use weights
2(1−t) and 2t. Call ramp_curvature.coefficients with matching domains,
strictly increasing edges and source knots, and density values at the
knots. Multiply the first two entries in each row by the corresponding
mean changes and sum. The remainder is bounded by the third entries
times bounds on the absolute second derivative of the **response
change**, taken in the original normalized band coordinate, before
scaling each cell to unit length.

To see this, project each source hinge (t−c)₊ onto affine functions
in unweighted L². The residual has zero zeroth and first moments.
Its double primitive vanishes with its derivative at both endpoints.
On t ≤ c it equals (1−c)² t² [3c−(1+2c)t]/6, nonnegative there.
On the right reflect t and c together. Integrating twice by parts
therefore costs at most c²(1−c)²/24 times the curvature bound on the
unit cell, attained by constant second derivative. Multiply by the
absolute slope jump and the fourth power of cell length. Opposite
jumps in one cell may make the sum conservative.

Run `python -I tests/ramp_curvature.py` and
`python -I benchmarks/pupil_curvature.py`. Each witness adds the
reported rational amplitude times the second derivative of
t⁵(1−t)⁵ in the indicated state and cell (zero-based). Both ramp
moments vanish and the change joins zero with two continuous
derivatives. Bernstein bounds on 16 subintervals cap the change
at 0.5, the total magnitude at one and the curvature at the stated
limit. These are sufficient tests. The polynomial need not achieve
the worst possible offset.

使用带内归一化坐标限制响应差的二阶导数，精确斜坡均值消去
每格的仿射分量。反例在分格处保持二阶连续，用有理数重算
加权积分。真实合成光学量保持正值。未计入光子噪声和波长误差。

For limits 1, 100, 10000 and 1000000, curvature alone proves
positivity for 9, 7, 4 and 2 of nine partitions. At 100 the
eight-cell witness puts the nominal inference below −2.60 µW.
At both higher limits the 16-cell witness also reverses it.
The earlier bounded-response result still proves positivity at
64 and 128 cells when this curvature test alone returns unresolved.
The held 20-cell case at 10000 has witness upper end +2.20 µW,
which leaves the question open under these added constraints.

曲率上限为 100 时，八格已有平滑反号见证。更高两档另有十六格
反例。64、128 格仍适用前节有界响应正号结论。留出二十格的
原有跳变反例不满足新条件，平滑试探未能判定。

### Conditional ramp counts / 双输出计数

Use `os_photonics.ramp_counts.interval` with a flat vector of
preselected falling and rising sensitivities, one [plus, minus]
integer pair per entry, and the sum of the cell curvature remainders.
For each systematic error supply a vector in bias_modes multiplied by
one unknown coefficient in [−1,1]. A common vector with alternating
signs models one offset that reverses with the ramp. A diagonal matrix
allows separate errors. The bound sums absolute projections of these
vectors. Zero total in a channel with nonzero weight returns unresolved.

Conditional on fixed totals N, photons are independent ±1 observations.
For weights w, the two-sided Hoeffding radius for one fixed statistic
is sqrt(2 log(2/risk) sum(w²/N)). The confidence level applies per
frame. Choose weights before seeing the counts. At fixed total,
Cauchy-Schwarz gives continuous optimum N proportional to |w|.
allocate reserves one count per channel and uses largest remainders
for the balance. It does not optimize integer rounding exactly.

本例假定各通道光子独立、已知相同增益、无暗计数。先选权重，
再按每个斜坡的固定总光子数，计算双输出差值的加权和。共用加偏在
升降斜坡间反向，独立误差则逐项取最坏值。置信水平逐帧适用，
不保证跨帧同时覆盖。计数为零且权重非零时返回未决。

Run `python -I benchmarks/pupil_ramp_counts.py` with NumPy 2.3.5.
The synthetic analyzer uses its nominal response with alternating
contrast offsets ±0.0002. Both analyses allow curvature 100.
At 10⁸, 10⁹, 10¹⁰ and 10¹¹ counts, uniform allocation with a
shared offset gives 2, 986, 1673 and 1792 strictly positive nominal
inferences out of 2304 each. Weighted allocation gives 0, 1277,
1731 and 1792. With independent offsets none resolves positive.
Both analyses reuse each frame. No nominal contrast missed its
99% interval in 36864 evaluations. The experiment does not test
coverage for all allowed responses or establish actual detector noise.

曲率取 100，按九种分格各生成 256 帧。十亿光子时，共用偏差下
等分与加权分配分别有 986 和 1277 帧严格判正。允许独立偏差后
全部未决。没有漏覆盖不代表可忽略置信风险。

### Installed two-port reader / 双输出仪器读数接入

```sh
python -I -m os_photonics --python-example ramp_read | python -I -m os_photonics.ramp_read
```

Use `os_photonics.ramp_read.solve(**request)` for the same report.
Save the request, raw counts, calibration provenance and commit.
Use kind measured only for actual data. Each state has a known
piecewise linear **power** density in W per nm at knots_nm over
exactly the range of edges_nm. Wavelengths are in vacuum nm.
Sum the signed contributions of mutually incoherent states. No
unlisted wavelengths contribute. The target is integrated power
times port contrast, in W. Interpreting it as a difference of
physical outputs additionally assumes all power reaches the pair.

In each cell, use distinct exposure IDs and [plus, minus] counts
under normalized falling and rising **photon** densities linear in
vacuum wavelength. Verify these illumination shapes independently,
including photon conversion and common spectral efficiency.
curvature_per_nm2 bounds the absolute second derivative of the
full contrast in nm⁻². Each bias vector follows input state order,
then increasing cells, then falling before rising. Supply dimensionless
contrast shifts. The two-port gain, dark, independence, stationarity
and saturation flags are explicit assumptions. A missing guarantee
expressed as false gives unresolved. Raw spectra, spectral response,
source density uncertainty and gain calibration are not inferred here.

离线示例为合成三角功率谱。各状态按非相干方式求和，波长单位为
真空纳米，功率密度为瓦每纳米。标定斜坡指探测光子分布，需独立
确认波长响应与光子转换。二阶导约束此处针对完整对比度，单位为
每平方纳米。偏差向量按状态、分格、下降和上升顺序排列。每次曝光
记录唯一编号及正负端计数。未声明波段之外的功率不进入结果。

### Paired dark exposures / 配对暗场

For fixed-time independent Poisson exposures use
`python -I -m os_photonics.ramp_dark` or its solve function.
Start with the ramp_read example, remove dark_free and equal_gain
and set linear_poisson to true only when appropriate. Specify
gain_ratio (plus efficiency divided by minus) and dark_factor
(bright background rate divided by blocked rate) as endpoint
pairs. Each falling and rising exposure now needs a dark object
with its own id, ports and blocked-to-bright duration_ratio.
For a complete request see tests/ramp_dark.py.

Split risk equally among the ramp pairs of port counts. For each
exposure use half for the conditional bright share, a quarter for
the total bright mean and an eighth per blocked mean. Expand
blocked means by the allowed drift before subtraction. Independent
drift is allowed across ports and exposures. The common gain ratio
may be subdivided using panels before summing signed contributions.
Unconstrained informative shares give unresolved. Intervals are
numerical, with no directed rounding guarantee.

每次曝光另给独立暗场编号、双端计数以及暗场时长与亮场时长之比。
增益比为正端除以负端。暗率倍率指亮场背景率相对于遮光背景率，
允许每次和每端独立变化。信号保持平稳，光子计数假设线性独立
泊松。净份额无约束时返回未决。

Run `python -I benchmarks/pupil_ramp_dark.py`. Signal scale N is
before applying the 1.1 relative gain. Blocked rates on the bright
time scale are 0.7N and 0.5N, changing by +5% and −5% respectively.
All 384 synthetic reports with both uncertainties cover 300 µW.
Ignoring either drift or unequal gains misses all 128 frames at
each of N = 10⁶ and 10⁸, with no misses at 10⁴. Every lower endpoint
remains positive. Correct sign alone does not validate the interval.

忽略暗漂移或强制等增益时，中、高两档各漏掉全部 128 帧的
300 µW 真值，但下端仍全部为正。判对符号不足以验证计量精度。

Use `python -I -m os_photonics --python-example ramp_dark` for the
paired synthetic example. 安装示例含两次亮场及配对暗场的双端计数。

### Spectral gain mode / 光谱相关增益

Optional gain_mode maps every bright frame ID to a signed coefficient s.
Its effective gain ratio is g+s t with one shared g in gain_ratio and
one shared t in [−1,1]. Supply independently justified exposure-averaged
ratios. A center wavelength value alone does not establish this model.
When any coefficient is nonzero, panels subdivides t, allowing g to
range over its full interval in each term. One panel also covers the
relaxation with independent coefficients t per exposure.

Run `python -I benchmarks/ramp_color.py`. Two triangular 1 mW spectra
have constant true plus shares .65 and .351, giving a combined 2 µW
difference. Effective gain coefficients are +.12 and −.12, g=1.
With paired backgrounds, 1, 16 and 128 panels all cover 192/192
synthetic trials and none excludes zero. Incorrectly locking t=0
gives a negative upper bound in all 128 trials at 10⁸ and 10¹⁰.

gain_mode 以每次亮场编号指定有效增益的有符号系数。非零时分段的是
共用系数 t。两色真差为正，错误固定等增益时中高两档全部判为负。
保留增益不确定度后全部覆盖，但未能判定符号。这是曝光平均模型。

### Reference counts / 独立参考计数

Add references to ramp_dark as a list of independent exposures.
Each has id, ports and dark as above, gain_coefficient s and a
plus_share interval strictly inside (0,1) before applying gain.
The common g,t also apply to the references. Split risk among all
sample and reference exposures. Divide measured net odds by
reference odds to constrain g+s t. Intersect every lower line for
g with every upper line to bound t. For each panel take linear
extrema at endpoints and line crossings. An empty calibration
returns reference_mismatch. Save the original frame labels.

Run `python benchmarks/ramp_standards.py`. Add two nominally balanced
standards to the 192 two-color cases, allowing g in [.98,1.02].
Both 1 and 16 panels cover all true differences at all three
reference share half-widths. Positive lower bounds number 124, 64
and 0 for 0, .0005 and .002. Swapping the reference gain labels
misses 13 truths with exact standards despite unchanged sign counts.

每个参考曝光有独立暗场、增益系数及应用增益前的正端份额区间。
参考和样品共用风险预算及两个增益参数。假定参考半宽依次为 0、
.0005、.002 时，各覆盖 192/192，能判正的分别有 124、64、0。
交换参考标签后零半宽漏掉 13 项。未使用实测精度。

### Identical count laws / 相同计数分布

Run `python -I benchmarks/ramp_floor.py` for exact rational witnesses.
Assume equal color powers, constant shares within each color, fixed
labels, a free positive overall scale per exposure and the reference
study's nominal means. The smaller nominal gain 1−a can grow by at most
δ=(1−a)4h/(1−2h) for reference share half-width h, by the plus/minus
odds ratio. The other gain cannot exceed this maximum plus 2a.
Both maxima are attained by shifting the baseline by δ while keeping
the mode at its original endpoint, provided this baseline is allowed.
The function rejects wider cases. Each inferred share decreases with
gain, so this gives the exact minimum contrast in this model.

For nominal share p and gain G the alternative exposure scale is
1−p+pG/(G+δ). Its minus share is (1−p) divided by that scale. Both
signal means are unchanged, and all bright backgrounds and blocked
means can stay fixed. At h=.002 both signs of the mode admit a true
difference below −4.50 µW instead of +2 µW with identical independent
Poisson laws. A forced binary sign decision thus has worst-case error
at least one half. At h=.0005 the minima exceed +.373 µW. The first
zero lies between .00061490854527 and .00061490854621 for both modes.
Equality alone gives no strict sign reversal.

在各次总效率可独立变化且两色内部份额恒定时，调整基增益和参考份额
可保持明暗两端全部均值。半宽 .002 有严格反号的同分布对，增加计数
不能消除歧义。此结论依赖未知效率，不适用于已独立锁定绝对尺度的仪器。

### Independent scale limits / 独立效率约束

Supply sample_radius and/or reference_radius to ramp_floor.alternative.
For a relative scale in [1−r,1+r] the preserved minus mean requires
G′ ≤ Gp/(p−r) if r<p. Combine these bounds with reference odds.
Each gain also cannot exceed the other's cap plus twice the mode
amplitude. Taking both tightened caps together attains the minimum
contrast when their mean does not exceed the baseline limit.
The mode may move off the endpoint. Larger gains require scales at
most one, so the upper scale bounds hold automatically.

Run `python -I benchmarks/ramp_monitor_floor.py`. At reference share
half-width .002 the first zero as scale radius increases is as follows.

| Scales constrained / 约束范围 | t=−1 | t=+1 |
| --- | ---: | ---: |
| Sample / 样品 | .00159679845 | .001 |
| Reference / 参考 | .00122830650 | .00122830650 |
| Both / 两者 | .00159679845 | .00124003401 |

在正端点只监测样品，半径 .001 时恰能得到零差值，同时约束参考后仍严格
为正。表中为相同均值下首次可为零的近似半径，脚本输出有理数区间。
各曝光效率围绕原合成真值独立变化，未含有限计数误差。

### Expected signal scale / 信号计数尺度

Each bright sample or reference may supply signal_mean, a positive
interval for its expected signal count before relative gain and
background. It is an independent calibration input. With true plus
share p and scale N the expected minus signal is N(1−p).
Use half this exposure's risk for the existing net-share interval
and its two blocked means, and half for the bright minus mean.
Reuse the same blocked interval for subtraction. Intersect the
resulting share interval with the reference specification or the
gain-corrected sample interval. Skip inconsistent panels.

Run `python benchmarks/ramp_monitor.py`. At .002 reference uncertainty
all 2880 synthetic reports cover +2 µW. At 10¹⁰ and .001 scale radius,
calibrating only the samples resolves 0/64 signs, only references
64/64 and both 64/64. At .002 scale radius none resolves. At 10⁶
even exact scales leave all signs unresolved. The sample-only outer
bound does not exploit every joint implication of its own calibration.

可选 signal_mean 是各次应用相对增益前、不含背景的期望信号计数区间。
固定风险预算下，用负端读数约束正端份额。高计数档半径 .001 时只校准
样品仍无法判定符号，而只校准参考或两者均校准时各 64 项均判正。
未测量实际仪器的绝对效率。

With share_calibration=true, also project sample constraints onto the
same gain region. For sample scales giving a physical share interval
strictly inside (0,1), divide measured odds by those inferred odds
exactly as for a reference. This uses the same simultaneous events.
An empty joint region returns calibration_mismatch. When strips are
present, panels subdivides the color parameter.

Run `python benchmarks/ramp_monitor.py --shared`. All 2880 intervals
still cover and are nested inside the previous one-panel results.
At 10¹⁰ with only the samples calibrated to .001, positive lower
bounds increase from 0 to 32 out of 64, all at the negative mode
endpoint. The other endpoint allows an exact tie at equal means.

开启 share_calibration 后，将样品自身的负端标定与净份额共同约束同一
增益区域。相同样本未重复计入风险。原高计数单独校准样品的 0/64
变为 32/64，其余 32 项仍不能确定严格符号。

### Matched sample and reference scales / 同色等尺度

Run `python benchmarks/paired_scale.py` with NumPy and SciPy for the
[synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237151690).
Use os_photonics.paired_scale.signal_box on each independent exposure
with stationary backgrounds. Assign each of six exposures risk .01/6.
Each of four raw Poisson means uses a two-tail deviance bound at
log(8/risk). Subtract blocked intervals after division by the duration
ratio. A reversed net interval indicates incompatible count bounds.
The projector needs positive lower net counts for both reference arms.

Pass net [plus, minus] interval pairs to project. Sample replicates
must have identical true share p. The standard has share q in the
reference_share interval. All exposures in one color share unknown N
and gain g, with plus and minus means Ngp and N(1−p) after subtraction.
No equality across colors is required. Put x=1/N and y=1/(Ng).
A net box [A,B] × [C,D] requires the share in both [Ay,By] and
[1−Dx,1−Cx]. Intersect the resulting half planes with the gain strip
and reference limits. Include switches of active share bounds when
evaluating extrema. None means no common solution under those limits.
The polygon uses rational arithmetic on supplied bounds. Statistical
count inversions and final reporting are numerical.

Allow q in [.498,.502] and independent color gains in [.86,1.14].
All 192 synthetic contrasts cover +2 µW. At 10⁶, 10⁸ and 10¹⁰ the
positive lower counts are 0, 0 and 64 of 64. All 768 share endpoints
agree with separate four-variable LPs within 1e−9. Unknown independent
efficiencies invalidate the common-scale assumption.

同一颜色的样品和参考共用未知曝光尺度和增益，两次样品另共用真实
份额。以两个倒数变量作有理多边形裁剪。两色相互独立，参考份额
半宽 .002。192 项均覆盖 +2 µW，仅最高计数档 64/64 判正。不可用于
独立效率问题，参考净计数下界不为正时该接口不支持。

### Reference drift / 参考尺度漂移

Use os_photonics.paired_scale.average with two sample boxes, the same
reference, reference_share and gain inputs, and a positive interval
reference_scale for t=N_ref/N. Sample shares may now differ. Only
the two samples must share N. The gain remains common within each color.
For reference box [A,B] × [C,D] and share [a,b], the unknown scaled
positive fraction tq lies in [Ay,By], [t−Dx,t−Cx] and [ta,tb].
Hence t must exceed or equal each of Ay+Cx, Ay/b and Cx/(1−a) and
be no greater than any of By+Dx, By/a and Dx/(1−b). Intersect all
lower-to-upper inequalities including the supplied scale bounds. Split
the resulting polygon at both samples' switches before optimizing their
average. The method applies to positive scales and reference lower counts.

Run `python benchmarks/scale_drift.py` for the
[registered sensitivity test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237181849).
All 960 reports cover +2 µW and the 3840 individual endpoints agree
with independent six-variable LPs to within 1e−9. Only the 10¹⁰ dose
with t fixed to one resolves a positive contrast (64/64). Allowing
even ±0.0005 leaves none of these 64 resolved. This sensitivity does
not by itself prove identical count laws.

两个样品份额独立，同色样品共用尺度，参考与样品尺度比允许漂移。
960 项均覆盖真值。最高计数档等尺度 64/64 判正，允许 ±0.0005 后
0/64 判正。未决本身不能证明存在同分布反号。

### Same count laws with scale drift / 漂移下的同分布反号

Use ratio_radius in ramp_floor.alternative for independent per-color
bounds |t−1|≤r with t the reference/sample scale ratio. Retain the
balanced reference truth, endpoint color mode and linked gains above.
Write u=1−G/G′ for a gain increase and p for the true sample share.
To reproduce both arm means the sample scale is 1−pu and the standard
scale 1−u/2. Therefore |p−1/2| u ≤ r(1−pu). This gives another upper
gain cap. As before the componentwise optimum must satisfy the baseline
limit or the function declines to report it.

Run `python -I benchmarks/scale_law.py` for the
[registered exact comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237218518).
The first zero occurs near r=0.00036908130 for negative mode and
0.00036635123 for positive mode. At 0.0005 the same expected bright
and blocked counts permit about −0.7093 and −0.7300 µW respectively,
against the original +2 µW. Independent Poisson counts then have the
same distribution at any dose scaled jointly.

If t must instead be identical across colors, elimination gives
p′−p = −p(1−p)(t−1)/(p−1/2) for p≠1/2. The two slopes almost cancel.
Even allowing |t−1|≤0.005 leaves a lower bound above +1.878 µW at
these exact means. This is a necessary bound and need not be attained.
It does not include finite-count uncertainty.

各色独立漂移半径 .0005 时，两种模式都能保持明暗计数均值并反号。
若参考与样品的尺度比必须跨色相同，两条斜率接近抵消，半径 .005 时
同均值下界仍高于 +1.878 µW。后者仅为必要条件，未计有限计数波动。

### Shared scale ratio at finite dose / 有限计数共同比例

Use paired_scale.common with a list of colors (each the arguments of
average except reference_scale), one reference_scale and a positive
panel count. The result bounds the sum of per-color mean shares.
Split the common scale interval into equal pieces. Within each piece
allow the two colors to choose ratios independently. Discard a piece
if either color has no allowed share. This relaxation needs no extra
count events and may leave impossible contrasts in the returned range.

Run `python benchmarks/shared_ratio.py` for the
[registered test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237241665).
At ±0.005 common drift all 80 fixtures retain +2 µW at each resolution.
At 10¹⁰, 1, 8 and 32 panels give 0, 0 and 64 positive lower bounds
out of 64. Excess interval width over the joint 13-variable LP reaches
13.485, 6.803 and 1.891 µW respectively (rounded up). The LP also
resolves 64/64 at that dose. Neither resolves any of the 16 selected
lower-dose controls. The LP is a numerical comparison on count boxes,
not an independent experiment or proof of joint physical feasibility.

当两色共用参考与样品尺度比时，同时分片，逐片放宽两色比例。80 个
算例每档都覆盖真值。高计数档 1、8、32 片分别为 0、0、64 项判正，
联合线性规划也为 64 项。低计数两档各仅选 8 例，均未决。

### Rational check of the shared ratio / 共同比例有理复核

Use scale_dual.system with the same colors and ratio interval as common.
A positive normalizer rescales counts for numerical conditioning. For
each color the six nonnegative variables are normalizer/N,
normalizer/(Ng), both sample shares, tq and t(1−q). The last two sum
to the common variable t. Positive reference lower signals give finite
upper caps on the inverse scales.

For Ax≤b, 0≤x≤U, propose nonpositive multipliers y with SciPy.
For sign s equal to +1 or −1, certify uses exact fractions to bound
s cᵀx from below by yᵀb plus Σ min(0,(s c−Aᵀy)ⱼ) Uⱼ. The returned
quantity includes the final sign flip for upper bounds. A weak or
failed proposal may give only trivial bounds. These are implications
of the count boxes, with no guarantee of feasibility. The statistical
inversion supplying the boxes still uses floating point.

Run `python benchmarks/scale_dual.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237270898).
All 80 bounds contain +2 µW in each of three tests. Unrounded proposals
give endpoint differences below 1.54e−18 W against the numerical LP.
The 64 high-dose positive decisions fall to 42 with three-decimal
multipliers and zero with zero multipliers. The 16 lower-dose controls
remain unresolved.

用有理数代回原不等式，把对偶残差按变量上限扣除。三种提议各有
80/80 覆盖真值，原精度、三位小数和零乘子分别判正 64、42、0 项。
这只核对给定计数区间的推论，未证明计数反演舍入或物理解存在。

### Checking count endpoints / 核对计数端点

With python-flint 0.9.0 use count_ball.interval(count, risk="1/2400")
to check the two endpoints for one fixed-design Poisson mean. Use the
bounds field, a pair of fractions. For positive endpoints verify the
side and the strict inequality μ−k+k log(k/μ) > log(2/risk) with
real balls. Use cost μ for zero observed counts. A lower endpoint of
zero is always safe. If the proposed endpoint cannot be verified, round
outward to an integer and check again, allowing one further outward
count before reporting arithmetic failure. This is a separate audit
and does not alter earlier floating-point count calculations.

Run `python benchmarks/count_ball.py` for the
[registered verification](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237300538).
Six frames times four raw means give 24 intervals per contrast.
Allocate risk 1/2400 per mean for total risk at most 1/100 per contrast.
Of 3840 proposed endpoints over the 80 fixtures, 76 needed expansion.
The largest adjustment was below 0.98 expected count. Both precisions
(96 and 160 bits) give identical reports with 80/80 truth coverage and
64/64 high-dose positive lower bounds. This checks conditional Poisson
limits and rational projection, without validating the acquisition model.

每个对比度分配 24 个原始均值区间，合计风险上限 .01。用实球算术
检查浮点端点，3840 个端点中 76 个需要向外扩展，最大变化小于 0.98
计数。96、160 位结果一致，全部覆盖真值，高计数档 64/64 判正。
旧浮点计算未改动，计数分布及共同漂移假设仍需独立依据。

### Smaller outward corrections / 小步外扩

Use `os_photonics.count_decimal.interval(count, risk="1/2400")` for
a standard-library alternative. The bounds are rational and ulps
reports each movement in units of the original float's spacing.
Use an exact fraction string to avoid rounding the risk allocation.
A private decimal context rounds the threshold argument up, the mean
and k/μ down. Decimal natural logarithms use nearest rounding, followed
by the next decimal neighbor in the required direction. Accept only
when the lower bound on the cost exceeds the upper threshold and the
side is correct, or when the lower endpoint is zero. Otherwise double
the outward step until verified or report arithmetic failure.

Run `python -I tests/count_decimal.py` and
`python benchmarks/count_decimal.py` for the
[independent check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237328426).
At 160 bits all 3840 count endpoints and 28 control endpoints verify.
The same 76 count endpoints move by one original spacing each, at most
1.87e−9 count. These changes concern the supplied fixtures. Prior count
inversion paths still use their original floating-point evaluation.

标准库入口以定向十进制运算检查浮点提议，用有理数返回端点。
同一批 76 个端点各向外移动一个原浮点间距即可，最大不足 1.87e−9
计数。160 位独立对照另含 28 个控制端点。原有接口保持原算法。

### Common gain across moment frames / 谱矩帧共同增益

In pupil_moment_counts.solve, common_gain=true asserts a single
relative gain across all moment frames. Intersect all supplied gain
intervals. Corrected zeroth moments decrease with gain, so their
lower sum cannot exceed known core power and their upper sum cannot
fall below it. Bisect each inequality 48 times with rational arithmetic
and retain the outer endpoints. Empty intersections return gain_mismatch.
The subsequent moment projection relaxes gain dependence within this
narrower interval. Use outward=true to check each raw mean with
count_decimal at risk divided by four times the frame count. This
option excludes the separate conditional binomial refinement.

Run `python benchmarks/pupil_gain.py` for the
[registered high-NA comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237410396).
The original and outward count inversions give identical classifications.
At 10¹² counts per frame, 3/4 independent gain settings and 4/4 common
settings give strictly positive lower bounds and width below 100 µW.
At ±1000 ppm the independent range is about −72.38 to 97.81 µW.
The common gain is confined to about 0.9999881–1.0000146 and the
range becomes 8.24–16.95 µW. No lower dose passes. All 64 moment
projections agree with the numerical LP within 1e−12 W at both endpoints.
The fixed response envelope and constant common gain are assumptions.

各帧共享同一倍率时，用两个零阶矩之和等于已知带内功率收紧增益。
可另选标准库端点外包，不能同时使用条件二项式细化。最高计数档
±1000 ppm 独立增益未决，共同增益下为正且宽度达标。更低三档均
未达标。仅限所给响应与共同增益条件。

### Time-dependent moment gains / 谱矩帧增益漂移

Pass times_s keyed by bright frame ID and nonnegative gain_rate_per_s
to pupil_moment_counts.solve instead of common_gain. The rate bounds
the absolute change of dimensionless gain per second. Times must be
known. At a proposed gain z in frame i, the greatest simultaneous
allowed gain in frame j is the minimum of z+rate |tᵢ−tⱼ| and every
upper prior propagated to j in the same way. These minima are jointly
Lipschitz by the triangle inequality. Use maxima of lower cones for
the smallest gains. Apply the same monotone zero-order sum test at
each anchor. The later projection treats the narrowed ranges separately.

Run `python benchmarks/pupil_gain_rate.py` for the
[registered schedules](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237445251).
On the unchanged 10¹² draw with ±1000 ppm prior, both schedules pass
the positive and width targets at 0, 1 and 10 ppm/s. Neither passes
at 50, 100, 500 or 2000 ppm/s. No 10¹⁰ control passes. At the largest
rate the result agrees with independent gains.

A second synthetic input alternates 0.999 and 1.001 every second.
Incorrectly fixing the gain across frames excludes the true moments
at both doses in both schedules. With the two zero orders first and
10¹² expected counts per frame, this gives about −59.27 to −50.57 µW
despite a positive underlying signal. With the actual 2000 ppm/s limit
the moments are covered and the sign remains unresolved.

按亮帧编号提供时刻与增益的绝对变化速率上限。正确的高计数恒增益
对照在 10 ppm/s 仍达标，50 ppm/s 已未决。实际增益每秒在 .999 和
1.001 间交替时，错误假定共同增益会让重排后的两档读数误判负号。
恢复真实变化上限后覆盖真值，仍不能判号。

### Simultaneous gain checks / 同步增益参考

Use gain_guard.solve with measurement set to the timed outward
pupil_moment_counts request, and a nonempty list of standards.
Each standard has id, T, C, dark as for the main exposures, frame_id
naming a distinct simultaneous bright frame, and plus_share giving
an independently known interior interval before gain. Require
simultaneous_gain and independent_standards to be true. This assumes
a shared gain with the indicated bright reading and independent
stationary linear Poisson acquisitions including the blocked frames.

Allocate half the total risk to all standards, divided equally between
their raw count means. Divide the measured signal odds by the extreme
known share odds before intersecting with the frame gain prior.
Reserve the other half for the main measurement. A discrepancy can
reject the model. Failure to find one cannot verify its assumptions.

Run `python benchmarks/pupil_guard.py` for the
[alternating-gain comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237484339).
At the true 2000 ppm/s limit all 48 cases cover the moments. Eight
meet the sign and width targets. These require the 10¹² science dose,
exactly balanced standards and 10¹⁰ or 10¹² extra expected net counts
per standard. Either schedule and sampling all eight or only four even
times pass on those fixtures. Allowing a share half-width of .0001
leaves none passing. At an incorrect zero rate, full and even sampling
detect respectively 22/24 and 10/24 gain conflicts. The other 16
reports exclude at least one true moment without flagging a conflict.

同步参考需独立计数且与对应主曝光共用增益。总风险由主、辅各分一半。
真实变化速率下 48 项均覆盖，8 项达标，均使用最高主剂量及精确平衡
参考。每次参考另需 10¹⁰ 或 10¹² 净期望计数。误设零漂移时，全采与
偶数时刻采样分别发现 22/24、10/24 冲突，另 16 项未报警却漏掉真值。

### Fixed reference budget / 固定参考剂量

Before observing counts, gain_guard.select ranks the supplied frames
by absolute model multiplier, breaking ties by the existing state and
moment order. It returns count distinct IDs. This heuristic ignores the
directions of actual gain changes and the zero-order sum constraint.

Run `python benchmarks/guard_design.py` for the
[registered holdout](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237528500).
Keep the alternating gains and the valid 2000 ppm/s bound. Each science
frame has nominal dose 10¹². Assign 4×10¹⁰ additional expected signal
counts before gain to four or eight exactly balanced standards. The
four-frame comparisons share draws on overlapping frames. The designs
use independent blocked frames, so equal signal budget does not imply
equal acquisition time. Both schedules use the same 16 seed indices.

| Pilot choice | Original passes | Zero orders first | Largest width (µW) |
|---|---|---|---|
| m1, m2, m4, m3 by weight | 16/16 | 14/16 | 31.05 |
| Even times | 16/16 | 12/16 | 89.14 |
| All, half dose each | 16/16 | 0/16 | 22.54 |

All 96 sets contain the true moments. The narrowest worst-case interval
among the sampled designs does not give the most positive decisions.
These are synthetic diagnostics, without a yield estimate.

每组额外参考净剂量固定，按已知响应系数绝对值预选四帧，平局取原顺序。
96 项均覆盖真值，按权重、偶数时刻和全部减半剂量分别 30、28、16 项
同时达标。暗场采集次数不同，信号剂量相同不代表耗时相同。

### Relative pilot transfer / 参考与样品相对增益

Each gain_guard standard may specify gain_factor=[l,h] with
0 < l ≤ h. This constrains the pilot gain divided by the concurrent
science gain. The simultaneous_gain flag asserts the stated relationship,
with unity assumed when gain_factor is omitted. If the measured odds
and share specification bound the pilot gain by [a,b], intersect
[a/h,b/l] with the science gain prior. Different pilots can take
different factors. These are external calibration conditions with
no extra count budget.

Run `python benchmarks/guard_factor.py` for the
[registered replay](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237577324).
Reuse the 96 synthetic observations above. Each entry gives the number
of positive lower bounds with width below 100 µW out of 32, followed by
the largest width in µW across those 32 cases.

| Factor radius (ppm) | Weight | Even | All |
|---|---|---|---|
| 0 | 30 / 31.05 | 28 / 89.14 | 16 / 22.54 |
| 10 | 22 / 31.79 | 24 / 89.38 | 16 / 23.36 |
| 100 | 0 / 38.51 | 16 / 91.59 | 16 / 30.72 |
| 1000 | 0 / 105.73 | 0 / 113.65 | 0 / 104.43 |

All 384 moment boxes cover the synthetic truth and the power intervals
nest as the radius grows. Only the allowed uncertainty changes. The
generated pilot and science gains remain equal.

每项参考的 gain_factor 是同时刻参考与样品增益之比，默认取 1。
表中每格为 32 项中联合达标数和最大区间宽度（µW）。仅放宽外部标定
条件，复用原计数。半径 10 ppm 时偶数时刻方案达标数已超过权重方案，
100 ppm 时权重方案虽全部满足宽度要求，却无一能确认为正。此处未模拟
真实增益差的分布，也没有实测标定或等时长比较。

### Delayed gain standards / 非同步参考

Use `os_photonics.gain_guard.timed` with the same measurement, standards
and independent_standards arguments as solve. Replace simultaneous_gain
with shared_drift=True and pass reference_times_s keyed by standard ID
on the science clock. The frame ID still identifies the paired exposure.
Within each exposure both ports remain simultaneous. Each gain_factor
applies at the **standard** time. The underlying positive gain has the
same absolute slope bound L throughout. For a corrected reference
interval [a,b] at u, intersect every science prior at t with
[a−L|t−u|, b+L|t−u|]. Check the corresponding inequalities among
references too, then apply the science time and normalization constraints.
An outer interval does not prove a jointly feasible spectrum.

参考与样品共用同一时钟和有斜率上界的增益历程，倍率在参考时刻生效。
按参考 ID 传入秒数，参考两两检查并向所有样品时刻传播约束。只适用于
已知有效时刻的短门，门内变化与时钟误差需另计。风险分配沿用同步方案。

Run `python benchmarks/guard_lag.py` for the
[held orders](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237758968).
Both plans take eight science and four reference readings in 7.25 s,
each with an independent pre-acquired dark. Alternate gains 0.9992
and 1.0008 with linear ramps, and alternate ±100 ppm transfer by
frame index. With 0.25 s lag and the stated transfer interval, both
plans cover all 32 sets of true moments and nominal powers. Neither
resolves the sign. Maximum widths are 94.07 µW (weight) and 110.09 µW
(odd times), rounded up. Treating these readings as concurrent causes
128/128 gain mismatches across both transfer assumptions. Keeping
the lag but imposing unity gives one mismatch and only 45/64 moment
covers, despite all 63 returned intervals containing the nominal power.
No negative upper bound occurred. Counts are synthetic draws, not
coverage probabilities.

保留实际延迟和倍率范围时，两方案均覆盖全部真谱矩，均未定正。
强设同步使全部读数出现增益矛盾。仅错设倍率为 1 时，63 个返回的
功率区间均覆盖标称值，但其中 18 个漏掉真谱矩。固定总剂量、时间窗、
读出与暗场次数，未计硬件切换开销。
