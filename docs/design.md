# Compare designs / 设计比较

```python
from os_photonics import solve
case = solve({"task":"examples"})["design"]
print(solve(case)["result"]["feasible"])  # D300 and D150
case["targets"][0]["reduction"] = "worst"
print(solve(case)["result"]["feasible"])  # D300
```

Supply named candidates with film stacks, layer bounds_nm and optional allowed_materials matched against material_id. Use explicit source descriptions. Every scenario applies thickness_nm × (1 + relative) + delta_nm[i] to every candidate. Nominal conditions are always included. Additive vectors require matching layer counts. A process violation excludes that candidate from ranking and reports zero-based layer indices.

Specify target samples with vacuum wavelength_nm, angle_deg, polarization s or p, and positive quadrature weight. For R, T or A choose direction max for a lower limit, min for an upper limit. Reduction mean uses normalized weights. Worst selects the least favorable sample. Check the reported worst_index even when ranking by mean. The signed margin is positive on the acceptable side. Rank by decreasing minimum of target weight × margin across all targets and scenarios. Weight magnitudes control tradeoffs and never relax a limit. The binding condition and full per-case metrics are included. Use study-specific limits including any required numerical guard band.

This finite comparison does not find a global optimum or estimate production yield. The synthetic 150 nm film transmits 1 at 600 nm and 0.64 at 400 nm by the Airy formula. A 4:1 weighting passes the 0.90 mean target while the weaker sample fails. The 300 nm film passes both even with a +1% batch variation.

按候选膜系与厚度场景组合计算。先逐层核对材料和厚度范围，违反工艺限制时列出层号并排除。目标选择最大化时要求不低于限值，最小化时要求不高于限值。按加权平均或最坏样本计算裕量，再以各场景和目标的最小加权裕量从大到小排序。示例中 150 nm 膜的平均透射率为 0.928，最差波长却只有 0.64。300 nm 膜在给定厚度偏差下仍通过两种要求。这只比较有限设计与场景，不保证全局最优或实际良率。

## Finite substrates / 有限基板

Set substrate_thickness_nm for a [finite plate](backside.md). Older
design calculations using this field evaluated the front only. Recompute
such comparisons. A bare lossless plate with index 1.5 in air at normal
incidence gives T=12/13 with incoherent returns, below a 0.94 target
that the front surface alone would pass with T=0.96.

List back_layers from substrate to exit. Supply bounds_nm and any required
material identifiers on both faces. The common relative change acts on both
coatings. delta_nm, violation indices and [refinement](refine.md) ticks
follow the front layers then back layers, excluding the substrate. A sample
may set coherence to override the stack value. Specify this parameter on
the stack or every sample. Rear fields without a finite substrate are
rejected. The plate thickness and attenuation remain fixed.

有限基板输入现在按完整平板评估。旧版 design 曾忽略后膜，相关结果应重新
计算。场景向量、违规层号和优化步距按前膜再后膜排列，不含基底。样本可以
覆盖相干度，避免泵浦和宽带信号被迫采用相同的往返相干条件。

## Export manufactured scenarios / 导出制造场景

```python
from os_photonics import solve
job = solve({"task":"examples"})["design"]
job["scenarios"] = [{"id":"H-up", "material_relative":{"H":0.01}}]
lots = solve(dict(job, export_cases=True))["result"]["products"]
print([(p["design_id"], p["condition"], p["meets_limits"]) for p in lots])
```

Each material label in a scenario must occur in every design. Both faces
share its fractional thickness change. Apply the common relative factor,
then the material factor, then the layer offset in nm. Missing changes are
zero. [Refinement](refine.md) including exchange supports positive
material-specific scales.

With `export_cases`, products follow input order then scenario order with
nominal first. Each process-compatible case has the actual stack and a
unique id encoding the design and condition as a JSON pair. Even if another
scenario fails process checks or this case misses an optical limit, keep
it available for calibration. Inspect `evaluated` for excluded cases.
The original ranking still requires every scenario to be process-compatible.

Pass the products as `candidates` to [coating_batch](coating_batch.md).
Run `python examples/coating_run.py` from the repository for a synthetic
16-layer design with nine shared H/L drift pairs. The witness retains three.
Only nominal passes holdout and only the low-index −1% lot passes both
receiver limits. No lot clears both checks. The receiver uses discrete
45° samples, with its own limits separate from the design screen.

`material_relative` 按材料标签给两面各层共用的厚度相对变化，每个设计须包含
所列材料。先乘共用因子再乘材料因子，最后加逐层纳米偏移，未设变化默认为零。
refine 含 exchange 也支持正的材料比例因子。
启用 `export_cases` 后按候选及场景输入顺序导出工艺合规成品，标称在先，
编号为设计和场景的 JSON 二元组。其他场景工艺违规或本场景光学不达标均不
影响本场景导出。淘汰记录见 evaluated，原排名仍要求全场景工艺合规。
在仓库运行上述脚本，16 层合成膜九种制造情形经见证片校准保留三种，
只有标称通过留出，只有低折射率层偏薄 1% 通过接收指标，无一同时通过。
接收端 45° 离散功率要求与设计初筛分别计算。

### Optical phase recipes / 光学厚度生成

Run `python -I -m os_photonics --python-example film_seed | python -I -m os_photonics.film_seed`.
Use film_seed.solve with a stack without front layers, a materials dictionary
(n and bounds_nm per label) and one or more recipes. Each quarters entry
is a label and a positive number of quarter waves in front incidence order.
At recipe wavelength and angle set d = q λ / (4 n cos θ_layer) by Snell's law.
For passive films take the real part of n cos θ_layer in this denominator. Full material models
remain in the stack. Optional tick_nm rounds to nearest, ties to even.
Read details for ideal thickness, design for manufactured scenarios including
rejects and batch for optional coating_batch receiver results. The receiver
provides all fields except task and candidates. Inspect fit, holdout and
system status separately. The design comparison covers supplied candidates only.

Run `python -I tests/film_seed.py` for synthetic AR, HR, 50/50 splitter
and narrowband cavity workflows. The latter uses reversed mirrors around
a half-wave spacer. Its two stop samples do not certify the full band.

给定不含前膜的基底、材料表及按入射顺序的材料与四分之一波倍数，按折射角
生成厚度。有损膜取法向复折射率分量的实部计算相位厚度，可按工艺步距就近取整，正中取偶。
保留材料色散，分别查看理想厚度、工艺筛选、拟合、独立留出和整机判据。
上述四类合成案例使用独立导纳递推生成参考谱。窄带腔只核两侧离散阻带点。

### Continuous spectral acceptance / 连续波段验收

```python
from os_photonics.utilities import guide
from os_photonics.film_seed import solve
job = guide("film_seed")["example"]
job["bands"] = [dict(id="stop", range_nm=[570,630], angle_deg=0,
                     polarization="s", quantity="R", limits=[.98,1])]
print(solve(**job)["continuous"])
```

This optional check runs on every exported process case. Use the product
id to pair with design and receiver results. It does not alter their ranks.
Call `os_photonics.film_accept.check(stack, **band)` separately for a
single front stack. For the lossless method require transparent propagating media, constant
entrance index and constant or piecewise linear tabulated layers and
semi-infinite substrate. Each band tests inclusive R or T limits at every
vacuum wavelength for one external angle and polarization. Specify
max_intervals per band (default 1024) at least covering all knot segments.
A fail gives one violating midpoint with its numerical cushion. A pass
encloses the full range. Unresolved returns remaining suspect intervals
in nm. No claim about intermediate process conditions or angles.

The independent transfer calculation starts with unit transmitted power.
Interface matrices in a flux basis have norm exp(|η|) with η half the
log admittance ratio. Propagation is unitary. Split at all table knots
and include the internal p admittance minimum. Bound the change from the
center by telescoping the matrix product, using the product of maximum
norms times the sum of phase and η deviations. For reflected amplitude b
in this normalization T = 1/(1+|b|²). Floating cushions use ordinary
arithmetic without directed rounding.

按每个导出工艺成品编号独立核算，不改变原排名。使用透明传播区、常数入射
介质及常数或线性表格的前膜和半无限基底。每个波段在固定外角和偏振下、
逐真空波长检验 R 或 T 闭区间。按材料折点分段，包含 p 导纳内部极小值。
功率归一化传输矩阵从出口反推，最大矩阵范数连乘再乘相位和半对数导纳比
偏差之和，包住整个子段的变化。浮点裕量未定向舍入。失败给出越限点，
未决保留可疑子段，默认每波段最多 1024 段。未覆盖连续工艺或角度。

Run `python -BI tests/film_accept.py` after installation. 合成增透、高反、
分光和窄带腔对照独立散射样点。标称腔在 555–580、620–645 nm 反射
下界分别约 0.9880、0.9544，若跨越中间区间，600 nm 透射峰导致反射
要求失败。单段预算第一阻带未决。没有实测验证。

### Continuous cone and common thickness shift / 连续角域与整膜厚度比例

Add `angle_range_deg=[-5,12], scale_range=[.99,1.01]` to a band above.
The first interval must include angle_deg. The second multiplies **all**
film thicknesses on the exported product, staying within any bounds_nm.
These ranges and wavelength form a Cartesian product. At each fixed
index both admittances are monotone in absolute transverse wavenumber.
Include zero when the angle range crosses normal incidence. Bisect the
axis with the widest isolated enclosure at the current center. This
heuristic affects cost. Every leaf still encloses the full box. Here
max_intervals counts boxes. Replay a failure at wavelength_nm, angle_deg
and scale. Inspect unresolved_boxes for all three intervals.

每个波段可按上例加入含名义角的外角范围和整膜厚度比例。后者在导出的
具体工艺成品上再乘一次，全域须符合给定制造限值。逐点检验三维直积域，
跨法向时含零切向波数。按各轴单独变化的包络宽度选择细分方向，每个
叶盒仍包住完整三维变化。预算按盒数计，失败给出波长、角度和比例，
未决保留三维盒。没有逐层独立误差或入射光束权重。

Run `python -BI tests/film_cone.py`. 合成六对高反膜 582–618 nm、
−5° 至 12°、0.99–1.01 倍厚度，s 和 p 反射下界均超过 0.98，
分别用 481 和 755 盒。两盒预算未决，改为 0° 至 68° 得到可由
散射法复现的失败点。

### Absorbing coatings / 有损膜连续验收

Use `n=[2,.16]` or a sourced linear n,k table with positive n and
nonnegative k on a layer. Choose R, T or A (all film absorption divided
by incident power). Exterior media stay transparent and propagating.
Each layer segment must have n above the maximum transverse index or
strictly positive k throughout. A quarter-wave recipe fixes phase only.
Attenuation enters the design and acceptance calculations separately.

For complex normal wave number q in vacuum units, differentiate
q² = (n+ik)² − u with u the squared transverse index. Bound |q²| below
by max(n_min² − u_max, 2 n_min k_min). This controls changes of q and
log admittance on the segment. Interface norm is exp(|Re η|) and
propagation norm is exp(|Im phase|). Bound both entrance amplitudes
f and r by telescoping as above. Use T = 1/|f|², R = |r/f|² and
A = 1 − T − R. Large loss or loose boxes may leave [0,1].
No directed rounding or measured calibration.

按层给常数或有来源的线性复折射率表，实部为正，消光非负，每段实部
下界超过最大切向折射率或消光严格为正。两侧外介质透明可传播。按法向
波数平方模下界控制相位与对数导纳偏差，计入吸收传播矩阵的范数增长。
A 为全膜吸收占入射功率比例，强吸收或粗盒可能未决。运行
`python -BI tests/film_loss.py`，合成单层 590–610 nm、26–30°、±1%
厚度，标称 s 和 p 吸收率在 [0.08,0.4] 内，分别用 64 和 32 盒。
另核对偏厚工艺、独立散射样本与失败点。无实测数据。

### Individual layer tolerances / 逐层独立误差

In film_accept.check or each film_seed band, set layer_errors_nm to one
[min,max] pair per layer in entrance order. Actual thickness is the supplied
product thickness times the shared scale plus that layer's additive error.
The full box must meet bounds_nm. Each error can split independently.
Failures include signed errors for replay and unresolved boxes keep their
ranges. Use bands on products with matching layer counts. No yield distribution
is assumed. See python -BI tests/film_layers.py for synthetic corner checks.

按入射顺序每层给出加性误差区间，先乘共同倍率再加误差。全域必须满足制造
限制。单点失败保留实际各层误差，预算不足保留各轴区间。层数不同的设计
分开验收。合成双层例在 599–601 nm、19–21°、共同 ±0.1% 下另加
[−1,2]、[−2,1] nm，独立散射法复核角点和失败点。区间不代表良率。

### Finite plates / 有限基板连续验收

Use a backside stack with fixed coherence from 0 to 1 in film_accept.check.
Supply a transparent substrate_n and positive substrate_thickness_nm.
The substrate stays fixed. Scale and errors cover layers then back_layers
in +z order. exit_n defaults to air. Optional alpha_power_m_inv models matched path attenuation. The coherent
case includes the full substrate phase. Thick plates can exhaust the box
budget. For uniform phase use front T, R and reverse reflectance U and
rear V (reflection), W (transmission) at the same transverse wave number.
Reciprocity gives the same front T in reverse. Bound T W/(1−U V) and
R + T² V/(1−U V) by monotonicity, allowing the full upper limit for a
singular upper denominator. Total A follows by conservation.

For partial coherence or path loss, enclose the flux reflection and
transmission amplitudes on each face by complex disks. The one-way power
P uses the refracted path length. Form the round-trip gain g including P
and the substrate phase. Bound the coherent mean using 1/(1−μg) and the
fluctuation variance (1−μ²)/[(1−|g|²)|1−μg|²] for μ below one. Use the
same phase moments as backside. A possible pole leaves full power ranges.
The numerical guards are estimates, without directed rounding.

按 backside 的层序指定透明有限基板、0 到 1 的固定相干度和可选
alpha_power_m_inv。路径功率按折射后距离衰减，不改变界面导纳。反射和
透射复振幅分别用圆盘包络，按随机往返相位的均值和方差合成。
合成裸玻璃相干度 0.47、厚度 937 nm、衰减系数 320000 m⁻¹ 时，
600 nm 法向入射独立 512 相位积分得到 R=0.070898、T=0.675708。
厚度倍率和独立误差按前膜再背膜排列，基板厚度固定。相干时包含整段相位，
均匀随机相位时按同一横波数计算前膜正反向与背膜响应，利用互易性和单调性
包住多次返回的总功率。预算不足保留未决。运行 python -BI tests/film_plate.py
核对裸玻璃反射 1/13 和双面有损膜 599–601 nm、35–37° 的独立散射结果。

### Analyzed detector current / 检偏电流

Use film_accept.check quantities t_analyzed or r_analyzed with polarization
and analyzer Jones vectors. Each vector is normalized separately in the
flux basis, ordered s,p with [real,imaginary] components and tangential
signs. For a coherent plate or front film project the complex transmitted
or reflected field on the conjugated analyzer. A fixed lossless polarization
mixer before detection can be folded into the analyzer by its adjoint.
phase_halfwidth_rad allows a symmetric relative p phase error in [0,π].
The amplitude disk gains the corresponding maximum chord excursion.
The film itself is isotropic.

    from os_photonics.film_accept import readout
    band = dict(id="signal",angle_deg=36,angle_range_deg=[35,37],range_nm=[598,602],
                polarization=[[1,0],[0,1]],analyzer=[[1,0],[0,-1]],
                phase_halfwidth_rad=.01,quantity="t_analyzed",incident_W=.001,
                responsivity_A_W=[.4,.41],max_fraction_width=.003)
    leak = dict(band,id="leak",range_nm=[531,533],quantity="r_analyzed",
                incident_W=.0002,analyzer=[[1,0],[1,0]],max_fraction_width=.03)
    result = readout(dict(substrate_n=1.5,layers=[dict(n=[2,.06],thickness_nm=78)]),
                     source="synthetic",bins=[band,leak],limits_A=[0,11e-6],
                     scale_range=[.999,1.001],layer_errors_nm=[[-.1,.1]])

readout adds current bounds for mutually incoherent bins at a linear
detector. Each has a fixed total power with arbitrary distribution in its
spectral and angular ranges. Supply response bounds spanning that bin.
max_fraction_width optionally requests a maximum local fraction span
for subdivision. A missed width remains visible in the bin even if the
total outer current settles the limits. Separate bin extrema can overstate
the range for a common fabrication error. Only a disjoint total interval
fails, overlap without containment stays unresolved.

检偏前按通量归一，切向 s、p 依次填复数实虚部，允许 p 相对相位
对称误差。可把固定无损偏振混合矩阵的共轭转置作用到检偏向量。
各向同性膜内无偏振转换。每个谱角分区给定总入射功率和响应度
上下界，区内分布任意，区间非相干叠加。逐区取极值放宽了共同
工艺误差约束。局部宽度未达标仍保留记录，总电流与门限不相交才
判失败。合成示例约 6.54–10.09 µA，见 tests/film_readout.py。

#### Shared fabrication errors / 共用工艺误差

Set readout max_process_boxes above one to subdivide the same scale and
additive thickness intervals for every bin. Among cells outside full
acceptance, split the widest current range along the largest physical
thickness span. Intersect child current bounds with their parent's and
take the hull across remaining cells. Top-level bins retain the original
unsplit bounds. After a split inspect process_boxes for local bounds.
Each split costs two additional full bin evaluations. Correlations inside
each remaining cell are still relaxed.

readout 传 max_process_boxes=64 可在所有分区共用同一组厚度范围，
逐次二分，局部总电流与父区间相交。顶层 bins 仍为初始分区记录，
细分后查看 process_boxes。合成无损膜厚 26–54 nm，反透两路各
1 mW 入射，1 A/W，599.99–600.01 nm，独立极值无法判定，32 个
工艺盒把总电流限在约 0.961–1.041 mA，满足 ±5%。同一波长时
解析能量守恒给出 1 mA。见 tests/film_shared.py。

#### Retarders before the analyzer / 检偏前延迟片组

For a wavelength-dependent mixer supply retarders in optical order
after the film and before the analyzer in each analyzed band. Example
for a quarter-wave and half-wave pair near 600 nm

    retarders = [dict(axis_deg=[19.9,20.1],opd_nm=[149.5,150.5]),
                 dict(axis_deg=[59.9,60.1],opd_nm=[299.5,300.5])]

Each ideal plate advances the field phase along the given axis from s
toward p by 2π opd_nm/λ relative to the orthogonal component. Give signed
optical path and local axis ranges covering all rays in the bin. No walkoff,
loss or internal reflections are modeled in these external elements.
For each unitary use the phase chord plus the nominal phasor difference
from one times the sine bound on axis error. Sum these operator deviations
because intervening factors have unit norm. Film output power is at most
one, so this sum also bounds the added projection error.

延迟片按膜后到检偏器的光路顺序列出。轴向从 s 向 p 计角，沿该轴
相对正交轴加相位 2π 光程差/波长。角度和有符号光程差区间须覆盖
分区内全部光线，理想无损片忽略走离及内部回返。合成 1 mA 满量程下，
先四分之一波片再半波片约 159–200 µA，倒序约 632–711 µA。
见 tests/film_retarders.py 中逐片正向换基对照。

### Group delay and dispersion / 群延迟与色散

For signed pointwise limits use r_gd_fs, t_gd_fs, r_gdd_fs2 or t_gdd_fs2
in film_accept.check or film_seed.solve bands. Under exp(−iωt) take the
first or second phase derivative in ω (rad/fs) at fixed angle, thickness
and incident side. Use tangential E at the front (r) or exit (t).
Polarization ps subtracts the s derivative from p. Check power separately.

    check(dict(substrate_n=1.5,layers=[dict(n=dict(source="synthetic",
          samples=[[500,2.1,.04],[700,1.9,.08]]),thickness_nm=78)]),
          id="pulse",angle_deg=36,angle_range_deg=[35,37],range_nm=[598,602],
          polarization="p",quantity="t_gdd_fs2",limits=[-.16,.08],
          scale_range=[.999,1.001],layer_errors_nm=[[-.1,.1]])

Propagate complex disks for three Taylor coefficients of E,H from a unit
exit field. Use Im(z′/z) and Im(z″/z−(z′/z)²) on each amplitude factor.
These are real-arithmetic enclosures with floating guards, without a
roundoff proof. A possible zero or unstable transfer may force subdivision
and ultimately unresolved with null outer. Split bands at table knots
and interpret endpoints one-sided. Plates require full coherence and
zero extra matched attenuation.

固定入射侧、角度和膜厚求角频率导数，反射取入面、透射取出面，
ps 取 p 减 s。有符号群延迟用 fs，色散用 fs²。线性材料表在折点
分段检查，端点为单侧导数。有限基板须全相干且无额外匹配衰减。
振幅可能过零或传输不稳定时，细分耗尽仍未决，外包可为空。
合成有损膜在上述工艺范围内透射色散外包约 [−0.119,0.050] fs²。
用 python -BI tests/film_delay_box.py 对照逐点散射导数与匹配板解析解。

### Circular phase acceptance / 连续相位验收

In film_accept.check or film_seed.solve bands use quantity r_error_rad or
t_error_rad with polarization s, p or ps (p minus s, tangential electric
basis). Use the front face for reflection and the exit face for transmission,
exp(−iωt). The target is target_rad + ω delay_fs with ω in rad/fs.
Limits apply to absolute circular error in [0,π]. A phase match alone
does not guarantee a useful signal. Check power separately.

    check(dict(substrate_n=1.5,layers=[dict(n=[2,.06],thickness_nm=78)]),
          id="retarder",angle_deg=36,angle_range_deg=[35,37],range_nm=[598,602],
          polarization="ps",quantity="t_error_rad",limits=[0,.18],target_rad=0,
          scale_range=[.999,1.001],layer_errors_nm=[[-.1,.1]])

Each transfer amplitude disk excluding zero subtends a half-angle
asin(radius/abs(center)). Add both radii for ps and the maximum target
excursion on the segment. A disk reaching zero requires subdivision
or unresolved even for a π tolerance. Existing floating guards apply.
Finite plates require coherence=1 and zero matched attenuation.

反射以入面为准，透射以出面为准。相位目标为常数加角频率乘延迟，
ps 指切向电场基下 p 减 s。联合细分波长、角度、共用厚度倍率及逐层
加性误差，圆周绝对偏差按弧度验收。振幅圆盘含零时未必存在相位，
预算耗尽仍未决。有限基板限全相干且无额外匹配衰减。合成对照见
tests/film_phase_box.py，0.42 fs 目标失败，0.50 fs 通过同一门限。

## Grouped deposition grid / 分组沉积网格

```sh
python -BI -m os_photonics.workflow --example film_grid.solve | python -BI -m os_photonics.workflow
```

Use film_grid.example() and film_grid.solve(**job) with just standard
Python. Fix the layer order, materials and substrate. Give bounds_nm
per layer and omit thickness_nm. In front then back order assign each
layer a group. Choose one nominal thickness from ticks_nm per group.
Each assignment counts once regardless of the number of tied layers.
Every film_accept.check band must pass for all specified angles,
wavelengths, common scale and independent additive thickness errors.
Use R, T or A. The film process must remain inside manufacturing bounds
throughout each requested range. Include nominal conditions explicitly.

The search encloses each group interval with independent layer spans
including process errors. A passing enclosure admits every tick in the
box. Optical rejection requires a disjoint enclosure or a counterexample
for a singleton at actual process settings. A failed center of the larger
box alone never eliminates a candidate. Bounds inherit the numerical
assumptions of film_accept. The queue splits the largest thickness span
and can grow to the full product. max_boxes budgets visited boxes.
max_intervals applies separately to each band evaluation. A leaf with
reason budget has not been evaluated. Keep all unresolved leaves.

feasible_count bounds the number passing. minimum_total_nm bounds the
least total nominal film thickness if feasible. Its upper endpoint and
best are null without a passing stack. Both endpoints are null if all
candidates fail. leaves use inclusive zero-based choice indices.
Save the request with results to recover every candidate. No inference
about production yield follows. In tests/film_grid.py the synthetic
two-polarization 0–5 degree case classifies 15 of 74 as passing and
55 as failing. Four remain unresolved. The separate normal-incidence
Airy check finds 19 feasible with a 104 nm minimum.

固定层序和材料，按正面后背面的顺序指定组名，每组独立选择一个标称厚度，
同组跨层共用。逐带要求全谱角、共同倍率及各层独立加性误差下均满足功率和
制造范围。需要标称工况时显式包含。用放宽的独立厚度盒判整组通过，只有
包络完全错开或单候选有实际反例才按光学失败剔除。沿用 film_accept 的
数值假设。全局计数和最小总膜厚均给上下界，遇到预算不足保留未决叶，
索引从零开始含两端。无已通过设计时上界为空，全部排除时两端都为空。
示例为合成输入，不能据此估计良率。按上述命令或 tests/film_grid.py 复算。

### Material orders and cost / 层序与制造成本

Run `python -I -m os_photonics.workflow --example recipes | python -I -m os_photonics.workflow`.
`film_grid.recipes` accepts named sequences with different numbers of front and optional back
slots. Each slot selects one catalog material and one thickness group. Repeated groups share
thickness only. Each catalog layer supplies the optical model and bounds used by film_grid.
Bands apply to every sequence, so positional errors require equal lengths across sequences.
Counts refer to labelled assignments, including equivalent designs. Supply enough max_orders
and max_boxes for every order. Unused box budget rolls forward. The best cost is bounded
between the cheapest remaining leaf and cheapest passing corner, with null for absent bounds.
All rates are nonnegative. Costs use nominal thickness and supplied units, independent of
the realized deposition error. The example uses synthetic rates. See tests/film_recipes.py.

默认各候选层序按正面列表随后背面列表的顺序计费，实际工序可用下列选项。
每种材料首次使用收 setup，每层收 per_layer 加 per_nm 乘名义厚度，
相邻材料不同另收 change_cost，跨面也计。每组厚度在该层序内共享。
每种材料组合至少评估一盒，未决保留在成本下界和数量上界。
按命名工艺计数，等效膜系不合并。仅限所列离散组合，不推断报价或良率。

### Deposition order / 双面沉积路径

Use workflow --example routes or film_grid.route_example(). Optional deposition
specifies max_flips, flip_cost and a nested transitions map from material to
next material. A listed cost replaces the change charge, null forbids that
step. Otherwise different materials cost change_cost and repeats cost zero.
Start on either face without a flip. Each face grows from substrate outward,
reversing front only. Dynamic programming retains the cheapest prefix per
pair of layer counts, last face and flip count. It allows switching after any
layer, with shared setups across the job. Cost is independent of timing and
interruption history. Output deposition.indices references the concatenated
optical lists from zero. A null path excludes that order from overall feasibility
while its grid still reports optical and thickness results. Count designs once
regardless of path multiplicity. See tests/film_routes.py.

从基底向外沉积，正面倒序、背面顺序。任选起始面，逐层允许换面，
受 max_flips 限制，每次另收 flip_cost。transitions 按前后材料指定
替代费用，null 禁止该步。按两面进度、末面和翻面数保留最低成本。
返回正背拼接光学列表的零起点索引。无路径时仍保留光学及厚度判定，
总计按设计计一次。未考虑中断对膜质的影响、工时和实际机台数据。

### Shared chamber / 多片共批

Run the installed example with
`python -BI -m os_photonics.workflow --example batch_coating | python -BI -m os_photonics.workflow`.
Use `film_batch.solve(**film_batch.example())` for the same synthetic job.
Supply fixed [material, nominal nm] pairs in optical order on each face,
a bare substrate and film_grid bands for each plate. Reverse the front
chain for growth. Each run chooses at most capacity distinct plates with
identical next material and nominal thickness, masking all others. First
orientation is free. Serial flips and directed material changes precede
deposition. A transition overrides cost and time_s, null forbids it.
Default same-material change is free. No intentional idle or split layers.
Deadlines apply to each plate's last shot. Rates in nm/s follow
rate_nm_s × (1 + drift_per_s × chamber seconds) from time zero.
The controller times each shot at nominal rate, actual thickness integrates
the drifting rate. Reject nonpositive rates. Apply band process ranges
to these actual centers. Setup once per material, per_layer and nominal
per_nm once per run, per_s over all elapsed time. No yield or quote inference.

Count complete physically schedulable paths, including distinct masks.
Keep cheapest passing, failing and unresolved paths. max_states counts the
root and attempted extensions including rejected ones. Search is exponential.
Unfinished prefixes contribute nonnegative cost lower bounds. A null upper
bound means no verified pass yet. See tests/film_batch.py.

各片给定正背面光学顺序的材料与名义厚度、基底、截止秒数和验收波段。
正面倒序生长，可遮蔽其他片，同材同厚共批。初始面任选，换料和逐片翻面
串行，不插空等待或分层。按名义速率计时，积分从零时刻起线性漂移的速率，
按实际中心厚度复验。每材一次准备费，每炉一次层费和名义厚度费，另计
总工时。合成例最低 20.55，单片 27.95，非实机报价。按完整排程计数，
预算含根及被拒尝试。未搜完保留下界，上界为空表示尚无确认合格路径。

### Select recipes with synchronized witnesses / 配方与见证片联选

Run the installed two-step job outside the checkout.

~~~sh
python -I -m os_photonics.workflow --example witness_batch | python -I -m os_photonics.workflow
~~~

`film_batch.select(**film_batch.selection_example())` accepts chamber settings from
`solve` without plates. Each product replaces its two faces with a map of named
`recipes`, each containing front and back lists. Supply the same band requirements
across recipes (use common scale tolerances for variable lengths). A witness has
its own substrate, limits and `track=[product,face]`. Each coating run on that
face must include the witness front, consuming capacity. More generally
`solve(shared_faces=[[[plate,face],[other,side]]], ...)` ties identical face
lists in deposition order. All masks including rejected ones use the shared state
budget. The minimum spans all combinations. Unvisited combinations contribute
a conservative zero lower bound. Equal costs keep the first schedule.

`film_batch.validate` consumes the frozen best schedule. Each hypothesis scales
the integrated deposited thickness per material and predicts meter nm as
gain times thickness plus offset_nm. Standards use known reference_nm.
Other readings sum distinct zero-based layer indices in front then back optical
order. Only standards and tracked witnesses screen hypotheses by closed reading
intervals. Each survivor predicts every blind reading and repeats product band
checks. Keep failures even if a different hypothesis passes. No probability,
spatial transfer correction, continuous calibration guarantee or real quotation
is implied. Use source and kind for licensed local data. Example inputs are synthetic.

各成品的候选配方与掩膜、顺序共同枚举。见证片逐次跟随指定面，占用同一腔体容量。
预算截断仍给全局成本下界。合成例的标准片筛仪表增益，见证片筛材料速率，
成品读数只查留出残差，另算成品光学带宽。层号从零起，先前面后背面，按光学层序。
合成费用和离散假设不能推断真实报价或量产良率，未计片间空间差异。

### Instrument-constrained batches / 整机电流约束共批

Use `python -I -m os_photonics.workflow --example receiver_batch` in the same
pipeline as witness_batch. Optional `receivers` on a plate map names to
`film_accept.readout` arguments excluding stack. All channels see the same
deposited thickness vector at each schedule. Specify each channel's own
residual tolerances explicitly. Channel intervals are tested separately,
without assuming jointly attainable endpoints. A failed channel rejects
the schedule. Ambiguous bounds remain unresolved unless another test fails.
The nested grid counts still refer to manufacturing and power bands alone.
Recheck each product receiver under every surviving calibration, even on
blind mismatches. Coherent double-sided analyzed bins require coherence one
and zero matched attenuation. The synthetic 532 and 600 nm bins sample two
narrow neighborhoods only.

每片可声明多个检偏接收机，以谱角范围、光功率、响应度和电流范围约束排程。
逐个沉积方案、逐个保留标定假设重建双面膜厚，共用同一实际层序。
通道残余误差需逐项给定，不能把分通道区间端点当作同时可达。
示例只覆盖两个窄区间，未覆盖整个信号波段。

### Spatial transfer and line shape / 跨片转移和光谱仪线型

Run the installed standard-library workflow outside the checkout.

```sh
python -BI -m os_photonics.workflow --example mapped_batch | python -BI -m os_photonics.workflow
```

Call film_map.solve with a frozen film_batch.select best plan and the other
keywords from film_map.example(). For each plate and named site, positions_mm
lists chamber [x,y] coordinates after registration at **each layer**, front
then back in stack order. Include flips explicitly. Each material's fields
[a,b,c,r] multiplies the scheduled drifted thickness by
a+b x+c y+r(x²+y²) in mm coordinates. Inspect bounds_violations separately.
No interpolation between sites or extrapolated yield is implied.

For each finite hypothesis use gauge and meter [positive gain, additive zero]
in nm and power fraction respectively. Spectra use front incidence, local
plane waves, and the plate coherence settings. Each kernel_nm pair shifts
both vacuum wavelength edges by its signed offset and weights that interval
by its positive mass. Supply normalized masses and normalized incoherent
spot powers. Each shifted band uses film_accept.check bounds. A known
reference stack and tracked witness records can reject hypotheses. Partial
interval overlap stays unresolved and retained. The blind product spectra
and currents never select a schedule or hypothesis. current_A uses the named
receiver's own analyzed bins without spectrometer blur. design_status tests
the receiver specification separately from the held ammeter interval.
Save plan, source, permission, observations and raw acquisition files.

每片每点按前膜、背膜的光学层序逐层登记沉积时的腔内毫米坐标，翻面需另给坐标。
各材料用常数、横纵斜率及径向二次项调整排程厚度，另列超工艺界的点。
仪表增益和零点与离散线型共同筛选，谱线偏移单位 nm，光斑及谱线权重各自归一，
局部平面波功率非相干相加。标准片和见证片只排除确定不相容假设，区间交叠未决保留。
成品谱和电流独立判定。合成例两种面内分布均符合见证片，径向项预测的电流
满足设计下限却不符合电流留出。限所列点及谱窗，未含连续线翼、片间衍射、
完整信号带或实测良率。独立递推见 tests/film_batch_map.py。

Use workflow example mapped_beam or film_map.forecast(audit=..., plate=...,
channels=..., source=...) on the saved mapped_batch audit to change illumination
without refitting. Each analyzed receiver bin adds a site name. Its watts
already include the spatial weight. Unmapped sites contribute between zero
and full incident watts times peak responsivity, with no renormalization.
Interpret each retained hypothesis jointly across channels, including those
that failed a holdout. Use only trusted reports with their original plan.

可从已存 audit 离线重配各空间点的谱角偏振功率。每个分箱加 site，入射瓦数已含空间权重。
未登记位置按无源上限计入并单列瓦数，禁止把其余点重新归一。留出失败的假设照列，
按同一假设联合读取各通道。只用保有原排程的可信记录。

### Choose and replay a mapped witness probe / 面内补测与回填

Run workflow example mapped_probes before acquisition and mapped_followup
for a synthetic return. Use film_map.solve with training_only=true and omit
all blind rows. Register proposed witness sites in advance. film_map.probes
takes fresh witness observation IDs without limits, adding integer cost and
nonnegative halfwidth in instrument units. Closed prediction windows include
that error on both sides. A pair is separated if at least one chosen reading
has disjoint windows. Maximize the number of distinct separated pairs under
the budget then minimize cost. An interrupted search bounds the count using
the union of individually affordable remaining choices. Even equal bounds
can leave cost unresolved. Preserve the training report and design together.

Use film_map.update with the original reports and readings keyed by selected
ID, in the same units and of the same kind as training. It rechecks the search,
appends symmetric intervals, stores the acquisition source and permission and
refits the finite hypotheses. No authentication is provided. Preserve original
files separately. The example uses synthetic costs and observations. No
probability, calibration extrapolation or statistical independence is inferred.

预先登记见证位置，训练专用模式拒收成品留出。候选给整数费用和仪表单位的误差半宽。
预算内最大化可分假设对数，同数取最低费用。闭区间相交不算可分。受限搜索只界定
对数，费用可能未决。回填必须对应全部已选编号、同一数据类型，复算选择后再追加区间，
另存来源、许可与原始数据。合成例选择外点透射谱，0.8965 仅为模拟输入。

## Raw counts across mapped lots / 面内原始计数与跨批补采

    python -BI -m os_photonics.workflow --example raw_lots | python -BI -m os_photonics.workflow

Use film_acquisition.solve with UTF-8 CSV **text** (preserve newlines)
and a frozen plan per lot. Keep the inputs and returned raw text private.
Identify source, permission and kind (measured or synthetic). These are
caller declarations. Register each ID's conditions, face, spot weights,
wavelength bin in vacuum nm, angle, polarization and channel via the
film_map observation template without limits. Use the headers in example.
For R and T supply sample, full-scale reference and common dark in
counts with absolute errors. Evaluate (sample-dark)/(reference-dark)
at all box vertices. For current_A and thickness_nm supply value and
error only, leaving the last four fields empty. Each lot requires
standards and tracked witnesses. Use only independent product readings
for blind. Current is a direct calibrated measurement in A, separate
from spectrometer ratios. A readout bin uses incident W and A/W bounds.

Register zero-based deposition slots with chamber x,y and rectangular
halfwidths dx,dy in mm. Each layer uses its own flipped coordinates.
For a+b x+c y+r(x²+y²) include the stationary point on each axis.
Propagate independent layer envelopes through film_accept, including
receiver bins. Correlations lost between layers can widen predictions.
A bounds_violations row flags a possible manufacturing excursion.
Optional hypothesis slit_error=[shift_nm,tv,wing] broadens every kernel
lobe in wavelength, allows total variation tv in normalized weights
(error at most tv times the lobe/spot response span), and reserves up
to wing of total mass for unknown passive response [0,1]. Gain and
offset apply afterwards. These are conditional floating point bounds.

名字相同的假设表示同一个跨批情景。独立批次可如示例显式列笛卡尔积，
共用标定可只列允许的组合。先省略 followup_csv 和 blind_csv，按标准片
和见证片交集，在共用整数预算内最大化可区分的情景对数。报价 ID 全局唯一，
halfwidth 为归一化读数或膜厚的绝对误差。保存 registration，回填时作为
expected_registration 核对原计划与训练原文。摘要不能认证来源。实际误差
超过报价见 quote_overruns，原区分数仅适用于原报价。回填须覆盖所有入选项。
留出读数不参与选择。仅看顶层 after 和 predictions 判断跨批保留情景，
training 为分批初筛。区间相交只说明未排除，不能证明多行存在共同解。

tests/film_acquisition.py 的合成 A、B 两批用预算 7 选两处见证谱，
区分六对，回填后仅存 A 线性、B 含径向项。成品电流分别约 463.18–464.66
和 456.64–458.78 µA，均满足设计下限，仅 A 落入独立留出范围。
原始表中每个槽位须登记翻面后的中心及矩形半宽。误差按共同暗计数、
逐层连续空间极值、谱线偏移、权重总变差及未知翼部分开建模。
不能推断未登记面域、连续批次分布或真实良率。尚缺授权的配套实测数据。

### Adaptive lot yield / 跨批补采与缺测良率

    python -BI -m os_photonics.workflow --example lot_yield | python -BI -m os_photonics.workflow

Use film_yield.solve with the registered CSV formats of film_acquisition.
Keep the job and original UTF-8 strings locally. Identify the source, permission
and synthetic or measured kind. The digest covers the design, training,
conditions, priorities and costs. Save it as expected_registration on later calls.
Remove rounds and blind_csv for initial planning. Append one complete CSV per
selected probe to rounds, in order. The actual error replaces the quote for
inversion even on an overrun. Supply independent product readings in blind_csv
only for scoring. A disjoint reading can reject a prediction without retraining.

Each lot interpolates its two fields maps with one t in [0,1]. Give lots
the same axis name to share t, reversing endpoint order for negative correlation.
Each map gives [constant,x,y,r²] coefficients in inverse powers of mm for
the local thickness multiplier per material. divisions gives equal cell counts
by axis. The spectrometer has shared positive gain on dark-corrected ratios,
zero offset and three lobes at −width, 0, +width with weights ¼, ½, ¼.
width_nm bounds that spacing, not FWHM. Use width_cells subdivisions. The
Cartesian product allows up to 512 boxes. Thickness readings use a calibrated
nm gauge. Electrical limits apply directly to the registered receiver in A.

Within each box, the two endpoint quadratic extrema enclose the rectangular
footprint. Layer intervals relax correlations. Current calculations use 16
process subintervals, standard spectra use 16 spacing subintervals. Intersect
gain constraints from all reference and witness ratios. Surviving boxes are
outer approximations in floating point and may contain no feasible point.
At each round choose the affordable probe with highest summed unit weight
over pairs of boxes giving opposite resolved decisions and disjoint predicted
reading windows after quoted error. Break ties by cost then ID. This greedy
score depends on partitioning and has no statistical interpretation. Stop on
zero score even if some decisions remain unresolved.

Declare one distinct unit per evaluated part with registered spot weights,
receiver, inclusive limits_A and priority weight. Count pass and possible pass
jointly within each box before taking extrema. Add missing unmodelled units
only to the upper count and include them in the denominator. These bounds
apply to that roster and assumed illumination. They do not estimate future
yield or cover unknown spatial laws. See tests/film_yield.py.

先删除 rounds 与 blind_csv，保存 registration，回填时用 expected_registration
核对。每轮按选中的见证片编号追加一份完整 CSV，超报价仍按实际误差反演。
成品盲测只评分。材料面内二次场在两端图间连续变化，同轴名跨批共享坐标，
端图倒序可表示反向漂移。谱仪共用正增益，三瓣权重 1:2:1，width_nm 表示旁瓣
间隔的范围。每盒联立参考、见证及补测，再按成品相反判定的可分盒对加权选购。
层间相关性在盒内放宽，保留盒未证明有解。无正分可停止，未决仍保留。
合成两批先测 A 再测 B，三件中一件未建模，合格件数界由 0–3 到 1–3 再到
1–2。仅限登记光斑与名单，不推断全片或未来产线良率。

### Whole rectangular parts / 全片多指标验收

    python -BI -m os_photonics.workflow --example area_yield | python -BI -m os_photonics.workflow

Use film_yield.solve and the lot_yield training, provenance and freeze rules
above. For every unit replace spot, receiver and limits_A with these inputs.

* x_mm and y_mm are increasing edges covering the whole local rectangle.
  For each deposited slot in front then back order, frames contains a 2×3
  affine map from [x,y,1] to chamber mm. Include flips. Each transformed
  tile is enclosed by a chamber rectangle, including the corners.
* covered gives one boolean per tile in increasing y then increasing x
  (x fastest). False means the spatial model is unavailable. Its contribution
  ranges from zero to incident power times maximum responsivity for each
  passive analyzed bin. Report geometric missing area even in dark regions.
* metrics keys name plan receivers. Each specifies inclusive limits_A and
  nonnegative relative irradiance density in the same order. Multiply by
  area and normalize once across **all** tiles for each receiver. Its bins
  share that profile and sum incoherently. An entire unit passes only if
  every metric passes within that box. One failed metric rejects it. Count
  unregistered units separately via missing. Blind spot readings remain
  independent of these forecasts.

Optional positive integer horizon searches affordable quote subsets up to
that size, maximizing the weight of the union of separated conflict pairs.
Ties favor lower cost, fewer purchases then sorted IDs. Buy the highest
individual score in this portfolio (cost then ID for ties) and replan after
each CSV. Runtime grows combinatorially. This optimizes a finite subset score,
without a probability model for outcomes or a guarantee on future yield.

全片示例采用局部毫米网格，依次登记正背各层到腔体的仿射变换，翻面也须给出。
逐行先变 x。每指标按面积乘相对照度后在整片归一，谱角箱共享该分布，非相干求和。
未覆盖格按无源全范围计入电流，单列面积及各指标未覆盖瓦数。任一指标失败即该件
失败，全部通过才算通过。整件缺测另列。可用 horizon 枚举预算内组合，冲突盒对只计
一次，按最高单项分执行首项，收到实际观测再重算。组合数随深度增长。无连续最优或
概率保证。合成两批四件，A 通过，B 反射电流超限，C 缺 0.0768 mm² 未决，另缺一件。
两次补采后件数范围从 0–4 经 1–4 变为 1–3。见 tests/film_area.py。
