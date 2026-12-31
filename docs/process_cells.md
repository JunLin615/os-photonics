# Calibrated process films / 标定后的工艺盒膜系

Set both `export_table` and `export_process_boxes` on a process_lots
system before freezing the acquisition protocol. Use the same complete
study, including the raw acquisition files as strings, as in
[processcover](processcover.md). Example after defining study and rows
as in [the installed test](../tests/process_cells.py):

```python
from os_photonics import process_film, process_table

bundle = process_film.bind(study=study, system_id="new", films=[
    dict(device="part", samples=[dict(wavelength_nm=600, angle_deg=0,
                                      launch=launch)])], max_samples=16)
report = process_table.replay(bundle=bundle, rows=rows)
```

Pass the same keyword objects as JSON on stdin to
`python -BI -m os_photonics.process_film` and
`python -IS path/to/process_table.py` respectively. Only generation
needs Node. The default 4096 limit counts film samples summed across
devices and cells before field generation. It excludes the initial
process search and does not limit bytes. Treat bundles as private.
They contain the design, material alternatives, source information,
meter priors, calibration reports and acquisition digests. Retain
the original study for regeneration.

In data.evidence.models inspect shared_training and shared_joint
(per profile under profiles if present). Feasible witnesses give a
compatible calibration and training or joint lot boxes. A missing
witness supplies no calibration estimate. Selection uses training
only. Each data.cells entry links to this material by model id and
to its own fresh process box by zero-based index in base.models.
The meter constrains the material interpretation of measured power.
It supplies no phase. A fresh fabrication has independent thickness
errors. Never transfer the witness coupon thickness to it.

Point coordinates in order are scale, shared nm offsets, normalized
error axes and individual nm offsets in stack and layer order.
Each selected device uses front coatings between transparent media,
constant or tabulated indices for signed n,k shifts. See
[film conventions](processcover.md#generate-converter-tables-from-stacks--从膜系生成双侧离线表)
for local power bases, reference distances and launches. The four Jones
channels, actual simulated stack and layer loads at the requested launch
are in films. Replay may use new receiver paths, retaining only that
cell's power intervals. Stored loads always refer to the original launch.
For nonzero box widths, sample_decision uses center fields and cell power
intervals. Overall acceptance stays unresolved, even when every sample
passes. All simulations are conditional on the supplied models.

在锁定采集方案前给 process_lots 整机同时打开 export_table 和
export_process_boxes。上方两个调用分别生成、读出。也可用 JSON
经标准输入调用，读出只需标准库。默认预算在工艺搜索后、场计算前
限制所有盒与器件合计 4096 个谱角样本，不限字节。整档保留设计、
材料、标定参数、采集摘要和来源，应本地保存，并另存原始输入。

在 data.evidence.models 检查训练与联合标定可行点，多线型时逐个查看
profiles。没有可行点不代表已确定标定值。仅凭训练筛选材料。各盒
通过 model 对应材料，以 index 对应该模型从零计的独立新制程盒。
仪器只约束功率数据对应的材料，复相位来自模拟。见证片膜厚不移植到新品。
坐标依次为比例、公共厚度偏差（nm）、归一化误差轴和各器件逐层独立偏差（nm）。
支持透明两端之间的正面膜及常数或表格 n,k 偏移。films 给出中心膜系、
双侧四个复通道和原始入射对应的逐层吸收。离线可改光路并混合同盒功率区间，
原始层热量保持不变。盒有宽度时仅给中心模拟判定，整体验收保持未决。

Run `python -BI tests/process_cells.py` after installation. Synthetic CSV
references give gain 1000 and dark 20 counts at fixed drift 3 counts/s.
Independent Airy amplitudes on both sides yield heat fraction
1 − |r+t|² under equal in-phase illumination. Across 16 cell centers
the standalone readout gives 55.58–79.81 µA at 0.7 A/W under 1 mW.
合成原始计数，独立 Airy 复幅核对同相双侧吸收及离线电流，非实测。

## Continuous manufacturing cells / 连续制程盒

For optical decisions across **every** thickness and complex-index value in
each cell, use `process_film.bind(..., enclose=True)` and the same replay
call. Check `scope == "continuous"` and per-cell decision. The default
center-only interface above remains available. The new process-films-2
format stores process_radii per sample in converter order (front R,T
then rear R,T). These are absolute complex operator-norm errors. Use
the complete bundle for replay. Copying the matrices alone discards
the radii. Calibration-budget diagnostics require midpoint mode.

Thickness radii add scale, shared and independent contributions.
A complex index disk gives a permittivity disk of radius e. For axial
index q, sum the absolute square-root series to bound its shift by
e / (|q| + sqrt(|q|² − e)). Require positive real index and nonnegative
extinction at the requested wavelengths across the cell. Passive
propagation bounds the change in exp(i phase) by the complex phase
change. Propagate disks through interface admittances and the round-trip
reflection and transmission recursion in both directions. Take the larger
of s,p deviations per block, including the nominal discrepancy with the
stored amplitudes. A disk reaching cutoff or an unresolved denominator
falls back to radius 2 from passivity. The physical stack is passive for
every parameter combination. Arbitrary independent perturbations inside
the disks need not be passive. The reader bounds the physical subset.
This calculation uses ordinary floating point. It can overestimate
correlated errors and excludes model discrepancy and rounding error.
Stored layer loads describe the original launch only.

调用 bind 时加 enclose=True，离线按原方式读出。检查 scope 为 continuous
和逐盒 decision。每一谱角样本按正面 R、T、背面 R、T 顺序保存复幅
算子范数误差，单独复制中心矩阵会丢失误差。厚度汇总比例、公差轴和
独立偏差，复折射率以圆盘经轴向波数、导纳、传播和双向递推传递。
要求采样处整盒 n 正、k 非负，利用无源性在截止或分母无法界定时退回
半径 2。只考虑实际无源膜系，圆盘内任意独立扰动未必无源。
普通浮点，相关项可能放宽结果，未计舍入和模型误差。逐层热量仍限
原始入射。标定预算诊断请使用默认中心模式。

The same installed test checks 256 cell-corner combinations by Airy
summation. A 100 µA ceiling remains unresolved. Independent oblique
two-film characteristic matrices check s,p from both sides at 39°
front incidence with ±0.05 nm offsets, giving block radii below 0.00161.
同一安装测试核对 256 个盒角组合和异介质双层膜斜入射双侧特征矩阵。
100 µA 上限未决，±0.05 nm 的斜入射算例四块半径均小于 0.00161。

### Layer load limits / 逐层吸收范围

With enclose=True each launched sample also has loads[].layer_ranges_W
in physical front-to-rear order. For each mutually incoherent mode and
polarization, propagate the two input waves through both recursions,
combining the complex fields at each layer entrance before bounding
power. The phase error over a full traversal bounds every partial one.
Bound the RMS error on z/d in [0,1] using the triangle inequality for
the two electric waves, including the varying longitudinal factor h/q
for p. Recover the central RMS from integrated absorption and apply the
bounds on 4π n k d / wavelength to the squared RMS interval. Sum the
weighted mode powers. A failed denominator estimate falls back to the
full incident power for each lossy layer. These are individual intervals.
Their independent maxima need not occur together.

开启 enclose 后，原始入射各有按正背顺序排列的 layer_ranges_W。
先逐偏振、逐相干态合并双侧场，整层相位误差约束任意部分传播，
沿归一化层深估计电场均方根误差，p 偏振含纵向分量。
中心值由吸收积分恢复，平方后乘耗散因子范围并按模态加权求和。
分母无法界定时有损层退回总入射功率上限。各层最大值未必同时取得。

In tests/process_cells.py, nine independent two-layer transfer and flux
calculations at 39° with partial coherence fall inside 54.038–54.744
and 200.869–202.959 µW (rounded) for 1 mW combined power.
合成部分相干双侧入射，九组膜厚以独立特征矩阵和面间净通量核对。

### Change the incident fields offline / 离线更换入射场

Set `heat_basis=True` on a selected **film** in bind and enable enclose.
A sample may omit launch. Each selected sample consumes nine budget
units (one ordinary sample plus eight additional probes). Use

```python
loads = process_table.reheat(bundle=bundle, illuminations=[
    dict(device="part", sample_index=0, launch=launch)])
```

The same JSON works with the standalone reader. Select exact exported
samples by zero-based index. Use the front and matched rear Jones
vectors at their stored planes and the original coherence convention.
Entries add incoherently by device. Combine mutually coherent beams
into a single launch first. Read cells[].loads by device for center
layer_W and layer_ranges_W. The result describes absorbed power only.
Check the transfer status before using a prediction.

For each s,p and each layer, a Hermitian form in the two input amplitudes
describes dissipation. Unit front, unit rear, equal in-phase and equal
quadrature (rear leads by π/2) probes determine it. For x,y at the
front and rear, z = conj(x) μ y, weight the four probes by
|x|² − Re z − Im z, |y|² − Re z − Im z, 2 Re z and 2 Im z.
Signed interval sums can be wider than solving a known launch directly.

在 bind 中打开 enclose，选定膜系条目加 heat_basis=True，每个样本
占九份预算，可省略原入射。上方调用也可按 JSON 传给独立读出器。
依原参考面、偏振和相干度约定，按从零开始的样本编号指定新入射。
多条按器件非相干相加，相干光先合并成一条。逐盒按器件读取中心值
和各层区间，另查迁移状态。对每一偏振，用正入、背入、等功率同相、
等功率背面超前 π/2 四次模拟恢复双侧耗散二次型。有符号区间相加
可能比直接求解更宽。tests/process_cells.py 在无原始入射的导出档上
用标准库独立读出 0.4 和 0.6 mW 两条部分相干照明，复现上例
54.390、201.912 µW。The same test recovers both original center loads
with only the standard library and two new 0.4 and 0.6 mW entries.

For a completed raw study, pass conditioning="joint" or
conditioning="before_followup" in bind as in process_lots.posterior.
Both replay and reheat return the same conditioning label and evidence
digests. The default uses training material selection. Check with
`python -BI tests/process_posterior.py`.
原始研究结束后可在 bind 指定联合或补测前筛选，默认仍按训练筛选。
离线光路与热量结果均保留后验阶段、保留材料和对应证据摘要。

### Finite coherent plates / 有限厚相干基板

For process_film.solve or bind, supply substrate_thickness_nm,
coherence=1, substrate_n, optional exit_n (default 1) and
back_layers ordered from plate to exit. The process stack uses
method="taylor". Its axes, offsets and index shifts count front then
rear coatings only. Use substrate_error=dict(axis="run",delta_nm=-.6)
on the device to link thickness to a normalized error axis. Coating
scale never multiplies substrate thickness. The exported stack and
all heat vectors include the substrate at zero-based substrate_index.
The exterior rear port is now in the exit medium. The stack coherence
describes internal round trips, independent of launch coherence.
For partial round-trip coherence use the power table or the explicit joint law below.
With alpha_power_m_inv ≥ 0 the substrate is a matched attenuating
path with real propagating index. Multiply each traversal amplitude
by exp(−α d n/(2 q)), q = sqrt(n²−h²), h the transverse index, d
in metres. The stored matched array records substrate index in the
layer list, attenuation per metre and extra one-way phase (zero here).
Keep the interface admittance unchanged. Sum both directional losses
inside the spacer and integrate the coherent field within each coating.
Temperature and dimension intervals also affect the refracted path
length. Hold α fixed and use zero dk_K_inv for this substrate.

solve 和 bind 可处理有限厚相干基板，参数见上。背膜由基板向出口
排列。工艺误差依次编号正背膜，基板厚度仅用独立指定的有符号轴系数，
不乘镀膜比例。导出膜系和层热向量均在从零起的 substrate_index
处插入基板，背端口在出口介质。往返相干度与双侧入射的相干度分开。
部分相干往返用功率表或下述联合相位分布。可用 alpha_power_m_inv 指定沿折射光线的
匹配功率衰减，保持界面导纳，双向体损耗相加，膜内保留干涉。
基板须为实折射率且全盒可传播，热态允许改变折射率和厚度，固定衰减系数。

Run python -BI tests/process_attenuation.py. Against the independent
backside kernel, synthetic 120 µm glass at 36° and α = 2000 m⁻¹ absorbs
147.929 and 174.929 µW in the substrate for 1 mW s and p launches.
A separate bilateral process case gives 0.17338–0.17389 K substrate rise.
合成独立功率核对照，另测双侧部分相干入射、工艺区间及热态接收。

python -BI tests/process_faces.py compares both s,p ports at 36°
with independent characteristic matrices over two process cells.
For the synthetic 120 µm plate, a 1 mW two-sided launch gives rear
coating loads of 65.788 and 64.105 µW at their centers.
合成双侧照明和独立特征矩阵对照，非实测。

### Shared phase states / 共享单程相位

For a plate named part with coherence=.4 use e.g.

~~~python
from math import pi
states = [dict(weight=7,one_way_rad=dict(part=0)),
          dict(weight=3,one_way_rad=dict(part=pi/2))]
bundle = process_film.bind(study=study,system_id="fresh",films=films,
                           enclose=True,phase_states=states)
~~~

Each positive-weight state sets an additional one-way phase in radians
for every selected partial plate. Normalize weights together. Keep
each realization fixed across both directions, all samples, all returns
and all visits. Supply joint states across devices to describe correlation.
Require the weighted first round-trip moment E exp(2iφ) to match the
declared coherence within 1e−12. Higher moments and bilateral interference
depend on the supplied law. The original process power calculation uses a
wrapped Cauchy model with different higher moments. Keep its material and
process domain, discard those powers and supply path rows for replay.
The process-films-3 bundle stores separate states. Count them in both
cold and thermal budgets. Average powers before detector limits, contrast
and thermal feedback, assuming phase mixing fast relative to thermal and
detector response. No continuous phase quadrature error bound is implied.

显式给每个部分相干基板的单程附加相位，各片可相关。正反传播、多次
过片及各采样点共用同一状态。往返一阶矩必须与 coherence 一致，
高阶矩由离散分布确定。原功率表的圆周柯西模型仅用于原研究，整机
按新分布重算。各状态先算功率再加权，共用温度，适用于快速相位混合。
未包含连续分布离散化误差。

Run python -BI tests/process_phase_states.py. Independent two-face
scattering with repeated transmission gives 228.397 and 228.365 µW
at two process centers. Bilateral heating gives 0.17830–0.17885 K
in the spacer. 合成两面独立散射复算，另核离线热态回读。

### Continuous joint phase / 连续联合相位

Use phase_law in place of phase_states. For a synthetic partial plate
with coherence set to 0.4 sin(0.08)/0.08 use

~~~python
law = [dict(weight=w,one_way_rad=dict(part=x),axes_rad=[dict(part=.04)],bins=[8])
       for w,x in ((7,0),(3,pi/2))]
bundle = process_film.bind(study=study,system_id="fresh", films=films,
                           enclose=True,phase_law=law)
~~~

Each mixture component adds signed axis coefficients times independent
uniform coordinates on [−1,1] to its one-way offsets. Name every partial
plate on each axis, including zero coefficients. All plates share these
coordinates. Validate the analytic moment exp(2i offset) times the product
of sinc(2 coefficient), with sinc(x) = sin(x)/x. The tensor grid has
product(bins) equal masses in that component. Midpoints give approximate
central powers. Each plate's extra propagation factor carries a disk of
radius 2 sin(min(π, sum of absolute coefficients divided individually by
bin count)/2), recorded as matched[3]. Weighted bounds therefore include
within-bin variation in both scattering and layer dissipation at every
thermal step. Correlations within each bin are relaxed. Coarse bins can
give unresolved decisions. Refine bins within both sample budgets.
By default additive offsets are common to all spectral and angle samples.

每个混合分量由若干独立均匀坐标驱动，各片共享坐标，带符号的系数
控制相关性。按解析往返矩核对相干度。各格中点给近似中心值，单程
传播因子的弦长界包围格内变化，随吸收与散射进入每轮热反馈和门限。
默认同片各波长角度的附加相位相同。格内相关性放宽可能导致未决，可在
冷态、热态预算内增加分格数。

Run python -BI tests/process_phase_law.py. Dense independent repeated
transmission integration gives 228.364 µW within 215.726–241.363 µW
for the first process center. 合成双程独立积分，首盒基板温升
0.17629–0.18085 K。

### Dispersive phase drivers / 谱角共用相位驱动

Add phase_profiles to bind with phase_law. For each affected plate
give source and samples in film sample order. Each record has scale
and coherence. Multiply that plate's offset and every signed axis by
scale before computing its midpoint and chord bound. Check the analytic
first round-trip moment against the sample coherence. The unscaled law
must still match the stack coherence. All samples share mixture indices
and uniform coordinates. For a common optical path fluctuation one
can use the ratio of longitudinal wave numbers to a reference ray.
The supplied sensitivities stay fixed during heating. This integrates
continuous phase fluctuations on a discrete spectral and angular grid.

在 bind 另给 phase_profiles，按器件列来源与逐采样比例、相干度。
同一潜在坐标下按比例缩放单程偏置与各轴，再求弦长界并核对解析矩。
可按纵向波数与参考光之比描述共用光程扰动。热态固定比例，波长
和角度仍离散采样。

Run python -BI tests/process_phase_profiles.py. Synthetic 600 nm at 36°
and 550 nm at 15° yield 0.33367–0.34254 K substrate rise in the first
cell. The second ray reproduces its standalone scaled run. 合成双光线
共热，另核第二光线独立缩放结果。

### Follow optical paths offline / 沿整机路径离线累计层热

With heat_basis on every visited device, pass the same Jones paths
as a replay power row to process_table.trace(bundle=bundle, paths=paths)
or use the same JSON with the standalone reader. Give exact converter
samples and omit detector, absorb and power-only steps. Missing samples
raise an error. For each cell read loads by device and outputs in path
order. Each step deposits heat before following its chosen R or T
output. Discard the other output. Paths and separate visits add
incoherently. Do not duplicate shared prefixes by listing both branches.
Only the initial step can have two mutually coherent inputs. There
is no coherent return between devices in ordinary step lists. For a
linear cavity use the separate path configuration below.

For each coherence mode, take the first column of the accumulated
Jones product after the basis turn, together with the opposite input
if present. Apply the eight heat probes in physical front/rear order.
The square root of each passive layer loss is a seminorm bounded by
the incident field norm. Widen its interval by the upstream field
error before squaring. These bounds cover the same continuous cells
as replay. No temperatures or instrument response are assumed.

每个经过的器件都打开 heat_basis，把整机功率行的 Jones paths 传给
上方函数或标准库脚本。仅用精确采样的复通道，去掉探测器、absorb
和纯功率节点。缺采样时报错。逐盒按器件读取 loads，按路径顺序
读取 outputs。每站先计入吸收，再沿指定 R 或 T 出射，另一支舍弃。
不同路径和各次经过非相干相加，勿将共用前段按两个分支重复列入。
只在第一站支持相干双入射，不含器件之间的相干腔。以基旋转后的
累积场按实际正背方向计算八探针二次型，用上游场误差放宽每层吸收
的平方根区间后再平方。范围覆盖连续制程盒，不含温度与仪器响应。

Run python -BI tests/process_routes.py. Synthetic 1 mW partial coherence,
X transmission, 90° turn, Y rear reflection and X rear transmission
give 62.850 and 71.050 µW absorbed and 28.318 µW out at the center.
Independent Airy sums check the center and both thickness endpoints.
合成光路以独立 Airy 公式核对中心与厚度端点，读出仅需标准库。

### Steady thermo-optic feedback / 稳态热光反馈

Use the cold enclose=True bundle, even without heat_basis. As in
[tests/process_feedback.py](../tests/process_feedback.py), call

    from os_photonics import process_feedback
    report = process_feedback.solve(bundle=bundle, paths=paths, rows=rows,
        layers=laws, response_K_W=matrix, source="synthetic", steps=7)

or pass the same keywords as JSON to python -BI -m os_photonics.process_feedback.
List all heat-generating paths using trace conventions. Each receiver
row uses replay paths (current or power). The rows observe the device,
they do not add extra heat. In layers give one record per exported layer,
including each finite substrate, with device, zero-based layer,
positive max_rise_K and optional signed dn_K_inv, dk_K_inv and
expansion_K_inv (default zero). Use constant or tabulated indices for
shifts. The nonnegative square matrix follows that same order. Each
row maps layer watts to one mean temperature rise above the cold state.
Supply the response and source for the actual heat distribution,
contacts, illuminated areas and boundary conditions. Assume constant
thermal conductances, local uniform temperatures, linear index changes,
d(T)=d(cold) times (1+expansion times rise) and fixed exterior distances
relative to moving faces. No beam steering or stress feedback.

Each cell starts at [0,max_rise_K] per layer. Enclose the integrated
heating map using process and thermal radii together. For each continuous
physical model, mapping this compact box into itself implies existence
of a fixed point. Intersect with successive image boxes, retaining
all fixed points in the original domain. Inspect history for the
evaluated rise_K and resulting image_K in each step. Failure to show
initial inclusion leaves the result unresolved. There is no uniqueness,
stability or out-of-domain claim. Calculations exclude rounding and
thermal model errors. Budget max_samples (default 4096) counts nine
units per exported sample per cell per requested step.

Check status and acceptance separately. With status enclosed, inspect
receiver or use its companion bundle offline. Its matrices are at the
last evaluated box center, which need not be an equilibrium. Use the
ranges. The hot bundle removes cold power-only channels. Offline calls
label thermal_state and thermal_sha256. They keep the heating paths
fixed, so rerun from cold if heating changes.

以上入口用冷态连续盒、实际热源路径和独立观测行。每层含有限基板
按器件名、从零起的层号、有效温升上限和可选热光、消光、膨胀斜率
列一次。按相同顺序给非负 K/W 矩阵及来源，每行把分层瓦数映射到
一个平均温升。矩阵须符合实际光斑、热分布、接触和边界。假定热导
不变，温度分层均匀，折射率和厚度线性变化，参考面相对表面距离
不变，不含热偏转、应力、舍入或热模型误差。

每盒用全温升域启动，验证连续热映射回到该域，随后与各步像相交，
保留域内全部稳态。不证明唯一性、稳定性或域外情况。初次包含
未证实时保持未决。默认 4096 预算按每盒每个谱角每步九份计算。
分别查 status、acceptance 及 history。热态离线表删除冷态功率通道，
中心不一定在稳态，应使用区间。更换加热路径须从冷态重算。

Synthetic independent Airy iteration gives rises of 2.504 and 2.243 K,
moving the current from 372.106 to 369.660 µA. A shared ±0.01 nm
manufacturing error gives an outer interval of 369.292–370.029 µA
(rounded) and leaves the narrow window unresolved. A 0.5 K model
domain fails inclusion. 合成双片串联与独立 Airy 迭代对照，非实测。

### Depth-dependent thermal optics / 层内热光反馈

Pass depth_fractions={"X":[[.4,.6],[1]]} to process_feedback.solve
to split the first coating of a two-layer device into 40% and 60%
slices. For each listed device supply positive fractions summing to
one per original layer in front-to-rear order. Omitted devices remain
intact. Include finite substrates. Keep a matched attenuation or phase
segment whole. Use expanded indices (0,1,2 in this example) for laws,
thermal inputs and returned hot loads. For a continuous material set
the new internal contact to zero and repeat its conductivity. Align
the slice topology across laterally connected devices.

Each slice inherits the parent's cold index and proportional thickness
including fabrication error. At every iteration solve the stratified
optical problem with slice mean temperatures, including internal
reflections and separate absorption, index shifts and expansion.
Subdividing adds optical and thermal layers without adding process
coordinates or sample calls. An enclosure applies to that discretization.
It excludes the residual error of replacing a continuous gradient by steps.

上例把第一层分为两段，未列器件不变。按原层号含基板给正比例，
每层之和为一，匹配衰减或附加相位段保持整段。热定律、热柱、
矩阵和热态输出均用展开后的层号。连续材料新增接触热阻为零，
横向邻接时分层应对齐。各段继承同一冷态工艺，厚度误差按比例
分配。每轮依各段温升更新复折射率和厚度，重算内反射与分段吸收。
包围仅针对该分层模型，未计连续温度梯度离散误差。

Run python -BI tests/process_strata.py. The synthetic sliced film
reproduces the explicit three-layer calculation, including first-device
rises of 0.94926 and 0.83315 K in its two absorbing slices and a
371.006 µA receiver current. 另核分层后匹配基板的层号与发热。

### Physical thermal columns / 分层热柱

In process_feedback.solve replace response_K_W by a columns mapping.
For example, for two layers on device X, use

    columns = {"X": dict(area_m2=1e-10, conductivity_W_mK=[1.,2.],
        contacts_K_W=[2000], front_K_W=None, rear_K_W=10000)}

Give one independent column per exported device. Use front-to-rear
order including the finite substrate, one positive thermal conductivity
per layer and one nonnegative contact resistance per internal interface.
Each exterior resistance to the common bath is zero for an isothermal
face or None for insulation. Provide at least one sink. Keep source
for provenance. Assume constant cross section, full-area lateral
uniformity and insulated edges. At each iteration, include process
and thermal thickness changes in each layer resistance d/(k area).
The default profile="arbitrary" allows any nonnegative distribution
in depth within each layer. Use profile="uniform" only for a uniform
volumetric heating model. Both feed layer **means** into the optics.

For two sinks and total resistance L, the Green function between
resistance coordinates x and y is min(x,y) times (L−max(x,y)) / L.
Average over receiver depth. For distinct layers the numerator is
linear in source depth. Within the same layer of resistance r with
external resistances a,b, its maximum occurs at normalized depth
(b+r/2)/(a+b+r), minimum at a face. The uniform-source average is
ab+(a+b)r/3+r²/12. Bound nonnegative numerator terms and denominator
separately. For an insulated rear the Green function reduces to
min(x,y) measured from the sink. Two scans accumulate weighted sources
without assembling a dense thermal matrix.

在 solve 中改用上方 columns，逐器件给出独立等截面热柱，侧面绝热、
横向均匀。按正背顺序含基板给正热导率和各层间非负接触热阻。
两端到同一热浴的热阻为零表示恒温，None 表示绝热，至少一端散热。
保留 source 标注来源。每步把制程和热膨胀后的厚度范围带入热阻。
默认涵盖任意非负层内深度分布，只有均匀体热源才用 uniform。
用电阻坐标下的格林函数积分求层平均温升，异层源取两端范围，
同层源计入二次函数内部极值，双向扫描累加。光学反馈使用各层
平均温度，不含层内折射率梯度或横向热扩散。

Run tests/process_columns.py with NumPy and tests/process_feedback.py.
Independent 120-cell finite volumes check four boundary pairs, uniform
heating (within 0.0002 K) and five source placements. In the synthetic
optical cascade, active film mean rises span 0.845–0.877 K and
1.208–1.257 K (rounded), including the ±0.01 nm process offset.
合成对照含四组边界、均匀体热源和五组不同热源位置。

### Split heating paths / 分支光路共用热源

For process_table.trace and the heating paths in process_feedback.solve,
replace steps in a launch by branches, a list of complete step lists.
For example, with step dictionaries xr, xt for the same X input and
yr, yt for Y, use branches=[[xr],[xt,yr],[xt,yt]]. Supply launch
watts once. A common incident visit contributes heat once including
the splitting film. Each fork needs matching incident device, side,
ray and turn with complementary R,T choices. Output order follows
launch then branch order. To score detectors keep separate ordinary
steps in receiver rows. Unlisted exits leave the calculation. No coherent
recombination, back-coupled cavity or additional splitting on one exit.

同一次入射的多个末端用 branches，每项列完整路径，入射功率只给一次。
首次分叉要求同一入射器件、侧别、光线和转角，取互补反透输出。
分光膜与共用前段仅计一次吸收。不同入射项仍独立累加。探测行继续
分别用 steps，不计相干合束和腔反馈。运行 python -BI tests/process_branches.py
检查两个器件、三次访问、四个出口及热反馈输入的功率守恒。

### Uncertain beam mixtures / 连续照明混合

Pass illumination_vertices=[paths_A,paths_B,...] instead of paths to
process_feedback.solve. Set rows=[rows_A,rows_B,...] in matching order,
changing only detector paths. Each vertex is a full source scenario in
watts. The same nonnegative fractions summing to one mix the heating
and readout scenarios incoherently. At each trial temperature box the
thermal response is linear in launch powers for a fixed physical state.
Take extrema **after** applying thermal couplings, then iterate one common
box over every mixture. Interpolating hot endpoint solutions is unsafe.
max_samples counts optical solves, not downstream route evaluations.

Use process_table.mixture(bundle=hot,rows=rows) or JSON keys bundle and
mixture_rows in the standalone reader. Inspect vertices for per-port
coverage, contrast and linearity. The receiver is accepted only if every
vertex passes on the common box. A failed vertex alone cannot exclude
interior mixtures. The box may lose correlations. For different heating
profiles restart at the cold bundle. Exports retain independent snapshots
when the study and thermal input dictionaries change.

每个顶点给出整套入射和对应探测行，探测定义保持相同，仅路径可变。
用同一组非负、和为一的比例混合各组功率。先在共同温区内计算各顶点
热响应再取包络，逐步收紧。不能直接插值端点热态。离线接收给出逐顶点
证据，若各端点分别超出相反的限值，内部仍可能通过，保留未决。
运行 python -BI tests/process_illumination.py，独立 Airy 迭代检查 41 组
分光比例。合成电流包络约 485.824–531.465 µA。无相干合束或实测。

### Lateral thermal diffusion / 横向热扩散

In process_feedback.solve use one registered device per illuminated
or unilluminated patch, with columns as above, and add e.g.

~~~python
lateral = [dict(devices=["X","Y"],half_widths_m=[.5e-6,.5e-6],
                length_m=1e-4,contact_m2K_W=1e-8)]
~~~

This selects a layer-center finite volume model for **all** patches.
Omit profile. Each patch has one temperature and one integrated source
per layer. Axial neighbors connect through both half layers and the
contact. A bath connects through one half layer and the exterior
resistance. Only one sink per connected component is necessary.
List each neighboring pair once, with distances from centers to the
common face, its in-plane length and area-specific thermal resistance.
Layer j connects to layer j through area length times the smaller
local thickness. Divide this area by the sum of the two distance/k
terms and the contact resistance to get W/K. Use conformal layer
coordinates, fixed lateral dimensions and insulated unlisted edges.
The caller registers footprints and optical spot powers. No edge
diffraction, sloped interfaces or subcell error estimate is included.

Eliminate each thermal node with nonnegative conductances g. Move
its source to neighbors with fractions gᵢ/Σg and add pair conductances
gᵢgⱼ/Σg. Bound each fraction with its own conductance at one endpoint
and the others at the opposite endpoint. Back substitute using the same
fractions. Geometry intervals include expansion. Set max_star_updates
(default 100000) to cap pair updates per network evaluation. Inspect
diffusion on the final cell or each illumination vertex. Each edge
lists layer-law indices, signed flow_W from first to second and the
temperature gradient_K_m along that direction. Inspect status before
interpreting any final image as a steady enclosure.

每片横向区域单独登记器件和热柱。指定 lateral 后全部改用层中心
有限体积，省略 profile。法向串联两侧半层热阻及接触热阻，横向按
同层两侧中心至界面距离、共享边长、较薄层厚度及面接触热阻传热。
各连通分量至少有一个热沉。未列边绝热，横向尺寸固定，调用方负责
足迹与入射功率配准。输出按层参数编号，热流从前一片到后一片为正，
梯度沿同方向。限额计每次热网络消元的邻居对更新数。不含网格误差、
倾斜界面或边缘衍射。

Run python -BI tests/process_lateral.py. With only X heated and only
Y sunk, independent dense balances and Airy iteration at nominal
thickness give 2.58901 and 0.748215 K in the first layers and a
703.667 µW weak-probe equivalent transmission for 1 mW normalization.
合成双区独立矩阵与光学迭代对照，另核厚度区间两端、断热及预算。

### Spatial balance errors / 空间热平衡误差

With lateral, supply spatial_residual_W in layer-law order, e.g.
[0,1e-5,0,0] for the two-patch case. For the projected target rise
vector u, grounded network G and power p, bound |Gu−p| componentwise
over all retained geometries, trial temperatures and illuminations.
Record the basis in source. Assume passive heating with nonnegative
target rises. The solver does not infer a bound from a mesh comparison.
A second elimination on these nonnegative watt bounds shares the
max_star_updates budget with the first. Because the inverse of G is
nonnegative, this encloses the absolute temperature corrections.
Inspect diffusion.spatial_error_K for this contribution at the final
evaluation. It widens the thermal image before every intersection and
therefore enters the hot optical limits. Flow and gradient intervals
still refer to the discrete links. Provide independent evidence for
subcell optical effects or continuum flux accuracy.

按热定律顺序提供每节点空间离散残差绝对上界（瓦），须覆盖全部
工艺盒、温升域和照明，并在 source 中记录依据。假定被动加热，
目标温升非负。热网逆矩阵非负，第二次消元将残差上界映射为温升
误差，两次共用更新预算。每轮扩大热映射再求交，误差进入热态
验收。未自动估计残差，热流与梯度仍为离散边量。

Run python -BI tests/process_residual.py. Independent dense balances
check both signs. A synthetic 10 µW defect allowance widens the
neighbor response from 703.383–703.951 to 702.456–704.879 µW, changing
a narrow acceptance from pass to unresolved. 合成邻区探测由通过转未决。

### Coherent return chains / 片间相干回耦

For process_table.trace, replay and process_feedback.solve use e.g.

~~~python
ray = dict(wavelength_nm=600,angle_deg=0,polarization="jones")
link = dict(amplitude=[0,1],forward_deg=0,reverse_deg=0)
path = dict(power_W=.001,jones=[[1,0],[0,0]],
            steps=[dict(channel=d+".front.R",ray=ray) for d in "XY"],
            cavity=dict(output="T",links=[link]))
~~~

Supply a single Jones input. Each step identifies the upstream
reflection channel of a paired device and its local incident ray.
The reader finds both sides and both transmissions. Between successive
registered reference planes specify the complex one-way amplitude
[real,imag] common to both directions and the two local basis rotations.
Use a passive link, no other incident paths or branches in that launch.
Link loss escapes the modeled devices. The caller matches spatial modes.
Choose R at the entrance or T at the exit for a detector. In heating
lists include the chain once regardless of output. Both selections
generate identical loads. Only a linear chain is modeled.

Starting at the exit, let L map downstream outgoing fields back to
the same port. With rear reflection B and forward transmission T,
the outgoing map is (I−BL)⁻¹T. Pass the effective reflection upstream
and then evaluate both incident fields per device with the original
bilateral heat basis. Internal powers can exceed launch power.
Bound the inverse perturbation by r/[s(s−r)] where r bounds the
loop error and s is the nominal smallest singular value of I−BL.
If s≤r, the detector path is uncovered, trace raises ArithmeticError
and the thermal calculation reports unresolved.

逐片给上游侧反射通道及局部光线，各段给参考面之间的单程复幅和
正反转角。单侧琼斯输入，末端选 R 或 T，加热列表只列一次，逐片按
双向入射总场计算热量。相邻片之间全阶相干回波可使内功率超过入射
功率。逆矩阵未能包围时，探测列作未覆盖，单独 trace 抛算术异常，
整机热态保留未决。仅处理串联片，段内损失不计入片热。

Run python -BI tests/process_cavity.py. At one synthetic gap phase,
independent Airy summation gives 142.032 µW return, 691.492 µW
transmission and 56.217 plus 110.259 µW film losses at 1 mW.
合成对照另核偏振转角、加工区间两端和热态逆矩阵未决。

### Coherent multiport interconnect / 多端相干回耦

For general branching use cavity=dict(matrix=P, output=0) on the
same Jones paths. Each step names the near reflection channel of
one distinct optical mode. Order the internal ports as near then
far for each step, then append one or more external ports. Within
each port use s,p order. P is square with complex entries [real,imag].
Its columns receive outgoing film fields followed by incident
external fields. Its rows return incident film fields followed by
outgoing external fields. Drive only the first external port and
select an external output by zero-based index. Include the network
only once for heating, even when observing several outputs.
For simultaneous coherent drives encode the input splitter in P.

Use power waves at the registered planes. Supply all propagation
phases, polarization rotations and couplers in P. The joint matrix
must be passive. Missing power leaves the modeled devices. The
caller registers modes and provides an exact matrix per sampled
wavelength. For film scattering S and incident fields x, solve
x = Pii S x + Pie u by eliminating one two-polarization block at
a time. Recover both incident fields for each layer loss by back
substitution. Any failed pivot enclosure follows the chain's
unresolved policy. Cost can grow cubically in port count.

每步代表独立空间模式的近、远两个端口，末尾追加外部端口，每端按
s,p 排序。矩阵列接收各膜出射和外部入射，行给各膜入射和外部出射。
外部首端驱动，output 从零指定外部输出。相干多路入射用矩阵分流，
同一网络只计一次热。矩阵须联合无源，按采样波长给出参考面间的
传播相位、偏振和耦合，未计连接损耗发热或矩阵误差。逐端分块消元
并回代求双侧入射，逆未包围沿用串联未决处理。

Run python -BI tests/process_mesh.py with NumPy. A synthetic balanced
splitter feeds both films, relays the rear outputs crosswise and
recombines reflections. Independent dense solution at 1 mW gives
781.41 and 124.85 µW outside, 49.56 and 44.18 µW absorbed.
The hot transfer remains possible, so acceptance stays unresolved.
合成稠密矩阵对照及离线热态回读，制造转移未确认，验收保留未决。

### Optical Touchstone feedback / 光学复端口回耦

Use a table returned by touchstone.read_snp or one of the tables
from touchstone.solve. For a two-film, two-external-port example use

~~~python
channels = [side+"."+p for side in ("Xf","Xr","Yf","Yr","E0","E1") for p in "sp"]
cavity = dict(table=table,channels=channels,reference_planes_nm=[0]*8+[1,1,2,2],
              source="synthetic s,p registration",output=0,error_norm=.001)
~~~

List the table labels in the required near/far/external order.
The reader permutes rows and columns together and checks the
requested plane positions against the registered table in nm.
Use orthogonal unit-watt waves in exp(−iωt) convention after import.
Document physical alignment to the film reference planes and
polarizations and an additional absolute operator error bound in
source. The reader adds recorded S_error_frobenius_bound and Frobenius
norms of absolute_error_bounds and phase_only_error on the sample,
deembedding and alignment records. Cover any remaining uncertainty
in error_norm. Require passivity throughout this norm ball. Each
2×2 block inherits the total bound, potentially conservative. An
absent or unresolved wavelength is uncovered for detection and
cannot drive heating. Matching is by exact stored wavelength_nm.

按近端、远端、外部次序给出表中标签及参考面位置，行列同步重排。
使用导入后的负时间相位约定、正交单位瓦功率波。调用方在 source
说明实际参考面与偏振配准、额外算子误差依据。表内已有的去嵌、
相位与逐元误差按 Frobenius 范数另加，整个误差球须无源，各分块
共用总界可能保守。只匹配存储的精确波长，缺失或未决项不可供热。

Run python -BI tests/process_ports.py. A synthetic reversed-channel
positive-time file gives 617.983 µW, enclosed by 587.299–649.449 µW
with a 0.001 operator radius. 合成正时间相位逆序表，另核热态求解。
