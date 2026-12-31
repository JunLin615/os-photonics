# Continuous manufacturing and follow-up tests / 连续制造域与补测

```python
from os_photonics import solve
job = solve({"task":"examples"})["processcover"]
print(solve(job)["result"]["initial"])
job["rows"].append(dict(job["rows"][-1],id="fresh",role="verify",value=.36))
print(solve(job)["result"]["conditioned"])
```

Use a named source, kind synthetic or measured and a list of stacks.
Each device has an id, a transparent [stack](marginbound.md), a list of
axes and optionally a product unit. A unit can have several sites. Omit
unit for a witness. For layer i in front then rear order the thickness
is nominal_nm times a common scale in scale_range plus u[axes[i]] in nm.
A null axis adds zero. Axis numbers start at zero and may be reused across
stacks or layers to assert a physical link. Each u independently spans
±layer_radius_nm on its axis. Require layer bounds_nm to contain the entire
process. Indices may depend on wavelength. Substrate thickness is fixed by default.

Each row names a device, a unique id, R or T and positively weighted
incoherent samples (vacuum wavelength_nm, external angle_deg, s or p,
weight). Use the same conventions as marginbound. A target gives inclusive
limits on the weighted mean fraction. Count a unit once if all its targets
pass. min_pass is the required number of units. Fit, holdout and verify
observations supply value and abs_error in power fractions. Use independent
observations and justify the error limits. Preserve raw files separately.

* fit alone selects initial boxes. holdout only reports whether the
  reading overlaps any box. verify separately intersects **all** new
  observations in the same boxes without changing initial.
* A probe gives abs_error and a positive integer cost. For each possible
  pass and fail box pair, a probe separates when their closed power
  ranges expanded by probe errors are disjoint. Select up to 12 available
  options by maximizing separated pairs then minimizing total cost.
  A grade-ambiguous box pairs with itself. Pair counts depend on the grid,
  not on likelihood. A large pair search returns over_budget.
* Each box lists scale then additive intervals. ranges follow row_ids.
  Breadth-first bisection of the largest physical width stops at
  resolution_nm or max_boxes. budget flags retained coarse boxes.
  Reflection disks and affine bounds use floating cushions without
  directed rounding. Require transparent propagating media. Partial
  coherence at the rear can leave broad phase bounds.
* feasible requires an entire box satisfying the observations. possible
  leaves existence unresolved. excluded gives null counts. Pass counts
  enclose all surviving possibilities and may overstate the range.
  A definite decision requires feasibility and the same threshold result
  throughout. Probe separation alone does not prove feasibility.

Run `python -I tests/processcover.py` after installation. The synthetic
600 nm witness allows two orders. A 400 nm observation with error 0.01
separates them. The test checks the Airy formula and independently
propagates a second unit's two-layer, two-color rays by characteristic matrix.

每个器件指定膜系和逐层轴号，先正面后背面。各层厚度为标称值乘整批共用
比例再加相应轴上的纳米偏差，null 表示无附加偏差。重复轴号表示有依据的
共同偏差。成品可多测点共用 unit，见证片省略 unit。每件全部 target 的加权
平均功率比例落入限值才算合格。各光线给真空波长、外部角度、偏振和权重。
仅限透明传播区，按工艺厚度范围、给定材料和采样计算，不外推到未采样工况。

fit 决定原始域，holdout 只检查是否重叠，verify 另算同一参数盒中全部补测
共同相容的外包络。使用独立采集和有依据的绝对误差，另存原始文件。probe
按能区分的合格与不合格盒对数优先、总代价其次选择。最多给 12 项，未决盒
与自身不可区分。盒数不代表概率。budget 表示仍有粗盒。使用浮点裕量，
未定向舍入。仅整盒有解且全域结论一致才作明确判定。合成例按上述命令
核对双解、独立补测、矛盾和多层双色成品。

## Loss and layer heating budgets / 有损膜与分层吸收

Use `method="taylor"` alongside id, unit, axes and stack for a front
coating with passive films. For rear data see the finite plate section below. The two exterior media must
be real and propagating at each sample. At each process box the method
forms independent layer thickness intervals before bounding complex
fields. This can overstate variation inside a box. The default reflection
method above retains a shared scale for transparent stacks. Different
devices may use different methods in the same study.

For Taylor rows use R, T, A or selected_A. Supply layer_span=[start,stop]
only for selected_A. Count layers from zero in incident order, excluding
stop. The difference in normal Poynting flux includes interference inside
lossy films. Values are absorbed fractions of incident power, before
thermalization. Use actual power weights to predict absorbed fractions
for the same discrete beam. Broad boxes can leave [0,1] bounds.

有损正面膜在器件上指定 method="taylor"，两侧外介质要求透明且可传播。
每盒内先对各层厚度取独立区间，可能放宽原有关联。同一任务可包含默认
透明膜反射算法与有损算法。A 表示全部膜层吸收，selected_A 另给从零起
左闭右开的 layer_span，按法向通量差保留有损层内干涉。吸收比例相对于
入射功率，另需热化依据。上述安装测试还用双色斜入射、第一层有损而
第二层透明的特征矩阵通量亏损核对全膜与选层吸收区间。

## Joint raw calibration / 原始计数联合标定

Run `python -I tests/process_meter.py` for a complete synthetic study.
Add `instruments` to the request, for example

```json
[{"id":"ccd","source":"synthetic dark and unity","dark_counts":[0,50],
  "gain_counts":[500,2000],"references":[
    {"power":0,"counts":20,"error_counts":1},
    {"power":1,"counts":1020,"error_counts":1}]}]
```

For a fit, verify or holdout row replace value and abs_error with
`"instrument":"ccd","counts":20,"error_counts":2`. Counts are raw
readings with inclusive absolute errors. Use a single ID only for a
stable linear channel with common exposure, illumination and responsivity.
Its prediction is dark + gain × weighted power fraction. Gain is positive
in counts per unit fraction. Supply independent dark and gain intervals
and at least one reference with known power fraction. Reference readings
always constrain the channel. Use different IDs for independent calibrations.
Targets and prospective probe errors remain in power fractions.

For each process box, calibration reports the outer gain_range per channel.
A power interval [l,h] and reading interval [a,b] require
a − gain × h ≤ dark ≤ b − gain × l for possible overlap. Intersect all
lower versus upper inequalities, including references and dark limits.
A witness uses the reversed power endpoints to fit the whole box at once.
Only a replayable witness for each channel supports an inside box.
joint_calibration includes verification, with null for incompatible raw
constraints. Holdouts test individual overlap under the corresponding
shared calibration and never select boxes. The test independently
intersects rational boundary lines to check gain extrema for each box.
The optical bounds still relax within-box correlations. These extrema
apply to the relaxed calibration polygon, with floating point arithmetic
in the solver. Drift, clipping and uncertain reference powers are outside
this model.

按上述示例给出独立暗计数、正增益区间及至少一个已知功率比例的参考读数。
fit、verify、holdout 行用 instrument、counts、error_counts 取代归一化值与误差。
同一编号要求曝光、照明和响应稳定，预测计数为暗计数加增益乘加权功率比例。
参考始终参与约束。每个工艺盒联合消去暗计数，给出增益外包络和能覆盖整盒
的标定见证。补测另算联合解，单条留出只检查相容性。目标和探针仍用功率比例。
合成例 600 nm 拟合后保留 22 盒，400 nm 补测后 11 盒，合格数范围从
[0,1] 收至 [1,1]，留出与补测冲突仍可见。用有理数枚举边界交点独立核算
松弛多边形增益极值。未证明连续光学全局极值，未处理漂移、饱和和参考功率
不确定度，无实测验收。

## Delivered watts and independent extrema / 整机功率与独立极值核算

```python
from os_photonics import solve
from os_photonics.process_receiver import solve as receive
job = solve(dict(task="guide", model="processcover"))["example"]
report = receive(job=job, incident_W={"mirror":.001})
print(report["bands"]["mirror"])
```

Pass the same arguments as JSON on stdin to
`python -I -m os_photonics.process_receiver`. Each target row defines
an incoherent system beam. Its ray weights give relative incident power.
Provide total incident watts by target id. Use conditioned=True to include
all verification rows. Read process_summary for lot decisions, probe plans
and individual holdout overlap. Inspect conflicts before using a prediction.

For each surviving box a separate characteristic matrix calculation
checks the center and both ends of the main diagonal. Each point must
fit all active observations. Raw channels are clipped as polygons in
gain and dark using rational arithmetic on the floating inputs and
recomputed optical fractions. The reported calibration strings give
one feasible vertex per channel. Different bands can attain extremes
at different processes. Each extreme includes the simultaneous fractions.

When max_outside_fraction is zero, compare outer_W and sampled_W.
The minimum lies between their lower ends and the maximum between their
upper ends, subject to numerical error. A positive discrepancy flags
disagreement with an optical box. Missing samples leave the inner
estimate unknown. Excluded domains have no outer estimate either.
The optical enclosure comes from processcover. Only the sampled
calculation is independent. Use constant or tabulated films, constant real half spaces,
and R, T, total A or selected_A. For plates see below. Thick absorbers
can overflow the independent matrix.

Run `python -I tests/process_receiver.py` for a synthetic design from
phase_design through process bounds, raw observations and delivered watts.
At 532 nm the 66.5 nm recipe with ±6 nm drift transmits 640.000–644.630 µW
from 1 mW before verification. Both sampled extrema match independent
Airy extrema, including the interior minimum. Verification lowers the
sampled maximum to 641.994 µW while an 800 nm holdout remains incompatible.
The test also covers a lossy dispersive bilayer with oblique p and normal s.

每个 target 给出整机光束的相对入射功率权重，按编号另给总瓦数。补测后
用 conditioned=True，检查 process_summary 的留出冲突。每盒沿主对角线
取两端及中心，以独立特征矩阵重算，原始仪器用有理数裁剪增益与暗计数
多边形。极值样本各附共同工艺、标定顶点及各行功率比例。max_outside_fraction
非零提示独立样本与光学包络冲突。考虑数值误差，最小值位于 outer_W
与 sampled_W 两下界之间，最大值位于两上界之间。缺样本时内界未知。
限常数或表格膜料、实常数外介质和 R、T、总 A、选层吸收。双面膜见下文。合成例 532 nm
设计厚度 66.5 nm，独立 Airy 公式核对端点与内部极值。补测后透射样本
上限下降，但 800 nm 留出不符，不能据此验收。

## Shared film and instrument errors / 共用膜料和仪器响应误差

Run `python -I tests/process_index.py` after installation. For transparent
reflection-method devices add the following optional job fields.

```python
job["error_axes"] = [dict(id=k, source="synthetic", resolution=.125)
                     for k in ("film", "tilt")]
for device in job["stacks"]:  # one film per device here
    device["index_errors"] = [dict(axis="film", delta_n=.04)]
row = job["rows"][0]  # two-color fit observation
row["response_axis"] = "tilt"
for sample, slope in zip(row["samples"], [.5, -.5]):
    sample["relative_response"] = slope
```

Each named source defines a dimensionless coordinate z in [−1,1].
Reuse its id across rows or layers only for physically linked errors.
Box and receiver coordinates append these axes in input order after
thickness offsets. Resolution gives maximum requested coordinate width,
subject to the box budget. Supply one index_errors entry per coating
layer in the same order as axes. Use null for known films. The model adds
z × delta_n to the nominal real index at every sampled wavelength.
All media must stay propagating. Reflection disks bound both phase and
interface admittance changes, including the interior p admittance minimum.
Fixed exterior and substrate indices and rear coherence rules still apply.

For fit, verify, holdout or probe, use nominal detected weights including
instrument response. Each ray weight is multiplied by 1 + z × relative_response
before normalization, with slopes strictly between −1 and 1. This assumes
a reference taken with the same illumination and response. Raw dark and
gain apply after normalization. Target rows retain physical beam weights.
For fixed optical intervals each weighted endpoint is a linear fractional
function of z with positive denominator. Checking both ends encloses the
whole interval. Correlations within each box are relaxed. The bounds use
floating arithmetic and can be loose. Diagonal receiver samples can miss
extrema. A separately measured calibration is still needed for real use.

每个 error_axes 变量覆盖 [−1,1]，按输入顺序接在膜厚偏差后。resolution
为要求的最大无量纲盒宽，受盒数预算限制。仅在有物理依据时跨行、跨层共用
同一变量。每层按顺序指定 index_errors，已知层用 null。名义实折射率逐波长
加上 z × delta_n。限透明传播区，外介质与基底已知。反射圆盘同时覆盖相位和
导纳变化，含 p 导纳内部极小值。独立接收器的双面模型见下文。

观测或探针的名义权重已含仪器响应，再乘 1 + z × relative_response 后归一化，
每条光线斜率严格介于 −1 与 1。假设参考读数共用照明和响应，暗计数与增益
作用于归一化结果，整机目标仍按实际入射功率加权。固定光学区间后，两端
加权值均为正分母线性分式，检查 z 两端可包住连续变化。盒内关联放宽，
浮点包络可能偏宽，对角样本可能漏掉极值。上述合成双色例中，补测后保留
177 → 100 盒，1 mW 入射的 800 nm 透射外包络从 627.273–667.094 µW
收至 627.273–652.797 µW。独立 Airy 和特征矩阵检查，留出冲突仍在。
实际应用需另有标定和膜料误差依据。

## Extinction drift and absolute throughput / 消光偏差和绝对响应

```python
device.update(method="taylor",
              index_errors=[dict(axis="film",delta_n=.005,delta_k=.025)])
row.update(response_mode="absolute",response_axis="tilt")
for ray,eta,slope in zip(row["samples"],[.5,.8],[.2,-.1]):
    ray.update(efficiency=eta,relative_response=slope)
```

Use the named axes above. In Taylor front films a single coordinate
per layer adds z × (delta_n + i delta_k) to the nominal index at every
sampled wavelength. Specify either or both shifts. Require n > 0 and
k ≥ 0 over the entire axis at each ray. Enclose each box segment by
a complex disk centered at its midpoint with radius equal to the
half-length. Taylor remainder bounds relax correlations among layers.
The independent receiver evaluates the actual shared shifts.

Both methods support absolute response for fit, verify, holdout or
probe rows. Use incident power weights w. Supply nominal efficiency η
per ray, optionally multiplied by 1 + z × relative_response as above.
The efficiency must stay in [0,1]. For optical fractions f, predict
Σ w η(z) f / Σ w. Thus even a single ray retains the calibration effect.
Apply shared dark and gain to this detected fraction. Reference powers
must already be on that same calibrated scale. For fixed optical
intervals the weighted bounds are affine in z, so their extrema occur
at endpoints. For default normalized response omit efficiency. System
target rows retain physical incident weights and no response factors.

在正面 Taylor 模型中每层用同一变量联动 n 和 k，给出至少一项偏差。
各谱线在全域要求 n 为正、k 非负。将每盒复折射率线段包入以中点为心、
半长为半径的圆盘。层间相关在盒内放宽，独立接收器按实际共用变量重算。
两种方法的观测或探针均可用绝对响应，逐光线给出效率，可另给相对斜率。
按原入射功率和作分母，保留探测损失。暗场与增益作用于探测比例，参考
功率也须在同一尺度上。整机目标仍按实际入射权重，不能套用仪器效率。

Run `python -I tests/process_extinction.py` for synthetic oblique s/p
Airy comparisons at corners and midpoints and an independent matrix
receiver. 补测保留盒数 192 → 99，532 nm、1 mW 膜层吸收外包络由
55.962–121.148 收至 88.006–114.175 µW，留出冲突仍在。限各层一个
联动方向，未给出真实标定、实测验证或独立多维色散误差模型。

## Finite plates with lossy coatings / 双面有损膜的有限基底

Run `python -BI tests/process_plate.py` for a synthetic calibrated study
from linked front and rear n + ik errors through verification and system
watts. A minimal plate device for the job above looks like this.

```python
device = dict(id="plate", unit="A", method="taylor", axes=[None, None],
              index_errors=[None, dict(axis="film", delta_n=.01, delta_k=.05)],
              stack=dict(substrate_n=1.52, substrate_thickness_nm=120000,
                         coherence=.4, alpha_power_m_inv=270, exit_n=1.15,
                         layers=[dict(n=1.4, thickness_nm=84, bounds_nm=[79,89])],
                         back_layers=[dict(n=[1.9,.08], thickness_nm=120,
                                           bounds_nm=[115,125])]))
```

Supply a film error axis as above. Order both coatings along the incident
beam, from entrance to exit. Apply the common scale and additive offsets
only to coatings. The fixed real substrate and both external media must
propagate. Use matched intensity attenuation per path metre in the substrate.
Use coherence in [0,1] on the stack or override per sample as in backside.
A includes substrate_A. For selected_A, layer_span counts front then rear
films and **skips** substrate absorption even when the span crosses it.

With finite thickness the Taylor option uses complex disks on both faces.
It propagates a mean return load and adds the reverse illumination due to
the variance of the wrapped-Cauchy return. Disk radii relax within-box
correlations. Unresolved divisions or excessive round-trip phases can
give [0,1]. The receiver independently propagates tangential fields back
from unit exit E. Before input normalization, front fields are affine
in the random round-trip phasor. Normalize before averaging flux.
By default returns overlap on parallel faces. The extensions below
retain mutually incoherent rays. A thick absorbing coating can overflow the receiver.

按入射方向先排正面再排背面，误差轴同序。膜厚共用比例与附加偏差不作用于
固定基底。外介质与基底须透明可传播，基底另给每米光程路径上的功率衰减系数。
相干参数可按光线覆盖。总 A 含 substrate_A，selected_A 的左闭右开层号跨越
基底时仍只计膜层。双面 Taylor 入口采用复圆盘传播均值负载与反向照明方差，
盒内相关性放宽，未决可退至 [0,1]。独立接收器从出口单位切向电场反推，
先归一至单位入射再平均通量。限平行板，默认回返重叠、固定基底厚度，
下文扩展仍不含光线之间的相干叠加。厚吸收膜的独立矩阵可能溢出。

合成例按三种相干度与 backside 分层对照，并用独立 64 点相位积分核对无基底
衰减的部分相干反透。补测后保留 130 → 36 盒，1 mW 背膜吸收外包络从
150.582–237.478 收至 179.416–212.702 µW，独立样本范围 190.777–201.854 µW。
留出冲突仍在，无实测验收。

### Shared coherence error / 共用相干度误差

For Taylor plates a sample may carry
`coherence_error=dict(axis="contrast", delta=-.3)`. Declare contrast in
error_axes. Add delta × z to the ray coherence (default from stack).
The full interval must stay in [0,1]. Each sample can have a different
signed slope. Reuse an axis across observations and system rays only
with independent evidence of that link. This models one linear variation
of the wrapped-Cauchy parameter. Each ray is still power weighted.
Run `python -BI tests/process_coherence.py` for a synthetic transparent
plate checked against the closed Airy intensity average.

在双面 Taylor 器件的光线中用上述字段指定相干度的有符号偏差。名义值取该光线
或膜系的 coherence，再加 delta × z，全域须在 [0,1]。仅在有依据时跨谱线、
观测和整机光束共用同一轴。仅建模回返相干参数的线性变化，光线间仍加功率。
合成透明板以独立 Airy 平均强度核对，补测使保留盒从 68 减至 8，1 mW 入射
的透射外包络从 760.660–832.258 收至 793.439–801.971 µW。

### Substrate drift and Gaussian walkoff / 基底厚度偏差与高斯走离

```python
device["substrate_error"] = dict(axis="polish", delta_nm=70)
job["error_axes"].append(dict(id="polish",source="synthetic",resolution=.015625))
ray["waist_nm"] = 125000
```

For a finite Taylor plate add the signed shift times the named coordinate
to the substrate thickness. Require positive thickness throughout. The
same thickness enters attenuation, phase and lateral shift. Independently,
a sample may specify the surface Gaussian 1/e field radius w along the
plane of incidence. This gives total powers integrated over the whole face.
For lag j multiply the temporal correlation μ^j by exp[−(j s/w)²/2],
where s is twice the thickness times the tangent of the internal angle.
With round-trip field gain g and phase phasor Z having these moments,
sum M = E[Z/(1−gZ)] through at most 128 lags, enclosing the remainder by
a geometric tail using decreasing overlap. The forward intensity factor is
(1+2 Re(g M))/(1−|g|²). Broad boxes can remain unresolved. The independent
receiver sums up to 4096 lags. Use collimated beams with negligible
diffraction and coating angular variation. No wedge, clipping or edge loss.

双面 Taylor 板用具名轴坐标乘有符号偏差，叠加到基底厚度，全域须为正。
衰减、相位和每轮横移共用该厚度。光线可独立给出入射面方向沿板面电场
降至 1/e 的半径。按回返阶数差 j 的高斯重叠乘相干系数，累计全平面功率，
最多 128 阶并包住几何余尾。独立矩阵接收器最多求和 4096 阶。限准直、
衍射与膜系角度变化可忽略，无楔角、裁切和边损。

Run `python -BI tests/process_walkoff.py` for synthetic oblique s/p and
explicit walkoff path pairs. 合成斜入射双偏振与逐路径求和差小于 2e−12。
补测使保留盒 128 → 10，1 mW 入射透射外包络 560.020–609.027 →
581.235–587.817 µW。无实测标定。

### Finite slit in the process study / 连续工艺中的有限狭缝

Set `ray.update(waist_nm=125000, slit_nm=[-50000,85000])` for R or T on a
Taylor plate. Give increasing limits in surface nm along the signed
incidence direction (positive x for positive angle). Measure from the
incident center projected normally onto the relevant face. Each row now
predicts power through its specified windows relative to **total incident**
power. Omit slit_nm for full-face rays. Never count rejected light as heat.
Use separate full-face absorption rows. No slit diffraction is modeled.

For step s the reflected and transmitted paths start at 0 and s/2.
Each Gaussian pair has intensity width w/2 (standard deviation) about
its midpoint. Bound the captured fraction by the two extreme midpoints
and the one closest to the slit center. Include signed interference,
coherence and a geometric amplitude remainder after at most 64 paths.
Loose reflection disks can give [0,1]. The point receiver independently
uses characteristic amplitudes and erf, with a 512 path cap. Large
feedback can leave that calculation unresolved.

沿板面有符号坐标给出递增的狭缝边界，正角走向正 x，原点为入射中心
沿法线投影到相应板面的位置。R、T 均以总入射功率归一化，裁去的光
不算吸收。热计算另用无狭缝的吸收行。反射、透射路径从零、半步开始，
每对高斯光束按中点相对狭缝中心的最近、最远位置包住通过比例，保留
干涉与相干因子。最多 64 路并包住几何余尾，独立接收器用特征矩阵
和误差函数，最多 512 路。无狭缝衍射模型。

Run `python -BI tests/process_slit.py`. 合成斜入射双偏振与 walkoff 逐路径
求和差小于 2e−12，法向另对照标准正态积分。补测使保留盒 128 → 7，
1 mW 入射狭缝透射外包络 359.276–382.750 → 365.764–368.813 µW。
无实测标定。

### Independent deposition lots / 整批独立留出

```sh
python -BI -m os_photonics --python-example process_lots | python -BI -m os_photonics.process_lots
```

Use `process_lots.solve(job=..., models=..., lots=...)`. The processcover
template has target rows and observation rows with role `observe` and
no readings. In each model give id, source and indices mapping the same
material_id labels to optical constants or sourced tables. Apply these
alternatives across both faces of every stack and every lot. Other layers
retain their given n. For each lot give unique id, source, role fit or
holdout, optional instruments, and readings keyed by every observation id.
Use value and abs_error or instrument, counts and error_counts as above.

Each lot gets independent process coordinates and meter calibration within
the declared bounds. Fit lots alone determine retained models. For each
retained model inspect blind and blind_fractions (before any held readings,
after independent references) and joint (all readings on the same boxes
and calibration). Fractions precede dark and gain. Status feasible means
one common material model has feasible boxes in every lot. Possible keeps
numerical ambiguity. Excluded reports a transfer conflict. No_training_model
means training already excluded all models. Check target decision separately.
Archive the full request. Unique ids cannot establish actual independence.
Use distinct fabrication runs with independent calibrations and freeze the
models and limits before examining validation. No yield inference.

按同一工艺模板声明 target 与不含读数的 observe 行，各材料假设按材料编号
同时覆盖所有批次、所有器件的前后膜。每批给独立编号、来源、fit 或 holdout、
可选仪器和逐行读数。各批独立取工艺坐标与暗场增益，只有训练批决定保留
哪些假设。blind 与 blind_fractions 为留出读数加入前的判定和功率比例，
joint 要求同一批的全部读数共用工艺与标定。总状态 feasible 要求同一材料
假设在每批均有可行盒，possible 仍未决，excluded 为迁移冲突，
no_training_model 表示训练已无解。另查整机目标，不能推断良率。
不同编号无法证明真实独立性，应提前冻结假设与限值，另存完整输入。

Run `python -BI tests/process_lots.py`. 合成两训练批保留 n=2，独立一批
透射预测约 0.639997–0.642529，与 Airy 样点核对。修改留出值只改变
验证结论。两个计数可分别解释却无法共用同一暗场，改用独立仪器后有解。
无真实批次或标定。

### New designs from witness lots / 跨批材料用于新设计

Use `process_lots.solve(..., systems=[...])` or the same installed
JSON utility. See `python -I tests/process_system.py` for a film_seed
design with quantization, two training lots, a separate validation
lot, two fresh manufacturing windows and archive replay. Each system
gives id, source, processcover stacks with unit and thickness axes,
process settings and rows. Give each row id, device, quantity,
limits_W and samples with positive power_W instead of weight.
Optional uncovered_W contributes [0, uncovered_W] before testing.

Every retained material alternative overrides matching material_id
entries on both faces. Others keep their specified constants. Use
the same material IDs only where physical transfer is justified.
The new process variables are independent of those in the training
lots. Test all channels on the same box. A blind pass needs every
model and box inside all limits. A blind fail requires a violated
channel on every box of every model. No confirmed training model
leaves the decision unresolved. Check top-level transfer status
separately. A rejected validation lot invalidates transfer even if
the blind design prediction passes. No phase or unsampled beam
conditions are inferred.

按材料名迁移假设，新器件另给工艺范围。各通道使用实际光线瓦数，在同一
参数盒上联合判断。合成双角双偏振 1 mW 例，四分之一波膜的泄漏为
639.993–640.112 µW，信号透过 998.943–1000 µW，半波膜不通过。
新增 50 µW 未覆盖激发使前者未决。留出批不参与选模或预测，必须另看
顶层迁移状态。留出失败时不能凭设计盲算通过判定产品合格。

### One clock across lots / 跨批共用仪器时钟

In `process_lots.solve`, supply optional `shared_instruments`. Each has a unique
id distinct from lot-local instruments, source, dark_counts, gain_counts and
drift_counts_s intervals plus independent references with time_s, power
(known fraction), counts and error_counts. Every shared reading supplies
instrument, time_s, counts and error_counts. Counts follow
`dark + drift*time_s + gain*fraction` within the stated absolute errors.
Use one time origin and fixed gain per instrument. Freeze standards before
fitting. Reserve lots are independent depositions but share calibration.

With this option per-lot summaries precede shared readings (`lot_scope`).
Use the model's shared_training and shared_joint for simultaneous evidence.
Project dark out of all strips and clip the gain/rate rectangle with rational
arithmetic on the supplied binary numbers. A feasible witness (rounded for
display) covers one complete optical box per lot. Discard groups only if
their interval hulls have no common calibration. Remaining ambiguity or
exhausting max_groups (default 1024 per search) keeps possible. Optical
bounds retain their floating point assumptions. For curved drift see below.

各批独立工艺坐标，同一仪器共用零时暗场、恒定正增益与每秒线性暗漂移。
独立标准与各批读数需统一秒表原点。逐批报告尚未加入共用仪器读数，联合
判定看 shared_training 与 shared_joint。消去暗场后在增益和漂移率平面
裁剪多边形。联合见证覆盖每批一个完整光学盒，显示值有舍入。预算不足
保留未决。运行 `python -BI tests/process_drift.py`，合成四分之一波膜
三批按每秒 3 计数漂移，留出批增加 10 计数使联合验证从可行变为排除，
训练与盲算不变。无实测验证。

### Timed acquisition file / 原始计数到新设计验收

Give `process_lots.solve` a raw_csv object with source and text. Preserve
the original UTF-8 line endings, for example with
`Path("counts.csv").read_bytes().decode("utf-8")`. Declare lot ids,
sources and roles without readings, and shared_instruments without
references. Freeze the job mapping from row id to specimen and beam,
the training split, standards and fresh systems before acquisition.

```csv
acquisition,instrument,time_s,lot,row,power,counts,error_counts
zero,M,0,,,0,20,0
open,M,0,,,1,1020,0
a,M,0,A,witness,,380,1
b,M,10,B,witness,,410,1
c,M,20,C,witness,,440,1
```

Use unique acquisition ids. Only independent standards supply power,
a fraction. Every lot must supply every observation exactly once.
The result identifies source text by SHA-256 and records ending line
numbers. Archive the request for replay. With raw_csv and systems,
acceptance reports each blind decision only when a retained model
also explains the validation lots jointly. Otherwise it stays unresolved.
This checks the declared model family and bounds, without certifying
a physical unit.

按上表嵌入原始 UTF-8 文本，保留换行。每次采集编号唯一，标准只填
功率比例，样品只填批次与观测行。预先固定训练划分、标准、样品与光束
条件，批次和共用仪器清单分别省去 readings 和 references。保留全文
归档，可按摘要与行号追溯。运行 `python -BI tests/process_csv.py`，
合成三批见证片到新双偏振设计，400 nm 泄漏 639.982–640.235 µW，
600 nm 透过 999.753–1000 µW，79 数值零容差复算。留出多 10 计数时
盲算不变，迁移被排除，验收未决。无实物认证。

### Standalone beam reader / 独立整机读表

Set `export_table: true` on a fresh system in `process_lots.solve`.
Pass its output table and new system rows to
`process_table.read(table=table, rows=rows)`. Alternatively send
`{"table": ..., "rows": [...]}` on standard input to
`python -I -m os_photonics.process_table`. A copy of process_table.py
runs with the standard library alone. Use trusted JSON. SHA-256 checks
accidental changes after Python JSON serialization, without authentication.
Keep the originating request for fabrication details.

In process-power-1, each model stores one list per common process box,
containing [low,high] power fractions flattened in domain then sample order.
Rows identify a fixed channel id, device, quantity and optional layer_span.
Each condition includes vacuum wavelength in nm, incidence angle from the
front normal in degrees, s/p polarization and any receiver or coherence
settings. Change incident watts and limits, omit or repeat conditions.
Sum mutually incoherent powers. Any unmatched condition contributes
[0,power_W] and its zero-based index is reported. No interpolation or
phase. Export adds one optical evaluation per ray to the solver budget.
Single-ray bounds may be wider than jointly integrated Taylor bounds.
Check acceptance for validation and decision for blind prediction.

每个新设计可选导出逐工艺盒的功率表。保持通道编号、器件、量及层段，
按原入射条件精确匹配，可换光线瓦数与限值。未匹配时列出从零计的序号，
按零到该光线总功率包络。逐光线外包络可能宽于整束 Taylor 联算。
无相位和插值，摘要只查意外改动。运行 `python -BI tests/process_table.py`
将单文件复制到空目录，隔离运行。合成双角双偏振重配后泄漏
573.998–574.161 µW，与直接重算差小于 1e−14 W。250 µW 改投未采角度，
验收由通过转未决。

### Asymmetric layer tolerances / 逐层独立非对称偏差

For a device in processcover, a process_lots job or a fresh system,
give `layer_errors_nm` alongside axes, one ordered additive interval
per front then rear coating. Use [0,0] for unchanged layers. Thickness
is nominal times shared scale plus any linked axis shift plus this
independent error. Their **combined** domain must fit bounds_nm.
Each layer and each device gets a separate coordinate even when axes
are shared. Use only shared axes for perfectly linked shifts. In box
and receiver coordinates these extra intervals follow scale,
layer_radius_nm axes and error_axes, in device then layer order.
The search uses resolution_nm and accepts at most 1024 independent
intervals in total. Independent dimensions can exhaust the box budget.

在器件 axes 同级给 layer_errors_nm，先正面后背面逐层列纳米区间。
每层在共同比例及关联偏移之外，另加独立偏差，总厚度域须在制造限值内。
结果坐标在已有误差轴之后按器件、层依次追加。运行
`python -BI tests/process_layers.py`，合成两层新设计按 650 µW 限值
通过，第二层区间再偏移 15 nm 后泄漏从 638.983–641.316 µW 增至
680.494–706.261 µW，独立读表判失败。另用 Airy 公式及独立特征矩阵
核查双面膜的透射和有损背层吸收，未含实测。

### Choosing layer controls / 逐层工差收窄决策

For a table exported with independent layer tolerances, call
`process_table.plan(table=table, rows=rows, options=options)` or add
options to the standalone reader input. Give each option a unique id,
device, zero-based layer (front then rear), limits_nm inside the original
additive error interval, and positive integer cost in common units.
Choose at most one control per layer, including the unmodified baseline
in the search of at most 65536 combinations. Shared errors remain active.
Use controls only where tighter process bounds are independently justified.

The table adds layers and corresponding layer_boxes_nm per model.
Keep cells intersecting the narrowed interval interior, including closed
boundaries through adjacent retained cells. For point controls keep all
incident boxes. Reuse their full bounds. Coarse boxes can hide gains.
blind_pass gives the cheapest demonstrated pass and prediction gives
its power bounds. accepted additionally requires feasible transfer.
Compare lowest_unresolved before claiming cost optimality. A cheaper
unresolved option could still work. No production yield estimates.

用独立层区间导出的表可离线搜索。按器件和从零计的前后膜层给候选区间、
唯一编号与同单位正整数成本，每层最多选一个，保留共用误差。使用相交盒
的完整功率界，粗网格可能掩盖收益。blind_pass 仅在已证通过方案内比价，
另看更低成本的未决方案与批次迁移。运行 `python -BI tests/process_tolerance.py`
对照六次直接求解。合成双层各从 ±8 nm 收窄到 ±2 nm，成本 4+7，
泄漏上界从 698.820 降至 644.103 µW，六种组合两种通过四种未决。
改动留出批会阻止验收。真实成本与工艺能力需另给。

### Serial instrument paths / 多器件整机路径

In process_table.read or plan use a receiver row with id, limits_W,
optional uncovered_W and paths. Each path has power_W at launch and
ordered steps with channel (stored row id) and ray (exact stored sample
without power_W). Use one wavelength, one transported s or p basis and
a known optical route. Supply any folding angles explicitly. Intermediate
channels must be R or T. Products are evaluated on each common process
box before summing mutually incoherent path powers. Missing rays leave
the whole launch power of that path uncovered. Count each physical branch
once. The reader does not trace geometry, model coherent loops, infer
polarization or validate branch completeness.

同一个整机表内逐路径给出起始瓦数及有序通道、光线工况，固定波长并保持
同一 s 或 p 基。最后一步可以是吸收。每个共同工艺盒内先连乘后作非相干
功率求和，未命中工况按整条路径未覆盖处理。使用者负责方向、分支完备和
防止重复计数。python -BI tests/process_path.py 复核共享厚度漂移下的反射
再透射，201 个合成解析点均在范围内，上界 214.10 µW，拆开取最大值为
276.67 µW。

### Folded bases and balanced readout / 折转偏振与双端电流

Each step can specify turn_deg, the rotation of the local incidence
basis relative to the transported previous output before this interaction.
Keep ray.polarization equal to the launch label throughout. Zero is the
default. A 90° turn swaps s and p. General turns require both polarizations
in that channel. For diagonal optical responses, rotate field magnitudes
with the triangle and reverse triangle inequalities, retaining total power
bounds through each rotation. Unknown relative phase can widen the result
after multiple turns. Paths are mutually incoherent. Do not use diagonal rows for
polarization-converting films, mutually interfering arms or coherent feedback.

To evaluate linear photocurrent give limits_A instead of limits_W and
set each path's port ("+" or "-") and nonnegative responsivity_A_W at
its wavelength. Include separate rows for individual terminals if needed.
The reader subtracts negative-port currents within each joint box.
covered_A and uncovered_A are sums of absolute launch current capacities.
A missing ray spans zero to its signed capacity. Optional extra uncovered_A
is a symmetric uncertainty. Supply independent responsivity calibration.
No saturation, dark offset or electronics model is implied.

在每个 step 用 turn_deg 指定入射基相对上一步出射基的转角，整条路径的
ray.polarization 保持发射标签。90° 交换 s、p，一般转角需要通道内双偏振。
对角响应下由场幅三角不等式包络未知相位，换基保持总功率范围。多次折转
可能较宽。对角表不能表示偏振转换膜或相干合束。电流行改给 limits_A，逐路径给
port 正负号和该波长 responsivity_A_W，在共同工艺盒内做差，额外
uncovered_A 双向计入。各端可另列约束。python -BI tests/process_detectors.py
用两束独立合成光分别转 30°、90°，差分 14.32–18.78 µA，核查 101 个
厚度的 Airy 解析解及再转 60° 后 21 个相位的复场计算。无实测标定。

### Curved dark drift and separate holdouts / 曲线暗漂移与独立留出文件

A shared meter can add a quadratic_counts_s2 interval. The dark level
then includes q times time_s squared, with one common q in that interval.
After offset elimination, intersect the gain, slope and q box with each
constraint. When a cut excludes the current witness, clip its boundary
plane against all preceding constraints. Convexity guarantees that if
the intersection survives it also meets this plane. Rational arithmetic
retains equality constraints. Use modest record counts as each pair of
observations can generate a cut. The chosen law needs independent
physical justification over the whole time window.

For a second acquisition file set raw_csv.holdout to its own source
and text with the same header. The first file contains only standards
and fit lots. The second contains only holdout samples. Acquisition ids
must be globally unique. Inspect raw_csv.fit and raw_csv.holdout in the
result for separate digests and line numbers. This enforces the declared
split but cannot establish sample independence or authenticity.

共用仪器可加 quadratic_counts_s2 区间，在暗场中叠加 q 乘秒数平方。
消元后在增益、斜率和二次系数三维盒上逐面裁剪，保留等式约束。原始
raw_csv 可另带 holdout 对象，仍给 source、text 与同一表头。主文件仅
含标准及训练批，留出文件仅含独立批样本，采集号跨文件唯一，分别记录
摘要和行号。样品来源及时间窗内漂移模型需另行核实。运行
python -BI tests/process_quadratic.py，合成标准在 −10、0、10 秒暗场
分别 15、20、75，恢复每秒 3 计数和 q=0.25，20 秒留出 540 计数可行，
改至 550 后排除而训练及盲算不变。无实测。

### Replicate acquisitions / 原始重复观测

Set raw_csv.replicates to "joint" to allow distinct acquisitions at the
same lot and row, including in a separate holdout file. Supply all times,
meters and absolute errors. Every reading must hold on the same optical
box. Within each meter subtract pairs of strips for that row to eliminate
the common fraction and offset, constraining drift even for a broad cell.
Different meters retain their own calibration, so a coarse cell may
remain unresolved. extra_readings counts observations after the first.
Use only for an unchanged optical condition. The default rejects repeats.

在 raw_csv 顶层给 replicates="joint" 后，同批同观测行可以多次采集，
每次单独给时间、仪器、绝对误差及唯一编号。要求光学条件不变，全部
约束同一个工艺盒。同一仪器重复读数相减消去光学比例和暗场常数项，
不取平均。运行 python -BI tests/process_replicates.py，合成三批两仪器
复测，留出第二台从 730 改为 750 计数导致联合排除，训练不变。
同表同刻的 540±1 和 543±1 在宽工艺盒内仍互斥。

### Calibrated differential receivers / 带标定区间的差分接收器

For a limits_A row, give ports keyed by "+" and "-". Each value has source,
a nonnegative dark_A interval, linear_max_A and samples, each with a unique
wavelength_nm and a nonnegative responsivity_A_W interval. Keep port on
each path and omit path responsivity. Exact wavelength calibration is
required even for unknown optical rays. Assign all missing light to paths
with a terminal and wavelength instead of using uncovered_A. Launch
capacities use the largest responsivity and exclude dark current.

Within each box add dark current once per terminal, check each total
against its linear ceiling and test the signed difference. Optional
contrast_limits constrain the difference divided by the sum including
dark currents. A possible zero sum prevents certification and sets
contrast_undefined_possible. Read predictions as required linear input
currents, even outside the range. No clipped output is simulated.

电流行可给 ports 的正负两端，各含来源 source、非负暗电流区间 dark_A、
线性上限 linear_max_A 和 samples 的逐波长响应度区间。路径只给端名、
步骤及瓦数，未覆盖光也需分配端名及已标定波长。逐盒每端只加一次暗电流，
联合检查两端上限、差值及可选 contrast_limits（含暗电流的差除以和），和
可能为零时不签发通过。python -BI tests/process_detectors.py 合成 101 个
厚度各核查 16 个标定角点，差分 8.71–23.99 µA，对比度 0.0445–0.1362。
正端线性上限从 200 降至 50 µA 后即使差值合格也判失败。未模拟饱和波形。

### Predict held counts / 留出计数预报

Pass forecast_counts to process_lots.solve as a list of shared instrument,
holdout lot, row and time_s records (keys instrument, lot, row, time_s).
For each retained alternative inspect blind_counts. These are predicted
noiseless counts. Compare observation error intervals separately. The
forecast uses only reference and training counts plus the unconditioned
optical ranges. It relaxes correlations by taking hulls across training
boxes and across held optical fractions. Distinct extrema need not share
a feasible calibration. Joint qualification still uses shared_joint.
An empty optical range returns null. forecast_steps defaults to 32
rational bisections per endpoint. bracket_width_counts measures only
the last numerical bracket, excluding process and relaxation uncertainty.

运行 `python -BI tests/process_forecast.py`。两台合成仪器在留出批次上，
用训练批的重复采集约束二次漂移，±20 秒预测约 536–544、416–424 计数，
另一台 −15 秒约 730。改变留出计数只改变联合验收。上述区间是逐项
无噪声外包，不能拼成可行标定。查询时刻须自行确认漂移模型适用。

### Fixed Jones channels / 外接复偏振转换表

Call `process_table.attach(table=table, converters=channels)` once on
the exported power table. The standalone JSON reader accepts the same
keys. Use the returned process-jones-1 table in read or plan. Each
converter needs a unique id, source, kind (synthetic, simulated, fitted
or measured), incident side, quantity R or T, reference planes and samples.
Each sample maps an exact wavelength_nm and incidence angle_deg to matrix,
two rows of two [real, imaginary] pairs. Use exp(−iωt), power waves and
outgoing rows, incoming columns in local (s,p), p = k × s. The user
specifies transported bases including reflection signs. For example

```json
{"id":"P","source":"analytic fixture","kind":"synthetic","side":"front",
 "quantity":"T","planes":"physical faces","samples":[
 {"wavelength_nm":600,"angle_deg":0,
  "matrix":[[[0.6,0],[0,0.8]],[[0,0.8],[0.6,0]]]}]}
```

Use channel P like any other step, with exactly wavelength_nm, angle_deg
and launch polarization in ray. A positive turn rotates coordinates to
(c s_in + d p_in, −d s_in + c p_in), c and d the cosine and sine. Compose
successive matrices coherently. At each diagonal power response discard
relative phase and propagate component bounds through the next matrix
block by triangle inequalities and total power by singular values.
The same samples apply to all process boxes. Without device ids, passivity
is checked per port. For joint checks and calibration bounds see below.
No angular interpolation or general path recombination.

在导出的功率表上用 attach 一次加入定值转换器，独立脚本同样可读写。
给出唯一编号、来源、数据种类、入射侧、反射或透射、参考面与精确工况。
采用 exp(−iωt)，局域 s,p（p=k×s）功率波，行出列入，实虚成对。
正转角按上式换基，反射后基向由调用者给定。连续转换器保留相位，遇到对角
功率观测只保留幅值界，再以三角不等式和奇异值传播。转换表固定于所有工艺盒，
逐端口检查无源性，不保证多路总能量。运行 `python -BI tests/process_jones.py`，
合成 p 入射与 30° 换基得 490 µW，再透过膜系后为 219.52–219.56 µA。
把膜放入两转换器之间，201 个相位的独立复场计算落在约 6.4–313.7 µW 内。
该结果没有实测或转换器不确定度保证。

### Vendor intensity data / 供应商功率观测

Use observations alongside converters or alone in attach. Each observation
channel has id, device, source, kind, side, quantity R or T and samples.
Use the converter kinds and exact coordinates, adding polarization s or p
and fraction [lower,upper] instead of matrix. The power-only format works
when no converter is present. These intervals describe an **assumed
diagonal**, nondepolarizing device. No phase follows from intensity.
They apply to each design box and never refit the film or its holdout.
A direct row can constrain one observed channel while another row tests
the whole path. Missing required polarizations remain uncovered.

用 observations 加入有来源的对角功率区间，给出编号、器件、来源、种类、
入射侧和 R 或 T。每个样本含波长、入射角、s 或 p 及 fraction 上下界。
必须另有对角且不退偏的依据，不能仅由强度推断。各工艺盒共用这些区间，
不回填训练或留出。独立读表测试 process_jones 用合成目录反射率 s 为
0.25–0.36、p 为 0.81–0.90，联合检查膜系、目录单端功率和 30° 路径。
201 个相位、两端膜通量与四组反射率角点给出的功率均在 0.5756–176.164 µW
内。删除所需 s 样本则整条路径列为未覆盖。

### Drift validity / 仪器有效时段

On a shared instrument give valid_s as inclusive first and last seconds
relative to the same origin as time_s. Cite the calibration in source.
Every standard, training sample and held acquisition including repeats
must lie within its own meter window. An invalid acquisition raises before
fitting. Out-of-range forecasts return counts null and reason outside_valid_s
without discarding valid forecasts. Inspect meter_domains for source
and window. A null window preserves the legacy unchecked domain.

共用仪器可给 valid_s 闭区间，秒数与 time_s 同原点。逐仪器检查标准、
训练、留出及重复采集，越界拒绝拟合。越界预报单列空计数与原因。
meter_domains 记录各自来源及时段，未给时段仍需自行核实。运行
`python -BI tests/process_forecast.py`，合成 M 表 −10 至 20 秒，N 表
−15 至 30 秒，端点可用，M 的 −20 秒预报不再外推。

### Cross-instrument transfer / 跨仪器标定

In process_lots.solve give transfer_standards, a list of records with
unique id, source, fraction [low,high] in [0,1] and readings. Each reading
contains instrument, time_s, counts and error_counts. Use at least two
shared meters per standard. The meters still need individual references
such as a dark reading. A meter may now serve only as a reference for
another. These standards are calibration inputs, independent of held
samples. Keep the optical fraction unchanged across instruments, including
illumination, angular weighting and polarization.

For positive gain g use h=1/g. Divide each count constraint by g, scaling
the three dark coefficients likewise. This gives linear constraints on h,
scaled coefficients and one fraction per standard. Repeated training and
held samples on different meters also use one fraction per lot and row
in the outer test. The inner test requires one calibration to cover every
fraction in each candidate optical interval. Rational dual simplex keeps
equality constraints. Use modest datasets. The reported standard_fractions
give one joint witness, without implying uniqueness. Blind counts omit
held data while retaining transfers and common training samples.

transfer_standards 列表逐件给唯一编号、来源、功率比例区间和至少两台共用
仪器的计数、误差及时间。各表仍需暗场等独立参考，允许一台仅作传递基准。
标准件必须独立于留出样品，照明、角度权重和偏振一致。计数约束除以正增益，
共用同一标准件比例及各表漂移参数，外包时同批同行的跨表重复观测也共用比例。
用有理数对偶单纯形求可行解，standard_fractions 仅为一组见证。运行
`python -BI tests/process_transfer.py`，合成标准比例 0.5，第二表增益
2000，盲算从约 673–817 缩至 745。留出改成 760 后联合排除而盲算不变。
无实测，也不保证未知仪器的真实漂移符合多项式。

### Elliptical inputs and paired ports / 椭圆偏振与配对端口

Set path.jones to two [real,imaginary] pairs giving the unit-norm s,p
launch vector before the first turn. Set ray.polarization to "jones"
at every step. Watts remain in power_W. Incoherent mixtures can be
entered as separate weighted paths. To check the combined power of a
splitter add the same device and incident side to two converter channels,
one R and one T, using the same input basis and exact sample domain.
The reader requires R†R + T†T ≤ I at each sample even for elliptical
inputs. This check applies to named pairs. It does not prove reciprocity,
correct branch counting or passivity of an undeclared opposite side.

路径 jones 给出首个转角前的 s,p 单位向量，两分量均为实虚对，每步
ray.polarization 设为 "jones"。非相干混合用多条路径按瓦数加权。
同入射侧的转换器用相同 device 配对 R 与 T，须共用输入基和采样域。
逐样本检查所有偏振的两端口总功率，不能据此证明互易或未声明的另一侧无源。
`python -BI tests/process_jones.py` 在 23° 换基下两种圆偏振分别得
±500 µA，两个端口若错误地重复选通同一圆偏振则拒绝建表。

### Independent standard file / 独立标准件文件

For raw acquisition, optionally put source and text under raw_csv.standards
and omit readings from every transfer_standards entry. Freeze the id, source
and fraction range separately. The following synthetic rows measure grey on
two meters. Acquisition ids must be unique across all files. Each repeat
constrains the same fraction. Archive the original text for replay against
raw_csv.standards.sha256 and lines in the result.

```csv
acquisition,instrument,time_s,standard,counts,error_counts
m,M,2,grey,522,0
n,N,4,grey,1018,5
```

在 raw_csv.standards 内给出独立标准件文件的 source 和原始 text，
transfer_standards 只填编号、来源和预先确定的比例区间。跨文件采集编号
唯一，重复采集分别约束同一比例。保留原文以核对摘要和行号。
`python -BI tests/process_transfer.py` 以合成三文件复算，第二台表的
标准件误差 ±5 计数对应增益 1990–2010，独立预报 741.4–748.6 计数。

### Certificate and line scan import / 证书、仪器线型与盲选补测

In process_lots.solve add either or both files below to raw_csv. Each
has source, kind (measured or synthetic) and text. Preserve original
UTF-8 including line endings. The result records digests and line numbers.
Use certificates together with standards above, omitting transfer_standards.
Each certified fraction interval belongs to one stable standard, common to
all its acquisitions. A certified acquisition can replace the mandatory
reference on a shared meter. One meter suffices here. Insufficient
constraints can still leave gain poorly known.

```csv
standard,min_fraction,max_fraction
black,0,0
gray,0.499,0.501
```

In profiles give **integrated** positive bin weights including source
and instrument response, with any nonuniform bin widths already applied.
These are discrete incoherent lines. No extrapolation or estimate of
missing wings. On observe or prospective rows give profile by name and
omit wavelength_nm from samples. Each sample's angular/polarization weight
multiplies each bin. Leave relative_response blank unless using response_axis
as above. The profile must apply to all instruments and lots on that row.
Use separate row ids for different responses. Preserve independent evidence
of spectral calibration and stable gain.

```csv
profile,wavelength_nm,weight,relative_response
blue,400,1,
blue,420,2,
```

A prospective row specifies a new measurement without a reading. In
count_options give 1–12 forecast queries on prospective or observe rows,
each with additional unique id, nonnegative error_counts and positive
integer cost. Set count_budget in the same caller-defined units. Inspect
count_plan. For each retained material pair an option separates if blind
count intervals enlarged by the stated error are strictly disjoint.
Missing predictions earn no credit. Enumerate subsets within budget,
maximizing distinct pairs separated, then minimizing cost and number
of options. Ties use the first bit mask in input order. No holdout counts
enter this choice. This criterion distinguishes materials, without
resolving all thickness ambiguities or assigning probabilities. Joint
validation still uses all recorded holdouts and the same calibration.

在 raw_csv 中加入 certificates 或 profiles，逐文件给 source、kind
（measured 或 synthetic）和原始 text。证书与 standards 采集文件配对，
不再给 transfer_standards。每件标准的比例在证书区间内取同一未知值，
可只测一台表，也可代替该表单独的定值参考。需独立确认标准稳定及适用性。
线型按已含光源、仪器响应及谱格宽度的正积分权重给出。observe 或
prospective 行给 profile 名，样本只给角度、偏振和权重等，不填波长，
与各谱格相乘。相对响应斜率留空或配 response_axis。同行各仪器各批须
共用线型。离散非相干积分未计未测翼部或谱格误差。

prospective 行无读数。count_options 给 1–12 个留出批预报查询，可选
新行或已有观测，另加唯一 id、非负计数误差 error_counts 及正整数 cost。
在 count_budget 内穷举，优先区分最多保留材料对，再取代价与项数最小。
扩大误差后闭区间分离才计入，缺预报不计。留出计数只参与联合验收。
运行 `python -BI tests/process_protocol.py`，合成 0.499–0.501 标准件及
双色线型经独立 Airy 公式核对，蓝光补测两候选约 211.46–212.18 和
273.26–274.23 计数。留出改为 900 后联合排除，补测选择不变。
代价和标定均为合成输入，无实测验收。

### Before and after acquisition / 分阶段采集

Keep the full roster, including reserved lots. First omit raw_csv.holdout
and raw_csv.followup. Use only the training CSV and independent calibration.
Archive this exact request and the returned plan before acquisition.

```python
blind = process_lots.solve(**study, plan_only=True)
study["protocol_sha256"] = blind["protocol_sha256"]
study["raw_csv"]["holdout"] = held_file
if blind["count_plan"]["selected"]:
    study["raw_csv"]["followup"] = extra_file
checked = process_lots.solve(**study)
```

With retained models, blind status is awaiting_holdout. Joint results are
null and system acceptance stays unresolved, including on exported tables.
The protocol digest covers fixed inputs and training data as sorted compact
Python JSON, including numeric representation. Keep the same software
version. The digest checks replay consistency only. It cannot authenticate
a file, prove chronology or detect relabelled readings.

For locked replay, supply a separate holdout file of all regular observations.
Give exactly one additional reading per selected option in followup with
source, kind and text. Meter, time, lot and row must match. Absolute error
may not exceed the declared budget. Repeating an existing row this way
constrains the same optical fraction. Check shared_joint for the combined
result. The original training selection and forecasts stay blind.

```csv
acquisition,option,instrument,time_s,lot,row,counts,error_counts
extra,short,M,10,C,blue,274,2
```

预留批次先列在名册中，plan_only=True 时不提供留出和补测文件。保存原始
请求、版本和计划。此时联合结果为空，导出表及整机验收均未决。复算时提供
protocol_sha256 及独立 holdout 文件，所选每个选项在 followup 文件中
各给一条，记录来源、类型和原文。仪器、时间、批次和行号须相同，绝对误差
不得超过计划。摘要含训练文件及固定输入，保留数字表示，仅核对一致性，
不能证明文件真实性或采集先后。用 shared_joint 检查全部读数与同一标定。
上述 process_protocol 测试合成留出 335、补测 274 时联合可行，改为 212
后两项各自可解释却无法共用同一材料，联合排除且整机验收回到未决。

### Ambiguous line calibration / 多组候选仪器线型

If independent evidence supports several complete scan alternatives, use
`raw_csv["profile_set"] = {"first": file1, "second": file2}` instead of
profiles. Each named file follows the profiles contract. The same choice
must apply to every row and lot. For every material inspect profiles by id
for training and validation evidence. retained_profiles uses training only.
The material's shared_joint.status is feasible if any one alternative is
feasible across all lots. This is consistency, not proof of instrument
identity. Count planning uses a hull over retained scans for each material.
Check the separate predictions for gaps and numerical brackets. The hull
can hide useful discrimination. Work and storage grow with scan count.
Only the supplied discrete alternatives share this selection. Existing
continuous response axes remain local to each lot.

若独立证据支持多份完整候选线型，在 profile_set 以编号映射到各份
profiles 格式文件，代替单文件。所有行和批次共用同一选择。逐材料查
profiles 内的训练与联合证据。任一组全批可行即有相容解，不保证唯一。
retained_profiles 只依训练，补测按这些线型计数的外包区间选取，可能保守。
只联动所列离散备选，连续响应误差轴仍按批独立。运行上述 process_protocol
合成测试，增加 383 nm 备选后，折射率 2 的预报扩至 211.87–274.23 计数，
与另一材料重叠，不再推荐该项。收窄训练使其只容许原线型时，留出 382
只能由另一线型解释，因此联合排除。没有假设线型之间的连续插值。

### Coherent two-sided launch and calibration bounds / 双侧相干照明与标定界

Declare both R and T for each of two distinct sides of one converter device.
By default supply the same sample keys and planes string, aligned s,p bases and a
common phase reference for all four blocks. Use matched exterior media
and corresponding propagation modes at the same angle. The reader checks
the full scattering matrix [[R₁,T₂],[T₁,R₂]] for passivity, including
cross terms. A single declared side still uses the stacked R,T test.

Optionally give each matrix sample a nonnegative error_norm, an absolute
operator 2-norm bound on complex field error (default zero). Include
phase and basis calibration errors in that bound. For joint checks the
root sum of squared block bounds plus the nominal operator norm must
fit within unity. This sufficient test can reject correlated errors.
Across passive stages the reader sums field radii, then bounds each
component and total power before each diagonal intensity step. It
requires both polarization samples wherever uncertainty can mix them.

Set path.counter_jones alongside path.jones. Normalize the four complex
components together to unit norm and give combined power_W. Launch in
local coordinates with first turn zero. For first step R₁ the outgoing
field is R₁ jones + T₂ counter_jones. For T₁ it is T₁ jones + R₂
counter_jones. Use one path per output, counting the input once in
external power budgets. No coherent return loops.

同一 device 给两侧各自的 R、T，共用精确采样域、参考面声明与相位基准，
默认限两侧相同外介质、对应角度与模式。按完整四端口矩阵检查无源性。
逐样本 error_norm 是复振幅矩阵绝对谱范数误差上界，默认零，须计入基和
相位标定。名义谱范数加各块误差平方和开根须不超过一，相关误差可能被
保守拒绝。连续无源级的场误差相加，遇功率表前分别包络分量及总功率。
首步转角为零，jones 与 counter_jones 两侧四个复分量合计单位范数，
power_W 为总入射功率，每个出射口各列一路。无相干反馈。
`python -BI tests/process_jones.py` 用合成双侧同相照明和每块 0.02
误差，亮端 672.8–768.8 µW，暗端 0–0.4 µA，100 组独立复矩阵扰动
均落在界内。两侧反射同号时即使单侧检查均通过也拒绝。

### Calibration windows and attribution / 标定有效期与分项对照

Optionally give converter channels and individual detector ports a calibration
object with id, source and valid_s (two ordered seconds on a common clock).
All channels of the same paired converter must cite one identical record.
Calibrated matrices require explicit error_norm at every sample. Supply time_s
on the path row. Both dark currents and every traversed converter must have
valid calibrations at that time, including endpoints, where declared.

Use `process_table.read(table=table, rows=rows, calibration_budget=True)`
to repeat the calculation with Jones errors set to zero, detector dark and
responsivity intervals set to midpoints, then both. The three conditional
ranges retain process, power-table and unknown-phase uncertainty. Inspect
unmatched_indices for changes in coverage. Nonlinear widths need not add.
Only the original ranges determine acceptance.

转换器和探测器各端可用 calibration 指明编号、来源及共同时钟上的
valid_s 秒区间。配对器件共用一份标定，逐样本显式给 error_norm。
路径行 time_s 必须在所用标定的有效期交集内，含端点。
开启 calibration_budget 后，合成例 `python -BI tests/process_jones.py`
固定转换器得 287–433 µA，固定双端暗流和响应度得 336.4–384.4 µA，
同时固定为 360 µA。各项宽度不可直接相加，原判定仍未决。

### Registered ports, partial coherence and heat / 参考面、部分相干与吸收

In process_table.attach put `reference` on **every** matrix sample of
a two-sided converter to use unlike transparent media. For example at
30° in air use `{"n":1,"tangent_n":0.5,"distance_nm":47}` in both R and T.
On the other side use its own incident angle, index and distance, e.g.
arcsin(0.5/1.5), 1.5 and 183 nm. Match exact wavelength and tangent_n
across sides, with aligned transverse direction. The reader checks
n sin θ against tangent_n (relative 1e−12, absolute 1e−14), requires
propagating modes and keeps each side's local angle for lookup. Supply
power waves at the physical faces with one shared planes description.
The incident launch and outgoing result are at planes distance_nm outward
from each face. Each traversal adds phase
2π distance_nm √(n² − tangent_n²) / wavelength_nm at fixed transverse
coordinate. Include registration uncertainty in error_norm.

In read and plan a path with counter_jones can set `coherence:[0.3,0.4]`.
This complex mean μ of the additional counter-beam phase factor has
modulus ≤1, default 1. Zero means mutually incoherent. The reader averages
two coherent states with opposite unit phase factors ±exp(i arg μ) and
weights (1±|μ|)/2, exact for quadratic observables with fixed polarizations.
Unknown downstream phases and calibration errors still use conservative
bounds. Each user path keeps one coverage index.

Set `absorb:true` on a path ending in a paired converter R to request
the power incident on **that final stage** minus both outgoing powers.
This asserts that R and T exhaust all outgoing modes. If there is stray
light or unreported diffraction, this deficit cannot identify absorption.
No layer partition, feedback or thermal solve. For a current path supply
responsivity per absorbed watt.

异介质双侧转换器的每个矩阵样本加 reference。同侧 R、T 共用外介质
折射率 n、切向指数 tangent_n 和参考面向外距离 distance_nm。两侧按
真空波长和切向指数精确配对，横向同向，各用本侧入射角查询。限透明
介质传播模。矩阵给在物理面，输入输出平移到参考面，固定横坐标按上式
加相位，配准误差计入 error_norm。双侧路径的 coherence 为对侧额外
相位因子的复均值，默认 1，零为互不相干。用两个相反相位的非相干加权
处理连续相干度。路径末步取配对 R，加 absorb 为 true 表示仅有 R、T
两出射通道，求该级净吸收，可按每吸收瓦的响应度换算电流。漏收散射
不可归为吸收，不作分层或反馈计算。

Run `python -BI tests/process_reference.py` after installation. Synthetic
TE sheet, 1 mW, μ=0.3+0.4i, independent surface Joule heat 284.70 µW
(front launch definition), 449.16 µW (reversed). 合成薄片表面焦耳热独立
复算，交换主入射侧，另加衰减及四块各 0.02 误差，50 组扰动在
501.18–603.32 µW 界内。无实测。

### Generate converter tables from stacks / 从膜系生成双侧离线表
For separate simulations per calibrated process cell see [process films](process_cells.md).
逐盒生成标定后膜系见[分盒说明](process_cells.md)。

```sh
python -BI -m os_photonics --python-example process_film |
  python -BI -m os_photonics.process_film
```

Use `process_film.solve(device=..., source=..., stack=..., samples=...,
distance_nm=[front, rear])` with a film stack (incident_n defaults to 1,
substrate_n, layers of n and thickness_nm). Give exact wavelength_nm
and front angle_deg pairs. The filmports kernel solves s and p at both
faces, including dispersion. The exporter negates tangential p reflection
to express the result in local power bases. Feed the returned converters
directly to process_table.attach. Use device.front.R, device.front.T,
device.rear.R or device.rear.T with the local angle in the exported sample.
Generation needs Node. Subsequent standalone lookup does not.

Optionally supply launch per sample (front jones, combined power_W,
optional counter_jones and coherence at the shifted planes). Inspect
loads by zero-based sample_index. layer_W integrates dissipation from
the internal fields in front-to-rear order, scaling normalized plane
waves by total incident watts. balance_W subtracts this sum from the
offline R,T deficit. The two calculations share the stack solver.
One fixed simulated stack applies to all process boxes. No claim of
fabrication uncertainty, spatial heat density or measurement.

用上方安装命令或 process_film.solve，给出器件编号、来源、膜系、
真空波长和正面入射角列表，distance_nm 按正背面排列。生成时需要
Node，自动按折射角配对并将 p 反射的切向振幅换号，返回 converters
直接交给 process_table.attach，离线按本侧角度查询。可选 launch
按上节双侧功率波约定，主入射在正面。loads 按从零开始的样本编号列出
层内耗散积分及与离线净损耗的差。所有工艺盒共用这片定值仿真膜。
`python -BI tests/process_film.py` 核裸玻璃相位和色散基板合成三层膜。
1 mW 部分相干输入下各层 135.53、0、203.37 µW，离线按每吸收瓦
0.7 A 得 237.23 µA。两种计算共用膜系求解器，无实测或空间热密度。

### Local acquisition batches / 本地分批采集

Use new archive names and trusted private folders. Each initial descriptor
contains process_lots.solve arguments without plan_only, protocol_sha256
or held files. Replace any CSV text value by {"csv_file":"relative.csv"}
inside the descriptor folder. UTF-8 CSV bytes including CRLF are preserved
through text decoding and re-encoding. Enable export_table on each desired
system. A later descriptor supplies only holdout and, if selected, followup,
each in the raw_csv format above. Use the same ID as the original study.

```sh
python -BI -m os_photonics.process_files write plan.zip --source synthetic --study A planA.json --study B planB.json
python -BI -m os_photonics.archive read plan.zip A
python -BI -m os_photonics.process_files write checked.zip --source synthetic --previous plan.zip --study A laterA.json
python -BI -m os_photonics.archive replay checked.zip --atol 0 --rtol 0
python -BI -m os_photonics.process_files receiver checked.zip A fresh | python -BI -m os_photonics.process_table
```

In Python use process_files.write(destination,[(name,path)],source=note)
and process_files.receiver(filename,name,system). Inspect result.count_plan
when requested. A new archive includes only submitted IDs. Each supplement
reuses the saved training inputs and protocol digest. Keep both archives.
Use --max-bytes to bound each new descriptor plus distinct CSV files.
It excludes previous archives, expanded requests, solver memory and outputs.
One study and the manifest must fit memory. A bad input row gives exit 1
after later rows. ok records successful processing only. Inspect acceptance
on the receiver and study. Retain the original inputs for failed rows.

按研究编号分批归档，首次给不含留出文件的参数，CSV 原文可替换为同目录
相对文件引用。查看计划后另给 holdout 和选中的 followup，沿用原编号。
新档只包含本次提交项。输入字节上限不含旧档和求解内存。逐项核对状态与
整机验收，保留私有原件和可信清单。安装后运行 python -BI tests/process_files.py，
合成案例移走训练文件仍可接入留出、整档复算，独立标准库读出由未决变为通过。

### Joint pupil scans / 联合谱角扫描

In `process_lots.solve`, `raw_csv.profiles` or each `profile_set` file may
include an absolute signed incidence angle (degrees, strictly between
−90 and 90) in every bin. Each pair within a profile is unique.
Use integrated incoherent weights for just the listed pairs.

```csv
profile,wavelength_nm,angle_deg,weight,relative_response
pupil,430,0,2,
pupil,430,65,1,
pupil,900,65,5,
```

For observe, prospective and target rows use `profile="pupil"` and
`samples=[dict(weight=1,polarization="s")]`. Omit angle on these samples
only with a joint file. Keep relative_response blank for power targets.
For fresh systems give the design its own `profiles` file object with
source, kind and text, and replace weight by total power_W in each sample.
This is incident illumination, so also leave relative_response blank.
The power splits in proportion to integrated weights. Reuse the same
file explicitly only if both distributions match. Exported receiver rows
are already expanded. See `tests/process_joint_scan.py` for local files,
a frozen holdout, independent oblique Airy check and standalone reader.

在原始 profiles 或各候选线型文件逐格给有符号绝对入射角（度，严格在
−90 与 90 之间），每个线型的波长和角度组合唯一。只用列出的非相干积分
权重，行样本省略角度。训练、留出、补测和工艺目标均可按名称引用。
整机另给 profiles 文件对象，按比例分配各偏振样本的总 power_W。工艺目标和
整机照明的 relative_response 留空，只有照明与仪器分布相同时才显式复用文件。
合成空气中 75 nm、n=2 单膜 s 光独立 Airy 反射率 0.613886，若误用边缘分布
乘积则为 0.626331。移走扫描文件后，归档留出和独立读表得到 1 mW 入射下
透射 386.114 µW。未推断缺失谱角格、相干性或真实线型误差。

### Calibration after follow-up / 补采后的校准参数范围

Set `calibration_ranges=True` in `process_lots.solve` with shared meters,
starting at the blind plan. Inspect each material (and each profile if
applicable). Non-excluded shared_training and shared_joint results include
outer_calibration by instrument. With a followup file, shared_before_followup
records training plus holdout alone. Decisions, selected options and blind
forecasts retain their original evidence split.

For each meter multiply all inverse-gain constraints by that meter's
positive gain, fixing its scaled inverse gain to one. Gain and shifted
dark coefficients become linear. Rational simplex extrema are rounded
outward. This costs two extra optimizations per reported coefficient per
stage. The constraints preserve common references, standards and repeated
fractions but use the hull per optical row across process boxes. Marginal
endpoints can be incompatible with each other. These are set bounds with
no probability model, and possible cases can still lack a physical solution.

共享仪器在冻结计划时即启用 calibration_ranges。按材料和候选线型查
shared_training（训练）、shared_before_followup（有补测时单列加入留出）
和 shared_joint（联合）的 outer_calibration，排除时不报范围。按目标仪器
正增益缩放所有约束，以有理单纯形求各系数极值并向外舍入。各阶段每个系数
增加两次优化。保留共同标准和重复读数约束，但各光学行取跨工艺盒外包，
端点不能任意组合，未决范围也不保证存在真实解。盲预测和选项不回填。
`tests/process_posterior.py` 合成四分之一波膜 R=0.36，计数为
380 + r t + 0.25 t²。训练、5 秒留出和 10 秒补采后 r 依次约为
[−4,4]、[2.6,3.4] 和 [2.9,3.1] 计数/秒。把补采改为 500 计数则排除。
`tests/process_transfer.py` 共享半功率标准在第二台仪器 ±5 计数对应增益
[1990,2010]。均为合成数据。

### Offline optical work reservation / 离线批量光学预算

```sh
python -BI -m os_photonics.process_files estimate plan.json
python -BI -m os_photonics.process_files write batch.zip --study A plan.json --study B next.json --source synthetic --max-work 150000 --batch-work 210000
python -BI -m os_photonics.process_files estimate later.json --previous batch.zip --name A
```

`process_files.estimate` counts the same optical work units as the
processcover guard, before expanding sample products or launching Node.
For each row multiply max_boxes (default 1023), one plus front and rear
layer count, sample count and referenced bin count. Sum across all lots,
models and scan alternatives. Add each fresh system over all models even
if training could exclude some, counting rays twice for table export.
This is a scheduling bound. Input validity, the per-case kernel cap, LP
runtime, actual memory use and evidence archive size remain separate.

`process_files.write` accepts optional max_work per study and batch_work
per invocation. Rejected rows reserve nothing. Once admitted a row keeps
its full reservation even if a later solve fails. Use max_bytes separately
for new descriptor and CSV data.

estimate 在无 Node 时也可预估。逐行按最大盒数（默认 1023）×（前后膜层数
加一）× 样本数 × 引用线型格数，累加全部批次、材料和候选扫描。整机按全
材料预留，导表再计逐光线工作量。max_work 限单项，batch_work 按顺序限
本次整批。超限行不占额度，获准后即使失败也不退款。补采按归档原任务重估。
合成联合谱角例含 73,656 批次和 24,552 整机单位，合计 98,208，整批预算
196,415 只够一份。该量不含校准优化、内存、耗时与档案大小。max_bytes
另限本次新输入，预估不替代数据校验及内核单例上限。

### Conditioned system predictions / 联合证据后的整机预测

```python
from os_photonics import process_lots
blind = process_lots.solve(**completed_raw_study)
updated = process_lots.posterior(blind)
print(blind["acceptance"], updated["conditioning"], updated["acceptance"])
```

For a completed raw study, retain every material and scan pair with a
feasible or possible joint explanation. Drop a material only if all its
scans are excluded. Recombine fresh design power ranges and exported
table rows over those materials, keeping every new process box. Only
confirmed feasibility enables a decision. This consumes the holdout.
Independent validation of the updated model needs new data. Evidence
constrains the material and instrument hypotheses. The system's own
illumination is still specified separately.

Use `stage="before_followup"` to inspect the intermediate result when
calibration_ranges was enabled with followup. Supply `conditioning="joint"`
or `"before_followup"` to process_film.bind or process_files.receiver,
or use
`python -BI -m os_photonics.process_files receiver held.zip one fresh --conditioning joint`.
The standalone reader reports conditioning including acquisition hashes
and material-specific scan choices. A layer control plan reports
conditioned_pass for these tables. Default exports keep the blind models.

在完整原始研究结果上调用 posterior，保留各材料下联合可行及未决的线型。
若某材料全部线型均排除才剔除该材料。整机重新合并功率范围并筛选表格，
保留新工艺的全部盒和独立照明。无已证可行解则不下结论。该预测已使用留出，
再次独立验证需要新数据。开启 calibration_ranges 且有补采时可查
before_followup 中间结果。双侧膜系绑定和离线导表显式选 conditioning，
默认仍用原盲算。读表标明阶段、采集摘要、材料与线型。合成
`tests/process_posterior.py` 保留原盲算两种材料与未决判定，联合证据只余
n=2，1 mW 入射透射 640 µW，独立读表与单盒绑定均通过。补测矛盾则无预测。

### Shared calibration work limits / 共用标定求解限额

Supply e.g. `lp_limits=dict(max_cells=2500,max_total_cells=500000,
max_pivots=20000,max_solves=1000)` to process_lots.solve or in the
process_files descriptor. Any nonempty subset of positive integer caps
enables the rational simplex path even for a single shared meter.
`lp_usage` reports the peak dense tableau entries (including RHS),
sum of entries at construction, pivot count and solve count without
the max_ prefix. These span all alternatives, training, projections,
joint checks and forecast bisections in one call. Caps are checked
before allocating each dense tableau or executing a pivot. A breach
raises ValueError and process_files records a failed study. Optional max_bits checks the larger reduced numerator or denominator
bit length at construction and every tableau assignment. max_table_bytes
checks a reproducible dense storage estimate before construction (one
bit minimum) and as that width grows. For m rows and C entries charge
64(m+1)+8m+C(104+8 ceil(bits/30)) bytes per table using its own peak
width. This models list headers, pointers, Fractions and unshared 30-bit
limbs. It excludes list slack, sparse inputs, indices, temporary arithmetic,
objective, optical work and other process memory. Use a separate OS limit
for RSS. The protocol freezes limits, so reserve room
for later holdout and followup work when planning.

在 process_lots.solve 或 process_files 描述中设置 lp_limits 的任意
非空正整数限额组合。所有共用仪表改走有理单纯形法。lp_usage 依次统计
单表峰值格数（含右端列）、建表累计格数、换基次数和求解次数。一次调用
跨模型、线型、拟合、留出、补采、投影和盲算共用额度。在建稠密表或换基前
超限抛错，归档标失败。max_bits 在建表和换基逐格检查约分后分子与分母的最大位长。
max_table_bytes 在建表前按最小一位估算，再按表内峰值位长动态更新。
上式按每格独立整数估计稠密表，未计列表余量、稀疏输入、索引、临时运算、
目标及光学工作量，进程内存硬限需另设。冻结协议时给后续联合计算留余量。`python -BI tests/process_lp.py`
核对独立多边形分支与同额重放，并检查八种限额各减一和追加留出超限。

For a broader memory model, max_sparse_entries counts stored coefficients
(including explicit zeros), RHS and objective entries in one solve.
max_workspace_bytes adds two sparse systems, index lists, solution
references and eight temporary rationals to the dense estimate. Let
S(b)=104+8 ceil(b/30), i be input bit width including the objective,
w be current peak tableau width, t be one plus objective entry count
and E be sparse_entries for this solve. The extra charge in bytes is

```
2 [256(m+1) + E (96 + S(i))] + 192 + 40(m+n) + 8n
+ 8 S(max(3w+1, t(w+i)+bit_length(t)))
```

Here n excludes the RHS. This allows for a scaled copy, pivot products
and a rational objective sum. Checks start after assembling sparse inputs,
before the dense allocation, and update as w grows. The estimate excludes
allocator slack, runtime internals and surrounding job storage. The
synthetic blind control peaks at 87 entries and 70128 modeled bytes
including 19672 dense bytes. Peak fields can occur on different solves.

max_sparse_entries 按单次求解计入实际存储的系数（含显式零）、右端和目标项。
max_workspace_bytes 在稠密表之外按上式另计两份稀疏系统、索引、解向量引用和
八个临时有理数。i 是含目标的输入位宽，w 是本表峰值位宽，t 是目标项数加一，
E 是本次稀疏项数，n 不含右端。稀疏系统已组装、稠密表尚未分配时开始检查，
随 w 增长更新。未计分配器余量、运行时内部开销和外围任务。合成盲算峰值
87 项、70128 字节（稠密表 19672 字节），各峰值未必同时发生。

### Continuous scan mixtures / 连续线型混合

Use `raw_csv["profile_mix"] = {"a": file1, "b": file2}` for a continuous
convex hull of two or more complete scan files in the profiles CSV format.
Tag only observation or prospective rows with profile. Targets and fresh
system illumination remain independent. Each scan first gives its own
normalized detected fraction (or absolute fraction in absolute mode).
One unknown nonnegative vector summing to one mixes these **fractions**
across all rows, times, instruments and lots. Use this for stable
incoherent mixtures with shared coefficients. Raw scan amplitudes,
coherent superposition and arbitrary shape evolution require another model.
Use profile_set instead when only the listed alternatives are allowed.

For a given optical box the endpoint bounds L, U give
`sum(w L) <= fraction <= sum(w U)`. A common power variable per
replicated reading and the drift constraints share that simplex in
the outer LP. An inner witness admits the entire interval at the same
weights. Forecasts also use training weights in the held query. See
witness.profile_weights and, with calibration_ranges, outer_profile_weights
beside outer_calibration. These are marginal extrema over all box hulls.
Check profile_fractions on each holdout for individual blind endpoints.
Limits in lp_limits apply to mixture projections too.

用 raw_csv.profile_mix 按编号给两份以上完整线型文件，格式同 profiles。
仅观测和备选测量行引用线型。各文件按自身权重及响应先算出归一化或绝对
探测份额，再将这些份额以同一组非负、和为一的连续权重混合。适用于各仪表、
各时刻与各批次共享混合系数的稳定非相干响应。不能直接混原始幅度，不能
表示相干叠加或任意随时间变形。仅允许离散候选时仍用 profile_set。
每一光学盒按端点上下界加权，外包允许区间内的共同重复读数，内证要求整段
可行。盲算沿用训练约束。witness.profile_weights 给出一组可行混合，
calibration_ranges 开启时 outer_profile_weights 给全部盒外包的边际极值。
留出记录 profile_fractions 列各端点。目标和新设计的照明独立。

`python -BI tests/process_mix.py` uses synthetic Airy spectra and SciPy
HiGHS. Both discrete scans fail training, while their continuous mixture
predicts 276.8–291.2 counts before holdout. A conflicting reserved row
excludes the model without changing the forecast.
合成 Airy 与独立线性规划核对，两个端点均排除而连续混合可行，冲突留出
排除模型且盲算不变。

### Lot-linked posterior regions / 保留批次工艺盒关联的后验

For raw counts, set `process_regions=True, calibration_ranges=True` at
planning time. Read `models[i]["shared_training"]["regions"]`, the
analogous shared_joint and shared_before_followup fields (per profile
when using profile_set), or `posterior(result)["process_regions"]` for
retained cases. Each region groups one list of processcover boxes per
lot. Only combinations within that Cartesian product share its outer
calibration, mixture weight and optical fraction bounds. Fraction ranges
are optical hulls before meter filtering within each group. Extrema need
not be jointly attainable. A witness proves existence for its listed
boxes. Possible regions stay in the cover. A fresh system has its own
independent process domain.

The search continues past its first witness and reserves enough of
max_groups to project every remaining branch. A coarse region retains
multiple cells in at least one lot and sets the assessment budget flag.
Even fine cells may have residual optical width or exhaust max_boxes.
lp_limits also covers these extra projections. The root outer_calibration
and outer_profile_weights still describe the original unsplit relaxation.

原始计数冻结方案时同时启用 process_regions 和 calibration_ranges。
训练、联合及补采前各阶段的 regions 逐组保留各批次工艺盒、光学份额、
仪表和连续线型范围。posterior 的 process_regions 按保留材料及候选线型
列出所选阶段的结果。每组只对应组内各批盒的笛卡尔积。光学份额取该组
内部仪表筛选前的包络，各边际端点未必能同时实现。witness 仅证明所列盒
存在可行解，possible 继续保留，新设计仍用独立工艺域。找到首个见证后
继续分盒，max_groups 不足时给每个待查分支保留求解预算，多盒组标
coarse 并置 budget。细组仍可能存在光学宽度或耗尽 max_boxes。
根投影沿用初始整组松弛，额外投影计入 lp_limits。
`python -BI tests/process_regions.py` checks four synthetic thickness
combinations against an independent Airy point and a one-visit cover.
合成四组厚度组合核对解析 Airy 点与单次访问的保守覆盖。

### Repeat a count from an archived region / 从归档后验预测复测计数

For a completed process_regions archive use Python
`process_files.remeasure("done.zip","run",queries,stage="joint",lp_limits=limits)`
or pipe JSON into the installed command. Choose joint or before_followup.

```sh
echo '{"queries":[{"lot":"C","row":"witness","instrument":"M","time_s":7}],"lp_limits":{"max_solves":256}}' |
  python -BI -m os_photonics.process_files remeasure done.zip run
```

This rebuilds the calibration constraints for each archived region without
Node, source CSVs or a new optical solve. Repeated observations reuse their
unknown power, even across meters. Unobserved prospective rows use optical
bounds with the same mixture weights. Scaling the polytope by the requested
meter gain gives two linear objectives per valid query and region.
Predictions enclose expected counts before any new reading error.
Regional indices refer to the matching model and profile in posterior.
The combined hull includes possible and coarse regions. Each query is
marginal. Check outside_valid_s and no_region before using counts.
These conditioned predictions do not provide independent validation.

完整 process_regions 归档可用 remeasure 在 joint 或 before_followup
阶段预测仪表复测。无需 Node、原始 CSV 或光学重算。按组重建校准约束，
跨表复测同一批同一行共用功率，尚未测的备选行沿用相同混合权重和光学界。
用请求仪表的增益缩放后，每组每条有效查询求两次线性极值。结果尚未叠加
新读数误差，各条为边际范围。组号按 posterior 中对应材料和候选线型
从零计，汇总包括未决和粗组。域外或无保留组不给计数。已条件化的预测
不能充当独立验证。`python -BI tests/process_regions.py` exercises the
offline CLI with PATH empty after removing the descriptor.

### Condition the actual lot / 指定成品批次

Set `same_lot="C"` on a system before freezing a raw process_regions
study. Export both table and process boxes. Copy the job's stacks
(including witness and part), scale, axes, layer radii, resolution and
box budget exactly. Define shared errors on common axes and keep local
errors separate. The blind report still spans the original grid.
`process_lots.posterior(result)` now restricts integrated power and
single-ray tables to every retained C box, including possible and coarse
regions. Other systems remain independent. In a conditioned table or
hot receiver, `conditioning.cell_regions[model][index]` lists matching
profile and region indices in the selected posterior. A feasible group
does not certify every cell inside it. For a continuous thermal enclosure
use `process_film.bind(...,conditioning="joint",enclose=True)` followed
by `process_feedback.solve`. These are predictions after conditioning.

冻结原始标定方案前，在指定系统增加 same_lot="C"，同时开启 process_regions、
calibration_ranges、export_table 和 export_process_boxes。系统与标定共用完全
相同的膜系清单、误差坐标、分辨率及分盒预算。见证片和成品应在同一清单，
共同偏差共用轴，局部偏差分开建模。盲算保留全域。posterior 将积分功率、
逐光线表和后续温变整机限制在该批保留盒，包含粗组和未决组。按材料及盒序号
查 conditioning.cell_regions 可回溯所选阶段的线型与联合区域。组可行不保证
每盒可行。未绑定系统仍按独立工艺域处理，条件化结果不可当独立验证。
`python -BI tests/process_same_lot.py` checks synthetic 400 nm counts,
64 → 3 boxes, and a 521.600 µA Airy fixed point at 2.516 K rise.
合成 400 nm 计数将 64 盒缩至 3 盒，独立 Airy 热平衡核对温升与电流。

### Joint count windows / 联合计数窗口

To test several expected counts together, pass `windows=[[290,290],None]`
to `process_files.remeasure` or use JSON null in the CLI. Supply one
closed interval or null per query, with at least one interval. Include
reading error in each interval and constrain only valid times. Every
window enters one shared calibration LP per archived region, including
repeat power constraints across meters. Each region costs one feasibility
solve plus two solves per valid query if it survives. Top-level status
still describes the archive. Inspect `joint.status` for excluded,
no_region or possible. A surviving outer relaxation gives conditional
marginals, without certifying every combination of their endpoints.
The archive and its validation split stay unchanged.

在 remeasure 中用 windows 逐条指定期望读数的闭区间或 null，至少约束
一条。预先计入读数误差，仅在有效时域内加约束。每组将全部窗口和原
校准条件一并求解，跨仪表复测共享功率。每组先做一次可行性检验，
保留组每条域内查询再求两次极值。原归档状态保留，查看 joint.status
区分排除、无区域与可能。条件边际端点未必能同时达到。
`python -BI tests/process_regions.py` checks synthetic linear drift
(290 at 7 s implies 280.133–284.133 at 10 s) and a second meter
at twice the gain. 合成线性漂移和双倍增益仪表均按解析关系核对。

### Time-varying line scans / 时变仪表线型

Add `"profile_times_s":[0,5,10]` alongside `raw_csv.profile_mix` in
the frozen descriptor for a piecewise linear mixture on a shared clock.
Use at least two strictly increasing times. At each knot solve for one
normalized mixture shared by all lots, meters and measurement rows.
Interpolate **normalized** weights between knots. The original constant
model remains the default. The timed `outer_profile_weights` and witness
`profile_weights` are lists of time_s and weights. Each knot adds one LP
variable per scan, and each projected weight costs two optimizations.
Optical work is unchanged. Check lp_limits for the additional work.

Repeated readings and joint count windows reuse a common power per
lot, row and knot. Across multiple active knots including repeat queries,
the outer LP shares a static optical fraction per lot, row and profile.
For each uncertain fraction normalized to x in [0,1] it adds one common
variable and a product variable z per active knot of weight w, with
max(0,w+x−1) ≤ z ≤ min(x,w). These McCormick bounds enforce exact
products for pure profiles but can leave ambiguous mixtures unresolved.
With pure scan a at both knots, 250 counts forces 250 at the second
knot under constant known calibration, excluding 251. A switch to pure
b restores the full 0–1000 range in the synthetic control. The inner witness covers the entire interpolated interval.
Model gain, dark drift and reference counts separately. Sample readings
and count windows outside the knot span are invalid. Forecasts and repeat
queries there return outside_profile_times_s without extrapolation.

冻结方案时在 raw_csv.profile_mix 旁给出 profile_times_s，至少两个严格
递增时刻。每锚点求一组归一权重，所有批次、仪表及测量行共用，锚点间
按同一时钟线性插值。默认仍为常量。时变模式按 time_s 和 weights 列出
各锚点边际范围及见证。每个锚点每条线型增加一个变量，每个权重投影
求两次极值，光学工作量不变。按批、行和锚点共享复测功率。
多个有效锚点（含复测查询）对同批同行同线型共用一个归一光学响应 x，
每锚点增加一个乘积变量，用上述 McCormick 外包络约束与权重的乘积。
纯线型时乘积精确，混合情形仍可未决。合成恒定标定下两锚均为纯 a 时，
首锚 250 计数排除次锚 251；次锚改纯 b 则仍允许 0–1000。内层见证覆盖完整插值
区间。增益、暗漂移及参考计数单独建模。域外样品读数和约束窗口拒收，
预测域外标记 outside_profile_times_s。
`python -BI tests/process_timed_profiles.py` checks synthetic quarter-
and half-wave scans with weights .2 → .8 → .4, a blind 262.8 count
and a 241 count conditioned midpoint. 合成四分之一波与半波膜按解析值核对。

### Carry repeat windows into the instrument / 把复测窗口传至温变整机

For a completed process_regions study, supply a separate `recheck`
argument to process_lots.solve or put it next to holdout in the
process_files completion descriptor. For example:

```json
{"kind":"synthetic","source":"example repeat",
 "queries":[{"lot":"C","row":"witness","instrument":"M","time_s":5}],
 "windows":[[200.428,212.428]]}
```

Use the same queries and expected count windows as remeasure. Cite
the actual kind and source. Select `posterior(result,stage="recheck")`
or `process_film.bind(...,conditioning="recheck",enclose=True)` before
process_feedback.solve. The receiver and remeasure archive commands
also accept this stage. Only this stage uses these windows. It recomputes
inner witnesses and outer projections from the original optical cells,
including any prior followup. Regional indices belong to this stage.
The blind protocol, joint report and independent validation split remain
unchanged. The windows are post-validation evidence and are carried in
conditioning. An empty surviving set leaves acceptance unresolved.

在 process_regions 研究完成时，给 solve 传 recheck，或在完成归档描述文件
中与 holdout 并列给出。标明实测或合成及来源，查询和期望计数区间同
remeasure。选择 recheck 阶段后，按原始工艺盒、已有补采和新增窗口重算
内层见证、外层投影和同批成品。区域编号限于本阶段。归档 receiver、
remeasure 及连续膜系 bind 支持此阶段。复测窗口属于验证后证据，随
conditioning 传递，盲算协议和联合验证保持原样。无保留盒时验收未决。
`python -BI tests/process_recheck.py` checks synthetic time-dependent
scans and same-lot thermal replay against an independent Airy calculation.
合成双锚线型在 5 秒复测后保留 4 盒中的 2 盒，独立热平衡电流 512.600 µA。

### Choose repeats for receiver decisions / 根据整机门限选择复测

After validation use the exact arguments of a completed process_regions
archive to build one or more enclosed same_lot film bundles. Optionally
apply thermal feedback with fixed or mixed heating. Each required configuration
supplies a bundle and detector rows. Run offline with
`python -BI -m os_photonics.process_files plan-counts done.zip test`
and JSON on stdin or call Python directly.

```python
study = archive.read("done.zip","test")["input"]["arguments"]
cold = process_film.bind(study=study,system_id="part",films=films,
                         conditioning="joint",enclose=True)
hot = process_feedback.solve(bundle=cold,**heating)["bundle"]
request = dict(receivers=[dict(bundle=cold,rows=cold_limits),
                          dict(bundle=hot,rows=hot_limits)],
               options=options,budget=3,max_pairs=65536,stage="joint")
result = process_files.plan_counts("done.zip","test",**request)
```

Give 1–12 count_options-style candidates on any lot, including cost and
error_counts. For each region and receiver, disagreement across cells
stays unresolved. A definite failure in any required configuration
fails the combined requirement. All must pass for a combined pass.
Unresolved regions count on both sides and retain a self-pair. The plan
maximizes opposing pairs separated by at least one disjoint pair of
closed count intervals after reading errors. Ties prefer lower cost
then fewer acquisitions. Remaining pairs use region IDs from this
report. This score depends on the partition and gives no probabilities
or guarantee of an inner witness. Inspect status before interpreting
the decision. Use lp_limits for count projections. For a thermal bundle with illumination_vertices,
supply rows as one list per vertex in heating order. Use the same detector
contract at every vertex. All vertices must pass for a cell to pass.
A current or power hull entirely outside a channel limit can exclude
the cell. Opposite endpoint misses alone remain unresolved, as do
failures only of additional contrast or port constraints. A later recheck can condition on actual outcomes.

验证后，按完成归档中的原参数生成同批连续膜系包，按需计算固定或混合加热。
每种必需工况给出包和探测行。任一工况确定失败则联合失败，全部通过才算
通过，区域内分盒意见不一标未决。沿用 count_options 格式，任选批次给
1–12 项。未决区域可能通过或失败，保留自身配对。预算内最大化扣除读数误差
后仍能分离的相反判定对数，同分优先低成本再少测次。剩余配对按本报告区域
编号查询。分数受分盒影响，不代表概率或存在性证明。限制 max_pairs 及
lp_limits。混合加热时 rows 按各加热顶点顺序提供多组探测行，保持探测定义
一致。所有顶点通过才判该盒通过；电流或功率包络整体越界可判该盒失败。
两端向相反方向越界或仅对比度、端口约束失败仍保留未决。实测后可另做 recheck。
`python -BI tests/process_decision_counts.py` checks two synthetic
Airy counts, 166.976 and 343.048, a hot-only disagreement and an
offline budget choice. The 0.99–1 mW mixture preserves the split,
while opposite misses over 0.3–1 mW remain unresolved.
合成两材料冷态均通过，0.99–1 mW 热态出现分歧，0.3–1 mW 两端反向
越界时保留未决。

### Independent designs from one lot / 同批独立设计

Before freezing the protocol, set a system's `same_lot`, export options
and process_regions as above. To use its own stacks, grids and budgets,
also set e.g. `latent_axes=[{"job":"layer:0","system":"layer:1","sign":-1}]`.
Each pair shares one normalized coordinate in [0,1] across the two
declared ranges, with -1 reversing the system coordinate and +1 preserving
it. Select nonconstant axes once per side as `scale`, `layer:<zero-based
radius index>` or `error:<error_axes id>`. Supply the physical transfer
assumption in the design source. All unlinked axes and local layer errors
stay independent. Without latent_axes the original exact-grid join applies.

The posterior keeps every product box touching a retained projected lot
box, including closed faces. It evaluates whole boxes, so coarser product
grids can increase uncertainty. Runtime includes the product of distinct
projected grid sizes. The table stores axis indices and ranges. Cell links
continue into film binding, thermal replay and repeat planning.

冻结前在同批成品系统加入上述 latent_axes，可独立设定膜系、网格和预算。
两侧按各自声明范围归一到 [0,1]，sign 为 +1 同向、−1 反向。可选整体
比例 scale、厚度半径序号 layer:0（从零起）和误差轴 error:名称。每侧每个
非常量轴只能绑定一次。请在来源中记录物理假设。未绑定轴和局部层误差独立；
省略此项仍要求同一清单和网格。按闭区间投影相交保留整个成品盒，因此粗网格
可能扩大不确定性。比较量随两边不同投影数之积增长。表中记录轴序号和范围，
区域关联可供热态复算与复测选点使用。`tests/process_same_lot.py` 的合成
见证片 +3 nm 对应双层成品 −6 nm，64 盒缩至 6 盒，另一层独立偏差 −1、
0、+1 nm 的 Airy 电流均被包围。Synthetic Airy check with a second
independent layer error at both ends and center, 64 → 6 boxes.

### Append repeat rounds / 逐轮复测归档

Use a completed process_regions archive with a separate holdout and
no recheck as `previous` for `process_files.write`. Supply one descriptor
per study, for example

```json
{"budget":2,"round":{"id":"survey","cost":1,"source":"synthetic",
 "kind":"synthetic","queries":[{"lot":"C","row":"witness","time_s":5,"instrument":"M"}],
 "windows":[[0,500]]}}
```

Write each subsequent round to a fresh archive from its predecessor,
omitting budget and using a new round id. Costs are declared positive
integers in the caller's units for the whole round. Record actual costs
even when the acquired queries differ from the proposal. Each window
bounds an expected count with measurement error included. Rebuilding the
study reapplies all rounds jointly, preserving the blind protocol and
joint stage. A standalone study can also take `recheck={"budget":2,
"rounds":[...]}`. Keep the old single-window-set format for one-off use.

Rebind from the new archive with conditioning="recheck". Use
stage="recheck" for remeasure and plan_counts. The planner limits the
next proposal to the smaller of requested and remaining budgets and
reports plan.account. Historical joint-stage projections ignore later
rounds. No purchase or instrument control occurs.

以已补独立留出、尚无 recheck 的 process_regions 归档为 previous，首轮按
上例传入总预算和 round。之后逐轮从上一份归档写新文件，省略 budget 并使用
不同轮次编号。整轮实际费用按用户自定单位填正整数，允许与原提议不同。窗口
是计入测量误差后的期望计数范围。每次联合重算所有轮次，保留原盲算协议和
joint 阶段。单次输入亦可用上述 budget 和 rounds 列表。旧式单轮输入仍有效。
用新归档按 recheck 重新绑定热态系统及选点。plan.account 返回余额，提议以
本次额度和余额中较小者为限。历史 joint 不含追加记录。不控制设备或付款。

`tests/process_decision_counts.py` checks a synthetic budget of 2, two
unit-cost acquisitions retaining only n=1.6, and refusal of a third.
合成总预算 2，两次各耗 1 后仅留 n=1.6，第三次超支被拦。

### Return raw counts from the selected plan / 选点后回填原始计数

For a nonempty selection on the latest joint stage without recheck or
latest multiround recheck, keep the planning report. Its plan.ticket
binds the archive inputs and selected options to the decision evidence
(digest of receivers, regions and plan before ticket and account).
Use this alternative round descriptor with process_files.write and
the same previous archive. Include the total budget on the first round
as above.

```python
acquired = dict(id="acquired",ticket=result["plan"]["ticket"],
                counts={"precise":167},source="synthetic",kind="synthetic")
descriptor = dict(round=acquired)
```

Supply one raw count per selected ID. The archived ticket retains times,
meter, lot, query, declared cost and absolute count error. Each observation
uses its original count and error directly in the rational constraints.
If calibration or costs change use explicit windows and actual costs
instead. The archive append checks the previous input digest. Standalone
replay checks ticket contents but has no previous archive to authenticate.
These digests detect edits, they do not authenticate a source.

在无复测记录的 joint 或最新多轮 recheck 阶段，选点非空时保存计划报告。
将 plan.ticket 和按选项编号填写的原始计数按上例传给 process_files.write，
previous 仍用选点时的归档，首轮另给总预算。保留仪表、批次、采样时间、
选项、费用、绝对计数误差和决策摘要。直接用原始计数和误差建立有理约束。
费用或标定变化时改用显式窗口和实际费用。归档追加核对上一份输入摘要，
独立重放仅核对票据自身。摘要可检出改动，不能认证来源。
`tests/process_decision_counts.py` checks synthetic 167 ± 1 against
[166,168], and rejects edited and stale tickets. 合成对照验证两种输入
等价，篡改及过期的票据均被拒收。

### Joint feasibility across finished designs / 多种成品同时达标

Optionally pass `max_joins=4096` to plan_counts. In regions where
individual decisions leave ambiguity, intersect nonfailing cell indices
across configurations of each system. For distinct designs on the same
lot, pull those cells back to the shared witness axes and check closed
intersections with every retained witness box until a compatible choice
exists. Independent product errors stay local. Distinct lots have
independent process coordinates. If any required lot has no compatible
choice, joint_cells="excluded" and the region fails before selecting
repeats. A possible choice only preserves uncertainty. The study-wide cap
counts tested combinations of witness and product cells. Exhaustion
reports joint_cells="budget" and leaves the decision unresolved. Runtime
can grow as the product of cell counts.

plan_counts 可选 max_joins。对单项判定未能解决的区域，同一系统在各工况取
未失败盒编号交集；不同同批成品将盒投回见证坐标，与保留见证盒按闭区间
求交。独立成品误差和不同批次的坐标仍分开。任一必需批次无共同可行组合，
选点前即判此区域失败。找到组合只保留可能性。join_usage 统计本次调用已查
组合数，复杂度随盒数乘积增加，超限标 budget 并保持未决。

`python -BI tests/process_cohort.py` checks two lossless synthetic
400 nm systems with d1+d2=150 nm. Independent Airy thresholds requiring
78 nm on each yield exclusion after 81 combinations. A budget of 1
leaves it unresolved. Equal 75 nm thresholds retain the common boundary.
合成无损双成品总厚 150 nm，各需 78 nm 时查 81 种组合排除，限额 1 时
未决，各需 75 nm 时保留共同边界。

### Sort finished products under one budget / 共用预算分选多种成品

Call `process_files.plan_counts(done,"test",receivers,options,3,per_system=True)`
or add `"per_system":true` to plan-counts input to decide which products
can be used separately. A region keeps its combined decision and adds
by_system. Every configuration of the same system ID must pass together.
With max_joins, an empty intersection of nonfailing cells across these
configurations excludes that system. Incompatibility between distinct
systems can exclude the kit without excluding either product individually.

Each conflicting region pair counts once **per system** toward max_pairs
and the score. One reading incurs its cost once even if it resolves several
products. plan.by_system reports pair and separation totals. Each remaining
entry is [region ID, region ID, system ID]. This optimizes equal weight
per conflict, with no assumed yield distribution or product cost.
Ticket return and repeat rounds are unchanged.

按成品分别决定用途时可开启 per_system。保留整套判定，增加各系统判定。
同一系统编号的所有工况都要满足，启用 max_joins 时无共同未失败盒即可排除
该成品。整套无法共存时仍可分别分选。每个系统各自的冲突区域对分别计分
并占用 max_pairs，共用读数仅扣费一次。plan.by_system 报各系统冲突和
已分离对数，remaining 每项依次为两个区域编号、系统编号。冲突等权，
未假设良率或成品价值，仍可按原有票据流程回填。

`tests/process_decision_counts.py` uses two synthetic systems with opposite
0.47 mA limits. Both candidate materials fail the kit. A single cost-2
reading separates both product decisions, while budget 1 leaves both open.
合成算例两种材料均使整套失败，两个成品按相反的 0.47 mA 门限分选。
一次费用 2 的复测可同时区分两个成品的判定，预算 1 时保留两项。

### Observe process memory / 记录进程内存峰值

On Linux or macOS, put `--peak-rss` before any process_files subcommand.
For example, run each job in a fresh interpreter to compare solver budgets.

```sh
python -BI -m os_photonics.process_files --peak-rss write plan.zip --study device job.json --source synthetic
python -BI -m os_photonics.process_files --peak-rss plan-counts done.zip test < request.json
```

Read the last stderr line as JSON after the command runs, including
partial batch failures. Stdout and the archive keep their usual format.
Python callers can read `process_files.peak_rss()`. Both paths report the
kernel's getrusage high-water marks in bytes for the process
(self_peak_rss_bytes) and the largest waited child (largest_child_peak_rss_bytes,
zero if none). These include runtime overhead and can include inherited pages
or earlier work. Peaks can occur at different times and include shared pages.
Keep the values separate. There is no simultaneous tree measurement, memory
cap or guarantee of output after an OS kill. Use lp_limits for work estimates.

Linux 或 macOS 在子命令前加 --peak-rss，运行后从标准错误末行取 JSON，
批量部分失败也可读取，标准输出及归档格式不变。Python 可直接调用
process_files.peak_rss()。按字节分别列出内核记录的当前进程峰值和已等待
结束的最大子进程峰值（无子进程时为零）。峰值含运行时开销，可能含继承页
和早先任务，建议独立进程逐案运行。共享页和不同时刻的峰值无法直接相加。
未提供进程树同时峰值、内存硬限制或强制终止后的报告。工作量估算仍见
lp_limits。tests/process_files.py compares estimate and a synthetic archive
write with Node. 合成对照覆盖纯 Python 估算与 Node 联算归档。

### Refine time-dependent count bounds / 自适应细分跨时复测乘积

Use `process_files.remeasure(done,"timed",queries,max_product_splits=16)`
or add max_product_splits to the remeasure JSON input. For a timed
profile_mix, each marginal count endpoint takes the best remaining LP
bound and bisects the shared normalized optical response with the largest
absolute product discrepancy there. Both closed halves impose local
McCormick inequalities at all linked times. Gain-scaled variables satisfy
g z = x w at an exact product. The rational LP checks both children.
An empty queue excludes that region for this projection. Inspect joint
for exclusions and the original archive status separately.

The positive split budget spans regions, queries and endpoints in traversal
order. Each split adds two solves to lp_limits. product_usage reports splits
and relaxed_extrema, the count of endpoints still violating products at
the cap. Such endpoints retain their outer bounds. Even zero discrepancy
does not certify that every optical response can coexist in a physical
coating. This option leaves the archived fit, blind forecast and recheck unchanged. The queue costs extra memory outside LP estimates.

归档 remeasure 可给正整数 max_product_splits。对随时间混合的线型，逐个
计数端点取当前最外侧解，按乘积偏差绝对值最大处二分共享归一光学响应，
各关联时刻同时更新局部包络。两个闭半区分别求有理线性规划，队列为空
才据此排除区域。原归档判定仍保留，另查 joint。各区域、查询和端点
按遍历顺序共享额度，每次二分额外计两次 LP。product_usage 报二分次数
及用尽额度后仍违反乘积的端点数 relaxed_extrema，这些端点保留外界。
即使乘积一致，也未证明所有响应对应同一膜系。队列另占内存，未计入
单次 LP 估算。原拟合、盲测和回填不变。

In tests/process_timed_profiles.py, equal half mixtures, one dark channel
and a zero reading require zero again. The upper count drops from 500 to
250 and 62.5 with one and three splits. One split excludes a 400 reading.
合成等比例混合、一通道全暗、首次读数为零，第二次也应为零。计数上界
由 500 细分一次至 250、三次至 62.5，一次已可排除 400。

Pass the same max_product_splits to plan_counts to refine candidate count
intervals before scoring. This works with per_system and max_joins.
plan.product_usage and plan.excluded_regions record the work and omitted
archive coordinates. Region IDs are local to this plan. The status and
receiver reports still describe the archived population. If all regions
are excluded, no options are selected and there is no decision population.
Because refinement shares the cap, option order can affect the score.
tests/process_recheck.py checks a synthetic heated receiver against
the independently computed count in its recheck window.

plan_counts 同样可给 max_product_splits，先细分候选计数界再评分，可同时
启用 per_system 和 max_joins。plan.product_usage 和 plan.excluded_regions
记录工作量与排除的归档坐标。区域编号仅在本计划内有效。原状态和接收机
报告仍对应归档总体，全部排除时无可供判定的区域，不选点。选项共用细分
额度，顺序可能影响评分。合成热态接收机对照检查独立计算读数仍在回填窗口内。

### Freeze adaptive feasibility checks / 冻结自适应可行性检验

To filter the posterior itself, set `max_product_splits=8` in
process_lots.solve or the initial descriptor with process_regions,
profile_mix and profile_times_s. The protocol digest binds this setting.
Every model and stage (training, joint, before followup, recheck) gets a
separate allowance, shared across its process groups. This keeps later
acquisitions from consuming the original training allowance. lp_limits
still covers the entire run.

Outer feasibility checks split inconsistent products with unit
homogenizing coordinate. They discard a group only after all branches
are excluded. See product_usage.splits and relaxed_checks in each shared
report. A remaining relaxed solution only keeps a possibility. The inner
witness test, marginal calibration and profile ranges
stay unchanged. The separate remeasure and plan_counts
budgets still control post-acquisition count extrema.

在初始工艺描述中配合 process_regions、profile_mix、profile_times_s
指定 max_product_splits，可让后验本身按跨时乘积细分。协议摘要冻结此值。
各模型的训练、联合、补测前、回填阶段分别分配额度，各阶段内工艺组共享。
后续采集不会占用先前训练的额度，lp_limits 仍覆盖整次求解。可行性检查
固定齐次坐标为 1，全部分支排除才丢弃该组。各共享报告的 product_usage
记录二分次数及额度耗尽时尚有偏差的检查次数 relaxed_checks。松弛解仅保留
可能性。内证判据、标定和混合权重边界不变。复测计数极值
和选点另给额度。tests/process_timed_profiles.py excludes the conflicting
400 reading in one split during assessment. tests/process_recheck.py
carries this protocol through the heated receiver. 合成验证一次细分排除
矛盾读数 400，另验冻结协议贯通回填与温变接收机。

### Prioritize individual parts / 复测分件权重

With per_system enabled, pass `system_weights={"part":4,"other":1}`
to process_files.plan_counts or include the same map in plan-counts JSON.
Give a positive integer for each distinct receiver system. Each separated
region pair earns its system's weight once across the selected measurements.
The optimizer maximizes that sum, then minimizes cost and test count.
The plan keeps raw pair counts alongside total_weight and separated_weight.
Weights enter the decision digest. They express user priorities per conflict,
not probabilities. More finely partitioned systems can have more conflicts.

启用 per_system 后可用 system_weights 对各系统的冲突赋正整数权重，须覆盖全部
接收系统。同一冲突由多个选项区分只计一次。先最大化区分的总权重，再依次
最小化开销和测量数。原始对数和加权总量并列保留，权重纳入决策摘要。
这是逐对优先级，细分更多可能产生更多冲突，不能解释成概率。
tests/process_decision_counts.py checks the synthetic choice switches from two
unit conflicts to one worth three. 合成对照从两对等权冲突转选一对权重三的冲突。

### Predict before unsealing / 开封前预测

With max_product_splits set, process_lots.solve directly optimizes the two
gain-scaled count extrema for forecast_counts and count_options. Only fit
readings and standards constrain the calibration. The holdout contributes
optical bounds to the objective. Each model gets separate allowances for
blind_counts_product_usage and option_counts_product_usage, shared in query
order within each list. The method field is scaled_product_extrema instead
of a bisection width. forecast_steps still applies without refinement.
If refinement excludes the training relaxation the query reports null
counts and excluded_training_relaxation. It cannot score a separation.

给定 max_product_splits 后，盲测和选点分别按列表顺序共用各自的分割额度，
直接优化增益缩放后的上下界。仅训练读数与标准约束标定，盲样光学范围只进
目标函数。报告两份用量和投影方法，未启用细分仍用 forecast_steps 二分。
细分排除训练松弛时计数留空，该查询不计区分。tests/process_timed_profiles.py
uses synthetic w0 x = 0, w1 x = 0.4, forcing w0 = 0. Two splits reduce
the upper blind count from 600.098 to zero. 合成静态响应非零，首时刻权重
必为零，两次细分把盲测上界从约 600.098 降至零。

### Sample concurrent memory / 采样并发内存

On Linux add `--tree-rss-ms 10` before a process_files subcommand.
The stderr JSON includes peak_rss fields and a tree object with the
maximum observed sum of resident bytes, process count at that sample,
requested interval, sample count and failed scans. Python callers can
start with `finish = process_files.sample_tree(10)` and call `finish()`
in a finally block. Each scan links visible /proc stat records by parent
PID from the calling process, including any unrelated children it owns.
Scans are sequential and may miss transient, reparented or inaccessible
processes. RSS counts shared pages repeatedly. This is a sampling
estimate, not an atomic peak or memory limit. Polling itself adds work.

Linux 下在子命令前给 --tree-rss-ms 10，标准错误同时报告原有峰值和进程树
各次驻留字节和的最大观测值、该次进程数、设定间隔、样本数和扫描失败数。
Python 调用需在 finally 中结束采样。每次扫描按父进程号从当前进程追踪可见
后代，可能包含其他任务。顺序读取可能漏掉短命、已改父或不可见的进程，
共享页重复计，采样本身也有开销。不能据此保证内存上限。
tests/process_files.py checks a live child and grandchild with a 16 MB
allocation. 合成验证包含同时存活的子孙进程和 16 MB 分配。
