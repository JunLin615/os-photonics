# From witness to receiver / 从见证片到接收机

Run the synthetic example after installation. 安装后直接运行内置合成示例。

```python
from os_photonics import solve

job = solve({"task":"guide", "model":"coating_batch"})["example"]
report = solve(job)["result"]
print(report["status"], report["ranges"])
for row in report["products"]:
    print(row["id"], row["fit"], row["holdout"], row["failed"])
    # Reuse the actual product at another wavelength / 复用成品模型
    print(solve(dict(row["model"], wavelength_nm=500, angle_deg=15,
                     polarization="p"))["result"]["R"])
```

```sh
echo '{"task":"guide","model":"coating_batch"}' | python -I -m os_photonics |
python -c 'import json,sys;print(json.dumps(json.load(sys.stdin)["example"]))' |
python -I -m os_photonics
```

The 350 nm process ceiling rules out H450. A 600 nm glass witness fits
both H150 and H300. The independent 400 nm product check favors H150.
Only H150 blocks enough pump and only H300 passes enough signal.
The joint answer is `none_pass`, even though each marginal range includes
a passing value. These illustrative thresholds have no hardware significance.

工艺厚度上限 350 nm 排除 H450。600 nm 玻璃见证片对 H150 与 H300 无法区分，
400 nm 成品留出数据支持 H150。只有 H150 抑制泵浦达标，只有 H300 信号透过达标，
所以没有同时合格的候选。阈值仅作合成演示。

## Supply your run / 替换输入

- Name the data and illumination in `source`. Use named `candidates` with unique
  `id` and product `stack` as in design. Put [calibrate](calibrate.md) fields
  except candidates in `calibration`. Its process filter and fit Δχ² alone
  control membership. A fully rejected process set returns process_rejected.
  Specimen mappings affect observations only. Use independent holdout data.
- Give each band a distinct `id`, `quantity` R or T and inclusive fraction
  `min`, `max` or both, unless grading only detector current. Each mutually incoherent ray specifies incident
  `power_W`, vacuum `wavelength_nm`, `angle_deg` from the front normal
  and local `polarization` s, p or unpolarized (equal powers).
  Transmission enters the substrate for film. With `substrate_thickness_nm`
  it exits the rear of the plate via backside, requiring round-trip
  `coherence` on the stack or each ray. Supply that field again on replay
  if only rays provided it. No phase between rays or downstream collection
  efficiency is inferred.
- Explicitly book any unsampled incident watts in `uncovered_W` (default 0).
  `known_R_W` and `known_T_W` exclude them. The requested `power_W` bounds
  add zero to all missing watts, then divide by total incident power for
  `fraction`. A band passes if contained, fails if disjoint and otherwise
  remains unresolved. Supply positive total power. Invalid samples error.
  Floating-point limits need engineering margins.

用 `source` 记录来源。每个候选提供唯一编号与成品膜系，`calibration` 沿用
[校准输入](calibrate.md)（候选除外）。仅按工艺约束及拟合 Δχ² 保留，
全部工艺不符时返回 process_rejected。见证片映射只用于观测，留出数据应独立。
各波段按编号给 R 或 T 比例闭区间，可单侧。每条互不相干的光线给入射瓦数、
真空波长（nm）、相对前表面法线角（度）与局部 s、p 或等权未偏振。
半无限基底计算进入基底的功率，有限厚度计算背面出射功率，后者须在膜系或光线
给往返相干度。未建模入射瓦数须显式计入 `uncovered_W`，默认零，按零至全额
传播并用总入射功率归一化。总功率须正。非法采样报错。没有光线间相位或后级收集模型。
边界比较需预留浮点裕量。

## Read the result / 读取判定

Check `calibration.scores` and `rejected` by zero-based index in
`candidate_ids`. Optional `max_fit_chi2` and `max_holdout_chi2` grade
scores separately. Missing data and omitted limits yield `missing` and
`ungraded`, respectively. A product fails on any failed band and passes
only if all pass. Overall `all_pass`, `none_pass`, `mixed` or `unresolved`
describes predicted performance among retained products only. Any unresolved
product makes the aggregate unresolved. Inspect the three id lists and
individual grades before using a model. Marginal `ranges` name endpoint
products and cannot be combined into a fictitious stack.

按从零起的候选索引查校准分数与淘汰记录。可分别指定拟合及留出 χ² 上限，
缺数据或缺限值分开标记。任一波段失败即为该候选失败，全部通过才通过，
其余未决。总结果只描述保留集的预测性能，有未决候选即未决。
选用模型前另查拟合及留出等级。各波段端点可能来自不同膜系，不能拼接。
有限候选不代表置信区间或出厂认证。

Check exclusions in input order for product ids removed by process
or fit. If all fail the process filter, coating_batch and coating_files
now return process_rejected (previously an error). Products and ranges
are empty. No fit, holdout, receiver or probe score was computed. This
differs from none_pass where simulated bands fail on retained models,
and from no_products where design exported no trials. Direct calibrate
continues to reject an empty feasible set.

按输入顺序在 exclusions 查工艺与拟合淘汰的编号及原因。全部工艺淘汰时
coating_batch 和 coating_files 返回 process_rejected（原为报错），没有
拟合、留出、接收或探针预测。none_pass 表示保留模型接收均不达标，
no_products 表示设计阶段未导出。直接 calibrate 仍拒绝空可行集。

## Local CSV workflow / 本地光谱文件到联合判定

Run this synthetic example with the installed package. To use local
measurements, supply your own design, receiver and file list. The same
three keys as JSON on stdin work with `python -I -m os_photonics.coating_files`.
Use trusted inputs only. Paths are local to the invoking process.

```python
from pathlib import Path
from tempfile import TemporaryDirectory
from os_photonics import solve
from os_photonics.coating_files import run

examples = solve({"task":"examples"})
design = dict(examples["design"], scenarios=[])
receiver = examples["coating_batch"]
del receiver["candidates"], receiver["calibration"]["observations"]
receiver["calibration"]["specimens"][1] = dict(
    id="part", source="candidate itself", use_product=True)
with TemporaryDirectory() as root:
    files = []
    for specimen, split, row in [
        ("witness", "fit", "600,0,s,4,1"),
        ("part", "holdout", "400,0,s,36,1")]:
        path = Path(root) / (specimen + ".csv")
        path.write_text("wavelength,angle_deg,polarization,R,sigma_R\n" + row + "\n")
        files.append(dict(path=str(path), source="synthetic Airy", kind="synthetic",
                          instrument="ideal", specimen=specimen, split=split,
                          quantity="R", wavelength_unit="nm", power_unit="percent"))
    report = run(design=design, receiver=receiver, files=files)
print(report["checks"])
assert solve(report["batch"]["input"]) == report["batch"]
```

Use a design or refine request. All exported process-compatible trials
enter the batch. Inspect design.result for the original ranking and
excluded cases. No products yields no_products. Use [spectrum
CSV](spectra.md) with one R or T channel selected per file and positive
sigma. Optional file field band supplies rectangular_band keyword
arguments. Use kind measured for instrument data. Whole files go into
one split. Repeated file digests are rejected, but only the caller can
establish independent acquisition and control correlated errors. Archive
the original files alongside the source digests and both solver records.

Checks cover fit-retained products. Passing requires the original optical
targets for that trial, both chi-square limits and every receiver band.
A failed grade dominates, otherwise missing limits or uncertain coverage
leave the decision unresolved. Here neither product passes. Changing the
held reading from 36% to 0% interchanges the validation grades without
changing membership.

以上合成例可直接安装后运行。实际使用请提供自有 design 或 refine、接收机
和本地文件，实测注明 measured。每份 CSV 选择一个 R 或 T 通道并提供正标准
不确定度。band 可传 rectangular_band 参数。整份文件只能归属拟合或留出一方，
拒绝相同文件摘要，仍需自行保证独立采集并处理相关性。留存原文件、摘要与
两次求解记录。只用可信文件路径。

设计侧查原排名、工艺违规及无成品状态 no_products。checks 只列拟合保留集，
单一工况须同时满足原设计目标、两项卡方限值及所有波段。任一失败即失败，
否则缺阈值或覆盖未决则联合判定未决。此例无联合通过。把留出从 36% 改成
0% 只会交换两项验证等级，保留集不变。

## Registered deposition sites / 配准膜厚图

After installing, run `python -I examples/site_receiver.py` from the
checkout. It reads [deposition files](deposition.md) with a synthetic
two-site map. At 600 nm the center has R = 0 and the edge R = 0.36.
Shifting a 1 W beam from 25% to 75% on the edge raises reflected
power from 0.09 to 0.27 W. Only the first passes a 10% ceiling. The
edge thickness of 75 nm also violates the 100 nm process floor in
batch.json. The example deliberately evaluates the optics of the
as-built part without activating the calibration process filter.

Set calibration.site_map to an object with source, material_ids in
deposition order (front then rear) and points. Each point needs a
unique id, x_mm and y_mm in one surface frame, and a delta_nm vector.
Use os_photonics.deposition.site_map(batch) with the original import_batch
result for one or both faces. Retain provenance. Delta is **added** after candidate
drift. An imported part reproduces the original thicknesses only on
the reference stack. Reusing offsets across products assumes a common
additive map. The caller must justify that transfer and match layers.

Name a site on every ray and each use_product mapping. Witness mappings
still use the reference deposition. No interpolation, spatial coherence
or lateral propagation. Map weights are ignored, each ray supplies its
own watts. Route missing power to uncovered_W. Inspect site_models
for local replay. The model field is the reference. Explicit calibration
process limits apply to the reference and every site. Inspect rejected
for site_violations. In coating_files the design grade still covers
reference targets and site_bounds checks all mapped layer bounds.

上述脚本按测点编号连接厚度图、成品留出和光线。合成例边缘照明从 25%
升至 75%，反射由 0.09 W 升至 0.27 W。边缘 75 nm 已低于 100 nm 工艺
下限，此例有意保留成品光学结果，未启用校准工艺筛选。site_map 按前膜
再后膜提供材料编号与测点（同面毫米坐标及逐层纳米加性偏移），偏移在工况
之后叠加。跨候选沿用同一图是额外假设。光线和 use_product 映射必须指明
测点，见证片仍取参考沉积。只计光线自身瓦数，无空间插值或相干传播。
显式 process 限值检查参考及全图。coating_files 的 design 评级对应原参考
目标，另查 site_bounds 和各光线加权的接收结果。

## Two-face rerun / 双面成品复算

From the checkout run `python -I examples/plate_lot.py` after installation.
The script imports synthetic constants and thicknesses, refines both
faces of an incoherent glass plate at normal incidence, exports the
rounded trials, imports two local CSVs and checks every retained
product with the same spatial weights in both bands. The air-side
600 nm design target is at least 32% reflectance. The assumed shared H
drift is −2%, zero or +2%, with independent ±0.5 nm corners on the
two faces. The edge is 5 nm thinner per face than the center.

All 15 exported cases reproduce their original design metrics. Nine
remain after fitting at 500 nm on a front witness and all nine pass
the 700 nm edge holdout. With 75% of 1 W incident at the edge they
reflect 0.33977–0.34164 W at 600 nm and transmit 0.62551–0.63563 W at
500 nm. None meets the additional 0.64 W transmission floor. For each
case the script checks both powers against independent single-film
Airy reflectances and an incoherent geometric sum of rear returns.
The example uses synthetic standard uncertainties and a fixed finite
set of conditions. No continuous or measured guarantee follows.

安装后在仓库运行上述命令。合成玻璃板正入射、背面非相干返回，双面共用 H
厚度偏差 −2%、零、+2%，另各加 ±0.5 nm 角点。边缘两面各薄 5 nm。
优化量化后 15 个工况逐一复算与原设计一致。500 nm 见证拟合保留 9 个，
均过 700 nm 边缘留出。1 W 中 75% 照在边缘，600 nm 反射满足 32%，
500 nm 透射仅 0.62551–0.63563 W，均未达额外 0.64 W 要求。每个保留
工况都用单膜 Airy 公式及多次往返功率级数独立对照。无实测或连续保证。

### Alternative deposition histories / 不同沉积记录

Run `python -I examples/lot_library.py` with the installed package. In
this synthetic example, one unknown part could have index 2 and
150 nm at the center (A), or 1.5 and 200 nm (B). Each center is
half-wave at 600 nm. The edge thicknesses are 75 and 200 nm
respectively. Both fit the center reflection. Only A agrees with
the held edge reflection of 36%. With half a watt on each site,
A returns 0.18 W and B essentially zero. Both predictions remain
in the report.

For separate [imported records](deposition.md) in a Python list
`batches`, use these fields with the preceding file workflow.

```python
from os_photonics.deposition import design_candidate, site_map
design["candidates"] = [design_candidate(b) for b in batches]
maps = {b["provenance"]["batch"]: site_map(b) for b in batches}
report = run(design=design, receiver=receiver, files=files, site_maps=maps)
```

Give every record a unique batch name. Supply one map per design id
(for refine use selected). A map applies to all exported trials of that
design. In direct coating_batch calls put site_map on each candidate.
Omit calibration.site_map. The sites must have identical ids and mm
coordinates across maps. Supply a common registered frame and the same
illumination. Use the comparison only for alternatives explaining the
same observations. Run separately for distinct measured parts.
These discrete alternatives do not span continuous material uncertainty.

合成例 A、B 在 600 nm 的中心光学厚度都为半波，中心拟合无法区分。
边缘实际膜厚分别为 75 和 200 nm，只有 A 通过反射 36% 的独立留出。
两点各照 0.5 W，反射 0.18 W 和近零。两预测均保留。

用不同批号读入各自的材料常数与厚度图，site_maps 按设计编号指定，每个
设计的工况共用本设计偏差图。直接调用 coating_batch 时在每个候选设置
site_map，勿再给共用图。测点编号及毫米坐标必须相同，须自行配准。只在
同一待测件的备选解释间共用观测，不同实测件应分开运行。离散候选不能
代表连续材料误差范围。

## Detector current / 探测电流

Replace bands in the installed example with this synthetic band.

```python
job = solve({"task":"examples"})["coating_batch"]
job["bands"] = [dict(id="signal",quantity="T",min=.8,
    detector=dict(source="synthetic response",min_A=.45),
    rays=[dict(wavelength_nm=w,angle_deg=0,polarization="s",
               power_W=.5,responsivity_A_per_W=q) for w,q in [(400,1),(600,0)]])]
for p in solve(job)["result"]["products"]:
    print(p["id"],p["bands"][0]["detector"])
```

Sum selected outgoing watts times calibrated nonnegative A/W per ray.
Include collection and gain in that coefficient. Separate s and p rays
when efficiencies differ. Supply fraction limits, detector min_A or
max_A, or both. Each requested grade must pass. Here both films pass
the 80% power floor, but only H300 passes 0.45 A (0.50 versus 0.32 A).
Replacing 600 with 1200 nm also fails H150's power floor at 64%.

A missing coefficient leaves the corresponding outgoing watts unknown
to the detector. Add uncovered_W in full to obtain detector.missing_W.
For an upper current endpoint provide a common missing_max_A_per_W
bound, otherwise a positive missing amount gives null. Zero response
explicitly means insensitive. Noise and unreported
calibration uncertainty are external. Inspect each product's band for
current_A and power_status. Aggregate ranges still describe optical
fractions only.

按每条光线所选出射瓦数乘标定 A/W 再求和，系数含收集效率与增益，偏振
响应不同时拆分光线。可指定功率比例或电流上下限，也可同时指定。例中
均达到 80%，H150 仅 0.32 A，H300 为 0.50 A，只有后者满足 0.45 A。
改为 1200 nm 后 H150 功率比例为 64%，也未达标。缺响应的出射功率与
未覆盖入射功率相加，若非零且无响应上界则电流上界为 null。显式零才表示
无响应。噪声和未提供的标定误差需另计。总范围仍只针对光功率比例。

## Replay with embedded spectra / 内嵌光谱复算

```sh
python -I -m os_photonics --python-example coating_record | python -I -m os_photonics.coating_record
```

```python
from os_photonics import archive
from os_photonics.utilities import guide
from os_photonics.study import replay
job = guide("coating_record")["example"]
request = dict(utility="coating_record", arguments=job)
row = dict(id="lot", request=request, paths=[["checks"]])
archive.write("new-lot.zip", [row], source="synthetic Airy")
print(replay(archive.read("new-lot.zip", "lot"), atol=0, rtol=0)["matches"])
```

Use os_photonics.coating_record.solve with the arguments of coating_files.run
but replace each path by text. To preserve the exact digest use
`Path(filename).read_bytes().decode("utf-8")` without newline conversion.
The study includes all spectra, calibration assumptions and design inputs.
Keep private files local. Replay never needs the source files. Status
evaluated means the checks ran. Inspect each check separately. In the
synthetic example the 150 nm product passes the holdout and misses the
design target. The 300 nm product does the reverse. Neither passes both
receiver bands. The 450 nm option exceeds the process limit.

用 text 代替 path，按 UTF-8 解码原字节并保留换行。归档包含原始光谱、
配方及标定设置，敏感资料仅留本地。复算无需原文件。evaluated 仅说明
已执行判定。150 nm 通过留出但未过设计目标，300 nm 相反，均未同时通过
两个接收波段。450 nm 超出工艺上限。

## Spectral response and saturation / 光谱响应与饱和

```python
from os_photonics import solve

job = solve(dict(task="examples"))["coating_batch"]
table = dict(kind="synthetic", rows=[
    dict(wavelength_nm=400, angle_deg=0, polarization=p, responsivity_A_per_W=q)
    for p,q in [("s",1), ("p",.5)]])
meter = dict(source="synthetic", response_table=table, dark_A=.05,
             min_A=.45, saturation_A=.7)
job["bands"] = [dict(id="signal",quantity="T",detector=meter,
    rays=[dict(wavelength_nm=400, angle_deg=0, polarization="unpolarized", power_W=1)])]
for product in solve(job)["result"]["products"]:
    print(product["id"], product["bands"][0]["detector"])
```

H150 gives 0.48 A net and 0.53 A including dark. H300 gives 0.75 A net
and fails saturation at 0.80 A raw. Each band represents a separate
exposure. Use one band for simultaneous lines. Enter the chain response
for the selected outgoing channel indexed by **incident** vacuum nm,
signed angle in degrees and local s or p. The keys must match exactly.
Split equal incident powers before computing separate film transmissions.
Record the source and kind (measured, fitted, simulated or synthetic).
Do not mix per-ray coefficients with a table. Duplicate keys are errors.
Each sample gives zero-based ray and row indices. A missing row gives
null current and adds its outgoing watts to unmatched_W. Omitting p
here leaves H150 with 0.32 A known and no finite upper bound.

The existing current limits apply to net signal. Add nonnegative dark_A
(default zero) once to predict raw_A before clipping. An optional positive
saturation_A requires raw current strictly below that level. Possible
saturation leaves a passing prediction unresolved. Certain saturation
fails even without signal limits. No noise, nonlinear transfer, interpolation
or phase is inferred. The same detector fields work in coating_files
and in the receiver embedded by coating_record.

合成例中 H150 净电流 0.48 A，含暗底 0.53 A。H300 净电流 0.75 A，
含暗底 0.80 A，饱和失败。每波段单独曝光，同时入射的谱线放同一波段。
按入射真空波长、带符号角度、局部 s/p 精确索引所选出射通道的响应。
未偏振先等分入射功率，分别算薄膜和探测响应。注明来源和数据种类。
禁止与逐光线系数混用或重复键。光线和表行从零编号，缺行给 null，出射
瓦数计入 unmatched_W。删去 p 行后 H150 已知 0.32 A，上限未知。

电流限值比较净信号，非负暗电流默认零，只加一次。raw_A 为裁剪前预测。
指定正饱和阈值时必须严格低于该值，可能饱和使原通过项未决，确定饱和即
失败。无噪声、非线性、插值或相位推断。文件工作流及归档同样适用。

## Known-power detector CSV / 已知功率标定

```python
from os_photonics.utilities import guide
from os_photonics.coating_record import solve

job = guide("coating_record")["example"]
meter = dict(source="synthetic", instrument="example", kind="synthetic",
    dark_A=.0001, saturation_A=.003,
    text="wavelength_nm,angle_deg,polarization,reference_W,raw_A\n"
         "400,0,s,.002,.0011\n1200,0,s,.01,.003\n")
job["detector_files"] = {"pump":meter, "signal":meter}
for band in job["receiver"]["bands"]:
    band["detector"] = dict(min_A=.0003)
batch = solve(**job)["batch"]
print(batch["input"]["bands"][0]["detector"]["response_table"])
for band in batch["result"]["products"][0]["bands"]:
    print(band["id"],band["detector"])
```

Use one reading per key, with known positive reference power at the
selected coating output before collection. A/W equals (raw_A − dark_A)
divided by reference_W in a linear model. Exact dark means zero in
this model. Do not supply censored readings as dark. Below-dark and
saturated readings appear in rejected with source lines and never
supply a coefficient. At 400 nm this gives 0.5 A/W and 0.42 mA raw
for the first product. The saturated 1200 nm calibration leaves the
signal current unresolved. Use measured only for actual measurements.

Use detector_files keyed by band id with path instead of text for
coating_files.run. For a standalone detector use
`os_photonics.detector_csv.calibrate(path, **metadata)` with the same
fields except text. Keep calibration separate from limits. The table
records instrument and file digest. Archive the embedded job using
the coating_record example above to replay from original bytes.

每个入射条件只给一行。参考功率是所选出射通道在收集前的已知正瓦数。
线性模型取原电流减暗底再除参考功率。恰等暗底按零计，勿将低于检测限的
读数填成暗底。低于暗底和达到饱和的行保留在 rejected，不给系数。例中
400 nm 为 0.5 A/W，首件含暗底 0.42 mA。1200 nm 标定饱和，信号电流
未决。仅真实测量标 measured。按波段编号关联标定，限值仍放 detector。
本地文件用 path 代替 text，独立标定同上。响应表保留仪器与文件摘要。
用内嵌文本归档可从原字节复算。

## Independent receiver exposure / 独立接收机留出

```python
from os_photonics import solve

job = solve(dict(task="examples"))["coating_batch"]
ray = dict(wavelength_nm=400, angle_deg=0, polarization="s", power_W=1,
           responsivity_A_per_W=.5)
held = dict(source="independent exposure", kind="synthetic", raw_A=.33, tolerance_A=.005)
meter = dict(source="synthetic chain", dark_A=.01, holdout=held)
job["bands"] = [dict(id="monitor", quantity="T", rays=[ray], detector=meter)]
for p in solve(job)["result"]["products"]:
    print(p["id"], p["status"], p["bands"][0]["detector"]["holdout"])
```

Use independent measured or synthetic data at the same illumination,
geometry and settings. The caller establishes independence from witness,
product and detector calibration data. Raw predicted minus observed
current includes the same dark convention. Its interval must lie inside
±tolerance_A (inclusive). Disjoint means fail and partial overlap is
unresolved. Agreement joins the receiver grade after fitting. H150 passes
at 0.33 A and H300 fails by a residual of +0.18 A. Changing the reading
to 0.51 A reverses the grades without dropping either candidate.

For a clipped reading provide saturated=true in holdout instead of raw_A
and tolerance_A and specify detector.saturation_A. Agreement now tests
only the lower bound at saturation. A clipped exposure always fails the
receiver even if the prediction correctly anticipated clipping.

在相同照明、几何和仪器设置下独立留出，实测标 measured。由调用者保证
与见证、成品和标定数据独立。含暗底预测减读数的区间完全在正负容差内
通过，相离失败，部分重叠未决。拟合后并入接收判定。0.33 A 时 H150
通过，H300 偏高 0.18 A。换为 0.51 A 后判定反转，均仍保留。饱和读数
改用 saturated=true 并指定探测饱和阈值，省略读数及容差。agreement 只
检查下界，饱和曝光即使与预测相符也判接收失败。

## Bounded responsivity / 响应度误差界

A response_table row may supply responsivity_A_per_W as an inclusive
[low, high] pair instead of a scalar. In samples the corresponding
coating current_A is then also a pair. Use nonnegative finite endpoints.
This works with supplier_receiver as well. Scalar coefficients directly
on rays keep their existing meaning.

To derive bounds from the known-power CSV, add both abs_error_W and
abs_error_A columns, with absolute error limits on reference_W and
raw_A. Require a strictly positive lower reference power. Assume dark
and saturation thresholds are exact. A reading interval reaching
saturation is excluded. An interval wholly below dark is excluded.
Intersect the remaining net interval with nonnegative current and
divide its endpoints by the opposite power endpoints. Example:

```text
wavelength_nm,angle_deg,polarization,reference_W,raw_A,abs_error_W,abs_error_A
400,0,s,2,1.1,.2,.1
```

At dark 0.1 A and saturation 2 A the synthetic response is bounded
by 0.9/2.2 and 1.1/1.8 A/W. H150 transmitting 0.64 W now leaves a
0.31 A floor unresolved. These are worst-case bounds for freely varying
errors. They may overestimate the range under correlated calibration.

表行响应度可填有限非负闭区间，逐光线返回相应电流区间。供应商入口同样
支持。光线自带系数仍用标量。已知功率 CSV 可同时加参考功率与原始电流
绝对误差列，要求参考功率下限为正。暗底及饱和阈值视为确定值。可能饱和
或全低于暗底的区间剔除。净电流区间与非负半轴相交后，端点分别除以
另一侧功率端点。合成例暗底 0.1 A，饱和 2 A，响应为 0.9/2.2 至
1.1/1.8 A/W。H150 透过 0.64 W 时净下限 0.31 A 未决。若误差相关，
上述独立变化的最坏界可能偏宽。

## Shared illumination setting / 共用光源倍率

```python
from os_photonics import solve
job = solve(dict(task="examples"))["coating_batch"]
job["source_scale"] = [.1, 4]
def exposure(name, w, **limits):
    ray = dict(wavelength_nm=w, angle_deg=0, polarization="s",
               power_W=1, responsivity_A_per_W=1)
    return dict(id=name, quantity="T", rays=[ray], detector=dict(source="synthetic", **limits))
job["bands"] = [exposure("signal",400,min_A=.8),
                exposure("reference",600,dark_A=.25,saturation_A=1.75)]
print(solve(job)["result"]["source_scale"])
```

All retained products need a single positive incident-power multiplier
inside the given closed interval. Here H150 needs at least 0.8/0.64
at 400 nm. At 600 nm both require a multiplier strictly below 1.5.
Choose inside [1.25,1.5) with numerical margins. Multiply all ray and
uncovered watts together. Keep optical fractions, linear detector
response and dark current fixed. No thermal or nonlinear feedback.

The guaranteed interval meets the optical fraction, net current and
saturation requirements in every band for all modeled extrema. The
outer interval is necessary only. It permits different unknown responses
at each constraint. A null outer interval means infeasible, a nonempty
outer alone leaves the result unresolved. Check upper_open before using
an endpoint. Inspect lower_limit and upper_limit for tightening constraints.
The original grades still apply at the original power. Fit and holdout
observations, including detector exposures, remain at their recorded
conditions and are excluded from this prospective setting calculation.

全部保留产品及波段使用同一正功率倍率，范围由用户给闭区间。合成例在
400 nm 由 H150 要求至少 1.25，600 nm 两件都要求小于 1.5。按数值裕量
取内部点。所有光线和未覆盖瓦数同乘，光功率比例、线性响应与暗底不变。
无热反馈或非线性。guaranteed 满足全部模型极端下的光学比例、电流及饱和
要求。outer 仅为必要条件，允许各约束的未知响应不同。外界空则不可行，
仅外界非空则未决。检查上端是否开放及收紧边界的产品和波段。原始判定
仍对应原功率，拟合与留出数据（含接收曝光）不随倍率改变，也不作新设置
的约束。

## Registered site heating / 配准测点热源

Use the site map example above with top-level heat_frame. In the file
and record workflows put this field on receiver.

```python
job["heat_frame"] = dict(source="synthetic site illumination",
    origin_m=[0,0,0],axes_bench=[[1,0,0],[0,1,0],[0,0,1]])
for product in solve(job)["result"]["products"]:
    for exposure in product["bands"]:
        print(product["id"], exposure["id"], exposure["heat"])
```

Map site x_mm and y_mm onto the first two right-handed orthonormal
bench axes from origin_m. Positive local z points into the plate.
Use each band separately at the input watts. Never sum bands representing
alternative exposures or different observations of the same rays.
Within one exposure, repeated rays at a site add incoherently. Inspect
columns in first-appearance order for front_W, substrate_W and back_W.
Each layer vector follows input deposition order. A semi-infinite
substrate has null substrate_W since transmitted power leaves the model.

Pass heat to the [bench point exchange](https://github.com/JunLin615/os-photonics/issues/7).
Assume local conversion of all modeled absorption to heat with negligible
lateral walkoff and depth collapsed to the entrance. Use only where this
approximation is justified. balance_error_W covers sampled illumination.
Positive uncovered_W returns null heat and a separate known_heat for
sampled rays only. No projection across a gap or thermal solve is included.
Run `python -I tests/coating_heat.py` after installation. Equal indices,
a 1 mm plate and attenuation 1000 ln(2) per metre dissipate half the input.
The two synthetic spots deliver 0.25 and 0.75 W at 0 and 1 mm respectively.

用前述测点例加 heat_frame。测点毫米坐标由原点和右手正交单位轴变到
台架米坐标，局部正 z 指向板内。按单个波段的原始功率输出，切勿叠加
互为备选的曝光或重复观测。各点同位置光线非相干求和，按首次出现顺序
查看前膜、基底、后膜瓦数，层顺序沿用输入。半无限基底不计透射后耗散。
假设所算吸收均转为热，忽略横移并压缩到前表面。未覆盖非零时 heat 为
null，另列已采样 known_heat 与对应功率闭合差。不涉及间隙投影或热求解。
合成匹配板厚 1 mm，功率衰减系数每米 1000 ln(2)，吸收一半，两点复现
原交换例 0.25 和 0.75 W。

### Independent point transfer / 独立点功率传递

Install both engines locally and run
`python -I examples/receiver_exchange.py`. Tested with OS Physics
[4dbbc1e](https://github.com/JunLin615/os-physics/commit/4dbbc1ed1f7d47e4f36d6159ae29c185c8988344).
The synthetic archive includes glass witness, finished part, calibration
CSV, receiver holdout and deposition coordinates. It replays at zero
absolute and relative tolerances before transferring only the heat
object to Physics. At normal incidence a matched film leaves 4% glass
reflection. The finished plate has no reflection and transmits 1 W.
At 0.5 A/W plus 0.01 A dark the raw reading is 0.51 A. The other watt
is deposited at the two sites. Linear weights along a 2 mm triangle
edge put 0.625 and 0.375 W at its ends. Moving the mesh 0.1 mm normal
to the surface leaves 1 W unmapped with the stated 1 pm tolerance.

安装两引擎后运行上述脚本。合成档案包含玻璃见证、成品、标定 CSV、独立
接收留出和沉积坐标。绝对及相对零容差复算后仅传热源对象给 Physics。
匹配膜在玻璃上正入射反射 4%，成品无反射、透过 1 W，0.5 A/W 加
0.01 A 暗底给 0.51 A。另一瓦在两点耗散，沿 2 mm 边线性分配为
0.625 和 0.375 W。接收面沿法向移开 0.1 mm 后，1 pm 容差下全部未映射。
