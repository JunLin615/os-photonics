# Finite part screening / 逐件验收

```sh
python -I -m os_photonics --python-example coating_lot | python -I -m os_photonics.coating_lot
```

```python
from os_photonics.coating_lot import solve
from os_photonics.utilities import guide

job = guide("coating_lot")["example"]
report = solve(**job)
print(report["pass_count"], report["status"])
for row in report["units"]:
    print(row["id"], row["status"], row["reason"])
```

Supply a named source, a fixed roster of distinct unit ids and a required
integer min_pass. Use one [coating_record](coating_batch.md) protocol
including design, receiver and any shared calibration CSVs. Its files
may contain common fit witnesses only. In records keyed by unit id give
additional embedded files, including at least one use_product holdout
for that unit. Omit the unit record entirely when unavailable. Optional
site_maps follow coating_record. Keep detector exposure holdouts in the
unit's holdouts by band id. List mandatory band ids in required_holdouts.
A missing required exposure prevents a pass. A known failure still fails.

Use one observation kind, measured or synthetic, across witnesses, parts
and receiver holdouts. Detector calibration retains its own provenance.
Keep private data local. Establish independent acquisitions and common
acceptance criteria before comparing units. Identical raw unit file hashes
across records mark all affected units unresolved. Inspect duplicates
and the original reports. Byte equality cannot prove shared acquisition,
and differing bytes cannot establish independence.

Each part counts once. Require every retained explanation to pass all
joint checks for a pass, and every explanation to fail for a fail.
Mixed grades, missing records and no eligible models remain unresolved.
pass_count spans definite passes through all units without a definite
failure. Compare both endpoints with min_pass. The synthetic 150 nm lot
uses 60% signal floors. A agrees with 36% reflection, B reads zero, C
is absent. Between one and two units pass, so requiring two is unresolved.
This describes only the listed units under the supplied models and
thresholds. No extrapolation to future production or confidence limits.

预先列出不重复件号和最低合格件数。protocol 沿用 coating_record 的设计、
接收与共用标定，公共 files 仅可放拟合见证片。records 按件号给各自的
内嵌光谱，至少一份成品独立留出。完全缺资料则省略该件记录。可逐件给
site_maps 和按波段编号的 holdouts。在 required_holdouts 列必需接收曝光。
缺必需曝光不能通过，已知失败仍判失败。

见证、成品与接收观测须同为合成或实测，标定来源另列。自行核实独立采集与
统一判据。跨件原文件摘要相同则相关件未决，检查 duplicates 和原报告。
字节相同未必同次采集，字节不同也不能证明独立。

逐件只计一次。所有保留解释均过联合判据才通过，均失败才失败。混合、缺件
或无模型未决。合成例仅考虑 150 nm，信号下限 60%。A 符合 36% 反射，B
读零，C 缺失。合格数为 1 至 2，要求至少 2 件时未决。结论仅限该名单和
所给模型，不推断未来量产良率或置信区间。

## Raw lot files / 逐件原始档案

```sh
python -I -m os_photonics --python-example coating_manifest | python -I -m os_photonics.coating_manifest
```

Use `Path(path).read_bytes().decode("utf-8")` for each text, retaining
BOM and line endings. The manifest has columns `unit,spectrum`. Repeat
a unit for multiple required spectra, each with a unique acquisition id.
Key spectra by those ids using coating_record file objects. These are
labels only, never paths. Omitted files appear in acquisitions.pending.
A partial unit waits for all spectra before scoring. Duplicate checks
include its already available spectra. Optional site_maps key by unit.
Keep common witnesses and detector_files inside protocol.

Each exposure_files entry is one CSV text with columns
`unit,band,source,kind,saturated,raw_A,tolerance_A`. Supply one row per
observed unit and detector band. Use false and the two values in amperes
or true with both numbers blank for a saturation lower limit. Saturation
requires a detector threshold. Declare mandatory bands in required_holdouts.
The caller must match instrument, illumination and exposure settings.

```python
from os_photonics import archive
from os_photonics.coating_manifest import supplement
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
request = dict(utility="coating_manifest", arguments=job)
archive.write("first.zip", [dict(id="lot", request=request)], source="synthetic")
saved = archive.read("first.zip", "lot")
a = saved["input"]["arguments"]["spectra"]["a1"]
c = dict(a, text=a["text"].replace(",36,", ",35,"))
meter = job["exposure_files"][0].replace("A,pump,meter A", "C,pump,meter C")
new = supplement(saved, spectra={"c1": c}, exposure_files=[meter])
archive.write("second.zip", [dict(id="lot", request=new)], source="synthetic")
print(archive.read("second.zip", "lot")["result"]["pass_count"])
```

Keep both trusted ZIPs. Saved inputs hold the original CSVs including
calibration. supplement copies the request, rejects replacement and
adds measurements without changing the roster or limits. The synthetic
example moves from [1,2] to [2,2]. See tests/coating_manifest.py.

按件号和不重复的光谱采集编号预列清单，多份光谱重复件号。用字节读取后
按 UTF-8 解码，保留换行和文件头。只使用内嵌文本。共用见证和标定放入
protocol，接收电流按件号和波段另交 CSV。未饱和填 false、电流与容差
（安培），饱和填 true、留空两数。核对独立采集和光束、仪器设置。光谱未齐
暂不评分，已交部分仍参与查重。可信归档从 input 恢复原文，supplement
只增补，另存新档。合成例 C 的光谱和接收留出均补齐后确认两件通过。

## Common calibration / 共同标定误差

```python
from os_photonics.coating_manifest import solve
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
result = solve(**job, shared_gain=dict(source="synthetic reference", interval=[.9,1.4]))
print(result["pass_count"], result["units"][0]["guaranteed"])
```

Both coating_lot and coating_manifest accept shared_gain. Its positive
closed interval multiplies all predicted net currents, including any
bounds on missing responses. Supply this only for detectors sharing one
scale correction. Dark offsets, measured raw currents, saturation levels,
current thresholds, incident watts and film scores stay fixed. Avoid
counting the same uncertainty in both response rows and shared_gain.
The nominal subreport evaluates unit gain for reference even if outside
the interval. Its optional source_scale plan concerns illumination alone.

For each unit, guaranteed gives gains where **every** retained product
meets the criteria for its entire response interval. Possible windows
cover gains where **some** retained product could pass. These are outer
bounds when residual errors are correlated. A missing mandatory exposure
prevents a guarantee. Saturation excludes its threshold. Ratios give
exact endpoints for the supplied binary numbers, including the solver's
rounded currents. They do not bound optical discretization error.

The count sweeps starts and ends across the whole lot, including isolated
points. In tests/lot_gain.py two nominal 0.64 mA signals face independent
0.64 and 0.80 mA readings with 0.01 mA tolerances. Each unit could pass
individually within [0.9,1.4], yet at most one can pass at the same gain.
With 0.09 mA tolerances and [0.95,1.3], at least one passes even though
neither unit is guaranteed throughout. All values are synthetic.

两种逐件入口均支持 shared_gain。正闭区间内同一个倍率乘所有预测净电流，
含缺测响应上界。仅限共用同一标定误差的通道。暗底、饱和、原始电流、
限值和入射功率固定，勿与逐行误差重复计算。nominal 为倍率 1 的对照，
source_scale 另指照明。guaranteed 要求全部候选与响应区间均通过，
possible 是至少一个候选可能通过的外界。剩余误差间的相关性可能进一步
缩小范围。饱和上端开，ratios 仅按输入浮点数求精确比值，不保证光学精度。
逐端点扫描共同倍率，包含孤立点。合成例两件各自可能合格，窄容差下最多
一件同时通过。扩大容差并缩小倍率范围后，无法指定哪件但至少一件通过。

## Hand off the decision / 导出验收与补测表

```sh
python -I -m os_photonics.archive read first.zip lot | python -I -m os_photonics.lot_report
python -I -m os_photonics.archive read first.zip lot | python -I -m os_photonics.lot_report --view currents
```

Use a trusted coating_manifest study. Installed Python alone can read it.
Call `os_photonics.lot_report.rows(saved, view="units")` for dictionaries
or export_csv for machine CSV. The units view includes unscored parts,
pending spectra and mandatory exposures, even when both are absent.
Arrays and objects are JSON. The currents view lists one row per retained
product and detector band. No such rows means an empty output. Predicted
raw amperes include dark and span the gain bounds before clipping.
Blank high means unbounded. Blank observed_A may indicate clipping, check
saturated. Nominal columns use gain one. Use status and lot_status for
the actual decision. The manifest digest identifies the roster alone.
Retain the archive for raw provenance. Treat CSV identifiers as text
and disable spreadsheet formula interpretation.

安装后用可信单例直接读出，无需 Node 或重新求解。units 按件号列出验收和
待补光谱及必需曝光，数组和对象按 JSON 读。currents 仅列保留候选和探测波段，
无对应记录时输出为空。预测电流为计入暗底和倍率范围的削顶前安培值，上界
空白表示无界，观测空白需查饱和标志。nominal 列限倍率 1，实际看 status
和 lot_status。清单摘要只标识名单，原始依据请保留档案。按文本读取标识符，
禁用表格公式解释。见 tests/lot_report.py。

## Estimate the common gain / 独立标定共同倍率

```python
from os_photonics.coating_manifest import solve
from os_photonics.detector_csv import transfer_gain
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
files = job["protocol"]["detector_files"]
text = ("wavelength_nm,angle_deg,polarization,reference_W,raw_A,abs_error_A,abs_error_W\n"
        "400,0,s,.002,.002,.00001,0\n")
references = dict(pump=dict(files["pump"], text=text, source="synthetic second exposure"))
print(transfer_gain(files, references)["shared_gain"])
print(solve(**job, references=references)["transfer"])
```

Use references instead of shared_gain to retain the original independent
reference CSVs in the study. The declared detector_files must refer to one
instrument. Supply fixed nominal responses at the reference points.
Choose the reference bands before screening products. Each reference
uses detector_files syntax with its own dark and saturation settings.
Byte-identical reuse of a nominal file is rejected. Different bytes do
not establish independence. Verify a common linear scale drift applies
to all detector bands, including untested ones.

Match wavelength, signed angle and polarization exactly. Divide each
independently calibrated response interval by the nominal response.
Intersect across conditions. Empty or nonpositive support is inconsistent.
Rejected or unmatched reference rows, a zero nominal or a nonpositive
lower bound prevent use. The lot remains unresolved, the nominal report
stays available and exported predictions are blank when transfer fails.
No part holdout enters calibration. See tests/lot_reference.py for a
synthetic two-condition gain of 0.995 to 1.005 and conflicting readings.

用 references 代替 shared_gain 将独立标定原文一并归档。同一台仪器预先指定
参考波段，在波长、带符号角和偏振完全相同处，用独立标定响应区间除以固定
标称值，再对全部条件取交集。不得复用标称文件。须自行核实独立采集及共同
线性漂移假设对所有波段适用。参考点缺失、饱和、标称零值、无正下界或交集
矛盾时整批未决，保留标称结果，导出预测留空。成品留出不参与标定。双条件
合成例倍率为 0.995 到 1.005。

## Alternative response curves / 多套共同谱形

For a finite set of detector calibration hypotheses, add
`response_shapes={"tilt": alternative_files}` to coating_manifest.solve.
Give each alternative a complete mapping like protocol.detector_files
with identical band keys, instruments, kind, dark and saturation. Keep
the baseline in protocol. Supply the original CSV text and source per
band. For each alternative, any shared_gain or reference transfer
applies to that entire lot. A failed transfer leaves that case unresolved.
No exposure holdout selects the response shape.

Read shapes.baseline and each named report. The combined count takes
the smallest guaranteed and largest possible counts among these cases.
Inspect combined_status and combined_lot_status in lot_report alongside
the individual shape rows. This is a discrete uncertainty set with no
interpolation or probability weights. Runtime and storage scale with
the number of curves. In tests/lot_shapes.py, two synthetic calibrations
give either A or B a pass, always exactly one. Requiring two fails even
though each could pass separately.

在 coating_manifest 中用 response_shapes 给出多套完整的替代标定，波段、
仪器、来源类别、暗底和饱和阈值与 protocol 一致。原方案始终参与，另给
每套的原始 CSV 和来源。每套谱形整批共用，可再叠加共同倍率或独立标定。
标定失败的方案仍按未决计入，成品留出不选谱形。只包络给出的离散方案，
不插值、不赋概率。报告按方案分行，combined_status 和 combined_lot_status
给出联合判定。合成两件例中每套都恰有一件通过，但不能指定哪一件。

## Raw deposition maps / 逐件膜厚图

In coating_manifest, supply `deposition=dict(spec=spec, constants=text,
thickness={"A": map_a, "B": map_b})` using [deposition](deposition.md)
metadata and UTF-8 CSV texts. Use design with targets and no candidates.
The batch defines one reference stack and common material dispersion.
Omit other site maps. Register product specimens and rays to site IDs.
Absolute thicknesses become offsets from the reference stack, including
back layers in front-then-back order. Design scenario increments apply
on top of those offsets. Use an empty scenarios list to screen just
the recorded map. Check that increments represent real alternatives and
do not double count errors already measured. Map weights do not replace
ray powers.

Omit unavailable maps and inspect acquisitions.deposition.pending or
pending_thickness in the units CSV. Add them with
`supplement(saved, thickness={"B": map_b})`. Keep the original study.
In tests/lot_deposition.py a synthetic 200 nm map explains zero reflection
at 400 nm but fails the pump leakage requirement. The lot count changes
from [1,3] to [1,2]. Spectral agreement alone cannot qualify the part.

用 deposition 给共用沉积参数和材料光学常数原文，thickness 按件号给原始
膜厚 CSV。design 留下指标，省略候选和其他测点图。以批次为一个参考膜系，
成品和光线按测点编号配准。先正后背，绝对膜厚转为相对参考膜系的增量。
另加设计工况会继续叠加偏差，仅检查所测图时请用空 scenarios。光线功率
另给。缺图暂不评分，可从旧档增补并另存。合成 200 nm 例能解释 400 nm
零反射，但激发泄漏超限。

## Import a local folder / 直接导入本地目录

```sh
python -I -m os_photonics --python-example coating_manifest > plan.json
python -I -m os_photonics.lot_files plan.json first.zip --source "synthetic"
python -I -m os_photonics.lot_files extra.json second.zip --source "synthetic supplement" --previous first.zip
python -I -m os_photonics.archive replay second.zip --atol 0 --rtol 0
```

Use new filenames. In a trusted local plan replace any embedded CSV text
with an object like `{"csv_file":"raw/A.csv"}`. For example set manifest
to `{"csv_file":"roster.csv"}` or set a1's text to that A.csv object.
Paths resolve inside the plan's own folder. Keep CSVs and metadata private.
For the third command prepare extra.json with supplement arguments only,
for example `{"exposure_files":[{"csv_file":"new.csv"}]}`. Use the same
archive entry name (default lot) and preserve earlier ZIPs. A failed solve
records an error without the inputs, so retain originals. A successful
write may still contain an unresolved or failing lot decision.

Python exposes lot_files.prepare(descriptor, saved=None) for a portable
study request and lot_files.write(descriptor, destination, source=note,
previous=None, project=None) for a single archive entry. The file reader
is separate from the study solver. See tests/lot_files.py.

从可信目录读取时，可将模板中任一 CSV 文本换成仅含 csv_file 的对象，
路径相对于清单 JSON 所在目录且限其内部。补测用 extra.json 仅给增补参数，
按同一档案编号另存。文件只在导入时读取。写入成功还需检查验收结论。
失败条目不含原始输入，务必另保留原始材料，私有数据只放本地。

## Common material uncertainty / 共用材料误差

Add `material_tables={"low": dict(source="synthetic low index", constants=text)}`
to a deposition job. Keep the original baseline and provide complete
alternative optical constant CSVs of the same provenance kind. All
units keep their original thicknesses. Each table drives the same
design, witness, product and receiver calculations for the entire lot.
With response_shapes the solver runs every table and curve combination,
so budget memory and time for the full product. This assumes all such
combinations are possible. No interpolation between hypotheses and no
inference of a production distribution.

Read materials by name and inspect each acquisitions.deposition digest.
The top-level acquisition metadata describes the baseline. CSV exports
mark each table and expose overall_lot_status and overall_status across
both kinds of alternatives. In tests/lot_deposition.py two synthetic
index tables coincide at the witness wavelength but disagree at the
pump. The baseline lower count of one drops to zero across the tables.

在 deposition 任务中提供 material_tables，各项含来源和同类完整光学常数
CSV。保留原始基准和逐件厚度，同一方案整批共用，重算设计、见证、成品与接收。
若同时指定接收机谱形，枚举全组合，开销随组合数增加。不推断方案间连续值或
批次概率。顶层采集摘要对应基准，另查 materials 下逐表摘要。CSV 的 overall
列汇总所有组合。合成两表在见证波长相同，泵浦波长不同，合格下限从一降到零。

## Plan a discriminating observation / 比较补测条件

```python
from os_photonics.lot_probes import plan
from os_photonics.study import record
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
job["protocol"]["design"]["candidates"] = guide("coating_record")["example"]["design"]["candidates"][:2]
saved = record(dict(utility="coating_manifest", arguments=job), source="synthetic")
p = dict(wavelength_nm=600, angle_deg=0, polarization="s", quantity="R", abs_error=.01)
print(plan(saved=saved, unit="A", probes=[p, dict(p, wavelength_nm=532, angle_deg=45)]))
```

Pass the same arguments as JSON to `python -I -m os_photonics.lot_probes`.
Use a registered site for mapped products. Predict specular power fractions
for retained stacks under their saved incident side, material, substrate
and coherence assumptions. Detector alternatives share the same optical
predictions. All material hypotheses remain separate. Neither holdout
grades nor acceptance decisions filter the model list. Missing models
or solver failures prevent a separation claim. Indices start at zero.

A probe separates all predictions when the closest gap exceeds twice
the supplied absolute fraction error. Include model and instrument
uncertainty in that bound. This point calculation omits beam averaging.
Predeclare fresh observations separately from repeated conditions.
In tests/lot_probes.py, both synthetic designs coincide at 600 nm.
A new 532 nm, 45° s probe predicts 0.03659 and 0.12848 reflection, leaving
0.07189 after two 0.01 errors. This is a forecast only.

按成品已存入射侧、基底和相干条件，预测单色点的反射或透射功率比。带测点
的产品须指定 site。保留各材料表和所有拟合候选，不用接收或留出结果筛选。
缺模型或求解失败时不判可区分。最近两预测差超过绝对误差两倍才分离，误差
须自行包含模型与仪器偏差。未作光束平均。索引从零起，区分重复工况与新观测。
合成例在 600 nm 重合，另用 532 nm、45°、s 时扣除两侧各 0.01 后相隔
0.07189，仅为预测。

## Compare fresh spectra / 新光谱独立验证

```python
from os_photonics.lot_probes import compare
from os_photonics.coating_manifest import supplement

spectrum = dict(source="synthetic", instrument="ideal", kind="synthetic",
                specimen="A", wavelength_unit="um", power_unit="percent",
                text="wavelength,angle_deg,polarization,R,abs_error_R,T,abs_error_T\n"
                     ".532,45,s,3.66,1,96.34,1\n")
band = dict(source="synthetic", coordinate="nm", width=2, bins=2,
            angle_width_deg=2, angle_bins=2)
observation = dict(unit="A", spectrum=spectrum, band=band)
check = compare(saved=saved, **observation)
new_request = supplement(saved, verification=[observation])
```

Continue the previous two-design example. Use [bounded spectra](spectra.md)
with explicit absolute errors, matching specimen to unit and measured
or synthetic kind to the lot. Keep observations independent of fit and
prior acceptance. The optional band in plan and compare applies uniform
incoherent midpoint quadrature in nm or inverse cm and degrees. Unpolarized
means equal s and p power. Without band the comparison is pointwise.
Check quadrature separately. No implicit interpolation of missing readings.

Supply spectrum instead of probes to the CLI. Each model is compared
against every observed R or T in that file. An out-of-bound residual
rules it out under the stated assumptions. Missing predictions leave
agreement unresolved unless a different row already rules it out.
Compatibility tests individual bounds only. Check unavailable separately.
The synthetic example is compatible with 150 nm and incompatible with
300 nm. Archive the new request for replay. Verification is additional
evidence and never changes original grades, fits or thresholds.

沿用上例的两套膜厚。按件号、测量类别和实际单位提供独立光谱，逐项给绝对
误差界。plan 和 compare 的 band 可按波长或波数及角度做均匀非相干中点
求积，非偏振按 s、p 等功率。另查求积误差。命令行用 spectrum 替换 probes。
按每个模型核对全份 CSV 内所有已给 R、T，任何一项超限则不相容，缺预测且
无超限则未决。另查 unavailable。合成例与 150 nm 相容，与 300 nm 不相容。
核实独立采集。verification 另行归档复算，不改原评分和入选模型。

## Joint planning and sampled slit / 联合补测与离散线型

For plan, compare or supplement verification use e.g.
`band=dict(source="synthetic", coordinate="nm", offsets=[[0,0,3],[50,0,1]])`.
Each triple gives a spectral offset in nm (default) or cm^-1, an angle
offset in degrees and nonnegative integrated power, normalized by their
sum. Include bin widths in weights for sampled densities. No interpolation
or coherent mixing. A plan probe can override band, including null for
a point. plan returns joint.selected, a greedy list of zero-based probe
indices covering the most remaining distinguishable pairs at each step.
Check joint.status and remaining_pairs. This assumes separate hard
bounds, with no optimality or shared calibration guarantee. For two
or more verification files, joint_verification intersects agreement
by part, material and candidate across sites. See tests/lot_profiles.py.

offsets 依次为波长或波数偏移、角偏移（度）、相对积分功率。输入密度需自行
乘分箱宽度。按总和归一并非相干叠加。每项计划可单独指定 band。联合选择
按尚未区分的候选对贪心选点，序号从零起，不保证最少点数，误差各自有界。
合成 150、300、450 nm 三个膜厚在 400 或 450 nm 单独均有重合，联合
可区分。多文件留出按件、材料、候选合取各测点判据。实机线型需独立提供。

## Continuous common response / 连续共同谱形

Give coating_manifest.solve one response_shapes alternative and
`continuous=dict(source="synthetic", drift_A=[0,.0001])` without gain
or references. Every detector needs detector_files. All bands and
parts share one convex blend t from baseline to alternative (0 to 1)
and one additive dark drift in the given closed interval after calibration.
Signal thresholds use the blended photocurrent. Saturation and held
readings use the sum of that signal, the original dark and drift. Shifted
dark must stay nonnegative. Missing or unbounded currents leave that
band unresolved. The two shapes reports and their CSV rows remain
unshifted diagnostics. See combined bounds and continuous for decisions.

Linear inequalities partition this rectangle. Vertical slices at edge
intersections and between them, including boundary points, give count
extrema. Ratios in minimum_at and maximum_at use exact arithmetic on
already rounded model currents. Costs can grow steeply with the number
of distinct edges. Use small studies. These assumptions need separate
instrument evidence.

在批次清单中提供一套备选响应及上述 continuous，所有探测器均用文件标定，
不另叠加倍率或参考。两套谱形线性混合，整批共用一个比例和标定后的暗电流
漂移。信号限值只看光电流，饱和与留出看含暗底的原始电流。缺测或区间电流
对应的波段未决。单条谱形明细仍为无漂移诊断。按约束交点与开区间检查通过数，
有理数基于已舍入输入，适合小规模。安装后运行 tests/lot_blend.py。合成两件
均要求混合比例约一半，各需约 40 和 80 微安漂移，故最多一件通过。真实
联合误差范围需外部标定。

### Independent constraints on the blend / 共同参数的独立标定

Run after installation with two new filenames.

```sh
python -I examples/lot_transfer.py first.zip later.zip
python -I -m os_photonics.archive replay later.zip --atol 0 --rtol 0
```

Use continuous.references for a band-to-reference mapping or add new
bands in supplement via blend_references. Use the detector CSV format
with baseline dark and saturation. Endpoints may carry error bounds.
Each independent reading admits all blend and drift pairs for which
some input wattage within its absolute bounds predicts raw current
within its absolute bounds. All exposures must agree at the same
pair. Spectral and polarization keys must match exactly. Missing,
rejected or inconsistent references leave acceptance unresolved.
Check continuous.references.status and gaps. Verify independence of
acquisitions separately. The example records synthetic CSV inputs,
supplements the archive with an independent reference and two optical
holdouts, then removes the temporary folder and replays both ZIPs.

运行上例时用两个新文件名。参考曝光放在 continuous.references，后续可用
blend_references 按波段增补。复用探测器 CSV 格式及原暗底、饱和阈值。
两端谱形可带误差，参考功率和电流均允许独立绝对误差，在同一混合比例和暗漂
下逐行求交。缺匹配、拒收或矛盾均保留未决，另核实采集独立性。合成两件
初始通过数 [0,2]，独立参考约束后 [2,2]。两次光谱留出单独报告，未参与
标定或通过数判定。删除临时输入后两份 ZIP 均可复算。

### Interval current envelopes / 区间电流

Run `python -I tests/lot_ranges.py`. Use abs_error_A and abs_error_W
in either calibration CSV. At a fixed common mix and drift, the lower
and upper signal bounds are affine blends of their endpoint values.
A guaranteed pass needs the whole signal interval inside the allowed
window. A possible pass needs a nonempty intersection of all constraints
on the same signal, with strict saturation. Reference powers and
responsivities use interval overlap too. For independent_envelopes,
the endpoint errors may vary independently across readings. The upper
count is an outer bound. It may not be jointly attainable when calibration
errors are correlated. A reference status of outer_only leaves that
question open. Inconsistent references still invalidate lot grading.

标定文件可给电流与功率绝对误差。各端点电流上下界分别按共同参数混合。
必过要求整个区间都合格，可能通过要求同一个波段信号同时满足所有约束，
饱和点排除。合成例中留出允许至多 650 微安，指标至少 660 微安，即使
两者各自与预测区间重叠也判失败。端点误差按各次曝光独立放宽，相关时
通过数上界未必能达到。outer_only 仅表示参考未被外包范围排除。

### Shared calibration rows / 共用标定行

Set `continuous=dict(source="synthetic", drift_A=[0,0], shared_rows=True)`.
Supply zero or more response_shapes. One simplex of nonnegative weights
summing to one mixes baseline and alternatives across the lot. Each
uncertain row has a single weighted response z in [weight × low,
weight × high]. The same shape, instrument, dark, file digest and line
share z across bands, rays, parts and independent references. Other
rows and shape endpoints vary independently. Represent a repeated
acquisition with the same file under the same shape. Use distinct
files for independent meters. A missing nonzero ray on any shape
leaves that band unresolved even at zero weight.

The solver sums output watts times z and partitions candidate pass
conditions by first violated inequality. Rational Fourier–Motzkin
elimination retains strict clipping and closed tolerances on already
rounded inputs. Region count and intermediate inequalities can grow
exponentially. Use small lots and short tables. minimum_at and maximum_at
record weights, drift and uncertain weighted rows as rational strings.
They witness count bounds under the declared model. Missing records
can still contribute to the upper bound. Check physical validity and
reference independence separately.

安装后运行 `python -I tests/lot_joint.py`。启用 shared_rows 后，基准与任意
多组备选谱形在整批共用非负、和为一的权重。每个谱形内按仪器、暗底、
文件摘要和行号共用带权响应；不同谱形与不同行的误差独立。标定行在参考、
产品、波段和各件间保持一致。缺失非零功率对应的任一谱形响应时该波段未决。
逐光线按已舍入瓦数乘带权响应，使用有理数消元，饱和点排除。只适合小批短表，
复杂度可随约束数指数增长。合成两件的独立外包 [0,2] 收紧为 [0,1]，加入参考
后为 [1,1]。另例三谱形内部混合在参考约束后两件均通过。极值点以有理数字符串
记录，缺测仍可能计入上界。真实误差关联与参考独立性需另验。

### Paired process scenarios / 联合工艺漂移

Run `python -I examples/lot_process.py new-lot.zip`. This synthetic
folder supplies optical constants, unit maps, witness and finished
spectra, detector response and reference, current holdouts, independent
verification and two process alternatives. The driver checks exact
replay after the input folder is gone. The witness selects candidates.
The product slit uses relative integrated powers 3 and 1 at offsets
0 and +50 nm. Both fit and holdout spectra in coating_files.run can
use the same band.offsets syntax as probes. Fresh verification stays
separate from acceptance.

In coating_manifest.solve, deposition.drift optionally names embedded
CSV text with columns `unit,layer,delta_nm`. Use one row per roster
unit and zero-based layer (front then rear), including zeros and
pending parts. Add the signed offset to every local product thickness
for that layer. The nominal design and witness thickness stay fixed.
material_tables entries supply source and either constants, drift or
both. Omitted fields inherit the baseline. Each entry is one whole-lot
scenario. Only these sampled combinations are evaluated. Inspect the
original and drift hashes in acquisitions.deposition, local site_models
and lot_report rows. Neither production probabilities nor continuous
process guarantees follow from these counts.

用新文件名运行上例。可在 deposition 或 material_tables 的各方案内提供
drift 表。每个名册件、每一层均需一行，正反面依次从零编号，显式填写零值
和待测件。按件、按层给出的有符号纳米偏移加到该件所有测点，标称设计及
见证片厚度保持原值。备选材料表与漂移表可配对，省略项沿用基准，不能逐件
混搭。原图与漂移摘要分别保留。拟合和留出可用与补测相同的非均匀谱角分布。
合成例基准两件通过，早、晚各偏移一件 50 nm 后分别只有另一件通过，联合界
为 [1,2]。独立 450 nm 留出只排斥 B 件偏移的预测，未反向筛选验收。
仅覆盖指定工艺情形，不能推断连续保证或生产良率。

### Read mixed currents at count bounds / 读回通过数极值点电流

```sh
python -I -m os_photonics.archive read new-lot.zip lot | python -I -m os_photonics.lot_report --view operating
```

Use lot_report.rows or export_csv with view="operating" for feasible
shared_rows studies. Rebuild the weighted responses from archived CSVs
and each recorded calibration point without Node or optical recomputation.
Each scenario supplies one point at each count bound. These points need
not extremize any individual current. detector_status checks the signal
limits, raw saturation and available exposure only. Check the units view
for pending records, other grades and missing candidates. Missing
responses leave predicted_raw_A blank. Residual is predicted minus
observed in A. Output currents are rounded after rational comparisons.

可行的 shared_rows 归档可按上例导出各方案上下界对应的逐件逐候选电流，
仅用已存光线功率与标定文件。每个通过数界取一个共同参数点，不保证电流
也取极值。detector_status 只检查信号限值、饱和和已有曝光。另查 units
中的待补记录和完整判据。缺响应时预测留空，残差为预测减观测（安培）。
比较后才舍入显示。安装后用 tests/lot_operating.py 核对。

### Per-unit mixtures and common curve errors / 逐件谱形与跨曲线共同端点

```python
job["continuous"] = dict(source="synthetic", shared_rows=True, drift_A=[0,0],
    unit_weights=dict(A=dict(baseline=1,alt=0), B=dict(baseline=0,alt=1)),
    endpoint_groups=dict(baseline="meter",alt="meter"))
```

For a two-part manifest with baseline and alt calibration files, give
nonnegative relative weights for every shape and every part, including
pending ones. Each vector is normalized separately and fixed across bands.
Only positive weights require coverage. For independent references include
reference_weights in continuous or with the first supplement's blend_references.
The original free common simplex remains available by omitting unit_weights.

By default identical raw rows (instrument, dark, digest and line) share a
response across shapes in this mode. To specify correlations explicitly,
name an endpoint group per shape. Within a group, equal meter, dark and
spectral/angular/polarization coordinates share the same fractional
position e in [0,1] inside their respective A/W intervals. This asserts
a common error mechanism, including between distinct files. Choose it only
with supporting calibration evidence. It preserves the actual interval
widths. It imposes no correlation between wavelengths. A single dark
shift applies to the lot. Use lot_report's operating view for each
attained endpoint. Run `python -I tests/lot_endpoints.py` after installation.

逐件给定谱形相对权重，逐件归一化，每个波段沿用该件权重，零权重不要求覆盖。
独立参考曝光另给权重，首次追加参考时可同时指定。此模式默认跨曲线复用
同仪器、暗底、文件摘要和行号相同的响应。若改为逐曲线显式分组，同组、同仪器、
同暗底、同波长角度偏振的标定区间共用分位位置 e，即低端 + e × 区间宽度，
不同波长仍独立。仅在有标定依据时使用，不能凭此推断误差分布。合成两件例
独立时合格数 [0,2]，共用后 [0,1]，加入等权参考曝光后 [1,1]。可导出
极值点逐件电流，未涉及实测或自由逐件权重拟合。

### Paired witness deposition / 配对见证片沉积

```python
job["deposition"]["witnesses"] = dict(glass=dict(
    source="synthetic witness", site="W", constants=nk_csv, thickness=map_csv))
```

In a raw deposition job name any mapped front witness by specimen id.
Use the product CSV formats but number the witness layers consecutively
from zero in mapping order. Supply its own passive index table and
absolute thickness map, unit scale, matching material ids and a selected
site. The witness retains its own substrate and rear optics. The selected
values become witness_n and witness_thickness_nm in the calibration mapping.
See acquisitions.deposition.witnesses for hashes and indices.
A material_tables entry may replace the entire witnesses dictionary along
with product constants and drift. Omission inherits the baseline dictionary.
Unlisted witnesses follow the original candidate scale rule.

按见证编号配对另一份 n,k 表与绝对厚度图，格式同成品，按见证映射顺序
从零编号，仅限正面、比例一、材料编号对应。另选测点，基底背面沿用
见证片设置。工艺方案可一并替换成品常数、偏移与整份见证字典，省略
字典沿用基准。未指定的见证仍用成品标称层与比例。安装后运行
`python -I tests/lot_witness.py`。合成例见证膜 n=2.5，600 nm 处半波与
四分之一波的反射率分别为 4% 和约 37.565%，与解析式核对。成品 n=2，
留出和整机电流不随见证变化。只检验预列组合，未推断工艺概率。

### Decide which parts to remeasure / 根据整批判据选择补测件

```python
probe = dict(wavelength_nm=400, angle_deg=0, polarization="s", quantity="R", abs_error=.01)
options = [dict(unit=u, site="C", probe=probe, cost=c) for u,c in zip("ABA",[8,3,2])]
job["decision"] = dict(options=options, max_states=10000)
# After recording the manifest, append independent bounded spectra
request = supplement(saved, verification=fresh, condition_decision=True)
```

Use with material_tables. Read result.decision separately from the original
acceptance. The same calculation is available via lot_probes.decide(saved=saved,
options=options, condition=False) or JSON stdin to os_photonics.lot_probes.
Costs are additive positive integers in one user unit. Each probe follows
lot_probes.plan. Two process cases with different lot grades are separated
when every cross-case model pair on that part has disjoint closed intervals
of possible readings. Missing predictions cannot separate. A dynamic
program maximizes the number of separated case pairs then minimizes cost.
selected indexes options from zero. over_budget leaves the plan unset.
partial can also mean a case remains internally unresolved, for instance
because a calibration or part is missing. Even separation assumes the true
case is listed and the supplied error bounds hold.

Only with explicit condition=True and independent verification does the
conditional report exclude a whole process case, when some part has every
retained model contradicted by at least one reading. Unavailable models
stay possible. The original checks, candidate sets and grades are preserved.
No remaining case gives inconsistent, never a pass. Confirm acquisition
independence separately. The digest check detects identical bytes only.

仅用于 material_tables。按整批结论不同的工艺方案配对，逐候选比较补测
可能区间。某件能区分两方案需所有跨方案模型对的闭区间均不交。以正整数
成本先最大化可区分对数，再最小化代价。返回从零开始的选项编号。状态
过多返回 over_budget，方案内部仍有未决则 partial。显式启用条件判读并
提供独立光谱后，某件全部候选均与补测冲突才排除该整批方案。无方案可留时
为 inconsistent。保留原验收，不重拟合，结论依赖于方案覆盖和误差界。
请自行核实采集独立性。安装后运行 `python -I tests/lot_decision.py`，
合成两件例在三项中选成本 3 和 2 的两项，补测后分别检查通过、失败和矛盾。

### Standalone power and current check / 脱离求解器核对功率与电流

```sh
python -I examples/lot_process.py raw.zip
python -I -S os_photonics/lot_receiver.py raw.zip --atol_W 1e-16 --atol_A 1e-16 --rtol 0
```

Copy lot_receiver.py and a trusted archive/1 or /2 ZIP to a machine with
Python 3.10+ alone. Use --name for a different entry. read checks the
record digest. compare starts from embedded product n,k, site thickness,
drift, receiver ray and calibration inputs. It propagates tangential
fields from the substrate by a characteristic matrix, with exp(-iωt),
incident-side angle, equal s/p powers for unpolarized rays and linear n,k
interpolation in vacuum wavelength. Compare reflected and transmitted W
and net current bounds in A for every discrete process and detector file.
Errors are reconstruction minus saved value. Use tolerances appropriate to
your data. Missing products yield partial. Only match exits successfully.

Limit this check to moderate optical depths, constant real half spaces,
front coatings with a single nominal design and fully covered rays and
meter rows. Thick absorbing stacks can overflow the matrix. It checks
individual calibration endpoints. It leaves continuous mixture inference,
fit, verification and acceptance to the main workflow.

仅携带单文件和可信归档即可核对原始材料、厚度、偏移、光线与仪器表到
反射透射功率及净电流上下界。独立特征矩阵法从基底反推切向场，差值为
复算减存档。支持实常数半空间、正面膜、单一标称设计、覆盖完整的各离散
标定和工艺方案。强吸收厚膜可能溢出。未重算拟合、连续混合、补测或验收。
缺成品返回 partial。安装后运行 `python -I tests/lot_receiver.py`。

For feasible shared_rows records the same command also emits operating.
It reads saved rational calibration points at both count bounds, checks
weights sum to one, dark drift and response intervals, reports residuals
against raw exposure CSVs and compares reconstructed mixed currents.
To preserve the exact boundary rule it evaluates current thresholds using
the original rounded ray powers. Counts at these points reuse saved
design, witness, holdout, site and optical band grades. The calibration block checks every known-power reference against the same
drift and weights, including per-unit fits. For prescribed mixtures it
also checks normalized weights and equal fractional positions across
shared response groups. Inconsistent points raise ValueError. These
checks do not prove extremality. No operating rows means no feasible shared_rows points were
checked. An exposure discrepancy may be a verified failure of the device.

可行 shared_rows 档另列 operating，读回合格数两端的有理数标定点，
检查归一、暗底与响应区间，对原始曝光表输出残差，并核对独立复算混合电流。
为保持原阈值判定，用存档光线功率判读电流，沿用设计、见证、留出、测点
与光学波段各项等级复核合格数。逐点独立检查参考曝光、漂移和逐件权重，给定权重时另核分组误差
分位一致性。联合不可行时报错，未证明极值。无 operating 行表示未校验此类参数点。复核相符可包含不合格件。

### Infer each part's meter curve / 逐件反演接收谱形

```python
job["continuous"] = dict(source="synthetic", shared_rows=True,
                         drift_A=[0,1e-5], unit_references={})
# Record the manifest before and after new known-power exposures.
request = supplement(saved, unit_references={"A":{"pump":ref_a},"B":{"pump":ref_b}})
```

With fixed endpoint curves (baseline and response_shapes), each unit gets
an independent simplex of nonnegative shape weights summing to one across
all bands. A single additive drift in A affects all references and product
readings. Each ref uses detector_files format with optional absolute
current and power errors. Supply each independent file once. Units without
references keep their entire simplex. Use this mode without unit_weights,
global references or endpoint_groups. Uncertain endpoints would make a
shared error times unknown weight nonlinear and are rejected. All shapes
must cover a ray to use it, even at a zero fitted weight.

Read continuous.weight_ranges and drift_range_A as closed marginal
projections of the calibration constraints alone, in rational strings
for the parsed binary inputs. Do not combine component extrema as a
single point. Product exposures remain holdouts. The operating view uses
jointly attainable points for the lot count bounds. Elimination and grade
partitioning can grow exponentially. Use small lots. Check independence
separately, as duplicate detection only compares bytes.

在 shared_rows 下给 unit_references 字典，按件、按波段追加独立已知功率曝光，
格式同仪器表，可给电流与功率绝对误差。各件分别反演所有波段共用的非负归一
权重，整批共用暗电流漂移。仅支持固定端点曲线，要求各曲线均覆盖所用光线。
无参考的件保留完整单纯形。边际范围为解析后浮点输入的有理数投影，不能任意
拼接。成品留出不拟合。独立性须另核，重复文件仅按字节排查。适合小批次。
安装后运行 `python -I tests/lot_inverse.py`，合成两件合格数从 [0,2] 收紧到
[2,2]，替代曲线权重分别为 [0,1/256]、[127/256,1/2]，另核缺测及矛盾。
