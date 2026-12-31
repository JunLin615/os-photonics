# Frozen spectrometer campaigns / 多台谱仪的冻结补采

Start with the [scheduled wafer registration](film_schedule.md) and an
installed package. This synthetic two-lot study uses Node only for the
initial optical calculation. Allow several minutes for 128 process cells.

```sh
python -BI -m os_photonics.workflow --example instrument_wafer > study.json
python -BI -m os_photonics.workflow < study.json > run.json
python -Ic 'import json; print(json.load(open("run.json"))["results"]["prediction_sha256"])' > prior.sha
```

Before reading any new sample save the inputs, program revision, permission,
source, specimen identity, untouched run and digest outside the acquisition
directory. The digest covers the packet serialized with Python
`json.dumps(sort_keys=True,allow_nan=False)`, UTF-8, SHA-256. It detects
changes relative to the separately held digest. It cannot establish
permission, specimen continuity, authenticity or prior blindness.

Call `film_yield.solve` with resolved plans and instruments instead of gain
and drift. Use a schedule with conditional reading bins. Each optical row
names an instrument. Its controls are a rectangular array of positive
[low, high] gain pairs, rows for time from zero to duration_s and columns
for nominal wavelength over range_nm. Degrees are counts minus one.
The tensor Bernstein weights w interpolate **unknown** coefficients g.
An observation constrains w·g after the three-lobe slit average. The
instruments share the slit-width coordinate and the lot model. Gains
are independent between instruments. Direct thickness and current
measurements bypass gain. Absolute times are seconds on a common clock.
No extrapolation or within-slit gain variation.

For every surviving process box retain the linear strips on g. Three
passes bound each coefficient by subtracting extremal contributions of
its neighbors. For a new setting w and every prior strip on v·g, bound
c(v·g)+(w−cv)·g over that strip and the coefficient box. Intersect results
at positive breakpoints w_i/v_i. This relaxation can retain infeasible
combinations. Floating operations have no certified rounding. See
tests/film_surface.py for independent SciPy linear programming comparisons.

To vary a scan time or instrument give alternatives separate candidate IDs
with the same global booking string. The example offers 2–4 and 48–50 s
for each witness. Completing either consumes both alternatives for that
witness. Search reserves one operator across all meters. No overlapping
shots or continuous optimization between registered times. Conflict
weights depend on the subdivision and are not production probabilities.

## Consume observations / 离线读取

Use the raw nine-column CSV in [film_drift](film_drift.md). Supply exactly
the selected lot and candidate ID in receipt.csv. Record its actual errors
even if they exceed the quote. A different slot needs a new registration.
Keep older files and use a new destination for every acquisition.

```python
import json
from pathlib import Path
from os_photonics import film_frozen as f

a = json.loads(Path("run.json").read_text())["results"]
digest = Path("prior.sha").read_text().strip()
p = f.verify(a,digest)
print(p["design"]["selected"],p["design"].get("slot_s"))
# Only after acquiring a selected observation
b = f.update(archive=a,expected_prediction=digest,
             receipt_csv=Path("receipt.csv").read_text(),
             source="synthetic instrument",permission="public example")
with open("next.json","x") as out:
    json.dump(b,out,allow_nan=False)
```

The new packet contains the raw receipt, parent digest, remaining budget,
conditioned forecasts and next decision. Re-freeze before opening targets.
For a complete independently registered blind CSV call
`f.check(archive=b, expected_prediction=saved_next_digest, blind_csv=text,
source=source, permission=permission)`. The result contains marginal scores
and a common-calibration exclusion test. It cannot feed training. Both
operations are installed workflow calls. An empty posterior explicitly
reports inconsistent_training. No optical recalculation occurs.

A separate standard-library program from the checkout checks the original
receipt or a complete blind file against a saved forecast, without installing
the package. Use the digest of the exact forecast being tested.

```sh
python -IS examples/read_wafer.py run.json "$(cat prior.sha)" receipt receipt.csv
python -IS examples/read_wafer.py next.json "$(cat next.sha)" blind blind.csv
```

This reader intersects marginal intervals and reports zero-based surviving
indices. The receipt count cover ignores shared gain correlations, so it
can be wider than the updated report. Blind comparisons give no count update.

合成例用公共工艺轴和各批局部轴。每台仪器独立登记未知增益控制网，行列分别为时间和
标称波长，增益作用于狭缝平均之后，共用狭缝宽度。观测限制同一仪器所有条件的控制点，
保留线性约束并作三轮区间收缩，逐条约束推算新设置的外包络。可能保留不可行组合，
浮点舍入无严格证明。直接厚度与电流不乘增益。给同一采集的多个时段或仪器分别报价，
不同 ID 共用 booking，全体仪器共用一名操作员，仅优化列出的离散预约。

冻结前登记同件状态、原始训练、版本和许可，另存摘要，再读选中的原始补采。超差仍用实收
误差，生成带父摘要的新档，预算扣减，重选后另行冻结。独立验证必须最后开启，全部留出
共同检查，不回训。独立程序只算边际重叠与补采件数外界，联立后验由安装版 update 计算。
两者均无需重算光学。摘要不能证明来源或盲性。没有新增实测。

## Independent slits and parallel receipts / 异狭缝与并行回填

By default the serial example above shares a width. To vary each meter's
line shape and reserve batches, edit the installed workflow before solving.
Each option is independently usable.

```python
from os_photonics import workflow
job = workflow.example("instrument_wafer")
a = job["steps"][1]["arguments"]
a.update(width_nm=None, width_cells=1)
for name, w, d in [("blue",19.95,-.01), ("red",20.05,.01)]:
    a["instruments"][name]["slit"] = dict(
        width_nm=[w,w], width_cells=1,
        offset_nm=[min(0,d),max(0,d)], offset_cells=1)
a["schedule"]["parallel"] = 2
archive = workflow.solve(**job)["results"]
print(archive["packet"]["design"])
```

The slit uses wavelength offsets δ−w, δ, δ+w with respective weights
1/4, 1/2, 1/4 relative to the nominal setting in nm. Gain stays indexed
by nominal setting. Each meter has one static pair (w, δ) across all lots.
The Cartesian product of their subdivisions and process cells must fit
512 cells. Each box stores slits by meter. Within a cell the solver bounds
each lobe independently, so narrow intervals can improve discrimination.
These are set-valued calibration bounds. No probability law is assumed.

Setting schedule.parallel to a positive operator count requests
wafer-campaign/2. Search enumerates fixed bundles through horizon shots,
including successive slots. Slots are half-open. Each requires one operator,
exclusive use of its instrument, its (lot, plate) when present and each
global string listed under candidate resources, e.g. ["shared lamp"].
Keep booking for mutually exclusive alternatives even across disjoint times.
For each bundle the planner intersects all combinations of marginal
reading bins, minimizes worst surviving conflict weight, then cost, finish
time and IDs. Shared gain can make some combinations impossible. This
conservative search is exponential in batch size. Keep horizons short.

Freeze and save the digest before acquisition as above. design.selected
is now a list. Use update with a CSV containing any nonempty subset of
those IDs. The first receipt charges the whole batch and advances the
next free time to its end. Each receipt fits the joint cover and refreshes
blind forecasts without reading targets. Save each new packet and digest.
While design.reserved is true, selected lists outstanding IDs only and
check refuses targets. No new batch is chosen until all receipts arrive.
Choose when to end acquisition and open the complete blind set once,
without subsequent training. Separate storage and access control remain
the operator's responsibility. The detached reader also accepts partial
receipts and reports marginal overlap only. See tests/film_parallel.py
for a transfer-matrix equivalent single-film recursion and synthetic
four-cell purchase with out-of-order delivery.

默认串行例仍共用宽度。上例逐台登记独立狭缝半间距 w 与波长偏置 δ，单位 nm，
三个谱线位置相对标称值为 δ−w、δ、δ+w，权重 1/4、1/2、1/4。增益按标称值计算。
同台跨批共用参数，联合工艺格总数至多 512。逐格分别包络三条谱线，后验为可行集外界，
未假定概率分布。两项扩展可独立使用。

parallel 为操作员数。批内最多 horizon 项，时段左闭右开，同一谱仪、同批同片及
resources 登记的共享设备同时限用一次，booking 互斥跨时段。按联合读数格最坏剩余
冲突权重、费用、完成时刻及编号依次选择固定组合。边际相交可能保留不可行组合，
搜索随批大小呈指数增长。新档 selected 为列表，首次回填扣整批费用。允许分次乱序
回填，每次重新冻结摘要，reserved 期间只列待收编号，拒读盲测。收齐再安排下批。
结束补采后方可一次性开盲，文件隔离由操作者负责。独立读器只复核边际区间。

## Switching meters and missed appointments / 仪器切换与失约重排

For an automated selector, extend the parallel input **before** solving.
In the installed instrument_wafer example the candidate costs are at least
one budget unit. A refund can range from zero (default) through the
individual integer cost. Register later retry slots with different IDs
and the same booking as the first attempt.

```python
a["schedule"].update(parallel=2, stations=dict(
    bench=dict(instruments=["blue","red"], active="blue",
               switch_s=1, switch_cost=1)))
for meter in a["instruments"].values():
    meter["reference"] = dict(id="reference-1", offset=[-.01,.01])
for lot in a["lots"].values():
    for q in lot["candidates"]:
        q["refund"] = 1
```

A station can use only one listed meter at a time. Meter lists must be
disjoint. Each change occupies that station immediately before acquisition.
It consumes time and budget even if the sample fails to arrive. No operator,
sample or additional resource is required during the automated change.
The fixed plan records switches in time order and carries the final active
meter to the next planning round. Other meters remain independent.

Optional reference IDs model a **common additive gain error** δ across
instruments and lots, constant in time and wavelength. With nominal meter
controls g the predicted optical reading is (δ + w·g) times the slit-averaged
power fraction. All members of a group must give the same dimensionless
offset interval and guarantee positive gain. One joint control vector binds
observations on every member, including calibration standards. Raw CSV
denominators and dark errors remain individually bounded. This model needs
a separately justified common bias. For a physical reference that cannot
occupy two instruments at once, also declare a shared resources string.

After saving the forecast digest, use the installed film_frozen.update
operation in Python or workflow. For example, for a selected missed ID:

```python
b = f.update(archive=a_saved, expected_prediction=prior_digest,
             missed=["spectrumAEarly"], source="synthetic log",
             permission="public example")
```

Use the actual selected ID. Optionally include receipt_csv for other
outstanding shots in the same call. Set resolved_s to the time of receipt
in seconds if later than the batch end. It cannot move backwards. The
history records refunds and raw text (null for misses alone). A miss adds
no observation, so its uncertainty remains. A received slot exhausts all
alternatives for that booking. A miss consumes only that slot. The planner
uses the remaining budget and eligible times after the last outstanding
slot resolves. Save the new packet and digest before acting on its design.
Old partial packets can only use alternatives still in their available
list. Use the updated solver for all stages. Keep all targets isolated
until acquisition ends and check the final frozen digest once.

Run `python -BI tests/film_refreeze.py` after installation. In the synthetic
case an X reading of 21 ± 0.1 against 100 with zero dark, known R=0.2
and unit local gain gives δ in [0.045,0.055]. Thus Y with local gain
[0.99,1.01] and target R=0.5 predicts [0.5175,0.5325]. The test also
exercises the optical workflow on a reduced registration.

在并行计划中，每组自动切换台独占所列仪器，组间不得重复。active 指初始仪器，
切换紧接在采集前，耗时 switch_s 秒，收费 switch_cost，自动切换不占操作员、
样片或其他资源。失约仍落实切换并保留末态。不同 ID 共用 booking 可预登记改期。
各候选 refund 为零至本次报价的整数，默认零。失约仅退登记金额，不退切换费。

可选 reference 的同名仪器共用一个与时间、波长无关的无量纲增益加性偏差 δ，
区间须一致且总增益保持正值。预测为狭缝平均功率比乘以 δ + w·g，跨台联合约束。
仅适用于有该偏差依据的标定，原始参考和暗计数误差仍逐行外包。实物参考片互斥
另用 resources 登记。合成手算中 X 的参考归一化读数 0.21 ± 0.001、反射率 0.2、
本机增益 1，推得 δ 在 [0.045,0.055]，Y 留出读数外界 [0.5175,0.5325]。

每轮先另存预测和摘要，按实际预约 ID 给 missed，可与其他读数一起提交。迟到时
用 resolved_s 标明不早于批末和上次更新的时间。缺测不收缩可行集，既有缺件仍计入
合格上界。实收才取消同 booking 其他时段，整批结清后再选，重新冻结后再操作。
旧档已删除的备选时段无法恢复。全程使用新求解器，最终冻结前隔离全部盲目标。

## Reference drift, validity and staffed shifts / 参考漂移、有效期和跨班次

Use the installed instrument example with these edits before acquisition.

```python
from os_photonics import workflow
job = workflow.example("instrument_wafer")
a = job["steps"][1]["arguments"]
for meter in a["instruments"].values():
    meter["reference"] = dict(id="common",
        offset_knots=[[0,-.01,.01],[30,-.03,.02],[60,-.02,.02]])
a["schedule"].update(parallel=2,
    shifts=[dict(slot_s=[0,24],operators=1), dict(slot_s=[40,60],operators=2)],
    standards=dict(tile=dict(valid_s=[0,50])),
    stations=dict(bench=dict(instruments=["blue","red"],active="blue",
                             manual=True,switch_s=1,switch_cost=1)))
for lot in a["lots"].values():
    for row in lot["training"] + lot["candidates"]:
        if row["role"]=="standard":
            row["standard_id"] = "tile"
# Optional small optical registration for a quick installation check.
a.update(divisions=dict(A=1,B=1,common=1),units=a["units"][:1])
packet = workflow.solve(**job)["results"]
```

Use either offset or offset_knots. Each triple gives seconds on the common
clock and lower and upper bounds on a dimensionless additive gain error.
At completion time the gain includes the linear interpolation between the
two adjacent unknown offsets. Shared IDs require identical knots and bind
the same variables across meters. No extrapolation, drift within a scan or
uncertainty on the knot times. A time-dependent gain prior is distinct
from possession of a certified physical standard.

With standards present, every standard row must name one registered
standard_id. That tile is exclusive across lots and meters during candidate
acquisitions. Its valid_s must cover the entire acquisition including the
completion time. Training without duration_s uses its timestamp alone.
Invalid prior training is rejected. The planner omits out-of-window quotes
and lists their IDs in design.invalid_standard_slots. It does not audit
historical simultaneous use or infer a certificate from observed counts.

Shifts are ordered, disjoint half-open intervals with staffing from zero
to parallel. Gaps have no staff. Each manual change occupies one operator
immediately before its acquisition. Automated changes may run unattended.
The planner checks changes in demand and staffing throughout each bundle.
Handover between adjacent shifts is allowed. It assumes interchangeable
operators and fixed slots. To retry across shifts, pre-register a later
slot sharing the booking and use missed and resolved_s as above. The active
meter persists across shifts. New features use wafer-campaign/3 to prevent
older solvers from silently ignoring drift or staffing. Existing /1 and /2
archives remain readable.

Run `python -BI tests/film_shifts.py` after installation. The separate
four-cell synthetic transaction checks 16 staffing, switching and tile
configurations by counting occupied seconds. A missed manual appointment
rebooks in the next shift. The 2 s observation bounds the common error at
4 s to [0.04,0.06], giving a blind prediction [0.52,0.53] for R=0.5.
The small optical workflow checks registration only.

各仪器以同名 reference 共用一组加性增益误差。offset_knots 各行为公共时钟秒数、
无量纲下界、上界，至少两行，时刻严格递增。按完成时刻线性插值，不能外推，
不计扫描内部漂移或结点时刻误差。与固定 offset 二选一。实物标准片单独登记。
启用 standards 时所有标准行均须给 standard_id，跨批跨台独占一片。valid_s
覆盖采集全程含结束时刻。训练未给时长时只核时间戳，越界拒绝，不追查历史冲突。
候选越界则跳过并列入 invalid_standard_slots。

shifts 按时间排列，左闭右开，不重叠。每班人数不超过 parallel，空档无人。
manual 为真时换台紧接在采集前占一人，否则允许无人自动换台。允许相邻班次接力，
操作员可互换。跨班次仍须预登记同 booking 的其他时段，失约用 missed 回填，
按 resolved_s 和换台末态重排。新功能写入 /3 档，旧 /1 和 /2 档可读。
合成四格用独立逐秒枚举核对 16 种排程，失约后下班次重排，盲预测为
[0.52,0.53]，评分不回训。缩小光学例只核登记，不代表实测。

## Integrated exposures and amended bookings / 扫描积分、人员与改约

The following options use wafer-campaign/4. Earlier archives remain readable.
For a fixed optical setting, set integrate_gain=True on individual R or T
rows with positive duration_s. The prediction uses the **mean** of the
meter surface and additive reference over the exposure ending at time_s.
For degree n in time, write L(t)=1−t+t z with normalized clock t. Over
[a,b] the mean of L(t)^n is the average of L(a)^j L(b)^(n−j) for j=0…n.
The coefficients give nonnegative integrated Bernstein weights. Each
linear reference segment is integrated separately. The same weights
constrain all training, receipt and blind projections. This assumes
constant flux, fixed wavelength distribution, uniform integration and
a constant optical sample. Omit the flag to retain endpoint sampling.
No extrapolation or certified floating point enclosure.

For a named roster set staff on every shift. For example
`dict(slot_s=[0,5],operators=2,staff=dict(a=["change","Y","Z"],b=["Y"]))`.
Use skills on candidates or manual stations to require all listed skills.
Set operator to pin a task to one person. At every scan, switch or shift
boundary a matching assigns distinct qualified people to simultaneous
jobs. Inspect design.staffing for a feasible assignment on each segment.
Instant handovers are allowed unless pinned. No travel, rest or handover
delay is inferred. A change and the following scan are distinct jobs.

Set schedule.audit_training=True to require time_s and positive duration_s
on **every** training row, including thickness. Register each selector's
initial meter at zero in initial and its actual planning state in active.
The solver checks historical shifts, switches, physical resources and
final selector states before accepting the registration. See
packet.training_audit. Supply operator for known historical identities.
Unpinned assignments show feasibility only. Training predates the budget.
This audit does not inspect blind targets.

Before the first switch or scan of an uncommitted parallel design, a
time amendment can reuse the sealed optical predictions. For example,
move a synthetic witness scan to finish at 51 s in the parallel example.

```python
from os_photonics import film_frozen
new = film_frozen.rebook(archive=archive, expected_prediction=saved_digest,
    times_s={"spectrumA":51}, now_s=1, source="synthetic amendment",
    permission="public example")
print(new["packet"]["design"])
```

Only future available candidate IDs can move. Duration, instrument,
settings, cost, observations and targets stay fixed. Every amendment
stores the parent digest, previous design and changed times. The planner
recomputes gain windows, staffing and selection. A moved quote can lose
its place. The budget is unchanged. Save the new archive and digest
separately before acting. Resolve started batches with update instead.
As with all offline packets the operator must prevent forks, preserve
the clock log and end all training before accessing blind files.

Run `python -BI tests/film_roster.py` after installation. The synthetic
four-cell case compares 16 rosters against worker permutations. For a
triangular shared offset peaking at 0.06 at 4 s, the means on [4,8] and
[3,7] s are 0.03 and 0.04125. Two purchased readings predict a blind
R=0.5 over [0,4] s in [0.51495454,0.51504546] after outward display
rounding. The reduced optical example covers registration and amendment
without an actual purchase conflict.

上述选项启用 /4，旧档可读。逐条 R 或 T 设置 integrate_gain=True 和正 duration_s，
以 time_s 为结束时刻。对时间 Bernstein 权重取区间均值，参考误差逐段线性积分，
训练、回填与留出共用。假定光通量、谱分布和试件不变，曝光均匀。默认仍取末值，
不外推，未认证浮点舍入。

每班 staff 列出与 operators 人数相同的姓名和技能表。候选或人工换台指定 skills
需全部满足，operator 可固定个人。每个班次或任务边界允许即时交接，按二分图匹配
给出 design.staffing，不计路程和交接耗时。启用 audit_training 后，所有训练含测厚
须给时刻和正时长。各换台须登记零时 initial 和计划开始时 active，核历史占用、
证书、技能及末态。未指定人员仅证实存在可行排班，训练不扣后续预算。

整批首次换台或扫描开始前，rebook 仅改仍可用的未来候选结束时刻。登记当前秒数、
来源、许可和原摘要，保留父档及原计划，重算增益与人员选择，改约后可能落选。
开始后改用 update 结清。另存新档与摘要，开盲后不得继续回填，离线分叉和文件隔离
仍由使用者负责。合成四格的两项回填给出约 [0.51495454,0.51504546]，独立读器
覆盖手算 0.515。缩小光学例仅核八条训练登记与改约，无新增实测。

## Swept exposure and partial amendments / 轨迹曝光与余单改约

For an R or T instrument row in training, candidates or blind, try
the following fields with film_yield.solve or the installed
instrument_wafer workflow. These options use wafer-campaign/5.
Previous archives retain their original semantics.

```python
row.update(time_s=6, duration_s=4, integrate_gain=True, range_nm=[530,534],
           scan_halfwidth_nm=.001, scan=[[0,531,0],[2,532,1],[4,533,2]])
```

Each knot gives elapsed seconds from scan start, commanded vacuum nm
and relative incident exposure rate. Interpolate both linearly, including
reversals and dwells. Span the full duration, use nonnegative rates with
positive integral and keep the command ± positive halfwidth inside range_nm.
Gain follows the central command. Optical bounds per segment enclose
the swept interval, halfwidth, registered offset and three-lobe slit.
Split long segments with collinear knots to tighten them. In each segment
integrate the product of rate and tensor Bernstein gain by expanding
affine factors and using the beta integral. Split additive reference
terms at their own clock knots. Divide by total integrated rate.
The resulting positive effective gain multiplies each segment's optical
bounds separately. Lower and upper responses give two necessary linear
constraints per observation. The cover can retain infeasible controls.
No floating point certification, wavelength dynamics or exposure rate
uncertainty. Unscaled and target scan entries store segments in path order.

For parallel named shifts, set schedule.handover_s to positive seconds.
A task has one qualified lead per shift. To replace them at a boundary,
both must work the final handover_s of that task in the outgoing shift.
Register the incoming worker on both rosters with the necessary skills.
A search over assignments enforces occupancy including manual switches.
Use modest calendars as assignment cost can grow exponentially.

For parallel orders register schedule.flexible=True before freezing.
Use rebook before commitment for fresh selection. To keep the selected
set while shifting future jobs use amend, including after partial update.

```python
new = film_frozen.amend(archive=partial, expected_prediction=saved_digest,
    times_s={"Z":9}, now_s=3.5, source="synthetic", permission="public")
print(new["packet"]["reservation"])
```

The first amend or update commits the batch and reserves the full cost.
For flexible orders, resolved_s must cover the received or missed scans
and prior clock, defaulting to the earliest such time. Log actual delays.
A scan or its selector change starting strictly before now_s locks the
whole job and its crew. Jobs starting exactly now may move before dispatch.
The full plan is checked again, including completed jobs, exclusive
resources and switch charges. The packet's schedule anticipates batch
completion. reservation stores the original scheduling state, current
clock and amended plan. No replacement orders until settlement.
Keep each parent and digest. The detached reader checks marginal receipt
or blind overlap only. Both readers block blind input while committed jobs
remain pending. Operators still control file separation and archive forks.

Run `python -BI tests/film_scan.py` after installation. Seven synthetic
integrals match piecewise Simpson. The 4000-point single-film Airy
reference gives about 0.252695. A separate eight-cell order locks X,
keeps Y staffed during handover and moves Z from [6,8] to [7,9] seconds.

仪器 R/T 训练、候选及盲测行可按上例登记 scan。结点为相对起点秒数、
真空波长 nm 和相对曝光率，两者分段线性，可停留或折返。覆盖整段时长，
通量非负且积分为正，设定值加减正半宽不得越出 range_nm。增益取指令中心，
光学逐段包住扫过范围、半宽、偏移和三瓣狭缝，增加共线结点可缩窄区间。
以贝塔积分求通量乘时谱增益，参考项另按自身时标切分，除以总曝光。
逐段光学上下界形成两条必要约束，仍可能保留不可行解，未认证舍入、
动态误差或通量不确定度。未标定值与目标按顺序保存 segments。

具名班次设正 handover_s 后每个任务每班固定负责人，换人时新人须在上一班
末尾连续同岗指定秒数，两班均登记并满足技能。含人工换台，搜索可能指数增长。
并行排程预设 flexible=True，首次 amend 或 update 锁单扣费。部分回填时
resolved_s 至少覆盖本次收据、失约结束与已登记时刻，默认取最早可行时刻，
实际延误须另填。扫描或换台早于 now_s 即锁定整项和人员，恰在当前时刻
尚未派发可改。仅改余单完成时间，重新检查全批占用及费用，结清前不换项。
schedule 为预计批末状态，reservation 留原态、时钟及现计划。保留父档和摘要，
独立读器只核边际区间，待结时禁止开盲，文件隔离及防分叉仍由操作者负责。
上述选项写 /5，旧档沿用原语义。测试均为合成或独立数值对照，未做实测。

## Adaptive optical bounds and order exchange / 自适应光学包络与换单

After installation, use this synthetic job or pass your own rows to
`film_yield.solve`. A single coarse process cell demonstrates optical
integration and may produce no purchase. Run `python -BI tests/film_adaptive.py`
for the separate eight-cell order and independent reader.

```python
from os_photonics import workflow, film_frozen
job = film_frozen.adaptive_example(workflow.example("swept_wafer"))
packet = workflow.solve(**job)["results"]["packet"]
print(packet["boxes"][0]["unscaled"]["A"])
```

On any instrument scan, `refine={"power_span":.02,"max_segments":6}`
caps the **total** segments in each process cell. Alternatively call
`film_surface.adaptive_scan(row, response)` with a function enclosing
passive power on a wavelength interval in nm. Among moving segments above tolerance, bisect the
one maximizing integrated exposure times power span. Keep all original trajectory
knots and intersect child bounds with the parent. Each result contains
the refined scan, segments and zero-based unresolved exposed indices.
The cap, process uncertainty and finite slit can leave wide bounds.
Time shifts reuse the path and recompute integrated gain.

Set `schedule.relay_s` to sorted distinct absolute seconds inside named
shifts. At these additional boundaries, a replacement lead needs the
same continuous qualified overlap as at a shift change. With flexible
orders the following call exchanges one untouched pending quote for a
different available frozen candidate. Use the **new** ID for time
overrides or pass an empty times_s to retain its registered time.

```python
new = film_frozen.amend(archive=partial, expected_prediction=saved_digest,
    now_s=3.25, replacements={"Z":"W"}, times_s={},
    source="synthetic", permission="public")
```

Exchanges are one for one. Retire the displaced quote and release its
full charge. Reprice the complete batch including switches, retaining
previous missed-slot credits and all locked work. This assumes no
cancellation fee. The original minimax ranking does not apply to the
revised order. Keep each parent and external digest before receiving
data. These options write /6. The detached reader recomputes committed
charges and refunds as verified_remaining (null if historical revisions
lack plans or the schedule is serial). It checks marginal predictions
only and refuses blind files during outstanding reservations. Accounting
does not authenticate receipts, source identity or prior blindness.

仪器扫描行增加 refine 后，逐工艺格按曝光积分乘光学功率上下界之差，
优先二分超过 power_span 且权重最大的移动段，保留原轨迹节点，子段与父段
包络取交。max_segments 限制总段数，unresolved 从零列出仍超差的曝光段。
有限狭缝和工艺不确定度可能限制收紧。也可直接调用 adaptive_scan，回调按
波长区间（nm）返回无源功率上下界。改时复用路径，重算时谱增益。

具名班内可按绝对秒递增登记 relay_s，换人须连续共同在岗 handover_s 秒。
灵活排程下，未启动且尚未切台的余单可逐项换成冻结可用候选，times_s 用新
编号，空表沿用新单原时刻。旧单退出并释放全部费用，保留原失约退款、
锁定任务及人员，重新检查全批资源与换台费。假设取消免费，原最坏分歧
排序不再适用。新选项写 /6，独立读器核收据边际与余额，缺旧修订计划
或串行时余额返回空值。未结拒开盲，仍须外部留存各版及摘要、隔离盲件。
上例为单格合成光学计算，可能无采购，八格交接与换单见独立测试。
