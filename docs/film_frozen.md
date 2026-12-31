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
