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
