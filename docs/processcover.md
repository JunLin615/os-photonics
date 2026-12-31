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
process. Indices may depend on wavelength. The substrate thickness is fixed.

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
coating with passive films. Omit rear data. The two exterior media must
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
