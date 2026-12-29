# Grouped thickness search / 分组膜厚搜索

```python
from os_photonics import solve
case = solve({"task":"examples"})["recipe"]
out = solve(case)["result"]
print(out["status"], out["stack"], out["training"]["binding"])
```

Start from a process-compatible film stack. Use the same source,
allowed_materials, targets and scenarios as [design](design.md).
List disjoint groups of zero-based layer indices. One tick adds
quantum_nm to each member relative to the starting recipe. Other
layers stay fixed. Use positive decreasing integer steps_ticks ending
at 1. At each step evaluate positive and negative single-group moves,
taking the largest strict improvement in worst weighted margin across
all training conditions. Iterate until no improvement then reduce
the step. Negative moves precede positive moves within each group.
A tie keeps the first improving proposal. The process check includes
the perturbations in scenarios. Optional holdout_targets evaluate
only the returned stack with the same scenarios.

max_evaluations counts unique proposed tick vectors including the
starting point and rejected proposals. A partial neighborhood can
improve the result but returns budget_exhausted. With a completed
final neighborhood, coordinate_stationary only means no single
one-tick group change improved this solution. Inspect meets_limits
separately and compare different initial conditions and groups.
This procedure can miss simultaneous or distant improvements.

The example changes n=2 film thickness from 50 to 75 nm in air.
At 600 nm the quarter wave gives R = (3/5)² = 0.36. The holdout
at 300 nm in tests/recipe.cjs instead gives a half wave with R = 0.

从符合工艺限制的膜系出发，按 design 设置目标、允许材料与扰动。
指定互不重叠的层号组，从零计数。每格对组内所有层同时增加 quantum_nm，
以初始膜厚为原点，未分组的层保持固定。按递减正整数步长搜索，最后
一级为 1。每轮分别尝试各组正负方向，采用最差加权裕量提升最多的
可行方案，平局取先出现者。没有提升再缩小步长。留出目标只在最终
膜系上计算，不参与搜索。

预算按不同候选计数，含初始点和工艺拒绝点。未完整检查邻域时标记
budget_exhausted。完成后只说明单组一格的调整无法继续提升。应另查
是否真正达标，改变初值与分组复算。例中 600 nm 达到四分之一波膜
反射率 0.36，但在 300 nm 留出条件下反射率为零。
