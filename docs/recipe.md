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

## Angular challenge / 角度复核

Run `python examples/recipe_challenge.py`. Start from synthetic D500
with separate common adjustments for eight H and eight L layers.
A tick is 0.25 nm. Use the worst 532 nm transmission (≤ 0.15) and
mean signal transmission (≥ 0.70) for both polarizations under
nominal and ±1% common thickness changes. Training uses eight equally
weighted lines from 550 to 900 nm. Checks use 555 through 895 nm
in 10 nm steps. The first challenge informs the second search.

| Training angles / 训练角度 | H, L change / 调整 nm | Training margin / 训练裕量 | Worst checked leakage / 复核泄漏 |
| --- | --- | ---: | ---: |
| 42,45,48 | −2,−0.5 | 0.01846 | 0.19652 |
| 40,42,45,48,50 | −1,−0.25 | 0.00397 | 0.13785 |

A new set of six off-grid angles checks the second result. The
interior challenge does not replace the training endpoints.
No continuous wavelength, angle or fabrication guarantee follows.

初始 D500 的高低折射率各八层分别联动。每格 0.25 nm。考察两种偏振，
标称和整体 ±1% 膜厚误差。训练信号按 550 至 900 nm 的八条谱线等权，
复核用 555 至 895 nm 每隔 10 nm 取样。第一次复核推动第二次重新设计，
另取六个未用于搜索的角度复核。仍需保留端点要求。结果不保证连续波段、
全部角度或生产批次性能。
