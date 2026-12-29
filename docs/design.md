# Compare designs / 设计比较

```python
from os_photonics import solve
case = solve({"task":"examples"})["design"]
print(solve(case)["result"]["feasible"])  # D300 and D150
case["targets"][0]["reduction"] = "worst"
print(solve(case)["result"]["feasible"])  # D300
```

Supply named candidates with film stacks, layer bounds_nm and optional allowed_materials matched against material_id. Use explicit source descriptions. Every scenario applies thickness_nm × (1 + relative) + delta_nm[i] to every candidate. Nominal conditions are always included. Additive vectors require matching layer counts. A process violation excludes that candidate from ranking and reports zero-based layer indices.

Specify target samples with vacuum wavelength_nm, angle_deg, polarization s or p, and positive quadrature weight. For R, T or A choose direction max for a lower limit, min for an upper limit. Reduction mean uses normalized weights. Worst selects the least favorable sample. Check the reported worst_index even when ranking by mean. The signed margin is positive on the acceptable side. Rank by decreasing minimum of target weight × margin across all targets and scenarios. Weight magnitudes control tradeoffs and never relax a limit. The binding condition and full per-case metrics are included. Use study-specific limits including any required numerical guard band.

This finite comparison does not find a global optimum or estimate production yield. The synthetic 150 nm film transmits 1 at 600 nm and 0.64 at 400 nm by the Airy formula. A 4:1 weighting passes the 0.90 mean target while the weaker sample fails. The 300 nm film passes both even with a +1% batch variation.

按候选膜系与厚度场景组合计算。先逐层核对材料和厚度范围，违反工艺限制时列出层号并排除。目标选择最大化时要求不低于限值，最小化时要求不高于限值。按加权平均或最坏样本计算裕量，再以各场景和目标的最小加权裕量从大到小排序。示例中 150 nm 膜的平均透射率为 0.928，最差波长却只有 0.64。300 nm 膜在给定厚度偏差下仍通过两种要求。这只比较有限设计与场景，不保证全局最优或实际良率。
