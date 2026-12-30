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

## Finite substrates / 有限基板

Set substrate_thickness_nm for a [finite plate](backside.md). Older
design calculations using this field evaluated the front only. Recompute
such comparisons. A bare lossless plate with index 1.5 in air at normal
incidence gives T=12/13 with incoherent returns, below a 0.94 target
that the front surface alone would pass with T=0.96.

List back_layers from substrate to exit. Supply bounds_nm and any required
material identifiers on both faces. The common relative change acts on both
coatings. delta_nm, violation indices and [refinement](refine.md) ticks
follow the front layers then back layers, excluding the substrate. A sample
may set coherence to override the stack value. Specify this parameter on
the stack or every sample. Rear fields without a finite substrate are
rejected. The plate thickness and attenuation remain fixed.

有限基板输入现在按完整平板评估。旧版 design 曾忽略后膜，相关结果应重新
计算。场景向量、违规层号和优化步距按前膜再后膜排列，不含基底。样本可以
覆盖相干度，避免泵浦和宽带信号被迫采用相同的往返相干条件。

## Export manufactured scenarios / 导出制造场景

```python
from os_photonics import solve
job = solve({"task":"examples"})["design"]
job["scenarios"] = [{"id":"H-up", "material_relative":{"H":0.01}}]
lots = solve(dict(job, export_cases=True))["result"]["products"]
print([(p["design_id"], p["condition"], p["meets_limits"]) for p in lots])
```

Each material label in a scenario must occur in every design. Both faces
share its fractional thickness change. Apply the common relative factor,
then the material factor, then the layer offset in nm. Missing changes are
zero. Use this option with design. Refinement including exchange rejects
material-specific scales.

With `export_cases`, products follow input order then scenario order with
nominal first. Each process-compatible case has the actual stack and a
unique id encoding the design and condition as a JSON pair. Even if another
scenario fails process checks or this case misses an optical limit, keep
it available for calibration. Inspect `evaluated` for excluded cases.
The original ranking still requires every scenario to be process-compatible.

Pass the products as `candidates` to [coating_batch](coating_batch.md).
Run `python examples/coating_run.py` from the repository for a synthetic
16-layer design with nine shared H/L drift pairs. The witness retains three.
Only nominal passes holdout and only the low-index −1% lot passes both
receiver limits. No lot clears both checks. The receiver uses discrete
45° samples, with its own limits separate from the design screen.

`material_relative` 按材料标签给两面各层共用的厚度相对变化，每个设计须包含
所列材料。先乘共用因子再乘材料因子，最后加逐层纳米偏移，未设变化默认为零。
用 design 评估，refine 含 exchange 暂不支持此项。
启用 `export_cases` 后按候选及场景输入顺序导出工艺合规成品，标称在先，
编号为设计和场景的 JSON 二元组。其他场景工艺违规或本场景光学不达标均不
影响本场景导出。淘汰记录见 evaluated，原排名仍要求全场景工艺合规。
在仓库运行上述脚本，16 层合成膜九种制造情形经见证片校准保留三种，
只有标称通过留出，只有低折射率层偏薄 1% 通过接收指标，无一同时通过。
接收端 45° 离散功率要求与设计初筛分别计算。
