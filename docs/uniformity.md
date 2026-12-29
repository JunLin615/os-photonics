# Spatial thickness inversion / 面内厚度范围反演

```python
from os_photonics import solve
case = solve({"task":"examples"})["uniformity"]
for n in (512, 1024):
    r = solve(dict(case, bins=n))["result"]
    print(r["status"], r["sites"][1], r["sites"][2]["predictions"])
```

Use a single specimen, instrument and source with kind synthetic or
measured. The reference stack follows [marginbound](marginbound.md)
with transparent propagating materials. Each local scale multiplies
all coating thicknesses on both sides. The substrate thickness is fixed.
Enter positive ordered scale_range and an independently justified upper
bound slope_per_mm on the change in that dimensionless scale per mm.
No deposition gradient or calibration is inferred from the optical data.

Every site gives xy_mm in a common plane and readings with unique ids.
Specify wavelength_nm, angle_deg, polarization s or p, quantity R or T
and split. Fit and holdout require value and hard absolute abs_error.
A probe needs neither. radius_mm (default 0) encloses the full illumination
footprint. An arbitrary nonnegative normalized intensity average inside
the footprint is allowed. Local plane-wave approximation only. No phase
interference between locations, angle spread, instrument drift or spot
registration error beyond this support.

1. Divide the common scale interval into closed bins. For each reading
   expand each center bin by slope_per_mm times radius_mm, clipped to
   scale_range. Use the affine reflection enclosure over this interval.
   Reject a bin only on a disjoint fit range. local lists remaining runs.
2. For every pair of sites reject bins without any partner within the
   slope times their separation. Repeat until stable or passes exhausted.
   scale lists the surviving intervals. Empty support implies excluded.
   budget retains the incomplete outer cover. possible does not certify
   any globally feasible map. Marginals cannot be selected independently.
3. Report remaining outer prediction ranges. A holdout is excluded only
   when all its remaining bins disagree. Holdouts never change support.

合成例取基准 150 nm、折射率 2。单点 600 nm 反射率 0.36 同时允许
75 与 225 nm 附近的膜厚。相距 10 mm 处另有 500 nm 读数，在假定
倍率斜率不超过 0.002/mm 时排除薄解。中点处半径 1 mm 的探测光斑
在 512 格下给出 532 nm 反射率约 0.2608–0.2901。放宽梯度上限
可能使薄解重新出现。[测试](../tests/uniformity.cjs) 用单层解析式
复算可达点，并分别扰动留出、光斑足迹和梯度限制。

## Joint beam envelope / 共享厚度图的光束功率范围

```json
{"task":"uniformity","source":"synthetic map","specimen":"air witness","instrument":"ideal scanner","kind":"synthetic","stack":{"layers":[{"n":2,"thickness_nm":150}],"substrate_n":1},"scale_range":[0.8,1.2],"slope_per_mm":0.001,"bins":512,"sites":[{"xy_mm":[0,0],"readings":[{"quantity":"R","angle_deg":0,"polarization":"s","wavelength_nm":600,"abs_error":0.08,"split":"fit","id":"a","value":0.08},{"quantity":"R","angle_deg":0,"polarization":"s","wavelength_nm":480,"abs_error":0.001,"split":"probe","id":"p","value":0.36}]},{"xy_mm":[10,0],"readings":[{"quantity":"R","angle_deg":0,"polarization":"s","wavelength_nm":720,"abs_error":0.001,"split":"probe","id":"s","value":0.36}]}],"beam":{"rays":[{"id":"p","power_W":0.5},{"id":"s","power_W":0.5}]}}
```

Pass to `python -m os_photonics`. Optional beam.rays assigns positive
incident power_W to each referenced probe id. Add selected outgoing
powers incoherently. Include any missing incident power in uncovered_W,
which contributes [0, uncovered_W]. Ensure the selected channels actually
feed the same receiver. Polarization is local s or p at each probe.
independent_W allows all sites to choose thickness bins independently.
selected_W also requires pairwise spatial support on the same specimen.

Encode each bin index by ordered Boolean thresholds (index ≥ k).
If site i reaches bin k, require every other site to reach at least the
first bin whose upper edge plus the allowed excursion reaches the left
edge of k. Both directions are imposed. The objective sums local lower
bounds or complements of upper bounds, divided by covered incident power.
Any inadmissible bin costs 2, larger than the whole feasible cost.
Each unary cost is a constant plus signed increments on successive
thresholds. Positive increments connect to the sink and negative ones
to the source, with an offset. High-capacity implication edges enforce
threshold order and spatial constraints. Minimum cuts solve these two
relaxations, checked against the resulting costs.
At most 2400 thresholds and 60000 site-threshold combinations.

The zero-based minimum_bins and maximum_bins describe the discrete
relaxations. Continuous scales within bins may still disagree, as may
different spectral or spot checks on a bin. These are outer bounds only.
A relative-to-covered-power 1e−9 numerical cushion is used without
directed rounding. The [tests](../tests/cut.cjs) enumerate three-site
assignments with disconnected supports and compare a dense analytical
scan of the two-ray example.

合成例总入射 1 W，480 和 720 nm 各占一半，光斑相距 10 mm。
单层 600 nm 反射率只知位于 [0,0.16]。允许各点独立选厚度时反射
范围约 [0.00001,0.32835] W；共用 0.001/mm 的倍率梯度上限后约
[0.13689,0.18431] W。增加 0.2 W 未覆盖入射使上界增加 0.2 W。
放宽梯度限制后恢复独立结果。没有把不同波长的极值当作可同时实现。

## Revised dichroic / 修订二向色镜

Optional layer_radius_nm lists independent additive errors after scaling
in nm, front then rear. Each reading encloses the full offset box.
Only the common spatial scale participates in the slope constraints.
Different readings may relax to different offsets, making the cover
conservative. No additive offsets apply to the substrate.

After [export](envelope.md) run `python examples/plate_map.py envelope.json`.
Use only the exported stack. Recompute two **discrete** signal lines with
incoherent rear returns, separately from the broadband model. Three equal
spots at x = −10, 0, 10 mm carry 1 W total at angles 40°, 45°, 50° with
equal s and p powers. Synthetic point readings follow the hidden linear
scale 1+0.0004 x without additive error. Inversion allows scale 0.99–1.01,
slope up to 0.0005/mm, 0.15 mm footprint radius and ±0.002 power errors.
Use the left 575 nm reading, then add the right 575 nm reading. The
central 590 nm reading remains held out. The script checks the latent
scale at each location and the independent direct stack power.

在各层 ±0.05 nm、512 格时，580 nm 总透射上界由约 0.7857 W 降至
0.7240 W。780 nm 仅用左端读数时，独立选择各点的透射下界约
0.9381 W，加上空间一致性后约 0.9408 W。两个单色结果均不代表
整个信号带。留出未被排除并不能证明厚度场唯一。
