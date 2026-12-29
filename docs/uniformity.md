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
