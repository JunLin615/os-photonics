# Continuous growth during exposure / 连续变速沉积

```python
from os_photonics import solve
q = solve({"task":"examples"})["dwellcover"]
for panels in [150,300,600]:
    r = solve(dict(q,panels=panels))["result"]
    print(r["status"],r["ranges_nm"],r["probes"])
```

One initially absent transparent layer grows on top of a fixed
transparent stack between two half spaces. Require propagating rays.
Use one or two simultaneous full-duration rectangular averages of
incoherently weighted R or T. Each fit supplies value ± abs_error as
hard limits. Each probe is an instantaneous endpoint prediction.
Supply the same provenance and ray conventions as [deposition](deposition.md).
Use positive speed bounds rate_nm_s=[v,V] throughout duration_s.
Search only through limit_nm. No endpoint quantization or minimum
time between changes. Growth must be absolutely continuous.

Divide the thickness span into equal panels of width h. Enclose every
ray on each panel using the reflection disks of [marginbound](marginbound.md).
For a proposed end in panel i (zero-based), every earlier panel takes
between h/V and h/v seconds. Allow the last panel between zero and h/v.
This relaxes the dependence of partial travel time on exact thickness.
Project the observed rectangle and each panel's power bounds on a
direction d. To bound the largest average, reserve mandatory time first,
then assign remaining time to the panels of greatest upper projection
until capacity is exhausted. Both channels **share** this time budget.
Reject the entire endpoint panel only if that maximum plus a numerical
guard falls below the observed minimum. rejected lists one such direction
and both numbers per optical rejection. Rate-infeasible panels are
omitted before these comparisons.

Use directions divisible by four, equally spaced over one turn. A
single channel uses both signs. Retain the union of all undecided
panels clipped to reachable thickness. Excluded means no endpoint in
the requested domain. Possible means undecided. The probe hull can
span gaps. Floating point, no directed rounding. Refining the panel
or projection grid can help but cannot establish a witness by itself.

与双波长离散示例相同的合成中心读数，这里改用 ±0.0005 硬界。
300 个厚度区间、64 个方向时，两路各自均不能排除 47 nm，同步
约束只保留约 51.5–67.75 nm。600 区间约 51.875–67.375 nm。
这不是统计置信区间。测试用不落格点的速度切换和解析 Airy 积分
检查真厚度未被错删。固定材料、视场和光谱响应的误差需另行评估。
