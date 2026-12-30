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

## Constructing feasible trajectories / 构造连续可行轨迹

```python
from os_photonics import solve
q = solve({"task":"examples"})["dwellcover"]
r = solve(dict(q,trial_nm=[53,60,66,67],segments=256))["result"]
for v in r["trials"]:
    print(v["endpoint_nm"],v["status"],v.get("probes"))
```

Supply up to 16 trial endpoints in the search domain, positive fit
errors and 2–2048 segments. For each endpoint strictly between the
kinematic limits, split the thickness uniformly and search for a
piecewise constant rate profile using the [two-channel projection](deposition.md).
Use errors as positive scales only to generate the candidate. This
search is incomplete. A failed trial remains unresolved. Check every
duration, recompute each optical trapezoidal integral and require its
entire error interval inside the corresponding hard observation limits.
A witness supplies seconds_per_tick and instantaneous probe predictions.

For each transparent ray the power T is a constant divided by
|1+c exp(iβd)|², β=4π n cos θ / λ in the growing layer. The modulus
of c is at most the magnitude r of the first interface reflection
by passivity. The first two derivatives of log T have magnitudes at
most 2βr/(1−r) and 2β²r/(1−r)². Since T≤1 and R=1−T, either second
power derivative is bounded by β²(4r²+2r)/(1−r)². Average those bounds
with the ray weights. The mean trapezoidal error for each segment
of thickness h is at most this bound times h²/12. The time average
obeys the same bound. A numerical pad of 1e−10 is added.

对 53、60、66 nm，构造的连续厚度轨迹都能解释两路读数。
600 nm 的终点反射率分别约 0.31096、0.33722、0.35181。
测试对每条轨迹的 256 段独立使用解析积分复算。67 nm 找不到
合格轨迹，但本例外包络还没有排除它。中间各点也未逐一证明。

## One additional reading / 单次补测选择

Run `python examples/dwell_plan.py`. Replay its request field with
`python -m os_photonics.dwell_plan` or call
`os_photonics.dwell_plan.plan(**request)`. Use one probe ID for the
in-use power target and other probe IDs as independent alternatives.
Each candidate supplies a source and an absolute measurement error.
Assume calibrated unsaturated endpoint readings on the same frozen film.
Each optional reading conditions only its own candidate. A null
conditional_range means inconsistent with the outer model.

Minimize ambiguity in the **target** rather than using thickness alone.
With export_panels=true the solver attaches endpoint_panels containing
the thickness range and bounds in probe order. Inflate each candidate
bound by its reading error. For each possible reading, retain all panels
that could yield it and take the hull of their target predictions.
The widest such hull occurs at a left endpoint since every overlapping
family includes its largest left endpoint. This gives an upper bound
on worst-case width. Repeat with verified point witnesses and a small
inward numerical guard to give a lower bound. Sufficient means the
upper bound meets limit. Insufficient requires an actual ambiguous
witness pair exceeding limit. Otherwise the result remains unresolved.
No statistical coverage or uniqueness of the best candidate is implied.

合成例要在 45°、532 nm、s 偏振下把反射率范围宽度限制在 0.007。
法向补测绝对误差限 0.002。400、480 nm 的具体反例分别给出约
0.00874、0.03762 的宽度下界。600、780、950 nm 的宽度上界均约
0.00617。检查 60 nm 真厚度对应的每个读数，条件范围均需包含
独立斜入射解析值。换膜料、标定条件或样品后需重新计算。
