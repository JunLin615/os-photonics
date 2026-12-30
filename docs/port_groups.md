# Multiple calibrated count groups / 多组独立标定计数

Run the installed Python function `os_photonics.port_groups.infer(**request)`
or pipe the same JSON to `python -I -m os_photonics.port_groups`.
The function needs only the standard library. Get the following synthetic input with `python -I -m os_photonics --python-example port_groups`.

```json
{
  "source":"two synthetic counters", "kind":"synthetic",
  "alpha":0.05, "stationary":true, "equal_duration":true,
  "linear_poisson":true, "unsaturated":true, "segments":8, "endpoints":true,
  "objective":{"coefficients":[0.5,0.5,0,0],"error":0},
  "groups":[
    {"dark":100,"full":100000100,"signals":[
      {"coefficients":[0.5,0.5,0,0],"error":0,"count":60000100,"slope":0.1},
      {"coefficients":[0.5,0,0,0],"error":0.001,"count":50000100,"slope":0.1}]},
    {"dark":150,"full":200000150,"signals":[
      {"coefficients":[0.5,0.5,0,0],"error":0,"count":120000150,"slope":-0.1}]}
  ]
}
```

Use a common normalized two-port input state q in the unit ball with
coordinates |a|²−|b|², 2 Re(a* b), 2 Im(a* b), or their mixture averages.
Use the same port phases, wavelength, illumination and normalization
for all groups. Each group has its own positive gain G and dark mean D
in counts, with unit mean D+G. The expected signal count is

    D + G [(1+slope η)(c₀ + c·q + δ) + drift ξ]

where η is common, ξ is specific to the group, both in [−1,1].
The row gives coefficients [c₀,c₁,c₂,c₃], |slope|<1, optional drift
(default zero) and |δ|≤error. This allowance is **before** multiplying
by the uncertain factor. A separate exposure with a calibrated fraction
uses c=0, as in the first group's second signal. The user supplies its
response uncertainty. Fixed observations and objective follow
[port_state](vector_shell.md), in their own units. No phase recovery
from power alone is assumed.

Use fixed exposure schedules and integer counts 0 through 10¹².
Set kind to synthetic or measured and supply provenance. Declare all
four counting conditions true only when justified. Mean intervals use
one union bound at family risk alpha across all frames including dark
and unit. The count intervals use floating point, followed by rational
feasibility on the supplied values. No optional stopping or unmodelled
calibration errors are covered.

For each η segment, use independent extreme factors per row including
the largest scaled response error. Eliminate each group's dark, gain
and ξ conditional on the same q. If every segment is excluded the
result is incompatible. Overlapping unit and dark intervals can give
unresolved. An outer_bound encloses feasible objective values and may
survive even when no common η fits. Its endpoint states can be relaxed.
Inspect midpoints or, with endpoints=true, samples (midpoints plus
segment boundaries). A witnessed result reconstructs a common state
and η, each group's calibration, mean counts and pre-factor response
errors at both objective ends. Inspect gaps in objective units.
States and calibration records are rounded for JSON. An unresolved
sample search cannot establish emptiness.

所有组共用输入态和乘性漂移参数 η。各组分别计暗场、单位参考和加性
漂移 ξ。独立标定帧用常量响应行，误差给在乘性因子之前，须由外部
标定依据确定。计数置信区间覆盖本次固定设计的全部帧。区间外包允许
同一段内各帧乘数不同，不能用外包端点声称找到了真实可行解。
midpoints 只查中点，endpoints=true 时 samples 另查段边界。只有
witnessed 给出两侧可复算的共同参数。两种抽样都可能漏解，全部分段
外包被排除才能由此判空。复算用 `python -I tests/port_groups.py`
和 `OPENBLAS_NUM_THREADS=1 python benchmarks/group_gain.py`。

### Synthetic equal-heat test / 合成等吸热检验

In group_gain the detector groups have opposite slopes, independent
dark and full counts, a common optical state and η=−0.75. The extra
half-scale exposure has an independent response allowance of 10⁻⁵.
Both with and without this exposure the outer bounds cover all
24 synthetic heat inputs. Midpoints witness 9 and 18 respectively.
The true η lies on a partition boundary. Including boundaries gives
24 witnesses on each side in both designs, with maximum gaps of
0.01176 and 0.01084 nW. These gaps measure the distance to a feasible
endpoint, not the uncertainty in heat. The largest outer widths are
0.29727 and 0.29606 nW respectively. The added exposure changes the
per-frame risk allocation. Flipping the second calibration slope
excludes every segment in all 24 cases.

两个探测组增益斜率相反，独立标定时仍共用光学态和 η。真值正落在
分段边界，加入端点前两类实验只有 9 和 18 例有可行中点，加入后各
24 例均找到两侧证据。标定斜率错误的 24 例全部判空。见证与外包的
间距不是吸热区间宽度。合成输入与已知标定误差不能代替实测。

### Exact state projection / 精确状态投影

The count solvers clear denominators on each rational constraint once.
A projected state stores three integer numerators with a common positive
denominator. With one plane fixed, a double cross product gives the next
normal projected into its tangent space. With two independent planes fixed,
the next step is along their intersection. An excluded point with no
remaining direction means the current slice is empty. Compare affine
bounds by integer cross products, breaking exact ties in the same order
as rational arithmetic. No tolerance is added to measured allowances.

`python -I tests/port_projection.py` checks equality to an independent
rational Gram-Schmidt projection, including parallel cuts, ties and
a unit-ball tangent displaced by 10⁻⁸⁰. The original mean interval
calculation still uses floating point.

计数区间先按浮点数计算，随后将约束化成整数，投影中保留公共分母。
近切面、平行面和仿射极值并列均与原有理数实现逐项比较。加速只涉及
求解过程，不扩大可行域或补齐未观测数据。
