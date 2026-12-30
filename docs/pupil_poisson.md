# Poisson counts at both monitors / 双监视器泊松计数

Run `python benchmarks/pupil_poisson.py` with NumPy and Node after
installation. Use `python -m os_photonics.pupil_poisson` with JSON or
call solve. Reuse [the pilot inputs](pupil_counts.md), removing alpha
from observation. Design and budget follow [the upstream analyzer
example](pupil_analyzer.md). Here are the first synthetic target counts.

```python
from os_photonics.pupil_poisson import prepare, solve
target = dict(source="synthetic Poisson", kind="synthetic",
    stationary=True, simultaneous=True, unsaturated=True, linear_poisson=True,
    dark=dict(id="blocked", T=599, C=904, duration_ratio=100),
    equal=dict(id="equal", T=124516, C=99828),
    frames=[
        dict(id="a", T=39825, C=168289, split="fit", analyzer_quv=[-.6,.8,0]),
        dict(id="b", T=186774, C=50426, split="fit", analyzer_quv=[0,0,1]),
        dict(id="c", T=155095, C=75726, split="holdout", analyzer_quv=[.8,.6,0])])
print(prepare(**target, alpha=.025))
report = solve(alpha=.05, analyzer=target, common_lab_state=True,
               design=design, observation=observation, assessment=assessment,
               budget=budget)
print(report["status"])
```

Fix all acquisitions, axes and splits before collecting data. Supply
raw integer counts with simultaneous T,C on every target frame.
Use the same intensity, normalized state, exposure time, responses
and background rates throughout the science scan and equal-share
calibration. Use 2–7 science pairs. The equal frame requires an
independently justified setting with exactly half the beam in each
port for every state. Equal power need not produce equal counts.
The blocked frame duration_ratio is blocked time divided by science
time. Saturation, flux drift, extra noise or unknown bias can break
the model. Metadata flags and unique IDs cannot prove independence.

## Joint coverage and calibration / 联合覆盖与校准

For a target pair the means are dark_T + full_T f and
dark_C + full_C (1−f), with share f from the lab analyzer.
Split family error alpha equally between pilot and target. For m
target pairs including blocked and equal, invert Poisson deviance
at log(4m / target risk) on every raw count. This spends at most
target risk / (4m) on each tail by the Chernoff bound. Use a union
bound across both monitors. No additional risk is spent on numerical
subdivision or projections. The count coverage is conditional on
the assumptions, separate from floating-point and modeling errors.
It gives no guarantee for repeated selection of favorable scans.

Rescale blocked intervals to obtain shared dark priors. Enclose full
responses by twice the difference of equal and dark intervals.
A nonpositive upper response rules out positive gain, and failure to
bound the gain away from zero blocks this solver. Keep the equal row
as fit index zero with zero analyzer vector, enforcing its coupling
to the same dark and gain as the science frames. Science indices in
the downstream audit start at one. The target request is reusable
with the [stationary model](pupil_analyzer.md). Inspect held
compatibility separately from fit-only predictions.

## Fixed synthetic replay / 固定合成复算

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8222796880).
Each case has its own alpha=.05 family. Target counts are Poisson
draws. Pilot counts are rounded means. Use matrix spectral bounds.
The point calculation shares the characteristic equations but
evaluates physical wavelengths and rays at midpoints. The pupil
axes are swapped relative to the earlier lobe, negating Q in that
point calculation. Residuals are mW relative to a 4% leakage limit.

| True share | Fit-only range | Coarse → fine | Shared residual |
|---:|---:|---:|---:|
| .62 | .22202–.77798 | −28.138 → −28.137 | −30.507 to −25.051 |
| .51 | .25448–.74552 | 11.283 → 11.290 | 4.869 to 18.776 |
| .68 | .13896–.86104 | −11.243 → −11.240 | −15.263 to −6.872 |

All three joint checks accept the original counts and reject a
25,000-count increase in held T without changing fitted predictions.
The share ranges remain broad. These checks leave the previous
2/3 decision and earlier 0/3 and 1/5 studies unchanged.

固定曝光、分组、检偏轴与门槛。输入同步双路未扣暗整数，暗帧时长
给成科学曝光时长的倍数。等份校准须保证对任意偏振态两路各一半功率，
响应不同可产生不同计数。全程强度、响应、背景率和源偏振均须稳定。
总风险各半分给辅助光和目标光，目标光逐侧按泊松尾界分配。等份曝光
作为零号拟合行约束共用响应与暗偏，科学行从一编号。低计数若不能
确定响应为正则未决。三组分别按 .05 计算，目标计数为合成泊松抽样，
辅助光为期望值取整。三组可决且负控均拒绝，但份额区间仍宽，不能
推断实测性能或覆盖多次事后挑选的结果。

For unknown per-exposure flux and dark-free channels see
[analyzer swaps](analyzer_swap.md)。无暗变亮度见[检偏交换](analyzer_swap.md)。
