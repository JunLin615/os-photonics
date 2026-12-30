# From split-reference counts to leakage / 从分光原始计数到泄漏判据

Run `python benchmarks/pupil_counts.py` after installation. The
following uses design and budget inputs from
[the fixed exposure example](pupil_budget.md). Replace readout's
precomputed readings with raw frames.

```python
from os_photonics.pupil_counts import solve
def exposure(name, count, ref):
    return dict(id=name, pattern=name, count=count, reference_count=ref,
                stable_background=True, signal_dark=dict(count=300,duration_ratio=100),
                reference_dark=dict(count=100,duration_ratio=100))
observation = dict(source="synthetic split monitor", kind="synthetic",
                   linear_poisson=True, simultaneous=True, unsaturated=True,
                   shared_ratio=True, alpha=.05, unit_ratio=[.8,1.6],
                   frames=[exposure("clear",2400003,2000001),
                           exposure("negative",1140003,1000001)])
request = dict(design=design, observation=observation,
               assessment={k:v for k,v in readout.items() if k!="readings"},
               budget={k:v for k,v in budget.items() if k not in ("assessment","design")})
print(solve(**request)["budget"]["shared_all"])
```

Send request as JSON to `python -m os_photonics.pupil_counts`.
For a single wavelength without budget, give shift_u and shift_v
directly in assessment. Use target rows with local polarization
for [fixed s or p](pupil_weighted.md) or omit it throughout for
[shared Stokes](pupil_stokes.md). The optional spectral and drift
budget uses the shared Stokes model. The top-level decision in
that case is for shared_all and depends on the declared common
slopes. Inspect independent_box and both intermediate controls too.

## Acquisition contract

Use a fixed family of simultaneous split pairs. Split the pilot
after selecting its spatial pattern and before the stop. The
reference bypasses the stop. Collect both ports without the target
coating. For reference net mean λ the signal net mean is λ g F.
λ may vary freely by exposure. F is the actual pattern-weighted
survival. Use the recipe's active positive and/or negative pattern
names. An optional clear frame bypasses or removes the stop with
F=1 and otherwise preserves the same optical response. Each
frame needs a unique id. Repeated pattern names require the same
F, including pattern stability. The integrated signal/reference
response at full transmission g must be common across all patterns
and acquisitions. Supply a positive hard prior interval unit_ratio.
A spatially varying splitter, differential drift, saturation, read
noise or an unaccounted additive bias can invalidate this model.

Use the [fixed Poisson models](growthcover.md#noisy-simultaneous-monitor--同步参考也有计数噪声)
with simultaneous independent dark-free channels or explicit finite
dark acquisitions and stable background. Pass raw integers and
off/on duration ratios. No subtraction by the caller. Declare the
source, kind (synthetic or measured), and the timing, linearity,
saturation and shared response assumptions. Separate hard uncertainty
bounds on pattern intensity and chromatic transfer still apply.
Preselect the count family, patterns, acquisition settings and
decision before collecting data. No adaptive stopping or selection
of favorable frames is covered.

## One family, one calibration

`prepare(**observation)` calls count_limits once using all frames at
family error alpha. For a dark-free pair invert signal probability
p to odds p/(1−p). With measured backgrounds take opposite endpoints
of the two nonnegative net mean intervals to bound their ratio.
Never divide by a raw reference count. With a zero lower reference
bound retain the prior ceiling for g F. Two dark-free zeros give no
constraint. Intersect repeated products by pattern.

A clear product constrains g directly. Every other product lower
bound also bounds g from below because F≤1. Report incompatible
for an empty intersection. Otherwise optionally split calibrated_ratio
into panels equal intervals, default one. In each use the same
gain interval for every pattern. Each pattern may use different
values within that interval, a conservative relaxation that shrinks
with refinement. The reading_family holds these alternatives. Take
the outer union after the optical solve. These are nuisance parameter
ranges for the **same simultaneous count intervals**. Subdivision
does not spend extra statistical error. The reported inclusion
probability is conditional on the Poisson, calibration and optical
assumptions. It is not a probability that a particular instrument
passes. Numerical and modeling errors are separate.

## Synthetic checks

The two-lobe example uses rounded expected counts, g=1.2 and
survival 0.95. Reference net means for clear and masked exposures
are 2n and n. Signal and reference backgrounds are three and one
expected counts per acquisition, with off/on durations of 100.
Each row is a separate fixed design at alpha=0.05.

| n | Calibrated g | Shared residual upper mW | 4% decision |
|---:|---|---:|---|
| 200 | 0.86511–1.6 | +10.888 | unresolved |
| 1,000,000 | 1.19450–1.20553 | −4.286 | below |

Both independent calibration boxes remain unresolved. A separate
dark-free exercise uses the previously known [mask B](pupil_weighted.md)
with raw pairs (747881,1000000) and (489576,1000000), and no clear
frame. The broad prior [0.8,1.6] leaves the lower residual at
−0.50241 mW with 16 panels. Under a **different hypothetical prior**
[0.8,1.2], the lower bound at 1, 4, 16 panels is −1.44633, −0.05394,
+0.18411 mW. Only the last supports above 4%. Reusing the narrower
prior requires independent calibration evidence. A direct sum of
all 108 paired signal outcomes for fixed dark-free totals 8 and 11,
g=1.2, clear and F=0.4 gives simultaneous coverage 0.989256 for that
specific control. None of these examples are measured.

## 中文

辅助光先选图案再分光，参考臂绕过光阑，信号臂经光阑，两路均在目标
膜系之前计数。扣暗后的期望值分别为 λ 和 λgF。每次强度 λ 可不同，
整组共用无遮挡响应比 g。clear 是额外无遮挡标定，须保留同一分光和
探测响应。每个图案的重复观测要求保留比例 F 不变。原始整数使用
无暗独立泊松分光或另有稳定暗背景和实测暗帧的固定模型。暗帧时长
按亮帧时长的倍数给出，不预扣暗。图案、曝光和判据均需预先确定。

一次反演全组计数，先求 gF 区间，再用无遮挡参考和 F≤1 约束公共增益。
分片后每片覆盖全组，同片内仍允许各图案取不同增益，最后取全部可行
分片外界。分片不重复消耗统计风险。光学与校准假设应另行验证。短曝光
未决，长曝光只有在整组共模条件下支持低于 4%。另一组双图案的宽先验
仍未决，收窄假设需要独立证据。原遮挡留出未重做。所有数据均为合成，
没有仪器实测结论。

For a stationary target analyzer, see [shared projections](pupil_analyzer.md).
目标光检偏约束见[联合投影](pupil_analyzer.md)。
