# Paired instrument transfer / 配对仪器读数迁移

Run `python examples/filter_stops.py` after installation.
The six apparent transmittances are a numerical transcription of
[Table 2, K. D. Mielenz, J. Res. NBS 76A (1972), 455–467](https://pmc.ncbi.nlm.nih.gov/articles/PMC6716042/),
[DOI](https://doi.org/10.6028/jres.076A.040). Credit to the US National
Bureau of Standards, now NIST. The reported comparison uses focused f/5
light and changes which lens limits the beam. Table 2 supplies no
per-reading uncertainty or wavelength in this table. Treat them as
unknown. Use these historical research observations only as a transfer example. No new measurement was performed here.

We transcribed the numbers unchanged on 2026-12-29. See the [NIST non-SRD data terms and
disclaimer](https://www.nist.gov/open/license).
The original federal employee work is provided as is without warranties
of data accuracy, suitability or reliability. This independent analysis
labels the rows, chooses fit and holdout sets and adds assumed error
budgets. NIST does not endorse the derived model.

## Local interface

```python
from os_photonics.paired import solve
out = solve(kind="synthetic",source="linearity check",
            configuration_a="before",configuration_b="after",
            budget_source="hypothetical absolute bounds",
            gain_range=[0,2],offset_range=[-.1,.1],
            rows=[dict(id="1",split="fit",A=.2,B=.21,error_A=.001,error_B=.002),
                  dict(id="2",split="holdout",A=.3,B=.31,error_A=.001,error_B=.002)])
print(out["holdout"])
```

Use `python -m os_photonics.paired` with a JSON object containing these
same arguments on stdin. Supply dimensionless transmission fractions
and absolute errors, paired by specimen. For B = g A + b, g≥0, a fit
pair with A in [l,h] and B in [u,v] requires u−gh ≤ b ≤ v−gl.
Every lower affine line must stay below every upper line. Intersect
these inequalities in g, then evaluate the active offset envelopes at
their switches and endpoints. Decimal representations are converted to
rational numbers before clipping. Returned floats are for reporting.
Do not combine projected gain and offset endpoints independently.

Training compatibility tests the specified boxes only. Each holdout
prediction uses its A interval and the same unmodified fit. An empty
passive prediction is null. A positive gap excludes a row under these
assumptions. Overlap per row does not establish a joint fit. No propagation
of shared systematic errors or estimate of confidence is implied.

## Historical replay / 公开读数留出

用前三对读数中的前两对约束经验仿射关系，第三对独立检验。
把末位半格 ±0.000005 作为假设误差时，仅用公共倍率已被前两对
排除。允许偏置后第三对预测约 [0.587534,0.587617]，而记录值
为 0.58588，最小间隔约 0.001649。放宽到 ±0.0005 时区间重叠。
两组误差均为敏感性假设，不能当作原实验不确定度。孔径几何改变
可能改变收集效率，此处没有用这些读数反演膜厚、消光或实际仪器误差。

For the separate detector additivity experiment see [equal apertures](additivity.md).
探测器非线性单独校验，不从孔径配置对比中直接推断。

## Joint holdout discrepancy / 联合留出误差

For a compatible training set with holdouts, joint_holdout checks
whether a **single** gain and offset can explain all rows. The earlier
gain, offset and per-row predictions still use training alone. The
joint witness uses held-out data for diagnosis only. Never use it
as a new independent calibration.

Let δ≥0 enlarge only the held-out B intervals, after their original
passive clipping. Keep all A intervals, fit constraints and the
passive range [0,1] fixed. A holdout adds lower offset lines
−gh and u−gh−δ, upper lines 1−gl and v−gl+δ. Compare every
lower line to every upper. A comparison independent of δ restricts
gain. Otherwise it supplies a lower bound on δ affine in gain, with
divisor one or two. Minimize their upper envelope including zero at
endpoints and line switches. The exact rational minimum before float
conversion determines compatible versus excluded. If even unlimited
B slack cannot meet passivity, return no_passive_prediction and null
extra_B. No holdouts gives null joint_holdout.

Run the same script. The published row alone has the same minimum
additional B half-width as its previous gap in the two sensitivity
checks. In a separate synthetic control the fit passes (0.5,0.5).
Each of (0.25,0.375) and (0.75,0.875) is individually possible.
The two predictions must sum to 1 and the observations sum to 1.25.
Hence extra_B≥0.125, attained by unit gain and zero offset.

分别落入预测区间的两个留出点可能需要不同增益。联合检验保持训练
区间固定，只放宽留出 B 读数的绝对半宽。共同见证参数仅供复核，
不能用作独立预测。历史数据和假设误差预算均未改动。

### One shared readout shift / 单一共同偏移

For a passive joint prediction, common_B_drift tests the alternative
B_observed = g A + b + d for every holdout, keeping training at d=0.
Use the original observation boxes. The predicted g A + b must stay
in [0,1]. At fixed gain form the allowed intervals of b (training
and passive predictions) and b+d (held-out observations). Clip gain
where either interval is empty. The possible d are their differences.
Minimize the lower envelope boundary and maximize the upper boundary.
Convexity gives every intermediate shift. Also require each corrected
observation interval to intersect [0,1]. These pairwise intersections
of three intervals ensure a common predicted B per row.
The witness interpolates feasible gains to realize the nearest shift
to zero. Null excludes this explanation under the stated assumptions.

The midpoint example requires d=+0.125. Two observations at A=0.25
with B=0.2 and 0.4 permit independent extra half-width 0.1 but no
common shift. For the historical single holdout and assumed ±0.000005
radius, d ranges from about −0.001742 to −0.001649. One row cannot
establish drift or distinguish it from model inadequacy.

偏移定义为留出读数减去被动预测。共同偏移仅用于考察一种可能解释，
与各点独立放宽误差分开报告。原文读数和训练模型保持不变。

## A virtual balance across both stops / 两种限束配置的虚拟配平

Use `os_photonics.paired_balance.solve` or send its keyword arguments to
`python -m os_photonics.paired_balance`. Run `python examples/filter_stops.py`.
This separate **post-hoc** calculation uses all six Table 2 readings above.
It leaves the earlier two-fit, one-holdout test intact. The original
source, NIST terms and limitations at the top of this page apply.
The timing, errors and decision threshold below are hypothetical.
Table 3 concerns a separate additivity experiment at 525 nm and supplies
no wavelength or response calibration for this calculation.

Supply source, kind, configuration_a, configuration_b and budget_source
as in paired.solve. Give exactly three rows with distinct id strings,
one role each of low, probe and high, A, B, error_A and error_B. Use
role instead of split to keep this analysis separate. Each configuration
must have strictly ordered, nonoverlapping passive reading intervals.
Otherwise the result is unresolved_order. Supply ticks (1 to 10¹²),
duty_error (absolute fraction in [0,0.5]) and max_imbalance in [0,1).

For low, probe and high readings L,P,H, form a virtual reference
S=(1−w)L+wH with high weight w and signed imbalance D=(P−S)/(P+S).
An instrument could compute S by weighting separately normalized readings.
A time-division implementation additionally needs additive unsaturated
signals, commensurate beam and detector conditions, stable normalization
and negligible switching transients. The historical rows establish none
of these. S is a numerical combination of apparent transmissions. It
does not predict the transmission of stacked filters, a coherent field,
or the response of a particular device at a chosen wavelength.

First consider perfect adjustment of w=(P−L)/(H−L) in A. This weight
is unchanged by any shared positive affine rescaling within A. It grows
with P and decreases with either reference reading. Propagate its entire
interval through D in B, allowing independent reading errors, without
using B to adjust w. This yields B_if_A_balanced. The magnitude of D is
sensitive to additive offsets even though the zero is invariant.
common_null_possible tests whether some readings within the boxes admit
one ideal weight giving zero in both configurations.

Next plan one fixed command k/ticks using both configurations. Require
every possible applied weight within ±duty_error to stay in [0,1].
The largest signed D uses high P, low L and H, and the lowest weight.
The smallest signed D uses the opposite corner. To guarantee |D| ≤ m,
require S ≥ P(1−m)/(1+m) and S ≤ P(1+m)/(1−m) at those respective
corners. Intersect the resulting command intervals across configurations.
robust_duty is the continuous interval, robust_high_ticks the inclusive
integer interval. The maximum positive residual decreases with k and
the maximum negative magnitude increases. Compare adjacent integers
at their crossing to minimize the worst absolute residual. Arithmetic
uses rational decimal inputs. worst_exact is a rational string.

* robust gives a guaranteed command under the supplied boxes.
* tick_limit leaves a continuous solution but no integer solution.
* not_robust rules out the guarantee even with continuous adjustment.
* no_valid_command means no integer command keeps the full duty interval
  inside [0,1].

At assumed reading radius 0.000005 the ideal A and B null weights
are disjoint. Nulling A gives B imbalance +0.00114131 to +0.00120531.
For a synthetic limit 0.001 and duty radius 0.0001, 100 ticks cannot
guarantee the goal. At 1000 ticks only 432 high ticks work, with
worst absolute imbalance 0.00087718. Widening the reading radius to
0.0005 lets the ideal null weights overlap yet removes any robust
continuous command at that limit. The script checks all 64 corners
for transfer and exhaustively searches four finite command grids.

本项使用表 2 已见读数做事后分析，保留原仿射留出失败。用第一、三片
的表观透射率加权配平第二片，再将 A 中的配平权重原样用于 B。假设
读数误差 ±0.000005，B 的归一化差值约为 +0.114% 至 +0.121%。
若允许共同设计权重，另假定占空比误差 ±0.0001，目标为绝对差值
不超过 0.1%，100 步无法保证，1000 步中只有 432 步给高读数一侧
可保证。放宽读数误差后，某组读数可能恰好配平与全部允许读数均有
保证是不同结论。这里没有实测切换时序、指定波长或实际叠片的证据。

## Three-window curvature / 三个读数窗的曲率

```sh
python -m os_photonics --python-example paired_curvature | python -m os_photonics.paired_curvature
python examples/filter_curvature.py
```

Use three pairs with independent absolute reading errors. Clip each
window to [0,1] and require strictly separated A windows in ascending
order. Assume one twice differentiable nondecreasing B=f(A) with
values in [0,1] over the full span of those windows. The code bounds
sup |f″| for dimensionless fractions. This diagnostic uses all three
rows, including the previously held reading. It leaves the earlier
affine prediction unchanged.

Given A=[a,b] and B=[c,d], the curve intersects the box exactly when
f(a) ≤ d and f(b) ≥ c. The second divided difference at three ordered
abscissas has signs +,−,+ in the ordinates. Select the lower, upper,
lower constraints to bound it below and reverse those choices for
an upper bound at another triple. Twice each divided difference
equals f″ somewhere in that triple's span. Keep the larger necessary
magnitude, or zero when neither excludes a line.

The solver checks a quadratic through the active corners, or a feasible
line of nonnegative slope when the bound is zero (the intercept
may be negative). It verifies endpoint derivatives, passive range and
all six inequalities using rational arithmetic on decimal inputs.
attained gives the sharp value lower_exact and coefficients [h,g,c]
for h+gA+cA² as rational strings. unresolved gives only a lower
bound. An ordered decrease forced by the B windows gives
excluded_monotone. No extrapolation outside domain_A.

对上文表 2 的三个已见读数对作事后分析。假设误差半宽分别为 0、
0.000005、0.0005，最大绝对二阶导数的最小值约为 0.0252703、
0.0245813、0。前两项有单调凹二次式见证，第三项可用直线。
三个窗口不足以确定响应曲线或偏差来源。原实验未给出这些误差界，
不能把所求曲率当作实测探测器参数。

## Passive fractional transfer / 全域无源分式迁移

Run `python examples/filter_fraction.py` with SciPy. Send any request
to `python -m os_photonics.paired_fraction` for standard-library
replay. Use independent reading windows with exactly one holdout.
The empirical model on [0,1] is

    B(x) = [a (1−x) + b x] / [(1−x) + k x].

Supply ordered endpoint intervals black for a and clear for b/k,
and a positive denominator ratio interval for k. This enforces
monotonicity and passive range. A training box [l,h] × [u,v]
requires B(l) ≤ v and B(h) ≥ u. Clearing denominators gives linear
inequalities in a,b,k. Enumerate exact rational vertices from triples
of planes including endpoint and ratio bounds. Each held endpoint
extremum is attained at a vertex. Continuity over the connected
feasible set fills the interval. The result reports the two extremal
[a,b,k] vectors separately. training_excluded gives no prediction.
This small-dimensional diagnostic is limited to 20 pairs.

The same Table 2 readings and hypothetical independent half widths
give the following results with k in [0.5,2]. Using the first two
pairs to train, both endpoint conventions exclude training at zero
and 0.000005. At 0.0005, fixing black and clear to 0 and 1 predicts
[0.5864813,0.5897362] rounded outward, above the held upper bound
0.58638. Allowing [0,.05] and [.95,1] gives [0.5782744,0.5897362],
which overlaps. All 18 tests including rotated holdouts agree with
a separate linear program normalized at each held endpoint. These
post-hoc tests leave the original affine failure unchanged.

使用原表已见读数，不新增测量。对全域单调且无源的分式模型，
固定黑白端点时，即使假定半宽 0.0005，第三项仍与预测不相容。
端点也允许有限变化后才有交集。半宽 0.000005 时，原前两项
训练已经失败。区间只表达假设，不代表仪器实际精度或偏差机理。

## Global curvature sign / 全域曲率方向

Run `python examples/filter_shape.py` with SciPy. The module
`os_photonics.paired_shape` takes each query alone, using only the
standard library. This post-hoc test uses all boxes simultaneously.
Assume a continuous nondecreasing passive response throughout [0,1].
Do not impose exact black or clear levels.

A concave response must exceed or touch the lower B bound at each
right A endpoint. Add the floor zero at zero and the largest lower
bound at one. Take the least concave majorant by removing intermediate
points when successive slopes fail to decrease. It is nondecreasing
because the rightmost ordinate is maximal. If any left endpoint
exceeds its B ceiling, the returned chord forces a contradiction.
Otherwise the piecewise linear curve intersects all boxes. Rotate
both axes by replacing (A,B) with (1−A,1−B) for convexity. A convex
exclusion chord lies below the required minimum at the right endpoint.
All reported knots and gaps use rational arithmetic.

Both shapes are excluded at assumed radii zero and .000005, and both
are compatible at .0005. The six decisions agree with a separate
slope-constrained linear program. Bisection brackets the smallest
common independent half width for concavity between .00017298144
and .00017298151, and for convexity between .00018344742 and
.00018344749. This additional full-domain assumption explains why
the earlier local concave quadratic cannot settle the global question.
No absolute detector errors were measured.

全域要求单调、连续且输出在 [0,1]，不固定黑白端点。按原表三项
共同诊断，假设半宽 0.000005 时，全域凹与全域凸都不成立。
局部凹二次函数可覆盖读数窗，与全域约束不矛盾。若确有满足小误差
条件的全域二阶连续响应，其曲率须有正有负。未确定偏差来自何处。

## Full-span slope variation / 全域斜率变化

Run `python examples/filter_global.py` and `python -I tests/paired_global.py`
after installation. paired_global.solve accepts the same three rows
in ascending A order. The class is nondecreasing passive functions
on [0,1] with Lipschitz derivative. Minimize the Lipschitz constant,
equivalently an almost-everywhere bound on absolute curvature.

Use abscissas 0,a,b,c at zero, left edge of window one, right of
two, and left of three. Use ordinates zero, upper, lower, upper.
Call the three consecutive chord slopes m₀,m₁,m₂. For any admissible
function the differences m₁−m₀ and m₁−m₂ can only increase from
these corner values. They integrate the second derivative against
a positive unit-height tent on [0,b] peaking at a, and a negative
tent on [a,c] dipping at b. Add the latter with positive weight
(b−t)/(t−a) to place the zero at t. Dividing the combined difference
by the integral of the absolute combined tent gives a lower bound.

Seek a switch with equal opposite curvature by bisection. At the
rational approximation solve for two separate curvatures exactly
and check the derivative, passive endpoints and all reading boxes.
The two quadratic arcs meet with continuous slope. An affine witness
has zero cost. If this construction fails, unresolved gives no
upper guarantee. It is not a general spline optimizer.

| Assumed half width | Full-span minimum, approximate | Switch A |
|---|---:|---:|
| 0 | .04671512 | .256881 |
| .000005 | .04538453 | .256767 |
| .0005 | 0 | linear |

For these three historical cases exact upper and lower bounds differ
by less than 10⁻¹⁰. The displayed numbers are rounded. This measures
the cost of the assumed transfer class, not a detector property.

全域采用一阶导连续且斜率变化有界的传递曲线。用两个三角核的
组合求下界，再构造两段二次函数，以端点斜率梯形积分独立复核。
误差半宽 0.000005 下，局部约 0.02458，全域约 0.04538。
切换点处二阶导可跳变。该诊断没有修改原来的留出预测。
