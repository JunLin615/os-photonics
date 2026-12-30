# Several phase steps without a mirror / 无镜射约束的多帧校准

Run `python -m os_photonics --python-example jones_affine | python -m os_photonics.jones_affine`
or `os_photonics.jones_affine.solve(**case)`. Standard library only.
Use the same source, channel fields and inner search limits as
[jones_steps](jones_interval.md). Every observation is [step, reading, absolute error]. Use exact
quarter turns 0 to 3 or supply a known mean phasor as described below. The initial phase is unknown and shared. Use a
separate calibration for each quantity in axial_N, torque_Nm, net_W and
other_W. The four values and nonnegative errors are at 0, π/2, π, 3π/2
in that order. Calibrations stay fixed during the observations.

For any linear two-field response with fixed amplitudes, a quadratic
observable has form M+A cos φ+B sin φ. Each reading gives one slab in
(M,A,B). At a given phase every four slabs must intersect, which by
Helly's theorem in three dimensions is sufficient for a joint fit.
For a rank-three quadruple the four reading values must have zero dot
product with the signed three-row minors. Check whether the 16 corners
of the reading box bracket zero in that projection. Each minor is
affine in cos φ and sin φ because the cross product of two directions
rotating together is constant.

When a four-row subset has lower rank, all its minors vanish.
Any minimal infeasible subset of rank r contains at most r+1 rows by
Helly's theorem applied in the span of its normals. It can be extended
to rank three using 3−r of the four calibration rows, then padded to
four rows. Thus a lower-rank inconsistency must also fail at least one
rank-three test. This includes coincident phases and collinear means.

Evaluate each corner projection at phases 0, π/2 and π. In rational
half-angle coordinates the resulting quadratic coefficients are
p, 2q−p−r, r for these three samples p, q, r. Use both half circles.
A compatible result supplies a witness cosine and sine as exact fraction
strings. Incompatible requires all boxes excluded. Unresolved can mean
a very narrow intersection, an isolated solution or exhausted limits.
All input numbers are interpreted as their exact Python values.

各通道标定在所有帧固定，允许任意常数项、余弦项和正弦项。已知相对
相移为整数个四分之一周期，起始相位未知且共用。每条读数在三维系数
空间给出一组平行平面之间的区域。由 Helly 定理，逐四行检查相交
即可。用带符号子式对读数盒投影，再用两个有理半圆判定相位。
重合角度下若同向区间冲突，可加两条独立标定行检出。未决不能计为
相容或排除。不适用于未知相移误差或不同曝光采用不同标定的情形。

Run `python -I tests/jones_affine.py` for degenerate phases.
With NumPy and SciPy ≥1.15 also run `python -I tests/jones_affine_lp.py`
and `python benchmarks/jones_affine.py`.
The [registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233717619)
agrees with all 48 fixed-phase linear programs, including 24 infeasible
cases. Multiplying a synthetic j=3 angular index perturbation by
1+γz at normalized z, with γ=0, 0.3 or −0.6, gives 12 original and 12
torque-swapped pairs at two error levels. The general fit admits all
originals and excludes all swaps. Imposing z reflection falsely rejects
all four nonzero-gradient originals at unit error. Tenfold errors mask
this violation. These simulated inputs provide no instrument validation.

固定相位与独立线性规划 48/48 一致。合成轴向扰动的 12 个原始输入
均相容，12 个互换转矩的输入均排除。误用 z 镜射约束在基本误差档
错排四个非零梯度原例，十倍误差会掩盖这项模型失配。

## Finite exposures / 有限曝光

For a known phase history with fixed input magnitudes, replace a step
integer by [u,v], the real and imaginary parts of the mean of exp(iδ)
over the exposure. δ is relative to the common unknown phase φ. Use the
same weights that average the observable. For example, replace a single
step by [[0.75,0.25],12.25,0.01] for relative phases 0 and π/2 occupying
75% and 25% of the exposure. A zero phasor measures M. Means must lie
within the unit disk after numeric conversion. Supply actual bounds on
reading error. This model assumes exact mean phasors, no amplitude
changes and no nonlinear detector averaging.

Rotate each supplied point (u,v) by φ before applying the two response
coefficients. The minor test remains affine in sine and cosine because
all points still rotate together. Each distinct step adds a slab. The
number of quadruples grows as the fourth power of the number of distinct
steps. Use small collections and inspect unresolved cases.

Run `python -I tests/jones_plateaus.py`, `python -I tests/jones_affine_lp.py`
and `python -I benchmarks/jones_plateaus.py <a.jsonl`, where a.jsonl is
the output of jones_affine.py above. In the
[registered synthetic check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233808920)
both the 75/25 and held 62.5/37.5 mixtures admit 12/12 originals
and exclude 12/12 torque swaps. Treating their two readings as
instantaneous rejects every original. The fixed-phase LP comparison
adds 24 matches including a gate with zero mean.

若各束幅度固定，可用曝光期内相对相位复指数的加权均值 [u,v] 代替
整数步数。例 [[0.75,0.25],12.25,0.01] 对应两平台相差四分之一周期，
权重分别 75% 与 25%。均值为零时只观察常数项。均值视为已知，
不包含触发偏差或非线性探测。两种合成曝光各 12 个原始输入相容，
各 12 个转矩互换排除；若误作瞬时读数，全部原始输入都被错排。

See also [an independent necessary test](jones_invariant.md) for paired gates.
互补曝光还可用[独立必要条件](jones_invariant.md)快速排除。

## Uncertain complementary gates / 互补曝光的权重不确定性

Set plateau_weight to the nominal fraction w and weight_radius to
its common absolute uncertainty. This mode takes only labels 0 and 1.
They stand for mean phasors (w,1−w) and (1−w,w), respectively. Both
platforms have fixed input magnitude and are separated by exactly π/2.
The entire weight interval must lie within [0,1]. All channels share w.

At the center of a subinterval of radius r, relax each exposure error
by 2r times an upper bound on max(|A|,|B|) from opposite calibration
intervals. This follows from the difference between two quarter-separated
responses, bounded by |A−B|+|A+B|. Exclude the whole interval only
when this outer model has no fit. A witness requires a second fit with
the original errors at the center. Use weight_depth (default 16) and
max_weight_boxes (128) to limit subdivisions. An unresolved search can
contain feasible weights. A returned weight need not be unique.

两个平台相差四分之一周期且幅度固定，标签 0 和 1 分别采用 (w,1−w)
与 (1−w,w) 两组曝光比例。所有通道共享 w。只在判空时按相反标定
读数给出的最大振幅扩大误差。相容结果必须在原误差下有共同权重见证，
未决可能包含可行权重。

Run `python -I tests/jones_weight.py` and
`python -I benchmarks/jones_weight.py <a.jsonl` using the same direct
continuum data as the prior check. See [the registered inputs](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233867353).

The nominal weights reject all 16 original pairs. Fitting the common
weight within ±1/64 recovers all 16 and excludes 16/16 torque swaps.
When the torque fraction alone moves in the opposite direction, nine
cases are excluded but seven still have common-weight witnesses.
The largest search used 54 weight intervals.

标称权重误排全部 16 组原例，允许 ±1/64 后均有见证，并排除全部
交换。仅转矩权重偏差方向相反时，9 组排除，另 7 组仍有共同解。

### Timing pilot / 同步导频

A timing channel that independently bounds the first plateau fraction
can supply `weight_pilot=[reading, absolute_error]` alongside
`plateau_weight` and `weight_radius`. For example, a reading of 0.757
with error 0.001 intersects 0.75 ± 1/64 in [0.756, 0.758] up to input
rounding. The intersection uses exact ratios of the supplied binary
numbers. A disjoint interval returns incompatible with reason
weight_pilot before searching phase. A timing pilot cannot establish
that all optical channels actually use the same gates.

Run the [synthetic comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234094524)
after generating a.jsonl above.

```sh
python -I benchmarks/jones_weight.py <a.jsonl >weights.jsonl
python -I benchmarks/jones_pilot.py <weights.jsonl >pilot.jsonl
```

可用 weight_pilot 输入独立计时得到的首平台占比及绝对误差。
先对计时区间与原共同占比区间取交集，再检验各通道是否有共同解。
合成导频的中心采用非转矩通道的真实占比，未加入随机噪声。
计时通道本身无法证明各光学通道同步。

### Pilot bias / 导频偏差

The centered pilot excludes every opposite torque bias and swap at all
four tested radii (0, 1/2048, 1/256 and 1/128) and retains all original
pairs. An unknown pilot error requires a different test. Let t be the
true fraction, w a candidate fraction and r the pilot error radius.
Some reading can agree with both exactly when |w−t| ≤ 2r. Its midpoint
(t+w)/2 gives a witness. This is a worst-case design test with a known
synthetic t. Use the actual reading and the original radius when
interpreting an instrument file.

Run `python -I benchmarks/jones_pilot_bias.py <weights.jsonl` for
[the registered test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234189277).
A compatible row gives one possible pilot reading, with no frequency
or probability interpretation.

导频居中时四档均能保留全部原例，排除全部反偏与交换。若允许
导频中心偏移，真实占比与候选占比只需相距不超过两倍误差半径，
即可共用两者的中点作为导频读数。这是已知合成真值的最坏情形
设计检验。处理真实读数时应使用原误差半径。

All five radii retain 16 original witnesses and exclude all 16 swaps.
At 0, 1/2048 and 1/256 all 16 opposite biases are excluded. At 1/128
and 1/64 the same seven as without a pilot have witnesses again.
The centered result at 1/128 thus depends on the pilot realization.

五档均保留 16 个原例并排除 16 个交换。半径为 0、1/2048 和 1/256
时反偏全部排除，到 1/128 和 1/64 时原 7 个反偏共同解再次可行。

Run `python benchmarks/jones_pilot_threshold.py <weights.jsonl`
for the [seven worst-case thresholds](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234304524).
Enlarging the radius retains every earlier witness. Bisect between
exclusion and a rational witness for ten steps, stopping early if a
midpoint is unresolved. With the synthetic −1/137 offset, four cases
have exclusion at 1912/262144 and a witness at 1913/262144. The other
three, with +1/128, give 2047/262144 and 2048/262144. These are
absolute fractions of a gate under this error model. They do not
prescribe a timing tolerance for another instrument.

对七个反偏例按最坏导频误差半径二分。−1/137 偏移的四例在
1912/262144 仍排除，1913/262144 已有见证。+1/128 偏移的三例在
2047/262144 排除，2048/262144 有见证。未决中点不得更新端点。
