# Phase ranges from four quadratures / 四相读数的区间

Use `python -m os_photonics --python-example jones_interval | python -m os_photonics.jones_interval`
or `os_photonics.jones_interval.solve(**case)`. Standard library only.

Supply a source description, quantity (axial_N, torque_Nm, net_W or other_W),
values at 0, π/2, π and 3π/2 in that order and four nonnegative absolute
errors in the same units. Use center_rad and half_width_rad for the unknown
phase and resolution for the smallest magnitude allowed to receive a sign.
Each reading is a hard interval. This model assumes linear response under
fixed E0 + exp(iφ) E1 and a quadratic observable. The phase angles of the
four calibration inputs are exact. The full output interval combines
uncertainty in readings and unknown phase.

The default parity is none. Select odd for axial force or even for the
other three quantities only if a z reflection maps φ to π−φ for this
observable. See [opposed equal x,y waves](vector_shell.md#reflection-constraints--相位镜射约束)
for sufficient material and illumination symmetries. The program cannot
verify those assumptions. A mismatch returns incompatible. sign zero
leaves direction unresolved. Power bounds include every value permitted
by the supplied intervals, with no passivity or positivity clipping.

Write the response as M+A cos φ+B sin φ. At a fixed M, intersect the
first reading minus M with M minus the third for A. The other two
readings bound B in the same manner. Each axis endpoint is piecewise
linear in M. Evaluate the corners at the mean interval endpoints and
all switches of those linear bounds. At a fixed phase the extrema occur
among these corners. For each corner also test stationary phases inside
the requested window. Odd parity sets M=B=0. Even sets A=0.
The feasibility and switch calculations use rational representations
of the supplied Python numbers. Trigonometric extrema are floating
estimates without directed rounding. Include numerical allowances in
resolution and the input errors.

仅用标准库。四个输入是相位依次为 0、π/2、π、3π/2 时的读数及非负
绝对硬误差。固定两束场振幅，假设线性响应和二次观测量。以共同
均值约束两对读数，在分段线性边界的折点求候选，再求未知相位窗
内的极值。默认不加对称约束。仅在物理条件支持时选轴力奇对称或
其他量偶对称。无解返回 incompatible，方向 0 表示未决。三角函数
未包舍入，输入误差和判断门槛应考虑数值误差。

Run `python -I tests/jones_interval.py` with either installation.
`python benchmarks/jones_interval.py` requires NumPy and SciPy ≥1.15
and adjacent scripts for the [registered shell study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233294461).
At each of the two input-error scales and with or without mirror parity,
all 72 observable intervals cover the synthetic reference extrema.
The independent grid of 1001 phases per window checks the harmonic
formula. Two off-grid field solves check its use for this model.
These checks do not certify a measurement error model.

| Error scale / 误差倍数 | Reflection / 镜射 | Force sign resolved | Fz accurate | Tz accurate | Net accurate | Other accurate |
|---|---|---:|---:|---:|---:|---:|
| 1 | no | 8 | 0 | 18 | 18 | 12 |
| 1 | yes | 8 | 0 | 18 | 18 | 12 |
| 10 | no | 4 | 0 | 0 | 18 | 11 |
| 10 | yes | 8 | 0 | 3 | 18 | 12 |

Each column counts windows out of 18. Unit scale uses absolute errors
of 1e−28 N, 1e−33 N m, 1e−18 W and 1e−20 W. Accuracy requires both
endpoints within 5% of their respective reference magnitudes and the
absolute caps 3e−22 N, 1e−32 N m, 3e−17 W, 1e−17 W.

每种误差档与镜射设定均覆盖全部 72 个合成区间。表中每项分母 18。
轴力没有一个区间同时满足两端的绝对与相对误差要求。定号、覆盖和
端点精度分开判断。额外两个相位复算了连续场，不代表真实仪器校准。

## One phase for several observables / 多项共同相位

Run `python -m os_photonics --python-example jones_common | python -m os_photonics.jones_common`.
The standard-library API is `os_photonics.jones_common.solve(**case)`.
Supply source, depth, optional max_boxes (default 4096) and channels.
Each channel has a distinct quantity and its own values, errors and
optional parity as above. Add a reading and absolute error for a new
exposure with an unknown phase shared by all channels. Assume independent
coefficient errors between channels and the same phase origin.

For signs s=±1 and −1≤t≤1, write (cos φ, sin φ) as
s (1−t², 2t)/(1+t²). Each coefficient corner must be tested against
the reading interval. At fixed t a channel can fit if **some** corner
lies at or below the upper endpoint and **some** corner lies at or above
the lower endpoint. The two corners may differ because the coefficient
set is convex. Multiplying by 1+t² leaves quadratic inequalities.
A box is excluded when all alternatives for one inequality have strictly
positive Bernstein coefficients. A compatible result supplies a rational
cosine and sine witness as strings. Incompatible means no boxes remain.
Depth or box limits with possible boxes left return unresolved. Exact
binary input values are used throughout. A single feasible irrational t
need never be sampled. No tolerance is inferred from the solver grid.

各项分别给定四相读数和硬误差，再加本次读数 reading 与误差 error。
各项系数独立，本次相位必须相同。用两个有理参数半圆覆盖全部角度，
在每段用二次多项式的 Bernstein 系数判空，端点和中点直接检查。
相容时给出有理余弦和正弦。深度或盒数用尽后仍可能相容则返回未决，
不能把未决计为排除或通过。

Run `python -I tests/jones_common.py` or, with NumPy and SciPy ≥1.15,
`python benchmarks/jones_common.py` for the
[shared-phase study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233409475).
The six held readings at 0.37 and 1.61 rad across three synthetic shells
all admit a common phase. Swapping just their torque readings still fits
every quantity separately. At unit error the joint check excludes 6/6
swaps. At ten times that error it excludes 4/6 and finds actual witnesses
for the two remaining swaps. Both depths and both mirror options agree.

三个合成壳层、两个留出相位均有共同相位见证。仅交换两相位的转矩
读数后，逐项仍全部相容。基本误差档共同判定排除全部六个交换，
十倍误差档只排除四个，另两个确有共同解。两档深度和两种镜射设定
结论相同，不能由逐项通过推断共同相位。

## Shared calibration across steps / 多次相移共用标定

Run `python -m os_photonics --python-example jones_steps | python -m os_photonics.jones_steps`
or use `os_photonics.jones_steps.solve(**case)`. Require the same z mirror,
axial rotation and equal orthogonal illumination assumptions as above.
Each distinct quantity now requires values, errors and observations.
Each observation is [quarter turns, reading, absolute error]. Integer
steps 0 through 3 add exact multiples of π/2 to the same unknown phase.
The calibration is fixed across steps. Use one sign convention throughout.

Write y=M+qB where q is the shifted sine for an even channel. For odd
force use shifted cosine and M=0. Compare every lower bound on M with
every upper bound to obtain constraints p(φ)B≥d. Calibration supplies
finite bounds L≤B≤U. Require max(pL,pU)≥d, including p=0. For every
other constraint qB≥e, if p>0 and q<0 then e p−d q≤0. These tests
are sufficient for the scalar B. Each conditional inequality is a union
of affine tests in sine and cosine, so the same rational charts apply.
The returned phase witness need not determine unique coefficients.

要求与上文相同的镜射与旋转对称性。每个量在各帧共用同一套标定，
observations 每行为相移四分之一周期数、读数、绝对误差。以共同
未知相位为起点，步数为 0 至 3 的整数。先消去共同均值再消去幅度，
相位见证不表示标定唯一。

Run `python -I tests/jones_steps.py` and `python benchmarks/jones_steps.py`
for the [two-frame check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233490220).
Adding a quarter-cycle exposure rejects all six first-frame torque
swaps at both error levels. Swapping both torque frames still permits
two cases at tenfold error. At unit errors and depth 16 the original
0.37 rad exposures remain unresolved for all three materials. Depth
32 finds witnesses for all originals. The separate-calibration control
reaches the same depth-32 decisions on these cases. The installed test
gives a counterexample with sine fixed to 4/5 and torque readings 1089
and 911 requiring an amplitude above the calibrated maximum of 110.

加一次四分之一周期曝光后，两档误差均排除全部六个首帧交换。
两个转矩帧同时交换时，十倍误差下仍有两个共同解。基本误差档
深度 16 时 0.37 rad 三项原始数据未决，深度 32 才全部取得见证。

### Common delay on the second exposure / 第二帧共同相移误差

In jones_steps set step_tangent_radius=r to allow an unknown common
offset 2 atan(t), −r≤t≤r, **only** on observations labeled 1. Calibration
and labels 0, 2, 3 remain exact. The default r=0 reproduces the exact
step solver. Set lag_depth (default 16) and max_lag_boxes (128) for this
outer search. Each inner phase check retains its own depth and max_boxes.

At an interval center t use the rational sine and cosine of 2 atan(t).
For interval half-width w, the phase changes by at most 2w. Inflate
each affected observation error by 2w times a bound on its harmonic
amplitude. For an even observable the amplitude is bounded by half the
largest difference magnitude between the two sine calibration readings.
For an odd one the largest calibration magnitude suffices. This outer
test may only exclude a lag interval. Accept a witness only after another
test with no inflation at the center. step_tangent is the fitted rational
t, not the angle. A feasible endpoint alone may remain unresolved.

仅对标为 1 的观测帧加入共同相移误差，写作 2 atan(t)。以有理
参数 t 的区间中心精确计算相位旋转。仅在判空时按最大相位偏差
乘振幅上界扩大各项误差。相容时需在中心不扩大误差重新取得见证。
其余帧和标定相位不变。只有孤立端点可行时可能仍未决。

Run `python -I tests/jones_lag.py` and `python benchmarks/jones_lag.py`.
For [the two synthetic delays](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233568323),
ignoring the offset rejects all 24 original records. With r=1/64 all 24
have witnesses. Exclusions among swapped pairs are 12/12 at unit error
and 8/12 at tenfold error. The remaining four j=4 swaps have witnesses.
No conclusion about actual clock or detector performance follows.

两个合成延迟下，忽略偏差会误排全部 24 个原始输入。允许 r=1/64 后
全部有解。双帧交换转矩时基本档排除 12/12，十倍档 8/12，另四个
j=4 交换仍有共同解。未确认真实时钟或探测器精度。

### Hidden first-frame force / 留出首帧轴力

Use `os_photonics.jones_steps.force_sign` with the solve arguments
except that channels must exclude axial_N. Supply force_values and
force_errors for the four calibration phases, plus resolution_N. The
force model is A cos φ. Intersect the 0 and reversed π readings and
check that both remaining intervals contain zero. If a compatible
phase witness and the amplitude interval imply a sign at that phase,
search the entire phase and delay domain again for the opposite closed
half-line, including the resolution band. Its exclusion is required
to return a nonzero sign. The returned status refers to compatibility.
A zero sign leaves direction undecided even for a compatible input.
A null sign means no initial witness. This inference requires independent
calibration errors and all mirror assumptions of jones_steps.

首帧轴力模型为 A cos φ。只用四相轴力标定和其他通道的曝光读数，
先求共同相位见证，再排除相反方向及零附近的整个闭半区。相容不
代表方向唯一。方向 0 表示未决，空值表示未取得初始见证。

Run `python -I tests/jones_hidden.py` and, after producing the two
[input streams](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233607253),
run the final step with the standard library alone.

```sh
python benchmarks/jones_steps.py >steps.jsonl
python benchmarks/jones_lag.py >lag.jsonl
cat steps.jsonl lag.jsonl | python -I benchmarks/jones_hidden.py
```

At each error level 18 paired exposures include six first-frame forces
above 1e−28 N. One frame resolves none. Two frames recover all six
signs without calling the remaining twelve. These include repeated
first phases across different delays. A correct sign here is conditional
on force calibration and symmetry, with no new measurement.

每档误差 18 个配对输入中，6 项首帧轴力超过判定门槛。单帧均不能
定号，双帧恢复这 6 项方向，其余 12 项未决。不同延迟重复使用了
部分首帧，结果依赖标定与对称性。

### Transfer the calibration / 换用体素标定

Run `python benchmarks/jones_transfer.py <steps.jsonl` after installation,
using the jones_steps file above. This
[registered synthetic transfer](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233684083)
retains both held two-frame readings from the direct continuum shell at
unit error, including torque, net and non-target power. No force exposure
enters inference. Replace **all** calibration quadratures by the matched,
allowed-channel or reflection-projected voxel prediction with a continuous
uniform background. The reference force still scores the sign.

For the ordered quantities Fz (N), Tz (N m), net (W) and other (W),
the three independent absolute calibration error assumptions are

| Label | Fz | Tz | Net | Other |
|---|---:|---:|---:|---:|
| shift | 1e−28 | 1e−33 | 1e−18 | 1e−20 |
| cap | 3e−22 | 1e−32 | 3e−17 | 1e−17 |
| study | 5e−29 | 2e−34 | 5e−19 | 5e−19 |

Check whether the 16 calibration numbers cover the reference before
using a phase fit. A feasible fit alone cannot establish calibration
coverage. These assumptions do not change the prior endpoint scores
or prove an error bound on new geometries.

使用上述 steps.jsonl 中的连续参考留出读数，四相标定换为三种
体素预测，仍需连续均匀球基值。每组标定 16 项先与参考对照，再
看共同相位是否有解以及方向是否可辨。三种误差假设都不能改变原
端点结果，也不构成其他几何的误差界。

| Calibration | Budget | Covered / 14 | Compatible pairs / 28 | Resolved signs / 28 |
|---|---|---:|---:|---:|
| Matched | shift or study | 0 | 0 | 0 |
| Matched | cap | 5 | 10 | 0 |
| Allowed or mirror | shift | 4 | 8 | 0 |
| Allowed or mirror | cap | 14 | 28 | 0 |
| Allowed or mirror | study | 14 | 28 | 10 |

Both projected methods miss ten shift-budget calibration checks on
non-target power alone. Under the study budget each recovers all ten
reference signs above the floor and leaves eighteen undecided. The
chosen budgets draw on earlier synthetic cases and do not constitute
blind calibration validation.

投影后的两组按 shift 档均有十项标定仅在非目标功率失败。cap 档虽
全部覆盖却无方向结论，study 档恢复十个高于门槛的方向，另十八个
未决。预算参照已有合成案例，不是盲测标定。
