# One material parameter and arm phase / 单个材料参数与双臂相位

For a second-degree field expansion, vary the index perturbation along
one affine line. Both scattered intensity and extinction then have
degree at most four in the real line parameter. For two coherent arms
they also have only the constant and first harmonic of relative phase.

```python
import numpy as np
from os_photonics.contrast_phase import bounds, evaluate

t = np.linspace(0, 1, 5)[:, None]
phi = np.arange(4)*np.pi/2
samples = abs((t-.31)**2 + .8*np.exp(1j*(phi-.21)))**2
print(evaluate(samples, .73))
print(bounds(samples, 0., .5, depth=5))
```

Give five equally spaced parameter rows including both ends. Each
row uses phases 0, π/2, π and 3π/2 in that order. Additional axes
can carry several real observables with their own units. For each
parameter subinterval the quartic is a convex combination of five
Bernstein coefficients depending on phase. Bound every coefficient
over the phase arc using its sinusoid. The lowest minimum and highest
maximum give outer bounds. Both end coefficients are actual parameter
values and give inner bounds. Each subdivision halves all intervals
by de Casteljau averaging. Cost grows as 2**depth. This assumes the
polynomial model. Five readings alone cannot establish that model.

对折射率扰动沿一条直线变化的二阶场，用五个等距参数点（含两端）
和四相位重建四次观测量。相位顺序为 0、π/2、π、3π/2。每片的
五个 Bernstein 系数逐个求相位极值，凸组合给外界，片端给内界。
深度每增一，区间数翻倍。原单位逐分量保留。需要二阶场假设，
仅五组读数无法证明。内外界不含浮点误差和模型截断误差。

[Registered synthetic check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237818803)
after installing NumPy, SciPy ≥1.15 and this package:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tests/contrast_phase.py
python benchmarks/jones_contrast.py >contrast.jsonl
```

Use [the fourfold 176/461 nm case](winding_green.md) with all index
perturbations scaled together by 0.9 to 1.1. At each Green order
(17, 19) scale field degree j by the j-th power of the multiplier.
Compare 4 and 32 pieces. The printed range uses order 19 and 32 pieces.
For π/2 ± 0.4 rad the sideband interval spans about 4.805 to
7.508 × 10⁻¹⁹ W. All six windows give negative axial force. Torque
is positive for both π/2 windows and has unresolved sign in the other
four. The outer and inner extrema agree numerically. Neither includes
roundoff or omitted scattering orders.

Independent shell iterations at orders 15 and 17 test multipliers
0.937 and 1.083. All 12 window pairs pass the original endpoint
tests at fixed multiplier. The largest relative error is below
1.44 × 10⁻⁶. All held windows lie inside the predicted joint
ranges. The two probes cannot establish coverage for every material.

合成剖面的折射率扰动共用倍率 0.9 至 1.1。Green 阶 17 和 19、
4 和 32 片，输出取高阶细分。π/2 ± 0.4 rad 窗侧带约为
(4.805 至 7.508) × 10⁻¹⁹ W。六窗轴向力为负，π/2 两窗力矩
为正，另四窗符号未决。末档内外界数值重合。独立球壳阶 15、17
留出倍率 0.937 与 1.083，12 项在固定倍率下均达原端点要求，
也均落在共同包络内。未证明所有材料均覆盖，保留直接体素失败。

## Independent material coordinates / 独立材料参数

Call `paired_bounds(samples, center_rad, half_width_rad, depth=4)`
from the same module with shape (5,5,4,...) for two independently
variable parameters followed by phase quadratures. Apply the same
conversion and subdivision along each axis. Products of Bernstein
basis functions form convex weights. Each patch has 25 coefficients,
four of which are realized at its corners. Cost grows as 4**depth.
Use a diagonal slice for `bounds` only if the diagonal polynomial
itself has degree at most four, as for a field of total degree two.

[Registered check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237916660).
Run `python benchmarks/jones_independent.py` with the preceding
installation. Apply one 0.9–1.1 multiplier to windings 0, 4 and 8
and another to −4 and −8. Compare 4×4 and 16×16 patches. For all
six windows, the independent range contains the diagonal inner
range within the drift tolerances. The largest endpoint movements
are about 1.10e−27 N and 2.17e−18 W in axial force and net power.
Sideband endpoints are unchanged numerically. Independent iterative
solves at (0.937, 1.083) pass all six comparisons at fixed multipliers
and their endpoints also fit both parameter envelopes. This holdout
does not distinguish the two assumptions.

两参数独立变化时输入形状为 (5,5,4,...)。按两个参数轴各作一次
转换和细分，每片 25 个系数的凸组合给出外界，四角给出内界。
取对角线输入单参接口还需验证对角线多项式至多四次。非负绕数
与负绕数各用倍率 0.9–1.1，对照 4×4 和 16×16 片。六窗独立
包络均在漂移容差内包含共用倍率内界，轴向力及净功率端点最大
变化约 1.10e−27 N、2.17e−18 W，侧带端点数值不变。独立迭代
留出 (0.937, 1.083) 六窗均达标且落入两包络，无法区分两种假设。

## Testing a common parameter / 检验共用参数

Use `endpoint_boxes(samples, center_rad, half_width_rad, depth=10)`
with the single-coordinate table. Each normalized interval in
`fractions` has a separate lower and upper bound on each of the
two phase extrema. Subtract the left control from every control
at the same phase. The smallest and largest values of those
differences bracket the pointwise change throughout the interval.
Adding those two limits to either extremum at the left endpoint
bounds that extremum even if the maximizing phase moves.
As above, this argument assumes exact arithmetic.

[Registered example](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237960129).
Run `python benchmarks/jones_compatibility.py`. Assume all extrema
can be observed with hypothetical absolute half errors of 1e−28 N,
1e−33 N m, 1e−18 W net and 1e−20 W sidebands times a common factor.
These are extra synthetic readings. A single exposure need not
provide an extremum. A piece survives if each error interval intersects
its corresponding prediction box. Surviving pieces need further work
to find a common parameter value. A true flag in single_key or
single_window means some piece survives the indicated subset.

At factor 1, neither 32 nor 1024 pieces leave a common multiplier
for (0.937, 1.083), even though each observable tested alone over
all six windows retains candidates. Either window centered at zero
or π already excludes the shared scale when all quantities are
tested together. At factors 10, 100 and 1000 the result is unresolved.
No test excludes the control (0.937, 0.937). Both Green and reference
orders give these classifications. These exclusions apply to the
truncated Green prediction within the specified errors.

同一参数片上各控制系数与左端系数逐相位相减，差值极限分别加到
左端两个相位极值上，给出每个极值的上下界，允许极值相位移动。
假定能读取各窗极值，四量半宽按上述数值乘共同因子。单次曝光
不保证取得极值。保留参数片仅表示未排除。因子 1 时，六窗逐量
检查均有保留片，联合却排除 (0.937, 1.083) 对应的共用模型。
仅用中心 0 或 π 任一窗的四量也可排除。放宽 10、100、1000 倍
均未决。两组阶数和两档细分分类一致，共用对照均未排除。结论限
规定误差和截断模型。

## Required error allowance / 共用倍率所需的最小误差

`fit_extrema(samples, windows, target, scale, tolerance=.01, max_splits=128)`
uses one table for all windows. Give center and half width in radians
for each window. The target has window and endpoint axes followed by
the observable axes of scale. Minimize the maximum absolute endpoint
residual divided by its positive scale. Each patch bounds endpoint
changes relative to its midpoint for a lower bound on this objective.
The midpoint also supplies an actual upper bound and fraction.
Subdivide the patch with smallest lower bound. Inspect resolved before
using the gap. Neither bound includes floating-point error.

[Registered example](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237995053).
Run `python benchmarks/jones_threshold.py` after installation. For
the preceding independent pair the minimum lies between 4.9608
and 4.9660 scale units across all four Green and reference order
combinations. A shared multiplier of about 0.93697333 works at factor
5. The common control needs between 0.0572 and 0.0648 units in this
model comparison. Direct recomputation of the second-degree fields
checks every proposed multiplier. The nonzero control error includes
model discrepancy. It cannot establish a physical noise floor.

各窗给中心与半宽（弧度）。目标依次为窗、上下端点及各观测量，
用正尺度归一。二分当前下界最小片，片中点提供可行上界。按
48 个端点最大归一误差求最小值。独立倍率留出所需因子在
4.9608 至 4.9660 之间，因子 5 下可用共用倍率约 0.93697333。
共用对照在 0.0572 至 0.0648 之间，含模型偏差。四组阶数组合
均代回二阶场复核。无舍入包络，不能据此确定实物噪声下限。

## Finite frames / 有限相位读出

`fit_frames(samples, phases, target, scale, offset_rad=[-.04,.04],
tolerance=.02, max_splits=384)` fits a single material fraction and
a shared offset added to each nominal phase in radians. Target has
one row per frame. On each parameter rectangle, bound every Bernstein
coefficient over each shifted arc. Distances to those intervals bound
the minimax error from below. The midpoint gives an upper bound.
Split the rectangle with the smallest lower bound along the direction
with larger estimated scaled variation. The split heuristic affects
effort. Coverage follows from keeping both halves.

[Registered check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238034558).
Run `python benchmarks/jones_frames.py`. Use the first 1, 2 or 4
quadratures with a common +0.013 rad offset. Compare known offset
and unknown offset within ±0.04 rad. The preceding independent pair
gives the following ranges in scale units across both orders of each
solver. Upper limits use a direct field recomputation.

| Frames / 帧 | Known / 已知 | Unknown / 未知 |
|---|---|---|
| 1 | 4.8370–4.8440 | 4.8232–4.8440 unresolved / 未决 |
| 2 | 4.9084–4.9098 | 4.9084–4.9098 |
| 4 | 4.9536–4.9676 | 4.9536–4.9676 |

All readings fit at their generating parameters within 0.075 units.
The common control fits within 0.065 units. Four independent single
frames with unknown phase zero exhaust the split budget before the
0.02 gap target. The other 44 checks pass. No claim of unique phase
recovery or of continuous-model accuracy follows.

各帧标称相位加同一零偏，读数目标每帧一行。参数矩形内逐个
Bernstein 系数对相位弧求界，再以归一距离给出目标下界。中点
给上界。优先二分下界最小的矩形，按归一变化较大方向切分。
合成零偏 +0.013 rad，依次取前 1、2、4 帧。真值点误差小于
0.075 单位，共用对照拟合小于 0.065。未知相位的独立倍率
单帧四组阶数组合用尽预算，未达 0.02 间隙，另 44 项通过。
未证明相位唯一或完整模型精度。

### Two outputs at a time / 同帧两量联合界

Set `pair_support=True` in `fit_frames` to add projections of each
pair of scaled residuals. For the material secant (a,b) at the center
phase, use weights (b,−a)/(|a|+|b|), skipping a zero denominator.
Their absolute sum is one, so the projected absolute error is at
most the largest component error. Bound that projection over the
entire rectangle, including away from the center phase. The secant
only selects a direction. No linearization enters the bound.
The extra work per rectangle grows quadratically with output count.

[Registered replay](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238071522).
Run `python benchmarks/jones_pair_limit.py`. All 48 new ranges
overlap the earlier ones. All reach the 0.02 gap, including the
four formerly unresolved single frames at unknown offset. These
now require 36 splits each and give 4.8423–4.8571 scale units.
Total splits fall from 4252 to 1276. A tighter lower bound may
stop the search earlier with a larger attained upper bound.

同帧两量归一残差用材料方向割线的法向量投影，绝对权重和为一。
割线只用于选方向，全片求界保留非线性。每片附加工作量随输出
个数平方增长。48 项与原区间均重叠，全部达到 0.02 间隙。
原四个未决项各切分 36 次，结果 4.8423 至 4.8571 个尺度单位。
总切分从 4252 降至 1276。下界收紧可能提前停止，所得上界
不一定更小。

## Installed finite-frame report / 安装后有限帧复算

With NumPy installed, run the following outside the checkout.

```sh
python -I -m os_photonics --python-example contrast_report | python -I -m os_photonics.contrast_report
```

The Python callable is `os_photonics.contrast_report.solve(**request)`.
Supply a source note, distinct keys including units, the five by four
table described above with one entry per key, nominal phases in radians,
two bounds on the additive phase zero and one row of readings per phase.
Give positive absolute error allowances per key in the same units.
Use the same two coherent arms and phase convention throughout.
The two opposed phase pairs must have equal means within 1e−12 times
the largest magnitude for that material row and key. Other departures
from the quadratic field assumption may go undetected.

The fit uses paired projections and reports a fraction in [0,1].
Tolerance controls the optimization gap in units of the supplied errors.
A recomputed upper value at most one gives compatible. A lower bound
above one gives excluded. Overlap with the threshold or inverted bounds
can leave the result unresolved. Treat near-threshold decisions carefully
because the calculation omits floating-point uncertainty. Without NumPy
the report returns missing_dependency.

For the synthetic table both scaled outputs equal t + sin(φ). The
opposed phases require t near 0.2 for one output and 0.8 for the other.
Both fit separately, but even at t = 0.5 a joint fit needs errors three
times the supplied 0.1 in normalized units.

安装 NumPy 后，输入来源、含单位的不同量名、五个材料参数点和
四相位的表、标称相位、共同相位零偏范围（弧度）、逐帧读数及
逐量正绝对误差。反相两对均值差限于该行该量最大幅值的
1e−12 倍。未核验完整二阶场假设。重算上界不高于 1 为相容，
下界高于 1 为排除，跨界或倒置可能未决。阈值附近未计舍入误差。
示例两量归一后均为 t + sin(φ)，单独拟合分别可取 0.2 与 0.8，
共同拟合最小误差为给定误差的三倍。
