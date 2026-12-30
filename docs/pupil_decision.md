# Designing for a leakage sign / 按泄漏符号选择观测

Given a compatible [joint pupil fit](pupil_spectrometer.md), ask which
new measurement could distinguish a nominal design alternative from
**every fitted mixture still allowing an adverse sign**. Use
`os_photonics.pupil_decision.rank` or pass JSON on stdin via
`python -m os_photonics.pupil_decision`.

```python
from os_photonics.pupil_decision import rank

# Supply the complete optical result and calibrated responses.
choice = rank(result=result,adverse="nonpositive",candidates=[
    dict(id="new",nominal=.57,T=T_intervals,C=C_intervals)])
print(choice["status"],choice.get("best"))
```

Use the output of pupil_joint.solve, or the result field in the
three-instrument raw audit. Keep the original normalized incident
distribution. Specify nonpositive to challenge residual ≤0, or
nonnegative to challenge residual ≥0. Supply nominal prospective net
T/(T+C) for ranking only. Each setting needs a T and C hard response
interval per incident component in fit order, including any detector
gains. Both ports must use common units per incident power. Include
all possible roll, polarization, band and calibration effects over
the fitted domain. Use a strictly positive total response. These are
signal responses before adding dark. Supply separate bounds for any
future net share. Do not divide raw counts after dark subtraction.

## Why a mixture can matter

For fixed optics and stop the residual is linear in incident powers.
For a mixture with weights w over fit vertices, the true residual
is bounded below by the same mixture of vertex lower bounds L. Thus a
nonpositive outcome requires w·L ≤ 0. For a nonnegative outcome use
the negatives of the vertex upper endpoints. Relaxations can allow
infeasible mixtures, including combinations across calibration boxes.

For each vertex compute prospective signals T,C at the lower T and
upper C response curves. Set D=T+C. After reweighting each vertex
by D and renormalizing, the signed constraint and prospective share
are coordinates in the convex hull of (L/D,T/D). Minimize its second
coordinate where the first is nonpositive. The lower convex chain
and its intersection with zero suffice. For the upper endpoint use
one minus the corresponding lower C share. Homogeneous integer
coordinates keep the chain tests exact for the provided decimals and
rational mass vertices. These calculations inherit the optical
enclosures' numerical and physical assumptions.

The gap is positive when the nominal lies outside the interval. Inside
it is minus the distance to the nearer end. A prospective gap does not
certify a sign. Evaluate only fresh, independent observations for a
selected candidate and account for every calibration and count risk.
Exploratory refits after selection are not fixed-family validations.

## 中文说明

输入联合膜系求解结果，或三仪器原始审计的 result。保持相同的归一化
入射分布。nonpositive 挑战非正余量，nonnegative 挑战非负余量。各
候选按拟合分量顺序提供每单位入射功率的净 T、C 响应硬界，包含增益、
带外、检偏与配准不确定度，要求总响应下界为正。名义净份额仅用于排序。
实测计数另做暗场和概率区间推断，不能直接扣暗后相除。

固定光学与遮挡时余量对各功率线性。若要余量非正，顶点下界 L 的加权
和必须非正。用各顶点预计总响应 D 重新加权后，可在 (L/D,T/D) 凸包
上求第一坐标非正时第二坐标的最小值。零点可能位于边内，故不能只
保留余量非正的顶点。反向检验取顶点上界的负值。允许跨标定子区间
混合会放宽结果。名义值到外界的有符号距离为正仅说明该设置有希望。
应使用独立新曝光并计入原有风险，事后扩展拟合不属于固定族验证。

## Fixed synthetic challenge / 固定合成试验

After installation with NumPy, SciPy and Node use a fresh export.

```sh
python benchmarks/pupil_transfer.py --export transfer
p=transfer/-36
python -I -m os_photonics.pupil_records "$p/plan.json" "$p/calibration.json" "$p/frames.csv" > old.json
python benchmarks/pupil_decision.py old.json
python -I tests/pupil_decision.py
```

The [prospective protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224955078)
uses the known synthetic alternative from the −36° case. Of 32 commands,
setting 9 selects +U and efficiencies [.1,.1,.9,.1]. The nonpositive
outer share interval [.49031,.53461] is separated from nominal .57723.
Independent floating linear programs agree on all 64 endpoints to
1e−8. The fresh pair (1945240,1424408) with tenfold blocked pair
(2982,5054) gives [.57593,.57873] at separate .01 risk. Post-hoc full
refit yields [+1.656,+5.903] mW. The old signed test remains 1/2.

采用已知合成名义分布，在 32 个候选中选出 +U 和 [.1,.1,.9,.1]。
非正余量对应的份额外界为 [.49031,.53461]。新增合成计数按单独 .01
风险得到 [.57593,.57873]。64 个端点均由独立线性规划复核。事后联合
拟合为正，原试验仍为 1/2。

## Follow-up with no nominal / 无名义源分布的新增计数

Call `os_photonics.pupil_followup.plan` with a compatible unresolved
joint result, a separate family risk for one future pair and candidate
id,T,C as above, omitting nominal. Use hard response bounds that
include gain. Preserve the plan before acquiring the follow-up.
The JSON entry `python -m os_photonics.pupil_followup` selects decide
when given a design and plan otherwise.

```python
from os_photonics.pupil_followup import plan, decide

study = plan(result=result,candidates=candidates,risk=.01)
if study["selected"]:
    # Only after a fresh observation at this command and independent
    # confirmation of the assumptions below.
    answer = decide(design=study,setting=study["selected"]["id"],exposure=pair,
        same_distribution=True, independent_poisson=True, simultaneous=True,
        unsaturated=True, stable_dark=True, calibration_valid=True, fresh=True)
```

For each command project both nonpositive and nonnegative families.
Subtract the two lower endpoints and the two upper endpoints in the
same order. Use the smaller absolute displacement if both have the
same sign. Otherwise there is no positive score. Choose the largest
positive score or abstain. This favors two distinguishing tails.
Shares in the overlap may remain unresolved at arbitrary brightness.

Use one new independent raw pair with id, T, C and dark (id, T, C,
duration_ratio), no subtraction. Exclude a sign family only if its
projected interval is disjoint from the new net share interval.
Excluding both reports incompatible. Keep the initial count bounds
unchanged. The union risk adds the new conditional risk to the old
family risk. This needs an independently acquired follow-up given
the selected command, correct calibration boxes and a valid original
family. It does not cover retries, untracked earlier selection or
changing the plan after viewing new counts.

无须输入名义分布。分别计算非正与非负余量的份额外界，按同一顺序
计算两区间下端点之差和上端点之差。同号时取绝对值较小者评分，选
最大正分，否则未决。重叠区域即使增加计数仍可能无法判号。固定计划
后只做一次独立新观测，使用同步原始双路计数及独立遮光帧。新净份额
区间与某一族完全分离才能排除它，两族都排除表示不相容。初始区间不
重拟合。风险按原族和新增条件风险相加，不覆盖反复尝试及未记录的筛选。

Alternatively, preselect goal="above" to maximize the larger extension
of the nonnegative interval beyond the nonpositive interval. For
goal="below" reverse the roles. These settings can work even when
one family contains the other. This affects command selection only.
The subsequent count test checks both families. It cannot guarantee a
decisive result in advance.

可另行预定 goal="above"，按非负族向非正族两端之外延伸的最大长度
选择。goal="below" 交换两族。即使区间包含也可能选出候选。该策略
只影响设置选择，后续计数仍检查两族，不能预先保证能判号。

```sh
python benchmarks/pupil_fresh.py old.json
python benchmarks/pupil_fresh.py old.json --above
```

In the [two-sided synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225034615),
all 4912 vertex upper endpoints are positive (minimum +.1852 mW).
Only 170 lower bounds are negative. The nonnegative outer projection
therefore includes every power vertex. All 32 candidates abstain and
no new pair is drawn. This fails the target. Low-count and corruption
controls use a separate three-vertex example in tests/pupil_decision.py.

双向合成方案中 4912 个顶点上界均为正，仅 170 个下界为负。非负族
投影包含所有功率顶点，32 个候选均未选中，未抽样，计为失败。低计数
及污染对照另在三顶点样例运行。

The [post-hoc positive-direction policy](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225097708)
also selects command 9, now without nominal inputs. Its upper extension
is .05993. The independent new draw gives [.57616,.57895], excluding
the nonpositive interval [.49031,.53461]. Both sets of 64 endpoints
match independent floating LP to 1e−8. The declared per-study union risk
is .06 under the acquisition assumptions. This leaves the original
two-sided failure and the 1/2 transfer score unchanged.

事后单向策略不使用名义输入，也选中设置 9。新的独立抽样区间为
[.57616,.57895]，排除非正族。两族 128 个端点均经独立线性规划复核。
在给定采集假设下，本组初始与单次追加的合并风险为 .06。原双向失败
和迁移判号 1/2 不变。

## Detector tables on a different grid / 异网格探测器标定

Use absolute vacuum wavelengths for the detector and offsets relative
to the uncertain source center for the illumination. For example

```python
from os_photonics.pupil_response import coefficients, candidate
print(coefficients(offsets_nm=[-2,0,6],center_nm=[530,534],
                   curve=[[520,1,1],[545,1,1]],panels=2))
setting = candidate(result=result,id="u",analyzer_quv=[0,1,0],
    T_curve=left,C_curve=right,outside_nm=outside,
    gain_ratio=[.995,1.005],panels=4)
```

The JSON equivalent is `python -m os_photonics.pupil_response`.
Give increasing [nm,lower,upper] conditional efficiency samples for
each port. The hard curves interpolate linearly and must cover the
entire shifted core. coefficients returns bounds in nm for the integral
of wavelength times efficiency against each normalized source hat.

candidate takes the complete joint optical result. It uses the same
lab mixture axes and instrument roll and visibility assumptions as
that fit. The optional center_nm may widen the fitted center support.
Keep the same calibration frame and optical path for the prospective
analyzer. Supply outside_nm in the joint calibration format, including
analyzer selection before gain. The T/C gain interval applies to T.
Pass the returned object directly in pupil_followup.plan candidates,
or add a nominal share for pupil_decision.rank. The candidate bounds
allow different center positions per component and port. Correlations
are lost conservatively. They do not correct an earlier fit with
incorrect spectral calibration.

Between crossings of detector knots with translated source knots,
the integration limits are affine in the center. The integrand on
each piece is a product of three linear factors. Integrate it exactly
by Simpson's formula with rational inputs. The integral is at most
quartic in the center. Recover its Bernstein control values from five
equally spaced evaluations per panel. Their convex hull encloses the
polynomial. The separate roll sweep still uses floating point.

Run `python benchmarks/pupil_response.py` for the [numerical
comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225158352).
An independent five-point Gaussian calculation at 501 centers and
all knot crossings agrees with the bounds to 4e−13 nm on the inward
side. The largest excess over sampled endpoints drops from .01621 nm
to .000344 nm at four panels. Both gain extrema are covered. These
numbers refer to integrated response coefficients, not wavelength
accuracy or a measured detector.

用 [绝对真空波长 nm,效率下界,效率上界] 的递增表描述每路检偏后的
条件效率，按波长线性插值，必须覆盖光源中心可变时的全部带内范围。
coefficients 求每个归一光源基函数下波长乘效率的积分界，单位 nm。
candidate 沿用原拟合的偏振、配准和可见度假设，带外响应已含检偏，
再给 T 相对 C 的增益区间。输出可直接用于新增曝光选择。各分量、
端口的中心位置可独立放宽，不能补救原拟合标定错误。

按探测器与光源结点相交处分段，积分限对中心位置仿射，三次被积函数
用有理数辛普森公式精确积分。积分对中心至多四次，逐段由五点值还原
Bernstein 控制系数并取包络。501 个中心及全部交点的独立高斯积分
复核中，四等分后的最大外扩为 .000344 nm。此处为光子响应系数误差，
不是仪器的实测波长精度。

## Shared wavelength uncertainty / 计数与膜系共用中心波长

For a physical source center uncertain **during** calibration, use
`os_photonics.pupil_center.solve` with the pupil_joint.solve request
and a positive integer center_panels. Replace the spectrometer's
photon_anchor_nm by source_interval_nm, a closed vacuum nm interval.
Omit top-level center_nm. Replace every efficiency_T and efficiency_C
by absolute T_curve and C_curve tables as above. For a channel without
an analyzer use absolute detection efficiencies on a common knot
grid, with the two upper limits summing to at most one at each knot.
Outside response intervals must cover the same illumination conditions.
The original fixed-anchor option still models shape transfer after
calibration at one known wavelength.

Each panel constrains all exposures and the film to the same center
range. The solver computes photon bounds on that panel, fits counts
and transfers its vertices only to that panel's film envelope.
Within a panel the interval relaxation may lose correlations across
ports, fitted masses and optical transfer. For acceptance at least
one panel must admit a shared count witness at its center midpoint
and the common analyzer trial if applicable. The witness applies to
the effective response boxes. It does not enforce correlated errors
of a detector table. Failure to find a trial alone is unresolved.
Retain all fit-feasible panels for predictions even if their held
checks fail. The result reports the fit interval union, held hulls,
per-panel count status, trial weights and optical range. To inspect
one panel's full result call pupil_joint.solve with its source_interval_nm.

```sh
python benchmarks/pupil_center.py
python benchmarks/pupil_center.py --export | python -I -m os_photonics.pupil_center
```

In the [fixed synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225227393)
the center is 532.375 nm in [531.5,532.5]. The independent film
residual −4.882 mW lies inside [−17.398,+2.396] for one panel and
[−15.474,−.568] for four. All four fit intervals survive. Four panels
resolve the sign but held main widths .11720 and .08124 both exceed
.05. **Neither resolution meets all targets.** Forcing 532 nm also
predicts a negative sign, so sign agreement cannot validate that anchor.

若标定期间源的中心波长也未知，则将 photon_anchor_nm 换为
source_interval_nm，主仪器每行给出绝对波长 T_curve 和 C_curve。
无检偏行使用同一结点网格，两路效率上界之和不超过一。省略顶层
center_nm。中心波长分段后每段内同时拟合所有计数并传递至同段膜系，
仍可能放宽段内相关性。至少一段要在中点及共用检偏试点找到联合见证，
仅限有效响应区间模型。预测保留所有拟合有解的段，不用留出筛选。
原单锚点接口仍用于已知标定波长后的谱形迁移。

合成真值 532.375 nm，独立余量 −4.882 mW。单段未决，四段判负，
四段的拟合区间全部保留。主留出宽度分别约 .11720 和 .08124，
均超过 .05，两档均未通过全部目标。误固定 532 nm 也能判负，
说明符号符合不足以验证锚点。

## Narrow independent marker / 独立窄线参考

Run `python benchmarks/pupil_marker.py` or export a joint example.

```sh
python benchmarks/pupil_marker.py --export | python -I -m os_photonics.pupil_marker
python -I tests/pupil_marker.py
```

Use pupil_marker.compare for the marker alone. Provide source, kind,
positive marker_nm interval, separate risk, stationary_line,
independent_poisson, simultaneous, unsaturated, stable_dark and 2–32
frames, including fit and holdout. Each needs id, split, raw T,C,
a distinct dark pair (id,T,C,duration_ratio), positive T/C gain_ratio
interval and a table over the full wavelength range. For example

```json
{
  "id":"f","split":"fit","T":500000,"C":750000,
  "dark":{"id":"blocked","T":0,"C":0,"duration_ratio":20},
  "gain_ratio":[2,2],
  "table":[[500,[0,0],[1,1]],[501,[1,1],[0,0]],[502,[0,0],[1,1]]]
}
```

Treat one fixed marker as monochromatic. Interpolate T and C detection
probabilities in absolute vacuum nm. Require the two upper efficiencies
to sum to at most one and the lower sum to be positive. At one wavelength
the photon factor cancels. Intersect the net count probability interval
with the achievable gain-scaled T share. Cross multiplication gives two
linear inequalities per segment. Keep every connected component.
Predict held optical shares before gain from the fit set only.

Use pupil_marker.solve with the shared-center request plus marker,
independent_marker and the hard interval marker_minus_center_nm.
A valid independent transfer calibration is essential. An unrelated
line cannot fix a spectral center. Shift the fit union to the science
source and intersect with the prior before film prediction. Acceptance
requires a joint science witness at a center consistent with all marker
observations. joint_witness reports rational strings for a possible
marker wavelength, science center, offset and power fractions. A
failed held marker cannot narrow the film result. The marker and
original family risks add. Neither covers systematic calibration error.

将单条稳定窄线视作单色。给出独立风险、标定表、同步双路原始计数和
每帧独立遮光。逐段线性插值探测概率，单色光子换算系数相消。净计数
概率与含增益份额交叉相乘后，每段仅需两条线性不等式。保留全部连通
区间，增益前留出预测只用拟合区间。联合计算须有独立依据的参考波长
减源中心波长硬界，不能用无关谱线。拟合并集映射到源中心后再约束
膜系。接受时须存在同一个计数见证兼容参考留出。原风险与新增风险
相加，不包含系统性标定错误。

In the [post-hoc synthetic test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225333475),
a single fit curve allows two branches. Two fit curves leave
[534.37402,534.37542] nm and predict held share [.34983,.35040].
Both fits match a 10001-point direct check. A changed held T rejects
with unchanged prediction. The science support becomes approximately
[532.36902,532.38042] nm. With one calibration box the sign is negative
but the main holdout width .06957 fails. A 4×2 roll and visibility
grid gives [−8.566,−2.711] mW and width .02801, passing. This adds a
hypothetical observation to the prior 0/2. Its original score remains.

事后新增合成参考。第一条曲线保留两支，第二条缩至约
[534.37402,534.37542] nm。10001 点复核一致。单标定区间仍超留出
宽度预算；4×2 分箱判负且宽度达标。原 0/2 不变。

### Finite marker profile / 有限宽参考线

Optionally add a profile to the marker, for example

```json
{"offsets_nm":[-0.08,0,0.14],"heights":[0,1,0],"tolerance_nm":0.000001}
```

Use a known nonnegative linear **power** density between offsets,
zero beyond them, stable across all pairs. The marker parameter is the
wavelength at offset zero. For an asymmetric line the centroid may
differ. Calibrate across its entire translated support. Weight each
integral by wavelength for photon counting. On each interval between
knot crossings, represent the two signed count inequalities as quartic
Bernstein polynomials. Subdivide ambiguous pieces by de Casteljau.
Keep undecided pieces at tolerance in the outer union only. The inner
interval endpoints are rational strings. A common witness must be in
the inner union. Outer membership alone can remain unresolved.

Run `python benchmarks/pupil_line.py` for the [synthetic asymmetric
test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225431209).
Independent Gaussian integration and raw brightness tests at 1001
centers find no missed feasible points or incorrect inner admissions.
The fit encloses 534.375 nm in [534.37406,534.37576] nm. The held
share lies in [.44109,.44193]. Forcing zero linewidth rejects the fit.

可选给出已知分段线性功率谱，支撑外为零。参考波长定义在零偏移处，
非对称线的质心可能不同。标定须覆盖全部平移范围。按波长加权换算
光子，在结点交叉间以四次 Bernstein 多项式表示计数不等式。细分到
容差仍未定的区间只进入外界，联合见证必须落在内界。合成参考在
1001 点独立复核未发现外界遗漏或内界误收。强制单色会拒绝拟合。

### Uncertain line shape / 参考线形不确定度

In pupil_marker.compare or solve, replace profile with mixture.

```json
{
  "first":{"offsets_nm":[-0.08,0,0.14],"heights":[0,1,0]},
  "second":{"offsets_nm":[-0.14,0,0.06],"heights":[0,1,0]},
  "fraction":[0,1],"tolerance_nm":0.000001
}
```

Normalize the two power densities separately. The fraction of **power**
in the second component must be identical across all frames, as must
the zero-offset wavelength. The two centroids may differ. Each detector
table must cover both supports. Treat response and gain bounds as
independent boxes between frames. The model excludes drift of the
mixture and profiles outside this convex family.

For each wavelength subinterval, blend the two minimum Bernstein
coefficients of each count inequality. This gives a necessary linear
constraint on the fraction. Requiring every corresponding blended
coefficient to be nonpositive gives sufficient constraints. Intersect
over all pairs at once. A nonempty sufficient interval gives a witness
for every wavelength in that box. Otherwise bisect in wavelength up
to tolerance, retaining undecided boxes in the outer prediction. The
fraction bounds may remain loose even on a certified wavelength box.
Use fit boxes alone to predict held shares. Read fit_fraction as an
outer hull and joint_boxes as certified [low nm, high nm, low fraction,
high fraction] rational strings. The joint_witness in solve includes
second_fraction. Its top-level holdout spans all fit-feasible science
branches even when the marker fit is disconnected.

用 mixture 替换 profile。两条分段线性功率谱分别归一，共用零偏移
波长和第二分量功率占比，探测标定须覆盖全部支撑。每帧的响应和增益
误差按独立区间处理。固定位置小段内，用两谱各自最小 Bernstein 系数
的混合作必要条件，逐项混合系数均非正作充分条件。对所有帧共用同一
比例取交集。仅充分条件通过才计入内界，容差内未决部分保留在外界。
fit_fraction 是拟合比例外包，可能较宽。joint_boxes 依次列位置和占比
的内界有理数端点。联合见证给出 second_fraction。科学留出区间覆盖
所有拟合可行分支，未用留出读数筛选。此法不含谱形漂移及族外谱形。

Run `python benchmarks/pupil_family.py` for the [synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225641711).
On 1001 centers, direct brightness elimination with segmented Gaussian
integration found no outer misses or false inner admissions. At 10⁷
expected net counts, [534.36984,534.39959] nm remains. At 10⁶, two
components [534.33608,534.34522] and [534.36414,534.38309] survive.
Forcing the first profile fails only at higher counts. Both cover held
shares and the independent optical reference with joint witnesses.
Residuals in mW are [−8.652,−2.574] and [−8.676,−2.645]. Both miss
the .005 nm union length target, leaving 0/2 complete passes.

按上列命令复算合成试验。1001 个中心点独立高斯积分与亮度消元复核
未发现外界遗漏或内界误收。低计数保留两支，误设仅有第一条谱仍相容。
两例留出份额、光学参考均覆盖，有共同见证且余量判负，但拟合区间
总长均超 .005 nm，完整通过 0/2。

### Select a marker observation / 选择参考通道

```sh
python benchmarks/pupil_choice.py
python benchmarks/pupil_choice.py --export | python -I -m os_photonics.pupil_choice
```

Call pupil_choice.rank with fit (marker_nm, mixture and fit_boxes
from pupil_marker.compare), candidates (id, table, gain_ratio as for
marker exposures) and width, an assumed maximum interval length for
the **net detected** T share. Each fit box gives rational strings for
wavelength and second power fraction endpoints in that order. Only
fitting observations enter those outer boxes. The detector tables
must cover the full marker prior including both profile supports.

For each box propagate its share interval through gain. Sweep possible
starts of the next observation interval. At each start take the extreme
wavelengths of all overlapping boxes. Rank by smallest worst remaining
diameter in nm, choosing the first tie. Scores report one adverse
interval and shares in box order. Box correlations are relaxed. This
bounds possible ambiguity under the assumed width, without promising
that a particular exposure will achieve it.

给出拟合外包 fit_boxes、两条线形、位置先验、候选通道标定和预期
净计数份额区间最大长度。只用拟合帧约束位置及第二谱功率占比。加入
增益界后扫描新观测区间的可能起点，取所有相容外包的位置极差。选
最坏极差上界最小者，同分取首项。此上界放松了区间内相关性，且依赖
实际计数精度。

For the [synthetic follow-up](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225719031)
nine edges compete. The higher-count fit selects 534.435 nm. Its
worst diameter bound is .020625 nm. The lower-count fit selects
534.355 nm, bound .03875 nm. Independent integration on a 501×501
grid covers all 7795 and 11018 feasible points. The added exposure
uses independent Poisson counts, with the .01 family risk divided
over four pairs including the new pair conditional on the old data.
Observed widths .000423 and .000565 meet the .0005 assumption only
in the first case. The two fitted diameters .008525 and .010689 nm
both miss .005 nm. Both holdouts remain compatible and contaminating
their counts rejects without changing their predicted intervals.

合成追加试验在九个边缘中分别选 534.435、534.355 nm，独立积分
复核全部 7795、11018 个可行网格点。新增独立泊松计数，总风险 .01
分给四对，新帧按给定旧数据处理。仅高计数例达到预期读数精度，两例
位置极差均超 .005 nm，完整通过 0/2。留出均相容，篡改留出使联合
检验拒绝，预测区间不变。

### Two complementary settings / 双通道设计

Set paired=true in pupil_choice.rank for a **common width budget
per observation**. For each candidate, two wavelength boxes can
survive the same reading when their predicted share intervals are
at most width apart. Intersect these pairwise compatibility masks
for the two settings. Take the widest surviving pair of boxes,
including pairs with themselves. The selected pair minimizes this
upper bound. Within a box the two readings may use different
mixtures in this relaxation. Refit actual counts with a common
mixture. To refine the bound set mixture.box_nm to a maximum box
width at least tolerance_nm *before* fitting. This subdivides even
certified wavelength intervals and increases runtime.

Run `python benchmarks/pupil_edges.py` for the [fixed photon comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225815199).
The two selected edges split the expected 10⁸ net counts equally,
with T/C gains in [.9998,1.0002]. The two best individual settings
serve as a control using the same random seeds. Direct pairwise
overlap checks match all 36 bounds at both box resolutions.

| Initial counts | Edges (nm) | Coarse bound (nm) | .0005 nm boxes | Actual diameter (nm) | Control diameter (nm) |
|---|---|---:|---:|---:|---:|
| 10⁷ | 534.295, 534.435 | .020625 | .009688 | .000771 | .000946 |
| 10⁶ | 534.295, 534.355 | .038750 | .011875 | .005818 | .003738 |

Both pairs meet the .001 per-reading precision and .01 held-share
budgets with a joint witness. The low-count case misses .005 nm.
The control passes twice. Ranking conservative diameters gives no
guarantee of the best outcome on realized counts.

令 paired 为真，为两读数指定相同精度预算。每个候选设置分别求
可能保留的区间对，两个设置取交，选择最坏极差上界最小的组合。
在同一位置小段内两设置可放松为不同占比，实际复算仍共用同一占比。
拟合前可设 mixture.box_nm 限制小段宽度，不能小于 tolerance_nm。
合成试验固定总光子预算等分两帧，逐对复核全部 36 项。低计数位置
极差超限，组合通过 1/2，取单项前两名的对照通过 2/2。最坏上界
的排序不能保证具体抽样结果的优劣。
