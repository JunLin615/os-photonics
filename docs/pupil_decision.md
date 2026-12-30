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
