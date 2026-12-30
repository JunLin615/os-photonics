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
