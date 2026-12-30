# Mueller reconstruction / 穆勒矩阵重建

```python
from os_photonics import solve
states = [[1,0,0,0], [1,1,0,0], [1,0,1,0], [1,0,0,1]]
rows = [dict(id=f"{i}-{j}", split="fit", incident_W=s,
             response=[x/2 for x in a], power_W=0.25, sigma_W=0.01)
        for i, s in enumerate(states) for j, a in enumerate(states)]
rows.append(dict(id="blind", split="holdout", incident_W=[1,0,0,-1],
                 response=[0.5,0,0,-0.5], power_W=0.24, sigma_W=0.01))
case = dict(task="mueller", source="generated", kind="synthetic",
            instrument="ideal", specimen="sample", observations=rows)
out = solve(case)["result"]
print(out["matrix"][0][0], out["depolarization_index"], out["holdout_chi2"])
# 0.5, 0, 1 (up to rounding)
```

## Measurements and fit

Use [polarimetry](polarimetry.md) conventions and one common wavelength band,
aperture, incidence, propagation direction and pair of reference planes. Supply
the calibrated incident [I,Q,U,V] in W at the sample and a dimensionless passive
analyzer first row a at its output. Both use fixed laboratory x,y power waves
with exp(−iωt) and Cxy=(U+iV)/2. Under Jones diag(1,i), U′=V and V′=−U.
Convert both generator and analyzer calibrations if the circular sign differs.

The predicted power is a M S. Each reading needs a unique id, dark-corrected
power_W and positive absolute standard uncertainty sigma_W. Use kind measured
or synthetic. Reserve independent holdout readings before fitting. Distinct ids
cannot guarantee independence. The synthetic example uses a half-throughput
complete depolarizer. Its blind reading lies 1σ below prediction.

Only fit readings enter the column-pivoted Householder QR. Row coefficients are
a[i] S[j]/σ in row-major order. The pivot cutoff is rank_rtol (default 1e−12)
times the first pivot. Rank below 16 yields no matrix. Inspect condition_inf_R
and the pivots. sigma_matrix contains marginal standard errors from the row norms
of the inverse triangular factor, reordered to match M. Assume independent power
errors and exact calibrations. The entries can be correlated. No residual rescaling
or generator/analyzer uncertainty is included. Each split reports Σz² with
z=(prediction−reading)/σ. The holdout score excludes fit uncertainty.

## Physical diagnostics

Let B be the identity and the Q,U,V matrices with diagonals (1,−1) for Q,
off-diagonal pairs (1,1) for U and (i,−i) for V, other entries zero. Compute
H=Σ M[i,j] (B[j]ᵀ ⊗ B[i])/4. Its eigenvalues sum to M00. Nonnegative values
permit a statistical mixture of Jones transformations. Separately, the extrema
of transmitted power fraction M00 ± norm(M01,M02,M03) must lie in [0,1] for
the selected passive channel. The absolute physical_tol (default 1e−12) allows
numerical error in both checks. No projection or clipping is applied.

For positive M00 the depolarization index is the norm of the other 15 entries
divided by √3 M00. Zero denotes a complete depolarizer and one a nondepolarizing
physical map. Complex conjugation flips V while preserving every polarization
length, yet has minimum H eigenvalue −0.5. Inspect the physical diagnostics before
interpreting the index. The tolerance does not quantify statistical significance.

## 观测与重建

沿用 [偏振测量](polarimetry.md) 的约定，固定波段、孔径、入射条件、传播方向及输入输出参考面。
incident_W 为样品入射侧已标定的 [I,Q,U,V] 功率，单位 W。response 为输出侧无源分析器的
无量纲穆勒首行。两端均按实验室 x、y 功率波定义，采用 exp(−iωt)，Cxy=(U+iV)/2。
Jones 矩阵 diag(1,i) 给出 U′=V、V′=−U。异号约定须同时转换输入态和分析器。

预测功率为 a M S。各读数保留唯一 id、扣暗背景功率和正的绝对标准不确定度，均以 W 计。
标明实测 measured 或合成 synthetic。预先留出独立观测，编号不同无法保证统计独立。
合成例为透过率一半的完全退偏器，留出读数比预测低一个标准差。

仅拟合组参与按标准差白化的列主元 QR 分解。秩阈值为首主元乘 rank_rtol（默认 1e−12）。
秩不足 16 时不给矩阵。检查三角因子的无穷范数条件数和主元。sigma_matrix 由逆三角因子
各行范数还原，给出各元素的边际标准误。假定功率误差独立、标定精确，矩阵元素可能相关。
未按残差缩放，也未传播输入态及分析器的标定误差。各组分别累加标准化残差平方，
残差取预测减读数，留出分数未计拟合不确定度。

## 物理性

按上式构造相干矩阵 H，特征值之和为 M00。半正定对应可用 Jones 变换的统计混合表示。
另行检查首行决定的功率比上下界是否在 [0,1]。两项均使用绝对容差 physical_tol（默认 1e−12），
超限标记异常并保留原估计。该容差不代表统计显著性。

M00 为正时，退偏指数为其余 15 元素的二范数除以 √3 M00。对物理可实现的变换，
零代表完全退偏，一代表不退偏。复共轭只翻转 V，保持所有偏振长度，但 H 最小特征值为 −0.5。
解读退偏指数前应先核查物理性。

## Shared fit uncertainty after normalization / 归一化后的联合误差

Add `fit_radius` for a **hard** upper limit on the Euclidean norm of
the fit power residuals divided by their individual sigma_W values.
The user must justify this budget. It is not automatically a confidence
level. Run `python examples/reflected_mueller.py` for a synthetic
full-rank replay from analyzer powers through frame calibration.

With pivoted QR write the response vector as x+B u. Here x is the
least-squares estimate and B is the inverse triangular factor with rows
restored to the original order. By orthogonality the remaining Euclidean
radius r for u is sqrt(fit_radius²−fit_chi2). Holdouts never consume the
budget. An insufficient budget is incompatible up to numerical tolerance.
If M11 can approach zero, normalization is unresolved.

For component i let m=xᵢ/x₀, g=r B₀/x₀, h=r(Bᵢ−m B₀)/x₀.
The ratio m+t is attainable iff |t|≤||h−t g||. Solve the quadratic to
get normalized.intervals. No physicality constraints are imposed on this
ellipsoid. The individual endpoints need not occur together. Combining
the maximum absolute deviations in quadrature gives a conservative
Frobenius matrix_error around normalized.matrix. Inspect the QR condition
and physical diagnostics separately. Generator and analyzer errors,
model discrepancy and numerical roundoff are outside this budget.

fit_radius 是对拟合读数的加权残差二范数给出的硬界，留出读数不参与。
归一化分子和分母共用同一误差向量。增益可能为零时不输出归一化估计。
这些区间没有施加无源性或完全正性约束。若额外施加这些物理约束，
实际可行范围可能缩小甚至为空。

## One fit for all held-out readings / 一组参数解释全部留出读数

When fit_radius allows a full-rank fit and holdouts exist, inspect
holdout_test.minimum. It brackets the smallest joint Euclidean norm
of standardized holdout residuals compatible with the fit budget.
The holdout-dependent witness is for diagnostics only. Keep using
matrix and holdout_chi2 for the original fit and blind score.
This extra calculation does not validate its own witness.

Write the holdout residual as b−H u in the QR coordinates above.
Search the regularized least-squares normal equations with a positive
shift to obtain trial vectors. Project each to the radius r for an upper
bound. For any unit direction v in reading space the minimum is at
least v·b−r ||Hᵀv||. Use the current residual direction for this lower
bound. A large gap, including from conditioning or numerical rank loss,
should remain unresolved. Bounds have numerical padding without directed
rounding. They exclude additional physical feasibility constraints.

In the original uniform example, fit radius 1 allows the direct .25 W
reading to move by .01 W. Two copies held out at .258 and .242 W are
each explainable alone. Jointly the best residual norm is √1.28.
Two .27 W holdouts instead give √2 with M11=.52 at the boundary.
See `node tests/mueller.cjs`.

留出组共用拟合预算内的同一个矩阵。逐条可解释不代表联合可解释。
用区间下界检验是否排除整组拟合候选，上界对应的矩阵已看过留出数据，
不可再将其成绩作为独立预测。原拟合矩阵与原留出得分不变。

## Can any physical matrix fit? / 物理性与测量预算

With fit_radius, inspect physical_budget separately from the nominal
physicality flags. minimum brackets the least whitened residual norm
needed by a passive Jones mixture. A lower bound above budget excludes
the entire set. A trial within budget is a numerical witness. Otherwise
the test can remain unresolved. The normalized and holdout bounds above
still use the original unrestricted ellipsoid. The trial never replaces
the original estimate or uses held-out observations.

For a linear condition c·z ≤ L the necessary additional radius is
max(0,c·x−L)/||Bᵀc||. Combine in quadrature with the nominal residual.
Check unit gain for unpolarized input and for the maximum-gain input
of the fit. For complete positivity, project the nominal coherency onto
the positive cone to get p and use c=x−p. The identity
c·z=4 trace(H(c)H(z)) and 0≤trace H(z)≤1 give a bound using the largest
eigenvalue of H(c). The trial uniformly rescales p if needed for passivity.
This is not an optimal weighted projection. Trial physicality is checked
with absolute numerical tolerance 1e−11.

合成共轭映射保留所有偏振长度，仍然不满足完全正性。对 16 条读数、
每条 0.01 W 的尺度，所需加权残差二范数至少约 33.33，已有物理候选
约 57.74。处于两者之间的预算可能未决。程序不把修正候选冒充原拟合。

### Optional joint refinement / 联合收紧物理修正界

With fit_radius set, physical_steps from 1 to 512 enables refinement
(default 0). Write c=p+q, with H(p) negative semidefinite and q zero
outside the first row (t,u), t≥||u||. For physical z, c·z≤t.
Seek a strong separator by increasing

    c·x − t − ||Bᵀc||²/2.

Use accelerated projected gradient steps, projecting p by removing the
positive coherency part and q onto its second-order cone. The step
1/(2||B||F²) uses the sum of the two normals. Every eight steps and
at the last step, recheck support using the actual maximum eigenvalue
and the first-row norm. Project x−BBᵀc to a positive mixture, rescale
for unit gain, and recompute its residual from original fit readings.
Keep the strongest lower bound and best checked trial so far. The method
can leave a gap. It does not require convergence to discard a candidate
below a verified lower bound. Physicality still excludes generator errors
and does not identify a particular layer structure.

At 128 steps the conjugation control tightens to [42.9786,43.1174]
(rounded outward). A budget of 41 fails, 44 admits a physical trial.
For all readings 0.75 W the exact minimum is 50. Each of four readings
through an unpolarized half-throughput analyzer is at least 0.25 W
too high. A channel returning Stokes (1,.5,.5,.5) W for each 1 W
input attains the bound and matches all twelve polarized readings.

可选联合迭代对同一拟合同时施加完全正性与增益约束。合成共轭例从
33.33–57.74 收紧至 42.9786–43.1174。每次都在原拟合读数上复核
候选，核对支撑不等式。留出组不参与物理候选搜索。
