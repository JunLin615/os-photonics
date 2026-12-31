# Candidate comparison / 候选膜系比较

Call solve with task `calibrate` and the request in [this executable example](../tests/calibrate.cjs). Each candidate uses the film stack format. Optional per-layer process limits filter declared material labels and thicknesses. The caller supplies optical constants consistent with those labels.

Supply observations with unique ids, a source, specimen, instrument, measured or synthetic kind, power fraction R or T as quantity, value, positive standard uncertainty sigma and split (fit or holdout). Each row has its own incoherent instrument kernel of wavelength_nm, angle_deg, polarization and positive weight samples. Weights are normalized per row. Only combine observations compatible with the modeled stack. Systematic error correction is external. For differing stacks see the specimen mapping below.

The result ranks candidates by sum of squared standardized residuals on fit rows. It retains all candidates within the caller's delta_chi2 of the minimum. Holdout scores never decide membership. The caller must enforce statistical independence across the split. Probe predictions and layer thickness ranges describe this finite set only. No statistical confidence level is implied. Compare the span with actual instrument uncertainty before scheduling a discriminating observation.

在 [测试样例](../tests/calibrate.cjs) 中，空气中的折射率 2 单层膜在 600 nm 下有两种可行厚度（150 和 300 nm）。400 nm 下反射率分别为 0.36 和 0。合成留出观测只用于校验，不影响筛选。按实际仪器的波长、角度、偏振分布加权，避免把理想单色结果当作测量。工艺约束按层声明材料名称、最小及最大厚度。输入者需核对材料名称与光学常数，并区分见证片、成品及测量来源。候选范围不代表统计置信区间。

## Correlated residuals / 相关残差

```python
from os_photonics.spectra import observations
# table from the CSV example in spectra.md
rows = observations(table, split="fit", quantity="T")
correlations = {"fit": {"order": [r["id"] for r in rows],
                        "matrix": [[1, 0.5], [0.5, 1]]}}
```

Pass rows as observations and correlations alongside candidates and delta_chi2. An unpolarized observation averages the s and p predictions equally. It does not create two independent observations. Assign a whole file to one split. The digest, line and quantity identify repeated observations. Renamed or reformatted copies, shared calibrations and repeated runs still require an independence review. Replace point kernels with the actual instrument weights if available.

By default row errors are independent. To include correlations, specify separate fit and holdout matrices with all ids for the respective split. Supply correlations of standardized errors, not dimensional covariance. A Cholesky solve gives the squared norm of whitened residuals. The solver rejects inconsistent ids, asymmetric inputs and non-positive or numerically unresolved pivots. The example coefficient 0.5 is synthetic.

CSV 转换器按完整文件指定拟合或留出，未偏振记录对应 s、p 预测值等权平均。按原文件摘要、行号和物理量识别重复观测。分别提供组内标准化误差的相关矩阵，默认独立。共同标定误差、文件改写及跨组重复仍需单独核查。示例相关系数为合成值。

## Witness to product / 从见证片到成品

```python
from os_photonics import solve
def sample(specimen, split, w, value):
    return dict(id=specimen, specimen=specimen, source="Airy", kind="synthetic",
                instrument="ideal", quantity="R", sigma=0.01, value=value, split=split,
                samples=[dict(weight=1, wavelength_nm=w, angle_deg=0, polarization="s")])
request = dict(task="calibrate", delta_chi2=1,
    candidates=[dict(substrate_n=1, layers=[dict(n=2, thickness_nm=d)]) for d in [150,300]],
    specimens=[dict(id="witness", source="synthetic", substrate_n=1.5,
                    layers=[dict(index=0, scale=0.5)]),
               dict(id="part", source="synthetic", substrate_n=1,
                    layers=[dict(index=0, scale=1)])],
    observations=[sample("witness", "fit", 600, 25/121),
                  sample("part", "holdout", 400, 0.36)])
result = solve(request)["result"]
assert result["retained"] == [0]
assert result["scores"][0]["holdout_chi2"] < 1e-10
```

With specimens supplied, every observation and probe must identify a mapped
specimen. Each mapping sets its own substrate and incident index (default 1
on the incident side), and selects candidate layers in increasing zero-based
order from incident side to substrate. An empty list models a bare substrate.
Multiply each candidate thickness by its positive scale, keeping the same
optical constants. Process limits and reported thickness ranges still refer
to the original candidate. The source should explain each transfer factor.
Repeat with alternative mappings to assess rate uncertainty. The [inverse](inverse.md) task accepts the same option. Without mappings all rows use the same candidate stack.

指定 specimens 后，观测和探针均须注明样品。每个样品独立设置基底和
入射介质（入射侧默认 1），按从入射侧至基底的顺序选取候选层，序号
从零开始且严格递增。空列表表示裸基底。各层膜厚乘以正比例系数，
沿用候选材料光学常数。工艺限制与输出膜厚范围仍针对原始候选。
请保留比例系数来源，并改变映射复核沉积速率不确定度。inverse 也支持相同映射。省略映射时，全部样品共用同一候选膜系。

At half rate the 150 nm candidate gives a 75 nm quarter wave at 600 nm
on the witness, with R = ((4−1.5)/(4+1.5))². The 300 nm alternative gives
a half wave with R = 0.04. The full-rate product is checked separately.
见证片按半速沉积，两个候选分别得到四分之一波与半波厚度。全速成品
的 400 nm 留出反射率只用于检验。以上均为合成条件。

## From a single witness to two bands / 单层见证片与双波段判断

Run `python examples/witness_system.py` after installation. The synthetic
D500 design from [robust_dichroic.py](../examples/robust_dichroic.py)
has eight H/L pairs. Compare independent common H and L thickness scales
of 0.99, 1 and 1.01. A characteristic matrix generates the observations
independently of the film recursion. The H witness has a 0.95 deposition
factor on index 1.46. Use its 800 nm normal-incidence R with a synthetic
standard uncertainty 0.0005 and Δχ² = 1. All three L scales survive at
H scale 1. The held-out 532 nm p observation at 50° on the finished
part separates them (χ² > 300 for both perturbed designs).

| L scale / L 膜厚比例 | Pump leakage W / 激发泄漏 | Signal W / 信号通过 |
| ---: | ---: | ---: |
| 0.99 | 0.044079 | 0.707926 |
| 1 | 0.039790 | 0.701261 |
| 1.01 | 0.036247 | 0.696953 |

The [cone](cone.md) uses 45° tilt, 5° half-angle and 0.25 relative edge
irradiance. At 532 nm the Stokes vector is [1,1,0,0] W. The signal
is 1 W unpolarized split equally at 50 nm intervals from 550 to 900 nm.
Going from 2×8 to 4×16 rays changes the powers by less than 0.0003 W.
Only the nominal candidate meets both illustrative limits, leakage
≤ 0.042 W and signal ≥ 0.700 W. These discrete lines and quadrature
changes do not establish a broadband guarantee or production yield.

安装后运行上述脚本。用独立特征矩阵生成模拟观测。D500 八对膜层的高低
折射率材料各有三种厚度比例，分别为 0.99、1 和 1.01。高折射率单层
见证片基底折射率 1.46，沉积比例 0.95。以 800 nm 正入射反射率拟合，
设标准不确定度 0.0005、Δχ² 为 1。高折射率层比例锁定为 1，低折射率层
三种比例仍全部保留。成品在 50°、532 nm 的 p 偏振留出数据能区分三者。

倾角 45°、半角 5°、边缘相对辐照度 0.25。激发为上列 Stokes 矢量，信号为
550 到 900 nm 每隔 50 nm 等功率采样的 1 W 非偏振光。角度加密后两项功率
变化均小于 0.0003 W。仅标称厚度同时达到示例要求，即泄漏至多 0.042 W、
信号至少 0.700 W。单层见证片不足以判定成品合格。离散波长结果不能保证
连续波段表现或批次良率。

## Selecting follow-up observations / 选择追加观测

```python
from os_photonics import solve
def point(w):
    return dict(quantity="R", sigma=0.01,
                samples=[dict(wavelength_nm=w, angle_deg=0, polarization="s", weight=1)])
case = dict(task="calibrate", delta_chi2=1e-8,
            candidates=[dict(substrate_n=1, layers=[dict(n=2, thickness_nm=d)])
                        for d in [150,300,450]],
            observations=[dict(point(600), id="fit", kind="synthetic", split="fit",
                               source="Airy", specimen="A", instrument="ideal", value=0)],
            probes=[point(w) for w in [600,400,900]],
            probe_plan=dict(count=2, max_sets=3))
plan = solve(case)["result"]["probe_plan"]
assert plan["selected"] == [1,2]
```

For each subset of count distinct probe indices, compare every pair
of retained candidates. Divide each predicted power difference by the
probe's positive standard uncertainty sigma. Maximize the smallest
Euclidean distance across pairs. By default this assumes independent errors for
future observations. It does not include correlated drift or unknown
model discrepancy. Historical holdouts never enter the objective.
Ties in floating-point scores keep the first subset in index order.
selected indexes probes from zero. Each selected prediction vector
follows retained order. weakest_pair indexes the original candidates.
The calculation reports over_budget without ranking if the subset count
exceeds max_sets. Cost per subset scales quadratically in retained count.

All three synthetic films have R = 0 at 600 nm. At 400 nm the 150 and
450 nm films coincide. At 900 nm the 150 and 300 nm films coincide.
Combining both distinguishes every pair with minimum separation
(27/91)/0.01 ≈ 29.67. This applies only to the three stated candidates.

追加观测须给出正标准不确定度 sigma。穷举指定数量的探针组合，对每对
保留候选按标准不确定度归一化功率差，取欧氏距离，再选择最小距离最大
的组合。假设追加观测的误差独立，不包括相关漂移与模型误差，留出数据
不参与选点。组合数超出 max_sets 时不排序。每组成本随候选数平方增长。
selected 为从零开始的探针序号，预测值按 retained 排列，weakest_pair
指向原始候选。示例三种膜厚在 600 nm 均无反射，单测 400 或 900 nm
仍有重合，合用后最小标准化距离约 29.67。只对给定候选集合有效。


## Design transfer / 从设计到校准

Use material_id for process labels in design, recipe, calibrate and jointfit.
The older material spelling remains accepted. If both occur they must agree.
For calibration declare the permitted thickness range and labels per
deposition explicitly. No optical constants are inferred from the labels.

Run `python examples/calibrated_dichroic.py` after installation. Synthetic
D500 deposition scales and shared wavelength offsets are scored jointly.
A withheld ellipsometric row at nominal 610 nm is reported without selection.
Pump and signal use equal discrete powers at 40, 45 and 50 degrees in s and p,
at physical 532 nm and 550–900 nm with 25 nm steps. The signal average gives
the endpoints full weight. These fractions are conditional on these samples.

设计与校准优先使用 material_id，兼容 material，两个标签冲突时报错。
厚度与材料约束逐层显式提供。合成例把工艺候选和波长零点偏移共同评分，
保留独立椭偏留出样本。再对每种保留膜系用真实工作波长计算泄漏和信号
透过率。等权离散样本不代表连续光谱积分。

## Finite substrates / 有限基板

With substrate_thickness_nm the power comparison uses the complete
[plate](backside.md) including rear layers. Instrument samples may override
coherence. Each mapped specimen owns its substrate, coherence, exit medium
and optional fixed back_layers. Its layers mapping selects front deposition
steps only. For unmapped candidates specify process constraints front then
rear and inspect back_thickness_nm separately. Recompute older results
that passed finite substrate parameters to front-only calibration.

有限基板按整片响应计算。使用 specimens 时，每个见证片或成品应单独列明
基板和后膜，前膜沉积步骤映射不会自动继承成品背面。部分相干的椭偏观测
需遵循 [ellipsometry](ellipsometry.md) 的显式定义。

## Correlated follow-up probes / 追加测量的相关误差

Give each probe a unique string id and set probe_plan.correlation.
For the three probes in the example above, use the ids in this order:

```json
{"count":2,"max_sets":3,"correlation":{"order":["p600","p400","p900"],
 "matrix":[[1,0,0],[0,1,0.6],[0,0.6,1]]}}
```

The full correlation matrix must be positive definite. For each
subset use its principal submatrix C. Whiten the difference vector z
already scaled by the marginal standard uncertainties. Maximize the
minimum √(zᵀ C⁻¹ z) over pairs. This marginalizes unacquired probes.
Conditioning on unobserved readings would overstate separation.
Training and holdout correlations stay separate. This assumes a known
common error model for the proposed readings. It does not estimate it
or cover cross-correlations with the training data.

Run `python -I examples/probe_correlation.py` with NumPy and Node.
[Independent enumeration](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232211024)
uses an Airy formula and dense linear solves. With three possible
films, three measurements and correlation 0.8 per index step,
400, 460 and 510 nm give a weakest separation of 71.523. Planning
as if independent selects 400, 720 and 900 nm and loses 19.161
under that correlation. With the fourth 600 nm film and three
measurements both plans select 400, 810 and 900 nm.

追加探针可按唯一编号指定相关矩阵。每个组合只取实际测量的主子矩阵，
逐对计算标准化差向量的马氏距离。合成案例枚举 336 个子集，另检验
探针逆序和更换留出值。已知相关性可能改变最优组合，但分离度不等于
分类正确率，也不含候选集外的工艺误差。

## Uncertain probe correlations / 相关矩阵不确定

For fixed marginal sigma, give probe_plan.correlation_end in the same
format as correlation. Both full matrices must be positive definite.
Their ID orders may differ. Plan against any C=(1−t)A+tB for 0≤t≤1.
Interpolate matrices, not an underlying process parameter. For example,
opposite correlations between the last two probes in the preceding
example can make an interior mixture the hardest case.

For each acquired subset and pair use the standardized difference z
and solve Cy=z. The squared separation f=zᵀy has derivative yᵀ(A−B)y
and nonnegative second derivative 2vᵀC⁻¹v with v=(A−B)y. Bisect on
the derivative and use tangents on the remaining bracket for lower
bounds. Take the minimum over pairs and maximize over subsets.
This order allows a common correlation for all pairs since minima
over the pair and the mixture commute. It does not require estimating
the correlation from the follow-up readings.

In this mode min_separation is the chosen subset's numerical lower
bound and weakest_pair identifies the pair giving it. limiting gives
a pair and mixture attaining the reported upper estimate for that
subset. optimal_upper bounds the best subset from above. Inspect the
gap, especially near singularity. Enumeration completes even if the
55 evaluations per pair leave uncertainty. Bounds assume exact
arithmetic apart from evaluation tolerance and omit rounding errors.

Run `node tests/calibrate.cjs` and, after installation with NumPy and
SciPy, `python examples/probe_segment.py` for the
[synthetic controls](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233225159).
Independent Airy and bounded scalar minimization agree within 9.31e−12
over 336 subsets. Checking endpoints alone overstates 197 weakest
distances by more than 1e−8. On the held pair of AR(1) endpoint
matrices (−.85,.65), three possible films and three probes, select
400, 720 and 900 nm for a weakest distance 44.1004. Checking endpoints
alone selects 400, 460 and 510 nm, losing 9.3074.

追加测量可指定起止两个相关矩阵，在全部凸组合上取最弱分离度。
固定各通道标准差。按编号对齐后只取实际测量子矩阵。检查所选
下界与最优上界的间距，未包含浮点舍入。合成对照 12 种条件中，
只查端点有 4 种改变选组。没有估计协方差或实际误分类概率。

## Shared additive bias / 共用仪器偏差

Optionally include in probe_plan

```json
{"shared_bias":{"order":["p600","p400","p900"],"coefficients":[0,-0.08,0.12]}}
```

List every probe once. Add u times its coefficient in reading units
to each proposed instrument output. The same unknown u in [−1,1]
applies to all probes in a candidate explanation. Two explanations
may use different values. The physical powers in predictions remain
unchanged. This is a proposed acquisition model only. It does not
modify the training or holdout data. With no correlation input the
random errors are independent.

For a pair let b be the coefficients divided by sigma. For each
correlation mixture minimize the squared distance of z+d b using
d=−(bᵀC⁻¹z)/(bᵀC⁻¹b) clipped to [−2,2]. Use zero for a zero vector.
limiting.bias_difference is the fitted d for the second candidate
minus the first. The squared distance is jointly convex by the
matrix fractional form. Minimizing over d preserves convexity in
the mixture. At the minimizing d the partial derivative in the
mixture gives the envelope slope, also when d meets a clip limit.

Run `python examples/probe_systematic.py` with the same dependencies.
[Independent comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233275802)
uses whitened bounded least squares. All 448 subset scores agree within
9.12e−12. Sixteen are within 1e−7 of zero. Ignoring the bias costs
more than 1e−7 in 12 of 16 selections. For four films with endpoints
−.6 and .8 and linear coefficient .12(λ−600)/300 for λ in nm, choose
400 and 565 nm. The weakest distance is 11.9195. Choosing 510 and
810 nm under a zero-bias assumption gives about 2.0251 after bias.

各探针给定一个带符号读数系数，同一候选解释共享一个 [−1,1] 内的
未知因子。不同解释可用不同值。按合成仪器读数规划，不裁剪偏移后
读数，也不修改物理反射率。独立最小二乘复算发现忽略偏差有 12/16
组损失。零距离附近须考虑数值误差，不据此推断真实仪器精度。

## Transfer the fitted offset / 留出时沿用拟合偏差

Set top-level observation_bias with order and coefficients as above,
listing each observation once, including holdouts. The bias coefficient
is in reading units before sigma scaling. It may differ across channels.
One unknown factor in [−1,1] is shared across all observations. Use
correlations separately within each split as usual. There is no
automatic link to a future probe_plan.shared_bias.

For each candidate, scores[].bias.fit_best minimizes fit_chi2, using
zero if the profile is flat. residuals[].predicted and z remain raw.
For retained candidates bias.compatible gives the interval with
training score at most the best overall training score plus delta_chi2.
The endpoints use numerical bisection, without outward rounding.
The holdout_chi2 field uses the training optimum unchanged. If held
data exist, bias.holdout also reports the smallest and largest joint
held scores (min, max) over the compatible interval and the factor
best giving the minimum. These are sensitivity checks. Neither held
score changes selection or narrows the training interval.

Run `node tests/calibrate.cjs` and `python examples/probe_transfer.py`
after installation with NumPy and SciPy. The
[registered synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233327031)
uses the two bias profiles above, no random draw and delta_chi2=4.
Independent Airy values, dense solves and scalar roots agree within
6.51e−10. All 120 training cases retain the true film and factor.
The joint held minimum stays ≤4 in all unchanged cases. A +.25 factor
shift raises the true candidate's minimum above 4 in only 40/120.
At starting factor 1 the challenge extends outside the assumed range.

| Fit wavelengths nm | Unique film / 40 | Truth lost ignoring bias / 40 | Shift detected / 40 |
|---|---|---|---|
| 510, 810 | 38 | 5 | 24 |
| 400, 565 | 40 | 0 | 8 |
| 600 | 0 | 0 | 8 |

训练与留出共用一个有界偏差因子。compatible 仅由训练分数决定。
留出同时报告沿用训练最优值的分数及整个相容区间上的联合极值。
400、565 nm 可区分本组合成膜厚，但留出漂移仅检出 8/40。
强分离度不能保证识别仪器漂移。这些离散结果没有给出统计检出率。

## Separate drift from film identity / 区分仪器漂移和膜厚

Run `python examples/probe_drift_plan.py > drift.jsonl` with NumPy,
SciPy and Node. To replay any request field alone, send that JSON
object to `python -m os_photonics.drift_plan` or call compare with
its keyword arguments (NumPy only).

Supply one prediction row per film, training columns first, their
count in training, an additive coefficient per column, a symmetric
positive definite covariance in squared reading units, nonzero shifts,
a noise radius in whitened units and a numerical margin tolerance.
In each explanation a single initial bias factor ranges over [−1,1].
For training compare different films with no shift. For drift use all
columns and compare a shifted first explanation against a stable
second one, including the same film. Add the specified shift to
the initial factor only on held readings, without clipping.

Project the difference of the predictions onto the common bias
direction in the whitened coordinates. Clip the optimal difference
of initial factors to [−2,2] and split it equally between the two
explanations. Two radius-r balls intersect if their centers are at
most 2r apart. The returned midpoint in reading units realizes the
overlap when the margin is negative. Margins within tolerance are
unresolved. The score is the lesser of the two closest distances.
This deterministic design test uses a common error metric. It does
not apply the separate training and holdout score limits above.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233391442).
Choose two of 400, 510, 565, 600 and 810 nm. Use the same three
held wavelengths as above. The two correlation blocks have AR(1)
coefficients .8 and −.6. Verify all 1520 pairs against independent
Airy predictions, eigenvector whitening and two-factor least squares.
The largest distance or doubled midpoint radius error is 8.53e−14.

| Bias | Absolute shift | Designs separating both at radius 1 | Best score | Score choosing only by training |
|---|---|---|---|---|
| flat | .25 | 0/10 | 1.2431 | 1.2431 |
| flat | .50 | 9/10 | 2.4862 | 2.4862 |
| linear | .25 | 4/10 | 3.0845 | 2.4850 |
| linear | .50 | 5/10 | 6.1690 | 4.9699 |

线性偏差下，联合评分选 565、810 nm，只按训练选 400、565 nm。
平坦偏差两档各有九个并列最优组合。较小漂移在半径 1 时无一组合
可同时区分膜厚与漂移。返回最近两套解释的因子和中点，便于独立
复算。这里的范数半径是给定假设，不是随机置信水平。

## Two bias modes and continuous direction / 双模式连续漂移

Use `drift_direction.compare` with the same arguments as drift_plan
except that coefficients has two columns and shift is one positive
Euclidean length. Each initial factor vector lies in [−1,1]². Add
the drift to the first explanation on held rows only, without clipping.
The covariance applies to the whole observation vector.

Whiten by the lower Cholesky factor. For different films, minimize
training distance over the initial difference square [−2,2]² by
least squares on each face including the interior. Separation in
the training marginal suffices to separate these films jointly.
For the same film, project the whitened held change matrix off the
span of the whitened initial coefficients. Its least singular value
times shift bounds the distance below for every direction. At a
minimizing direction solve the bounded difference problem to obtain
an upper bound. The two initial factors are first_factor and its
negative. The drift midpoint uses the first film. If the bounds
straddle twice the noise radius within tolerance, the drift test
alone is inconclusive. Status overlap requires a pair that fails
one of the design objectives by more than tolerance.

Run `python examples/probe_direction.py` with NumPy, SciPy and Node.
The synthetic example above now allows both flat and linear terms.
At drift length .25 none of the 26 training sets separates both
objectives, even using all five wavelengths. At .5, choosing 2, 3,
4 or 5 wavelengths gives 1/10, 9/10, 5/5 and 1/1 respectively.
The counts persist on reordering held acquisitions to 900, 460,
720 nm while retaining correlations by acquisition index. The scores
change. Airy, independent least squares and midpoint checks differ
by less than 2.6×10⁻¹³. A 4096-direction scan checks the projected
lower bound. It does not replace the continuous calculation.

初始偏差允许平坦和线性两分量同时变化。漂移方向任意、长度固定。
先在白化空间去掉初始分量，再以最小奇异值界定所有漂移方向。
候选方向另算可行因子和中点。长度 .25 时五个训练波长全用仍有
相交见证，长度 .5 时三个训练波长有九种组合可同时判别。留出
换序保持按采集次序的相关性。无生产测量或统计检出率结论。

## Repeated calibration blocks / 重复采集

Use drift_direction.repeated for two independent stages with separate
repeat counts and shared fractions. Within a stage every acquisition
has covariance C, and distinct repeats have cross covariance ρ C.
Their mean has covariance [ρ+(1−ρ)/N] C. Identical repeated center
differences lie entirely in the mean subspace, giving the same
whitened distances as the full design for ρ < 1. Repeating an
identical common error at ρ = 1 gives no extra information.
The deterministic joint radius stays fixed in this comparison.

Run `python examples/probe_repeats.py`. Choose training triples or all
five wavelengths and 1, 2, 4, 8 or 16 repeats separately for each
stage at drift length .25. Among designs that separate, minimize
exposures then maximize the smaller distance. Freeze before changing
the held sequence. All 1650 full versus compressed tests agree
within 6×10⁻¹⁴.

| Common fraction | Separated of 275 | Frozen exposures | Held reorder score |
|---|---:|---:|---:|
| 0 | 153 | 18 | 2.29468 |
| .2 | 87 | 26 | 2.01204 |
| .5 | 0 | none | — |

The 18-exposure plan trains at 400, 510, 810 nm. The 26-exposure
plan uses all five. Both repeat training four times and validation
twice. Assuming independence would incorrectly declare separation
for 66 designs at .2 and 153 at .5 in the original order.

每阶段内部允许重复间共用误差，两个阶段互相独立。按曝光次数最少、
再按距离最大选取，换序前冻结。共同占比 .2 时需 26 次曝光，
忽略相关性会把 66 项误判为可分。占比 .5 时，所试设计无一达标。

## Can more repetitions help? / 重复采集的极限

drift_direction.equal_budget takes the one-repeat compare report,
a common shared fraction and the same radius and tolerance. At equal
repeat count N the distances scale by 1/√(ρ+(1−ρ)/N). The formula
gives a sufficient integer count. Report a minimum only when the
preceding count has an overlap witness or one repeat suffices.
If the upper bound is below the threshold even with covariance
ρ C, arbitrary repeats of either block cannot separate the design.
Any finite allocation adds a positive semidefinite covariance to
that floor. This argument requires the same fixed noise radius.

Run `python examples/probe_order.py`. All 1080 synthetic combinations
of ordered triples or five training wavelengths and six held orders
still overlap at the .5 floor. The largest single-repeat upper
distance is 1.34556, below √2. The earlier 18-exposure independent
plan transfers to all six held sequences. The 26-exposure plan at
.2 only transfers to four. Both sequences with 900 nm in the middle
fail. A successful check of one alternate order did not establish
transfer to arbitrary acquisition schedules.

共同占比 .5 时，所有 1080 种次序在无限次重复极限仍有重叠，
单靠增加次数无法解决。占比 .2 的 26 次曝光方案只通过四种
验证顺序，900 nm 放在中间的两种都失败。这些结论依赖固定的
噪声半径和跨次相关模型。

### Adding a stable reference / 加入稳定参考片

Run `python examples/probe_standards.py`. Use all five training
wavelengths in ascending order and require separation for every
held ordering. In both stages append readings of a synthetic
reflectance 0.5 flat at one or two of the training wavelengths.
Its readings have independent 0.01 noise scales across wavelengths,
independent of the sample, with the same .5 shared fraction across
repeats. They see the same additive instrument factors as the sample.

Compare an exact reference with using only its held minus training
differences. The latter cancels a fixed reference error (checked at
±.005) and also discards reference information on the initial bias.
Use drift_coefficients in drift_direction.compare to specify a
different sensitivity to drift than to initial bias. The difference
row has zero initial sensitivity, the original shift sensitivity,
and double the one-stage variance. It enters only the drift test.

Both designs choose 400 and 600 nm by minimum total readings then
largest worst-order distance. Two repeats of 12 readings suffice.
The worst single-repeat distance is 1.88616 for exact levels and
1.83150 with differences. At 810 nm alone even unlimited repeats
cannot resolve all orders. Reference changes between stages are
not covered.

两阶段分别加入同一基准平片的读数。绝对水平准确或只用阶段差值，
两种条件均选 400 与 600 nm，共 24 项读数。差分消去基准自身的
固定偏差，方差增至两倍。尚未包含平片本身的时变漂移。

### When the flat changes / 基准随时间变化

Run `python examples/probe_reference_change.py`. The two final rows
in reference_change.bound must be independent reference differences
with no initial bias term. Each explanation admits separate changes
of up to reference_error in reflectance at each standard wavelength.
Use the two standards at 400 and 600 nm plus sample channels as in
the preceding design (24 total). The initial film separation remains
above two. Only the same-film drift objective needs further checking.

For each sampled drift direction project out unbounded initial bias
and clip each difference of reference changes to ±2 times the bound.
These optimizations decouple because the reference rows form their
own diagonal block. Subtract the largest projected displacement over
a half grid step using the operator norm times the maximum chord
length. Distance to the fixed error set is 1-Lipschitz, giving a
lower bound for all directions. Return a feasible upper bound by
clipping initial factor differences to their allowed square. Negate
both first_factor and first_reference for the stable explanation.

At 4096 directions all six orders separate for error limits zero
and .0005. At .001, .002 and .005 all six have overlap witnesses.
The independent bounded least-squares check replays the chosen
direction and the common midpoint. No distribution of flat changes
has been inferred.

两个标准对应的反射率变化可各自独立，初始固定误差已由差分消去。
每个解释都允许 ±.0005 时六种次序均可分离。放宽至 ±.001
时六种次序均有重叠见证。角度下界覆盖连续方向，未含严格舍入。

### Reference stability thresholds / 参考稳定性临界值

Set support=True in reference_change.bound for tighter lower bounds.
Project the whitened difference on the normalized least residual at
the panel center. Remove the initial factor space and subtract the
support of the two allowed reference changes in this direction. Over
a panel the remaining sinusoid has its minimum at an endpoint or an
interior negative stationary value. Take the stronger of the resulting
global bound and the chord bound. The angular_error field still
reports the original chord allowance.

Run `python examples/probe_reference_floor.py`. At 8192 panels the
largest bracket width is below 8.75×10⁻⁹. The rounded-out intervals
below contain the numerical brackets. Each lower end separates,
and the upper side has two admissible explanations whose midpoint
lies inside both noise balls. Reversal of the held sequence preserves
the AR covariance and the threshold.

| Middle held wavelength (nm) | Reference change per explanation |
|---|---|
| 460 | 0.000886840–0.000886849 |
| 720 | 0.000904464–0.000904474 |
| 900 | 0.000757949–0.000757958 |

Six 4096-panel brackets overlap their finer counterparts. The chord
test alone does not show separation at the tighter lower endpoints.
This is a numerical stability requirement under the assumed
covariance, without directed rounding or experimental validation.

对角度面板内的投影取解析下界。8192 段下六种次序均取得小于
8.75×10⁻⁹ 的临界区间宽度。若采集次序无法保证，应使用其中
最严格的一档。上界一侧通过两套解释的共同中点检查。

## Fitting acquired readings / 读数反演

Use `python -m os_photonics.drift_read` on JSON or call solve with
the same keys. Supply source, kind (synthetic or measured), candidate
predictions in rows, observed vector, covariance, two columns of
coefficients for initial bias and two of drift_coefficients for held
changes. Put zeros on training rows of the latter. reference_changes
has one column per additive error mode, already scaled to its maximum
magnitude. Use an empty row for each reading when no modes apply.
Supply the joint whitened radius and a smaller numerical tolerance.
Use consistent dimensionless readings and covariance in their squared
units. Save the input with the candidate film recipes and acquisition
order. NumPy and SciPy are required.

Each initial and reference factor is in [−1,1]. Fit stable and free
drift separately for each film. The free fit allows any two real
drift coefficients. Orthogonally project out those directions, then
solve bounded least squares. Replayed parameters give an upper bound.
Projecting onto the residual direction and subtracting the support
of the bounded error box gives a lower bound. A compatible stable
fit gives stable_possible. drift_required needs all stable models
excluded and a compatible free fit. Incompatible excludes even free
fits. Near-boundary cases can remain unresolved.

Run `python examples/probe_read.py`. With whitened noise norm .99
and opposite .0005 reference changes, the 24 stable trials still
allow stability. All 192 shifted trials require drift. The true film
remains compatible under free drift throughout. Incorrectly locking
both references happens to give the same classifications here.
Separate trust-region least squares and witness replay agree within
2.6×10⁻¹³. This random direction test is not worst-case coverage.

每个候选膜分别检验稳定与自由漂移。给出重放参数的距离上界和
残差投影下界。所有稳定解释都排除且自由解释相容才报告需要漂移。
锁死基准变化在这批随机噪声下未改变判断，不能推广到所有误差方向。

### Directional noise challenge / 定向误差复核

Run `python examples/probe_read_direction.py`. Keep the original
.99 noise norm but align it with the whitened reference changes or
their component orthogonal to both initial bias and drift. Test
both signs. Permitting the true reference changes keeps stability
possible in all 96 stable cases and requires drift in all 768
shifted ones. The locked-reference analysis gives 24 false drift
calls on the aligned positive cases. With positive orthogonal noise
it rejects all explanations on 216 trials, including 24 stable ones.
Both negative controls retain the original classifications.
These are constructed directions, not occurrence rates.

噪声范数不变。正向对齐时锁死基准误差导致 24 个稳定样本误报漂移，
正交余量方向则导致 216 项不相容，包含另 24 个稳定样本。
两组反向对照没有这些错误。不能按此推断真实发生率。

Use `python -I -m os_photonics --python-example drift_read` for the
first aligned case, recomputed with the Airy formula for 150, 300,
450 and 600 nm films. The first row generated the observations.
The last two channels are reference differences. Replace
reference_changes by ten empty rows to reproduce the false
drift_required outcome. Input reflectance is dimensionless.
Do not make this substitution when a flat may have changed.

安装示例用 Airy 公式再现首个稳定样本。最后两项为参考片差值。
把 reference_changes 改成十个空行可复现错误漂移结论。

### Use the complete product / 直接使用成品

To compare a mapped witness with each candidate's actual finished part,
give the part a separate mapping such as
`{"id":"part","source":"complete deposited plate","use_product":true}`.
This also applies to follow-up probes. It preserves each candidate's
incident medium, both coatings, substrate, exit and coherence with no
mapping overrides. Sample coherence still takes precedence.

见证片按步骤映射时，可按上述格式把成品指向每个候选本身，保留各自的双面膜、
入射和出射介质、基板及相干条件。成品映射不允许另设膜系参数，样本相干度
仍优先。探针也适用。见[文件工作流](coating_batch.md)。

For local product checks supply [site_map](coating_batch.md) and set
site on use_product mappings. Explicit process limits then cover all
sites. 按测点校验时用 site_map 和 site，工艺筛选也检查各测点。
