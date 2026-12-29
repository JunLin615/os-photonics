# Independent port validation / 端口独立校验

```js
const portfit = require('./os_photonics/portfit.cjs');
const z = [0,0], a = [1,0], b = [0,1];
const result = portfit({
  wavelength_nm:1000, channels:['L','R'], source:'synthetic',
  reference_planes_nm:[0,1000],
  trials:[{id:'a',incident:[a,z],outgoing:[z,a],sigma:0.1},
          {id:'b',incident:[z,a],outgoing:[a,z],sigma:0.2}],
  holdout:[{id:'c',incident:[a,b],outgoing:[b,a],sigma:0.3}]
});
console.log(result.rank,result.validation[0]);
```

This synthetic through connection has rank 2 and zero held-out error.
The prediction RMS uncertainty per output is √0.05 and the comparison
RMS uncertainty is √0.14 in √(W/m). Run `node tests/portfit.cjs`
for unequal weights, leakage isolation, weak drive and rank tests.

合成直通算例的秩为 2，留出误差为零。每个出射通道的预测均方根不确定度为
√0.05，计入留出观测后为 √0.14，单位均为 √(W/m)。上述测试可复核不等权重、
留出数据隔离、弱激励与秩不足情形。

## Contract / 输入约定

Use [multiport](multiport.md) complex power waves at one vacuum wavelength,
with distinct channels and ordered reference_planes_nm. Use exp(−iωt),
inward incident and outward outgoing amplitudes [real, imaginary].
Each squared modulus gives W/m. Keep the calibration and dataset
identifier in source. Transform inconsistent planes before fitting.

Supply nonempty trials for fitting and separate holdout observations.
Every row requires a distinct string id. Exact duplicates of a training
excitation in holdout are rejected. Repeated drives within trials are
allowed. Distinct labels cannot establish independent acquisition.
Separate correlated replicates and calibration runs by experiment.

沿用 [multiport](multiport.md) 单一真空波长的复功率波约定，提供互异通道名和
按通道排列的参考面坐标 reference_planes_nm。取 exp(−iωt)，incident 向内，
outgoing 向外，复振幅为 [实部,虚部]，模平方单位 W/m。source 标明数据集与校准
来源，参考面不同须先变换至一致。

拟合 trials 和留出 holdout 均须非空，各行使用互异字符串 id。允许拟合内部重复
激励，但拒绝留出与拟合使用完全相同的激励。标签互异无法保证采集独立性，
应按实验分开相关重复样本和校准记录。

## Identifiability / 可辨识性

With launches stacked as rows, Y ≈ X Sᵀ. Column-pivoted, twice
orthogonalized QR estimates weighted X rank. A remaining column norm
at most rank_tolerance (default 1e−12) times the original largest norm
is unresolved. pivot_channels gives the selected column coordinates.
At full rank the existing multiport solver supplies S, weighted design
condition_number and fit diagnostics including reciprocity and passivity.
The output S and plane metadata can be passed to [portdata](portdata.md).

For a new row x, solve cᵀ R = x in pivot order using the leading triangular
block. relative_defect is the remaining coordinate residual norm divided
by ‖x‖. Outside the numerical span, predictions are null. Otherwise
cᵀ Qᴴ Y predicts the observation even at partial rank. In this case no
unique full S, finite full condition number or global passivity conclusion
is reported. The numerical rank choice can discard real but weakly driven
directions. Compare rank tolerances against calibration precision.

按行排列激励，满足 Y ≈ X Sᵀ。带列主元和二次正交化的 QR 判断加权设计矩阵的秩，
当剩余列范数不超过原最大列范数乘 rank_tolerance（默认 1e−12）时停止。
pivot_channels 给出选定坐标。满秩时复用 multiport 求解 S、加权条件数、互易性
及无源性等诊断。输出矩阵和参考面可继续用于 [portdata](portdata.md)。

对新激励 x 按列主元次序解三角方程 cᵀ R = x，relative_defect 表示剩余坐标残差
范数与 ‖x‖ 之比。超过秩容差时不预测。即使秩不足，在数值可辨识范围内仍能用
cᵀ Qᴴ Y 预测。此时完整 S、有限全局条件数和全局无源性无法确定。阈值可能舍弃
真实但过弱的激励方向，应对照校准精度调整。

## Noise model / 误差模型

Either omit sigma on all rows for ordinary least squares with unknown
uncertainty, or supply every row's positive complex output RMS noise
√E|ε|² in √(W/m). Assume exact excitations and independent zero-mean
output errors with equal variance across channels within each trial.
Fit rows X and Y are multiplied by σmin/σrow. Thus fit residuals refer
to scaled trials. Prediction noise is σmin ‖c‖ per output. column_sigma
gives this for each unit-channel drive, hence the dimensionless RMS
uncertainty of each fitted entry in that column. These marginal values
do not supply joint covariance.

validation reports prediction minus observation, its RMS over output
channels, and comparison_sigma combining prediction and held-out noise
in quadrature. rms_over_sigma is a scale diagnostic. heldout_rms includes
only scored_count predictable rows, equally weighted, and is null if none
qualify. No confidence level or correction for systematic bias is implied.

所有行均省略 sigma 时执行普通最小二乘，不推断不确定度。若使用，则每行提供正的
复出射噪声均方根 √E|ε|²，单位 √(W/m)。假定入射已知，输出误差相互独立、零均值，
同一激励下各通道方差相同。拟合输入输出按 σmin/σrow 缩放，fit 内部残差对应
缩放后的数据。每个输出预测的噪声均方根为 σmin ‖c‖。column_sigma 给出各列拟合
元素的无量纲边际均方根不确定度，未提供联合协方差。

validation 返回预测减观测、按输出通道计算的均方根及预测与观测噪声平方和开方
后的 comparison_sigma。rms_over_sigma 用于比较误差尺度。heldout_rms 仅等权
汇总可预测的 scored_count 行，若无则为空。结果不提供置信水平，也不校正系统偏差。
