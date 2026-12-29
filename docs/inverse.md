# Joint index and thickness fit · 折射率与膜厚联合反演

Run `node tests/inverse.cjs` from the checkout for a synthetic joint
R/T fit, a nonunique film, and an analytic sensitivity check.
The example below demonstrates ambiguity without a forward simulator.
在仓库根目录执行上述测试可复算合成 R/T 联合拟合、膜厚多解和灵敏度
解析对照。以下例子直接使用解析反射率。

```js
const inverse = require('./os_photonics/inverse.cjs');
function row(id,wavelength_nm,split) {
  return {id,split,source:'analytic',kind:'synthetic',specimen:'A',
    instrument:'ideal',quantity:'R',value:0,sigma:0.005,
    samples:[{wavelength_nm,angle_deg:0,polarization:'s',weight:1}]};
}
const check = row('short',400,'holdout');
const result = inverse({
  stack:{substrate_n:1,layers:[{}]}, layer:0,
  grid:{n:[1.8,2,2.2],k:[0,0.1],thickness_nm:[125,150,175,275,300,325]},
  observations:[row('long',600,'fit'),check], probes:[check],
  delta_chi2:1e-12, refinement_steps:0
});
console.log(result.retained,result.conditioning);
```

In air, n=2 and k=0 give zero reflection at 600 nm for both 150 and
300 nm thickness. At 400 nm the predictions are 0.36 and 0. Retain
both despite their very different holdout residuals.

## Model and search

Use a [film stack](../README.md) and zero-based layer index. The selected
layer's optical constants and thickness are replaced at every evaluation.
Use n+ik for exp(−iωt), n>0 and k≥0, with thickness and vacuum wavelength
in nm. All wavelengths use the same fitted n,k. Restrict the spectral
interval to where this approximation is justified. Use [calibrate](calibrate.md)
for discrete alternatives with different dispersion laws.

Supply strictly increasing arrays for grid.n, grid.k, grid.thickness_nm.
Their endpoints bound the continuous search. A single value fixes an axis.
Observations, instrument weights, process limits, separate correlation
matrices, probes and delta_chi2 follow calibrate. Use the same specimen
and model throughout. Provide independent holdout data when available.
Without them holdout_chi2 is null. Keep raw provenance, uncertainties,
model assumptions and all settings for reproduction.

1. Evaluate the Cartesian product using fit rows only. rejected_grid
   lists initial points excluded by process labels or thickness limits.
2. From the best starts points (default 3), try all combinations of
   positive, negative and zero offsets on the three axes. Start at half
   the larger adjacent grid spacing on each axis, clip to the grid and
   process bounds, move on strict improvement, then halve the steps.
   refinement_steps defaults to 4. Zero gives a grid-only search.
3. Keep every evaluated compatible point within delta_chi2 of the best
   fit score. Only then evaluate holdouts and probe ranges. traces show
   accepted search paths. evaluated counts unique scored hypotheses,
   excluding sensitivity probes. ranges describe a finite retained set,
   with no implied confidence level. Check other grid spacings, ranges
   and starts for missed basins.

## Conditioning

At the best fit, vary each free parameter by 10⁻⁵ of its allowed span,
clipping to bounds, and divide prediction differences by the actual
scaled step. Divide each fit row by sigma and whiten using its supplied
correlation matrix. The singular values describe changes in standardized
predictions per unit **fractional span**. weakest_direction has coordinates
in axes order. Its sign is arbitrary. rank counts singular values above
10⁻⁸ of the largest. condition_number is null when rank deficient or
all axes are fixed. Check on_boundary before interpreting a one-sided
sensitivity. Absolute singular values matter even with a modest ratio.
Numerical derivatives can mislead near flat extrema and cannot detect
distant aliases. No uncertainty intervals, global optimum or uniqueness
are guaranteed.

## 模型、搜索与结果

选中 layer 指定的零起始膜层。每次计算替换该层的 n、k 和厚度。取
exp(−iωt)，复折射率 n+ik，要求 n>0、k≥0，膜厚与真空波长单位 nm。
拟合参数在整个光谱范围内为常数，请先核对该近似是否合理。若材料
色散不可忽略，可用 calibrate 比较给定的色散模型。

三条网格轴均严格递增，端点限定搜索范围，单值即固定该参数。沿用
calibrate 的观测、仪器权重、分组相关矩阵、工艺约束、探针和分数容差。
只用 fit 行枚举笛卡尔积。按拟合分数从最优的 starts 个点出发，默认
3 个。各轴初始步长取相邻较大间距的一半，组合尝试正、负、零位移，
限制在网格和工艺边界内。仅接受分数降低的点，每轮步长减半。默认
细化 4 轮，设为零则只比较网格。保留与最低分差不超过 delta_chi2
的全部已评估可行点，然后才计算留出误差与探针预测范围。

本例 600 nm 下 150 和 300 nm 膜厚均无反射，400 nm 下反射率分别为
0.36 和 0。留出观测不参与筛选。请自行保证观测独立性并保存原始
来源、仪器条件及不确定度。没有留出数据时对应分数为空。

局部条件数使用每轴可行跨度的 10⁻⁵ 作扰动，在边界截断，按实际归一化
步长差分。按标准差和相关矩阵白化灵敏度，再求奇异值。最弱方向按
axes 顺序，以各轴跨度为单位。数值秩阈值为最大奇异值的 10⁻⁸。秩亏
或参数全固定时条件数为空。请同时检查绝对奇异值、边界和远处多解，
调整网格与起点复算。保留范围不代表统计置信区间，也不保证全局最优。
