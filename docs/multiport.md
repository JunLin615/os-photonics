# Multiport identification / 多端口散射矩阵辨识

```js
const multiport = require('./os_photonics/multiport.cjs');
const result = multiport({
  wavelength_nm:1000, channels:['left:TE0','right:TE0'], source:'synthetic',
  trials:[
    {incident:[[1,0],[0,0]],outgoing:[[0,0],[1,0]]},
    {incident:[[0,0],[1,0]],outgoing:[[1,0],[0,0]]}
  ]
});
console.log(result.S);
```

This synthetic through connection swaps the two channels. Run
`node tests/multiport.cjs` to reproduce the complex three-channel
cycle, coherent gain, noisy data and rank tests.

合成直通算例交换两个通道。运行上述测试可复核三通道复数循环传输、
相干增益、含噪声输入数据及矩阵秩的检查。

## Data contract / 数据约定

At one positive vacuum wavelength in nm, provide 1–32 distinct
channel labels and the source of the trials. List each spatial mode,
polarization and port separately. Record the geometry and phase planes
with the source. Use exp(−iωt), inward waves for incident and outward
waves for outgoing. A complex [real, imaginary] pair has squared modulus
in W/m per invariant width. Use orthogonal, unit-power propagating modes,
as in [slab projection](modes.md). For reciprocity use time-reversed
incoming and outgoing bases at coincident reference planes with
consistent phases. Keep the same channel order for every trial.
Power-only data cannot recover complex scattering amplitudes.

所有工况共用一个真空波长（nm）。提供 1 到 32 个互异通道名及数据来源，
分别标明位置、端口、模式和偏振，随来源记录几何与相位参考面。
时间因子为 exp(−iωt)，incident 指向器件，outgoing 离开器件。
每个 [实部,虚部] 的模平方为单位宽度功率 W/m。使用正交、单位功率的
传播模，参见[平板模式投影](modes.md)。互易检查要求在同一参考面采用
相互时间反演、相位一致的入射与出射基。各次激励的通道顺序须一致。
仅有功率数据无法反求复振幅。

## Fit and validation / 拟合与验证

Each trial supplies a column pair x,y satisfying y ≈ Sx. The output
matrix has outgoing rows and incident columns. For N channels provide
at least N linearly independent excitations. Extra trials enter the
same unweighted least-squares fit. The implementation stacks trials
as rows, represents complex arithmetic by real blocks and applies
one-sided Jacobi rotations to obtain singular values and vectors.
The ratio of largest to smallest excitation singular value gives
condition_number. A smallest-to-largest ratio ≤ rank_floor
(2 × trial count × machine epsilon) raises an error. Large condition
numbers amplify noise even if residuals are small.

residuals_W_m gives ‖Sx−y‖² per trial. residual_W_m sums these values.
relative_residual is the square root of that sum divided by total
observed output power under the same square root, or null for zero
output. Hold out independent trials to assess prediction error.
No noise model, passivity constraint or reciprocity constraint is
applied during fitting.

每次实验或计算提供一对列向量 x、y，满足 y ≈ Sx，矩阵行对应出射，
列对应入射。N 个通道至少需要 N 个线性无关激励。额外工况等权参与
最小二乘拟合。内部按行排列工况，将复矩阵写成实分块矩阵，用单边
雅可比旋转计算奇异值与奇异向量。condition_number 为激励矩阵最大与
最小奇异值之比。其倒数不超过 rank_floor（两倍工况数乘机器精度）
时报错。即使残差很小，大条件数仍可能放大噪声。

residuals_W_m 记录各次 ‖Sx−y‖²，residual_W_m 为总和。将总和除以
观测出射总功率再开方即为 relative_residual，出射为零时返回空值。
应预留独立工况检验预测误差。拟合不加入噪声模型、无源性或互易性约束。

## Physical checks / 物理检查

The extreme squared singular values of S give max_power_gain and
min_power_gain over all coherent superpositions. worst_incident is
one unit-power maximizing vector. passive compares maximum gain with
1 + tolerance. unitarity_error is ‖S†S−I‖₂ and reciprocity_error
is max |Sij−Sji|. unitary and reciprocal compare those errors with
tolerance (default 1e−10). These checks describe only the fitted
channels at the supplied frequency. Missing power can include
unobserved ports and radiation. It does not uniquely imply absorption.

S 的最大、最小奇异值的平方给出所有相干叠加下的功率增益上下限。
worst_incident 给出一组达到最大增益的单位功率输入。无源检查要求
最大增益不超过 1 加容差。幺正误差为 ‖S†S−I‖₂，互易误差为
max |Sij−Sji|，分别与 tolerance 比较，默认 1e−10。结论限于当前
频率和拟合通道。功率差可能含未观测端口或辐射，无法据此唯一确定吸收。
