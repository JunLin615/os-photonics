# Complex two-port response tables / 双端口复响应表

```js
const network = require('./os_photonics/network.cjs');
function vacuum(wavelength_nm) {
  const p = 2*Math.PI*3000/wavelength_nm;
  const t = [Math.cos(p),Math.sin(p)], z = [0,0];
  return {wavelength_nm,S:[[z,t],[t,z]]};
}
const table = {
  source:'synthetic 3 um vacuum path', kind:'synthetic',
  channels:['left:TE0','right:TE0'], reference_planes_nm:[0,3000],
  samples:[vacuum(500),vacuum(600)], holdout:[vacuum(541)],
  wavelengths_nm:[550]
};
console.log(network(table).heldout_rms_complex);
console.log(network({...table,reference_delays_fs:[0,3000/299.792458]}).heldout_rms_complex);
```

The endpoint phases agree after one hidden turn. The held-out complex
RMS error exceeds 1 without compensation and falls below 1e−11 using
the known vacuum delay. Run `node tests/network.cjs` for this synthetic
test and additional passivity, interpolation and coverage checks.

合成真空光程的两端相位相差一整圈，复数采样值几乎相同。未经补偿的留出复振幅
均方根误差大于 1，采用已知真空延迟后小于 1e−11。上述测试另含无源性、
插值和覆盖范围检查。

## Input / 输入

Use [power-normalized ports](ports.md) at exp(−iωt). S rows are outgoing
waves and columns are incident waves, ordered left then right. Entries
are [real, imaginary]. Supply distinct channel labels including mode and
polarization, signed z reference planes in nm, source identifying the
dataset and calibration, and kind measured, calculated, fitted or synthetic.
All rows must share the same basis, calibration, geometry, ordering and
phase reference. Repeated metadata must match. Power-only spectra cannot
supply complex entries.

Supply at least two strictly increasing samples in vacuum nm. Optional
holdout rows use the same schema and disjoint wavelengths. They never
set interpolant parameters. Out-of-domain predictions and holdouts
raise an error. Keep the raw table with the predictions. Only original
knots have exact=true. Interpolated results derived from measured inputs
are model predictions.

采用[功率归一化端口](ports.md)，时间因子 exp(−iωt)。矩阵行是出射端，
列是入射端，均先左后右，元素为 [实部,虚部]。提供区分模式和偏振的通道名、
相位参考面的 z 坐标（nm）、记录数据集及校准信息的 source，以及数据类别
kind，取 measured、calculated、fitted 或 synthetic。所有行共用相同的基、
校准、几何、排序和相位参考。行内重复元数据必须一致。仅有功率谱无法填充复矩阵。

samples 至少含两个严格递增的真空波长点。可选 holdout 采用相同格式，
波长与拟合点互斥，不参与插值。预测及留出点均禁止外推。保存原始表和预测结果。
exact=true 仅对应原始节点。使用实测输入得到的插值仍属于模型预测。

## Interpolation and uncertainty / 插值与不确定性

Optional reference_delays_fs are known one-way delays at each port
(default zero). Before interpolation, remove exp(iω(τi+τj)) from Sij,
then restore it at the requested wavelength. Plane coordinates alone
do not establish optical delay. The compensated Cartesian entries use
C¹ cubic Hermite curves in wavelength with local quadratic interior
slopes and endpoint secants. Two samples give a straight line.

principal_step_rad is the compensated wrapped phase change. Below
phase_floor (default 1e−12) phase is unavailable. A step at or above
phase_limit_rad (default π/2) is flagged. Smaller steps still permit
missed turns. half_turn_delay_fs gives the residual constant delay
producing π between adjacent frequencies. Check denser samples and
independent delay information, especially near resonances or zeros.

可选 reference_delays_fs 为各端已知单程延迟，默认零。先从 Sij 撤去
exp(iω(τi+τj))，插值后再恢复。参考面坐标不足以确定光学延迟。
对补偿后的实部和虚部按波长作一阶连续的三次 Hermite 插值，
内部节点采用局部二次曲线斜率，端点采用割线。仅两点时为线性插值。

principal_step_rad 为补偿后的包裹相位差。振幅低于 phase_floor（默认 1e−12）
时不报告相位。步长达到 phase_limit_rad（默认 π/2）时提示风险。
较小步长也可能漏掉整圈。half_turn_delay_fs 给出相邻频率间导致 π 相差的
剩余常延迟。谐振或零点附近需加密采样并独立检查延迟依据。

## Checks / 核验

For each interval, the cubic is a convex combination of four Bézier
control matrices. Their largest squared spectral norm bounds power gain
because the spectral norm is convex and delay restoration preserves it.
A bound ≤ 1 + tolerance certifies the interpolant within that tolerance,
subject to floating point error. An inconclusive bound alone does not
prove gain. Inspect midpoint_check and predictions. No passive correction
is applied. These checks cannot establish causality or true device behavior.

validation reports absolute complex distance, signed predicted-minus-observed
power difference and wrapped phase difference per entry. RMS values average
squared complex distances equally over entries and then wavelengths.
heldout_rms_complex is null without validation samples. It does not quantify
instrument uncertainty.

每个区间的三次曲线均为四个 Bézier 控制矩阵的凸组合。谱范数是凸函数，
延迟恢复保持谱范数，因此控制矩阵最大谱范数的平方给出功率增益上界。
上界不超过 1 加容差时，浮点误差范围内可确认插值无源。上界过大时不能单凭
这一点断言有增益，应另查中点及请求点。程序不强制修正无源性，也不验证因果性
或器件真实响应。

validation 逐元素报告复数距离、预测减观测的功率差及包裹相位差。
均方根误差对矩阵元素和波长等权计算。没有留出点时 heldout_rms_complex
为空。该误差不包含仪器不确定度评估。

## Optional external feedback / 可选外部反馈

For a known coherent return path append this field to the input.

```json
{"feedback":{"source":"synthetic phase-matched return","return_matrix":[[[1,0],[0,0]],[[0,0],[0,0]]],"drive":[[1,0],[0,0]]}}
```

The return matrix F maps outgoing b to incident a in the same channel order
and at the original reference planes. The imposed drive d has units √W.
Both are constant over the requested wavelengths. Solve b = S a,
a = d + F b by partial pivoting on A = I − FS after restoring delays.
No internal states can be inferred from S alone. This steady-state calculation
does not certify dynamical stability, realizability of the drive or passivity of F.

外部返回矩阵 F 把出射 b 映射回入射 a，通道次序和原始参考面须与输入表一致。
外加驱动 d 的单位为 √W。F 与 d 在所求波长间保持不变。恢复参考面延迟后，
对 A = I − FS 选主元求解 b = S a、a = d + F b。仅凭 S 无法推断器件内部状态。
稳态结果不保证动态稳定、驱动可实现或 F 无源。

- `predictions[].feedback` reports A's singular values, condition number,
  worst amplitude gain 1/σmin and actual ‖a‖₂/‖d‖₂. A nearly dark direction
  can be absent in d. Even A = 0.001 I has condition number 1 and gain 1000.
  对比最坏振幅增益与当前驱动增益可识别未被激励的敏感方向，条件数本身无法给出增益。
- `relative_residual` divides ‖a − F b − d‖₂ by the sum of the three norms.
  `roundoff_indicator` estimates ε(1 + ‖F‖F ‖S‖F)/σmin using Frobenius norms.
  This is a heuristic. At or below 64ε(1 + ‖F‖F ‖S‖F) in σmin the solver
  returns `unresolved` with null waves. 相对残差按三项范数之和归一化，
  舍入指标为启发式估计。最小奇异值过小时不返回振幅。
- `validation[].feedback_deltas` compares the two computed wave vectors
  for predicted and held-out S under the same F and d, in √W, or null if
  unresolved. These are model differences, not measured fields.
  合成测试中 S 仅左上角非零，预测为 0.999999，留出值为 0.999998。
  上述反馈下留出复均方根误差仅 5×10⁻⁷，入射振幅差却约为 500000 √W。
  此项为两种模型的波矢量差范数，不能当作实测场误差。
