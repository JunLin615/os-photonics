# Scalar phase retrieval · 标量相位恢复

Run `node tests/retrieval.cjs` in a checkout. This synthetic example
uses analytically generated intensities. No experimental data are supplied.
在仓库根目录执行上述测试。本例全部强度由解析式生成，无实测数据。

```js
const retrieve = require('./os_photonics/retrieval.cjs');
function plane(z_nm,role) {
  const a = Math.sin(0.36)*Math.sin(2*Math.PI*z_nm*0.2/600);
  return {z_nm,role,intensity:[[1+a,1-a]]};
}
const input = {
  source:'synthetic', wavelength_nm:600, dx_nm:500, dy_nm:500,
  planes:[plane(0,'fit'),plane(750,'fit'),plane(300,'holdout')]
};
console.log(retrieve(input));
console.log(retrieve({...input, initial_phase_rad:[[0,0.36-Math.PI]]}));
```

The zero start finds a relative phase of −0.36 rad. A second solution
has relative phase 0.36−π rad. In this two-sample grid the DC and
Nyquist orders have longitudinal wavenumbers k and 0.8k. Their intensity
contrast depends only on the sine of the relative phase. Both solutions
predict every plane, including the holdout. Distinguishing them requires
other information, such as a calibrated coherent reference.

## Inputs and reconstruction

Use the [waves](waves.md) scalar periodic grid and exp(−iωt) convention,
one vacuum wavelength, real n (default 1), distances in nm. Supply a
source label and distinct registered planes, each a rectangular array
of nonnegative squared scalar amplitudes with the same dimensions, pitch,
origin and scale. Values are not automatically normalized. Correct offsets,
exposure and registration before fitting. Use 1–128 samples per axis.

Set role to fit for one non-dark reference plane at z_nm = 0 and at least
one positive-distance plane. Optionally include separate positive-distance
holdout planes, which enter only the final predictions. The aggregate
positive-distance fit data must have nonzero norm. The reference magnitude
is enforced exactly, so noise there directly affects the recovered field.

Start with zero phase or a supplied initial_phase_rad array. In supplied
plane order for each positive-distance fit plane, form

    U ← U + P†(sqrt(I) exp(i arg(P U)) − P U).

P is periodic angular-spectrum propagation. At a zero predicted amplitude
choose phase zero. The adjoint P† uses conjugation and forward propagation,
attenuating evanescent bins. Those bins are poorly observed. After each
sweep reset |U| to the reference amplitude. No random choices are made.

history records the relative L2 error of concatenated predicted intensities
against positive-distance fit data, starting at iteration zero. Stop at
tolerance (default 1e−6) or max_iterations (default 50). Return the
lowest-error field, earliest on ties. Status fit_tolerance_met refers
only to the fit residual. With iteration_limit inspect history and
best_iteration for stagnation or oscillation. Try different initial phases.
There is no guarantee of convergence, uniqueness or physical accuracy.

The gauge sets the brightest reference sample to real positive, choosing
the first row-major maximum. gauge_pixel_yx uses zero-based row and column.
phase_rad wraps to [−π,π] and is null at dark reference pixels.
predictions retains plane order, intensity, absolute RMSE and relative L2
error (null for a dark target). Preserve all inputs, initial state, history
and independent errors. The scalar model omits partial coherence, detector
integration, unknown gain, noise statistics and finite-window corrections.

## 输入和判读

采用 waves 的周期标量网格和 exp(−iωt) 约定，单一真空波长，实折射率
n 默认 1，长度单位 nm。提供来源标签 source。各平面距离必须不同，
强度为非负标量场模平方，网格每轴 1–128 点，位置、尺寸、采样间距和
强度标度一致。输入前需处理配准、曝光和背景。程序不会自动归一化。

将 z_nm=0 的非暗参考面及至少一个正距离平面标为 fit，正距离拟合数据
不能全部为零。可将额外平面标为 holdout，仅在最终预测时使用。初相位
默认为零，也可提供 initial_phase_rad 数组。按输入顺序对正距离拟合面
执行上式更新。角谱传播的伴随对倏逝分量仍为衰减。预测振幅恰为零时
取零相位。每轮后恢复参考面振幅，参考面噪声会直接进入结果。

history 从第零轮开始记录正距离拟合面强度拼接后的相对 L2 残差。
达到 tolerance（默认 1e−6）或用完 max_iterations（默认 50）时停止，
返回残差最小的最早一轮。请检查停滞和振荡并比较不同初值。选参考面
最亮点的相位为零，并列时按行优先。gauge_pixel_yx 为从零开始的行列
索引。相位输出为弧度，暗点为空。predictions 依输入次序报告强度、
均方根误差及相对 L2 误差，目标全暗时相对误差为空。

本例两个解的相对相位分别为 −0.36 和 0.36−π 弧度，所有平面强度均
一致，因为对比度仅依赖该相位差的正弦。留出误差小也不能证明唯一性，
可增加标定过的相干参考。请保留完整输入、初始相位、拟合历史及验证
误差。未包含部分相干、探测器面积积分、未知增益、噪声统计和有限视场
修正。
