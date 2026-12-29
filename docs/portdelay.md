# Wigner–Smith delay / Wigner–Smith 时间延迟

```js
const portdelay = require('./os_photonics/portdelay.cjs');
const samples = [998,999,1000,1001,1002].map(wavelength_nm => {
  const p = 2*Math.PI*1000/wavelength_nm;
  const t = [Math.cos(p),Math.sin(p)], z = [0,0];
  return {wavelength_nm,S:[[z,t],[t,z]]};
});
const result = portdelay({source:'synthetic vacuum',channels:['L','R'],
  reference_planes_nm:[0,1000],samples});
console.log(result.centers[0].proper_delays_fs);
```

A 1 µm vacuum path gives two equal delays of about 3.335641 fs.
Run `node tests/portdelay.cjs` to check sign, step refinement, unequal
paths mixed by reciprocal lossless couplers, complex eigenchannels,
nonunitary rejection and plane consistency.

1 µm 真空路径给出两个相等的延迟，约为 3.335641 fs。运行上述测试可复核
符号、步长细化、无损互易耦合器混合的不同路径、复数本征通道、非酉拒绝
与参考面一致性。

## Required data / 数据要求

Use [power-normalized scattering matrices](multiport.md) with 1–32
propagating channels. Record source, ordered mode labels in channels,
and the corresponding fixed coordinates in reference_planes_nm.
At least five strictly increasing vacuum wavelengths in nm are needed.
Each S entry is [real, imaginary]. Rows correspond to outgoing waves
and columns to incident waves. A [shifted table](portdata.md) may be
used after checking all planes, phase conventions and normalization.

Use the same continuously referenced channel basis across the spectrum.
Rephasing or mixing modes with frequency changes the derivative.
Mode labels alone cannot verify gauge continuity. Include every open
channel and avoid cutoffs within a stencil. Check calibration and input
uncertainty before interpreting narrow features.

采用 1 至 32 个传播通道的[功率归一化散射矩阵](multiport.md)。source 标明来源，
channels 按顺序记录模式名称，reference_planes_nm 记录固定参考面坐标。
至少五个严格递增的真空波长点，单位 nm。每个 S 元素为 [实部,虚部]，
行对应出射，列对应入射。核对相位和归一化后可输入[移动参考面后的表格](portdata.md)。

扫频时保持通道基与相位参考连续一致。随频率改变相位或旋转模式基会改变导数，
模式标签本身无法确认相位连续。应纳入全部开放通道，避免跨越截止点，
解释窄谱特征前另行核对校准和输入误差。

## Method and limits / 方法与局限

For exp(−iωt), a pure delay τ has S = exp(iωτ). Thus

    Q = −i S† dS/dω,     ω = 2π × 299.792458 / wavelength_nm   [rad/fs]

Each five-point window gives one center. Differentiate complex entries
by local fourth-degree Lagrange interpolation in actual angular frequency,
including unequal spacing. No endpoint extrapolation. raw_Q_fs retains
the computed matrix. antihermitian_fs is the Frobenius norm of
(Q−Q†)/2. step_delta_fs compares three-point stencils using adjacent
and outer neighbors. stencil_delta_fs compares the five-point result
with the adjacent three-point result. Both report Frobenius distances
in fs. They are sampling diagnostics, not error bounds.

With acceptable samples, Q_fs is the Hermitian part of Q. Its ascending
proper_delays_fs correspond to the unit vectors in incident_eigenchannels.
Each vector is indexed by the original channel order. Inside a degenerate
subspace the vectors are not unique. These are delays relative to the
specified planes. Individual transmission phase slopes and individual
mode transit times need not coincide with them.

按 exp(−iωt) 约定，纯延迟的频率响应为 exp(iωτ)，因此取上式符号。
每个连续五点窗口给出一个中心结果。按实际角频率用四次拉格朗日插值求复矩阵
导数，支持不等间隔，不外推端点。raw_Q_fs 保留原始矩阵，antihermitian_fs
为反厄米部分的 Frobenius 范数。step_delta_fs 比较相邻和外侧两组三点差分，
stencil_delta_fs 比较五点与相邻三点结果，均以 fs 报告矩阵差的 Frobenius
范数。两者都不是误差上界。

满足条件时对 Q 的厄米部分 Q_fs 求本征值。proper_delays_fs 按升序排列，
incident_eigenchannels 给出对应归一化入射向量，分量沿用原始通道顺序。
简并子空间内本征向量不唯一。结果相对于指定参考面，未必等于单个透射系数的
相位斜率或单个导模的传播时间。

If any sample in the window has ‖S†S−I‖₂ above tolerance (default 1e−9),
status is nonunitary. A neighboring difference ‖S₂−S₁‖₂ reaching
step_limit (default √2) gives large_frequency_step. In either case
physical matrices, proper delays and eigenchannels are null. The raw
product is diagnostic only. steps lists the angular frequency gaps and
half_turn_fs = π/gap for a pure delay. A small sample change cannot rule
out missed complete turns. Resample with smaller and offset steps,
especially when residuals are large. No causality or loss correction
is performed.

五点内任一 ‖S†S−I‖₂ 超过 tolerance（默认 1e−9）即标记 nonunitary。
相邻差 ‖S₂−S₁‖₂ 达到 step_limit（默认 √2）则标记 large_frequency_step。
两种情形均不返回物理矩阵、本征延迟或本征通道，原始乘积仅供诊断。
steps 给出角频率间隔及纯延迟产生半圈相差所需的时间。小变化仍可能漏掉整圈，
应采用更小步长及错位采样，尤其在残差较大时。程序不校正因果性或损耗。
