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

## Moving the reference planes / 移动参考面

```js
const portdelay=require('./os_photonics/portdelay.cjs');
const samples=[-2,-1,0,1,2].map(i=>{
  const wavelength_nm=1/(0.001-i*1e-6);
  const beta=2*Math.PI*1e9/wavelength_nm;
  return {wavelength_nm,beta_rad_m:[beta,beta],S:[[[0,0],[1,0]],[[1,0],[0,0]]]};
});
const r=portdelay({samples,source:'synthetic through',channels:['L','R'],
  reference_planes_nm:[0,1000],plane_shift:{target_planes_nm:[0,1001000],
  outward_sign:[-1,1],propagation_source:'synthetic vacuum',
  group_index:[1,1],extension_error_nm:[0,10]}});
console.log(r.centers[0].shifted.proper_delay_intervals_fs);
```

With optional plane_shift, start from the **original** spectral matrix
and add known matched, lossless, uncoupled leads. Keep the same ordered
power-wave basis. Use [portdata](portdata.md) coordinates, outward_sign
and propagation_source. Supply arrays beta_rad_m and group_index for
every channel. Optional absolute errors beta_error_rad_m,
extension_error_nm and group_index_error default to zero. Sample rows
override shared arrays in plane_shift. Use frequency-specific β in
rad/m, and n_g = c dβ/dω from a consistent model. Neither is inferred
from the other. The plane coordinates are fixed across the stencil.
No attenuation or uncertainty in loss is supported.

For signed lengths l in nm define D=diag(exp(iβ l 10⁻⁹)) and
T=diag(n_g l / 299.792458) in fs. Unitarity and the product rule give

    S′ = D S D
    Q′ = D† (Q + T + S† T S) D .

Use the original Hermitian stencil for Q. centers[].shifted holds the
new planes, S, Q_fs, proper delays and incident eigenchannels. It is null
for rejected original windows. Can mix channels through S even though
each lead is independent. Increasing a diagonal delay adds a positive
semidefinite matrix. The sorted eigenvalues therefore lie between
those from the componentwise minimum and maximum lead delays. Evaluate
all four corners of each length and group-index product, including for
negative lengths. Lead phase errors alone rotate eigenchannels without
changing the eigenvalues. Their slopes must be covered separately by
group_index_error. The returned proper_delay_intervals_fs include
the optional alignment term below. No eigenchannel error is inferred.

In the synthetic example the extension gives 3335.641 fs with about
±0.03336 fs from its length. Directly differencing the shifted table
would give nearly zero because each frequency step spans one whole
extra turn. The analytic shift cannot recover missing turns in the
original device data.

可选 plane_shift 从原始器件矩阵出发，加入匹配、无损、互不耦合的引线。
坐标、方向与传播来源按 portdata 约定。每通道给出 beta_rad_m 和 group_index，
须取自一致色散模型。传播常数、伸长量、群折射率的可选绝对误差默认零，
逐样点参数优先于 plane_shift 内共享数组。参考面坐标须固定。

上式用原始器件厄米时延矩阵直接求导，引线长度带符号，单位 nm。每个引线
时延增加都会使括号内矩阵增加一项半正定矩阵。对长度与群折射率上下界取
四个角点乘积，再用对角时延的逐项极值求有序本征时延区间。引线中心相位
本身只旋转本征通道，其频率斜率误差必须另由 group_index_error 覆盖。
原样本未通过时 shifted 为空。合成例每步恰好多转一圈，对移面后的矩阵直接
差分会得到近零，解析移面则给出约 3335.641 ± 0.03336 fs。这不能恢复
原始器件采样已丢失的整圈相位。

## Alignment uncertainty / 场形对准误差

Use a [porttrack](porttrack.md) result as each sample, all aligned to
the same registered reference basis. Require a consistent anchor and
a continuously meaningful physical gauge. Supply every phase_only_error
matrix with error_source, or omit all. These are absolute complex-entry
distance limits. For εᵢ their Frobenius norms and wᵢ the actual
five-point derivative weights including the center, set

    e = Σ |wᵢ| εᵢ ,  s = √(1+tolerance)
    alignment_error_fs = (s+ε₀) e + ε₀ ‖dS/dω‖F .

This bounds the perturbation of the sampled Hermitian matrix in spectral
norm and therefore each sorted proper delay. After shifting add
max |Tᵢ| ε₀ (2s+ε₀) over the allowed leads for the S† T S term.
These conservative estimates require the lossless physical model.
They exclude truncation of the derivative stencil, nonlinear changes
in modal basis, unreported calibration error and floating point effects.
A vanishing supplied error budget does not certify the physical delay.

可将 porttrack 对同一参考基的输出逐行接入。全部样点须带相位对准误差矩阵
及来源，或全部省略。用各行误差矩阵的 Frobenius 范数和实际五点权重绝对值
求和，按上式限制对准误差对离散厄米矩阵和有序本征时延的影响。下标 0
指中心点。移面后另计 S† T S 项的扰动。须确认相位约定具有连续物理含义。
这些界不含差分截断、额外模式混合、未申报的标定误差或浮点误差。
