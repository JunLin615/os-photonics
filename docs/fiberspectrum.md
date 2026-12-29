# Finite-band fiber interference / 有限谱宽光纤干涉

```js
const fiberspectrum=require('./os_photonics/fiberspectrum.cjs');
const p={wavelength_nm:1550,radius_nm:500,n_core:1.8,n_clad:1,source:'synthetic',
  forward:{HE11_x:[1,0],TM01:[1,0]},lengths_nm:[0,1e6,1e7],sigma_THz:0.1,
  sector:{radius_nm:500,center_rad:0,span_rad:Math.PI}};
const r=fiberspectrum(p);
console.log(r.samples.map(s=>[s.length_nm,s.status,s.sector_net_W]));
```

## English

Use a stationary source and a slow detector with flat response. Supply the
direct launch and sector of [fiberbeat](fiberbeat.md), up to 128 lengths,
and a positive sigma_THz for the **power** spectral density in ordinary
frequency. The Gaussian is centered at f₀ = 299792.458 / wavelength_nm
in THz. Truncate at ±5σ and renormalize the retained spectrum to unit
area. An infinite Gaussian has about 5.73×10⁻⁷ of its mass outside.
forward gives fixed complex modal ratios and integrated power waves in
√W, with a common spectral envelope. The relative phase of the modes
at each frequency is specified. No optical phase between different
frequencies is needed.

Each frequency uses its own propagation constants, power-normalized
vector fields and receiver matrix. Sum fields coherently within that
frequency and average the resulting sector powers with trapezoid weights
in frequency. This gives sector_net_W. monochromatic_W applies the
entire launch power at f₀. The model excludes time-resolved beats between
different frequencies, pulsed field reconstruction, length averaging,
port imports and frequency-dependent launch vectors.

Require real constant indices or sourced [tables](materials.md) linear
throughout support_nm, with no internal knots or extrapolation. For one
linear segment, n/λ is affine in frequency. Evaluate V² at the endpoints
and any internal stationary point of this quadratic. Reject support
outside 0.8 ≤ V ≤ 5 or touching the shared higher-mode cutoff within
10⁻¹⁰ in V. Use [fiberband](fiberband.md) separately for manufacturing
and temperature margins.

For each excited pair define Δβ = βᵢ−βⱼ in mode order. The spectral
phase factor coherence is the normalized weighted average of

    exp(i L [Δβ(f)−Δβ(f₀)]).

Its modulus measures phase cancellation alone. Receiver weighting can
also change with frequency. delay_ps = L dΔβ/df / (2π) uses adjacent
center samples. delay_delta_ps compares against twice the frequency step.
For linear phase, an untruncated Gaussian gives linear_gaussian =
exp(−(2π σ delay_ps)²/2). Compare max_nonlinearity_rad before relying on
this approximation. Reported powers use the full sampled response.

**Resolution.** intervals defaults to 32 (24–96, multiple of four).
panels defaults to 6 (even 4–24) per radial region. The numerical
tolerance defaults to 10⁻⁵. Return unresolved with null sector power
and coherence for a length if any unwrapped beat phase step exceeds π/2,
the complex coherence changes by more than tolerance on halving the
frequency grid, or the spectral power change or maximum radial refinement
change exceeds tolerance times total launch power. Inspect issues and
refine both axes. These tests cannot bound sub-bin variations, material
errors or accumulated phase error. Delay and linear_gaussian remain
diagnostics even when the spectrum is unresolved.

At 1 mm the synthetic example gives 0.824899 W versus monochromatic
0.891833 W. The numerical coherence modulus is 0.741552. At 1 cm the
default grid is too coarse. Run `node tests/fiberspectrum.cjs` for an
independent group-delay check, constant-β scaling and an alias near a
whole phase turn per bin. For frozen indices HE11 uses stored energy and
TM01 uses n_g = (n₁² Pcore + n₂² Pclad)/n_eff with unit flux, obtained
by differentiating the axisymmetric magnetic eigenproblem. This predicts
1.23077592 ps differential delay at 1 mm and Gaussian factor 0.741551.

## 中文

采用平稳光源、平坦响应慢探测器。沿用 fiberbeat 的直接前向振幅和扇形区域，
至多给出 128 个长度。sigma_THz 表示普通频率轴上功率谱密度的标准差。
高斯谱以真空波长对应的频率为中心，截取 ±5σ 并重新归一，舍去约
5.73×10⁻⁷ 的谱质量。forward 以 √W 表示全谱积分功率对应的复振幅，各模
具有相同谱包络，模间相对相位固定。每个频率重算模场、传播常数与接收矩阵，
同频相干叠加，再在频率轴上对功率作梯形积分。monochromatic_W 为同一总功率
集中在中心频率时的读数。不支持异频瞬态拍频、脉冲重建、端口导入、长度平均或
随频率变化的入射矢量。

折射率为实常数或有效范围覆盖全谱的单段线性材料表。利用 V² 对频率为二次式，
同时检查端点与内点极值。拒绝超出 0.8 ≤ V ≤ 5 或触及高阶模截止保护带
（V 容差 10⁻¹⁰）的输入。温度和制造裕量另用 fiberband。

coherence 是上述相对中心频率的复相位因子平均，其模只反映相位抵消。
delay_ps 按中心频率两侧差分求模间群延迟差，delay_delta_ps 比较加倍步长。
linear_gaussian 为无限高斯谱在线性相位近似下的预测，需检查最大非线性余量。
实际读数使用完整频率采样。未解析时仍保留延迟和解析估计作诊断。

intervals 默认 32（24–96，4 的倍数），径向 panels 默认 6（4–24 的偶数）。
若相邻未折叠模间相位变化超过 π/2，或频率网格减半后的复相干变化超过
tolerance（默认 10⁻⁵），或谱积分及径向加密功率变化超过总功率乘以该容差，
相应长度返回 unresolved，谱功率及复相干置空。这些检验不能排除格点间
未解析的变化，不能界定材料或相位累计误差。

合成例在 1 mm 处读数为 0.824899 W，单色时为 0.891833 W，相干因子模
为 0.741552。1 cm 处默认网格不足。测试用独立储能及磁场本征方程核验群延迟，
并覆盖传播常数恒定和每个频率区间相位近整圈的混叠。
