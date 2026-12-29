# Shared-pole scattering fit / 双端口共极点拟合

```js
const polefit=require('./os_photonics/polefit.cjs');
const row=x=>{
  const t=[x*x/(1+x*x),-x/(1+x*x)],z=[0,0];
  return {wavelength_nm:1000/(1+0.0005*x),S:[[z,t],[t,z]]};
};
const input={source:'synthetic notch',kind:'synthetic',channels:['L','R'],
  reference_planes_nm:[0,0],samples:[4,1,0,-1,-4].map(row),
  holdout:[0.5,-0.5].map(row),wavelengths_nm:[1000]};
const r=polefit(input);
console.log([r.status,r.model?.Q,r.passivity,r.predictions]);
```

This synthetic notch recovers Q = 1000. Run `node tests/polefit.cjs`
for an independent mixed-channel polar-phase example (Q = 100000,
50 ps total delay and held-out complex error below 10⁻⁸), a serialized
model check, and rejection of a hidden active peak, inconsistent holdout,
unidentified constant response and unstable pole.

合成陷波恢复 Q = 1000。另用独立极坐标相位合成的混合通道检验 Q = 100000、
50 ps 总延迟，留出复矩阵误差小于 10⁻⁸。测试还包括序列化重算和多种拒绝情形。

## Contract / 约定

Use [network](network.md) two-port data with one continuous, power-normalized
channel basis, fixed planes in nm, exp(−iωt), source and kind. Provide
at least five samples in increasing vacuum wavelength_nm, two or more
disjoint holdout rows and requested wavelengths_nm inside the fit range.
Specify independently known per-port reference_delays_fs (default zero).
Keep source, basis, delays and domain with the model. Power-only data,
changing gauge, untracked cutoffs or unknown propagation turns can invalidate
this model. Delay is never estimated from principal phases.

沿用 network 的复双端口数据，功率归一、通道相位基连续、参考面固定，
时间约定为负指数。注明来源和数据类型，至少五个真空波长递增拟合点和两个
独立留出点。留出点和预测均须在拟合范围内。独立已知的端口参考延迟以 fs
给出，默认零。请连同来源、基底、延迟和适用域一起保存模型。功率数据不足以
恢复相位。基底跳变、未跟踪截止或未知传播绕相会使拟合失效，不从主值相位
估计延迟。

## Reconstruction / 重算

With ω = 2π × 299.792458 / wavelength_nm in rad/fs, evaluate

    Sᵢⱼ(ω) = exp[iω(τᵢ+τⱼ)] [Dᵢⱼ + Rᵢⱼ/(ω−p)].

D, R, p are model.background, residue_rad_fs and pole_rad_fs.
Entries are [real, imaginary], rows outgoing and columns incident.
Q = Re(p)/(−2 Im(p)). One pole is shared by all entries. Its residue
need not have rank one. The model describes a narrow-band complex response
with constant background after delay removal. It cannot represent general
multimode dispersion or establish global causality of the underlying device.

上式 D、R、p 分别为背景、留数和极点。复数为 [实部,虚部]，行出列入。
所有元素共用一个极点，留数未限制为秩一。去除参考延迟后假设背景常数。
仅用于已验证波段的简化复响应，不足以描述一般多模色散或证明器件整体因果性。

Normalize frequency to x in [−1,1]. Remove known delays and orthogonally
project both xS and S off the affine span of 1 and x. Fit their shared
complex ratio by least squares, then recover background and residues
by affine regression. This minimizes an algebraic error and can be biased
by noisy samples. Curvature is the RMS Frobenius norm remaining in S
after affine removal. Below min_curvature (default 10⁻⁷) or with a pole
above the real axis the solver rejects the model. The center must lie
inside the band. Require fit samples on both sides 0.2–2 fitted half-widths
from center and at least one holdout within a half-width (−Im p).
Holdout never sets the coefficients. Every sample and holdout must meet
the absolute Frobenius error atol (default 10⁻⁶). A rejected fit returns
null model and no predictions. Invalid metadata or extrapolation raises.

将频率归一至 [−1,1]，去掉已知延迟，分别投影去除 xS 与 S 中常数和一次项，
用最小二乘拟合剩余量的公共复比例，再解背景和留数。代数误差在含噪时可能
导致偏差。去掉一次项后的矩阵均方根曲率默认至少 10⁻⁷。只接受下半平面的
带内共振，中心两侧各须有距中心 0.2 至 2 倍半宽的拟合点，至少一个留出点
位于一倍半宽内。留出点不决定参数。逐点复矩阵 Frobenius 误差默认不超过
10⁻⁶。拒绝时不返回模型或预测；元数据不符或外推则报错。

## Passivity / 无源性

Real-frequency samples alone do not bound gain between them. The fitted
delay-free matrix traces C + exp(it) A, with A = −i R/(−2 Im p)
and C = D + A. Delays are unitary factors on the real axis. The Gram
matrix G has ‖G″‖₂ ≤ 2 ‖C†A‖F. On each angular interval of length h
its maximum eigenvalue is bounded by the larger endpoint gain plus
h² ‖C†A‖F / 4 from linear interpolation error. Adaptive subdivision
tests the whole circle, conservatively rejecting inconclusive bounds
after depth 24 or 8192 subdivisions. Observations and model must both
satisfy unit power gain plus passivity_tolerance (default 10⁻⁸).
This floating-point bound concerns the fitted formula only. Finite
validation cannot exclude additional narrow poles between samples.

仅检查采样点可能漏掉点间增益。实频率下参考延迟不改变奇异值，去延迟矩阵
沿上述圆参数变化。利用 Gram 矩阵的二阶导数界和线性插值余项，对圆弧内
最大功率增益作上界。自适应细分覆盖全圆，达到限制仍无法判定则保守拒绝。
观测和模型的最大功率增益均不得超过 1 加容差，默认容差 10⁻⁸。该浮点界
只针对拟合公式。有限验证不能排除样点之间另有窄极点。


## Dielectric cavity / 介质腔

Run `python benchmarks/cavity_pole.py` after installation. Two eight-pair
mirrors enclose a half-wave spacer. Seven two-port fit samples and four
holdouts come from filmports. A separate characteristic-matrix calculation
checks complex transmission and the frequency width at half the 1000 nm
transmitted power. The 0.03 nm step model gives Q around 3382. At 0.05 nm
the fitted pole fails global passivity even though the complex holdout
errors remain below 0.001. This diagnoses model inadequacy, not active
material. Accepted predictions are confined to the fit band.

合成介质腔的八对膜镜之间放置半波间隔层。以独立特征矩阵复核透射
复振幅和半功率频宽。0.03 nm 步长下拟合 Q 约为 3382。放宽到 0.05 nm
步长，单极点模型虽有较小留出误差，却不能满足全频被动性，故拒绝交付。
未检查其他共振，不能将模型外推。
