# Coherent two-ports / 相干双端口

Run `node tests/ports.cjs`. This synthetic example propagates a
unit-power mode through a quarter guided wavelength. Replace beta_rad_m
with a [slab mode](modes.md) at the same vacuum wavelength and in the
same modal basis. The expected output on the right is [0,1] to rounding.

以下合成示例传播四分之一导波波长，右端输出约为 [0,1]。可将传播常数换成相同
真空波长、相同模式基下的[平板模式](modes.md)计算结果。

```js
const ports = require('./os_photonics/ports.cjs');
const result = ports({
  wavelength_nm: 1000, basis: 'TE0',
  sections: [{beta_rad_m: 2e6 * Math.PI, length_nm: 250}]
});
console.log(result.outgoing);
```

## Input and units / 输入与单位

One propagating channel per end, exp(−iωt), +z from left to right.
Incident and outgoing vectors are ordered left, right. Each complex
[real, imaginary] amplitude has squared modulus in W/m of invariant width.
Default incident is [[1,0],[0,0]]. Each backward mode retains the
forward transverse E phase and reverses transverse H. Place reference
planes on the external ends of the ordered sections. Adjacent planes
must coincide and share identical modal normalization, phase and basis.
The caller supplies basis as a label and ensures compatibility.
The wavelength labels a single evaluation. No dispersion is inferred.

每端仅有一个传播通道，时间因子 exp(−iωt)，+z 由左向右。入射、出射均按左右端排列。
复振幅 [实部,虚部] 的模平方为单位宽度功率 W/m。默认从左端入射 1 W/m。
反向波横向电场相位不变，横向磁场反号。外端面为相位参考面，连接面须重合，
并由调用者确保模式基、相位和归一化一致。basis 记录基的名称，真空波长只标记该工况。

For a matched uniform section use positive beta_rad_m, nonnegative
length_nm and optional alpha_power_m_inv ≥ 0 (default zero). Transmission
for length L in metres is exp(iβL − αL/2). Alternatively supply a
two-by-two complex S with source, e.g. a synthetic ideal through section
`{"source":"synthetic","S":[[[0,0],[1,0]],[[1,0],[0,0]]]}`.
Rows are outputs and columns are inputs. A field transmission coefficient
requires power normalization before use. A power spectrum alone lacks phase.

匹配均匀段输入正传播常数、非负长度和可选功率衰减系数（默认零），透射振幅为
exp(iβL − αL/2)，其中 L 用米。也可提供带来源 source 的复数矩阵 S，
行表示出射端，列表示入射端。场透射系数须先转换成功率归一化振幅。
仅有功率谱无法恢复所需相位。

## Diagnostics / 诊断与局限

The star product eliminates internal waves. At each join the round-trip
factor is g = S22(left) S11(right), with feedback_margin = |1−g|/(1+|g|).
Values ≤ 32 machine epsilons raise an unresolved feedback error.
Small margins amplify parameter error. Check phase sensitivity near resonance.

Both components and chain report reciprocity_error = |S12−S21|,
max_power_gain = largest eigenvalue of S†S, and unitarity_error =
spectral norm of S†S−I. reciprocal and unitary test the respective
errors against tolerance (default 1e−10). passive compares gain with
1 + tolerance for all coherent inputs. missing_W_m is signed incident
minus outgoing power. Radiation, omitted ports or gain can contribute.
No conversion to heat is implied. Instantaneous frequency-domain checks
do not establish dynamical stability of active feedback, causality,
or completeness of a truncated basis. Multimode coupling is excluded.

逐段星积消去内部波，反馈因子 g 为左段右反射与右段左反射的乘积。
feedback_margin 为 |1−g|/(1+|g|)，不超过 32 倍机器精度时报数值未解。
小裕量会放大参数误差，谐振附近应检查相位敏感性。

对各段及整体计算互易误差 |S12−S21|、所有相干输入的最大功率增益
（S†S 最大特征值）和幺正误差（S†S−I 的谱范数）。默认容差 1e−10，
可通过 tolerance 修改。无源要求最大增益不超过 1 加容差。
missing_W_m 为入射减出射的有符号差，可能含辐射、遗漏端口或增益贡献，
不能直接用作热源。单频检查无法保证有源反馈稳定、因果性或所选模式完备性。
此接口不处理多模耦合。
