# Single-mode Bragg waveguide / 单模布拉格波导

```js
const bragg = require('./os_photonics/bragg.cjs');
const result = bragg({wavelength_nm:1550,basis:'TE0',
  sections:[{length_nm:1000000,detuning_rad_m:0,kappa_m_inv:1000}]});
console.log(result.R, result.T, result.r_phase_rad);
```

The synthetic 1 mm uniform on-resonance grating gives R ≈ 0.580026,
T ≈ 0.419974 and a reflected envelope phase of π/2. Run
`node tests/bragg.cjs` to check the analytic limits and an independent
fourth-order integration of a piecewise complex grating from both sides.

合成算例为 1 mm 均匀共振光栅，反射率约 0.580026，透射率约 0.419974，
反射包络相位为 π/2。运行上述测试可复核解析极限及分段复耦合光栅
双向入射的独立四阶积分对照。

## Inputs and reference planes / 输入与参考面

Supply the positive vacuum wavelength in nm, the basis label of one
power-normalized guided mode, and sections ordered in +z from left
to right even for side='right'. Default incidence is from the left.
Each section takes nonnegative length_nm, real detuning_rad_m and
kappa_m_inv as a signed real number or [real, imaginary] in m⁻¹.
The caller supplies both coefficients at the stated wavelength.
For a constant grating period Λ a common convention is δ = β − π/Λ.
Use a common envelope convention across sections. Include grating
phase discontinuities in κ. Avoid counting pitch variation in both
the detuning and the coupling phase. For a spectrum, reevaluate the
coefficients at every wavelength and retain their source.

Use exp(−iωt). Forward F and backward B envelopes satisfy

    dF/dz =  i δ F + i κ B
    dB/dz = −i κ* F − i δ B

S maps [F(left), B(right)] to [B(left), F(right)] at the first and
last section faces. Choose a common rotating frame before cascading
with other devices. The carrier phase has been removed. For κ = 0,
transmission is exp(i δ L). With unit input on the requested side,
r and t are reflected and transmitted envelope amplitudes. Wrapped
phases in radians are null below amplitude 1e−14.

输入真空波长 nm、功率归一化的单个导模基名称，以及从左向右沿 +z 排列的
各段，右入射也保持这一顺序。默认从左入射。每段给定非负长度 nm、实失谐
rad/m 及耦合系数 m⁻¹，后者为有符号实数或 [实部,虚部]。常周期 Λ 下可取
δ = β − π/Λ。各段共用同一包络约定，光栅相位突变可写入 κ。避免在失谐与
耦合相位中重复计算周期变化。波长只标记工况，扫谱时应逐点重新求值并保存来源。

采用 exp(−iωt)，正反向包络满足上式。矩阵 S 在首尾端面把左右入射包络映射为
左右出射包络。已移除载波相位，级联其他器件前须统一旋转参考系。零耦合时
透射为 exp(i δ L)。r、t 为指定侧单位入射的反射和透射包络复振幅。
包裹相位单位为弧度，振幅小于 1e−14 时为空。

## Numerics and limits / 数值与局限

With γ² = |κ|² − δ², C = cosh(γL), H = sinh(γL)/γ and D = C − iδH,
the uniform section gives t = 1/D, r_left = iκ* H/D and r_right = iκ H/D.
Divide out C in the stopband to avoid growing exponentials. Use real
sine and cosine in the passband and H = L at either band edge.
[Two-port cascade](ports.md) retains multiple reflections. Check
components for feedback margins. Nearly singular feedback can be
unresolved, especially at narrow resonances between strong reflectors.
An extremely small transmission may underflow to zero. balance_error
is 1−R−T. Vary the slicing of smooth profiles independently.

This lossless coupled-mode model assumes weak perturbations and one
counterpropagating mode pair near Bragg resonance. It omits radiation,
absorption and higher-mode coupling. It does not infer κ from geometry.

均匀段按上述解析式计算。阻带消去增长的双曲余弦因子，通带用实三角函数，
两个带边均取 H = L。通过[双端口级联](ports.md)保留多次反射。
检查 components 中的反馈裕量。强反射段之间的窄共振可能超出数值分辨能力，
极小透射可能下溢为零。balance_error 为 1−R−T。连续变化的剖面应另查分段误差。

模型假设弱扰动、接近布拉格共振、仅有一对反向传播的导模。忽略辐射、吸收与
高阶模耦合，不从几何结构反求耦合系数。
