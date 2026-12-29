# Bloch strip lattice / 周期条纹时谐格点

Run `node tests/harmonic.cjs` from the checkout. Synthetic example
for a single rectangular grating in vacuum, invariant along y.
在仓库根目录执行上述测试。以下为真空中沿 y 不变的单层矩形光栅合成例子。

```js
const solve = require('./os_photonics/harmonic.cjs')
const model = {task:'harmonic', wavelength_nm:600, period_nm:900,
  thickness_nm:150, spacing_nm:25, fill:0.5, angle_deg:12,
  ridge:{n:1.4,sigma_S_m:1500}, groove:{n:1}, polarization:'p'}
const result = solve(model)
console.log(result.orders, result.A, result.balance_error, result.discrete_balance_error)
```

At this resolution T₋₁ ≈ 0.028344, T₊₁ ≈ 0.032812 and A ≈ 0.028593.
The continuum balance error is 0.000788, even as the discrete residual
is below 10⁻¹². 此网格下两侧一级透射及吸收见上，离散残差低于
10⁻¹² 时连续功率闭合误差仍有 0.000788。

## Convention / 约定

Use exp(−iωt), +z, signed angle from normal toward +x in degrees (default 0).
The centered ridge occupies fraction fill of the period with optional
shift_nm toward +x. Polarization s uses Ey and p uses Z₀Hy. Both ports
are vacuum. Each material has real n ≥ 1 and optional nonnegative
conductivity sigma_S_m in S/m (default 0). The continuum relative permittivity
is n² + i Z₀ σ λ/(2π) for vacuum λ in metres. equivalent_device supplies
the corresponding passive indices and geometry for [grating](grating.md)
or [tm](tm.md). This equivalence is at one frequency.

采用 exp(−iωt)，沿 +z 入射，角度由法线向 +x 为正，默认 0°。脊居中，
宽度占比 fill，可沿 +x 移动 shift_nm。s 解 Ey，p 解 Z₀Hy。两侧均为真空。
材料实折射率 n ≥ 1，非负电导率 sigma_S_m 用 S/m，默认 0。连续相对
介电常数按上式计算，真空波长换算为米。equivalent_device 给出用于
grating 或 tm 的同频被动复折射率和几何参数。

Only propagating orders are returned. Set s₀ = sin θ, xₘ = s₀ + m λ/P,
qₘ = √(1−xₘ²). kx_over_k0 is xₘ. Order r,t are [real,imaginary]
tangential electric ratios at z=0 and z=depth, origin at the cell center
in x. For p multiply the raw magnetic ratios by −qₘ/q₀ and +qₘ/q₀
respectively. R,T use the raw field moduli squared times qₘ/q₀.
A sums Joule loss independently, including both TM electric components
and interface half cells. balance_error = 1−R−T−A.

仅返回传播级。上式 xₘ 为 kx_over_k0，x 原点位于单元中心。r,t 为首末
界面的切向电场比 [实部,虚部]。p 的原始磁场振幅比分别乘 −qₘ/q₀ 和
+qₘ/q₀。R,T 为原始场比模平方乘 qₘ/q₀。独立求和焦耳损耗 A，计入
TM 两个电场分量和界面半格。balance_error 为 1−R−T−A。

## Discrete check / 离散验证

The periodic unknown removes exp(i k₀ s₀ x). Every transverse link
gets exp(±i k₀ s₀ h), including TM loss gradients. For grid step h
and Courant number S (default zero for continuous time) define

    K = 2 sin(π S h/λ)/S,   K(S=0) = 2π h/λ
    sin²(κₘ/2) = K²/4 − sin²(π h xₘ/λ).

An outward ghost plane multiplies each harmonic by exp(iκₘ), choosing
the outgoing or decaying root. kz_step_rad reports κₘ. The discrete
flux uses sin κₘ / sin κ₀ in place of qₘ/q₀. discrete_A equals
A cos(π S h/λ) K q₀ / sin κ₀. discrete_balance_error tests these
lattice quantities. A positive S includes Yee time differencing with
centered conductivity, without a pulse or time-window error.

以周期包络为未知量，去除 exp(i k₀ s₀ x)。所有横向差分含相应相位，
包括 TM 损耗梯度。上式 h 为网距，S 为 courant，默认零表示连续时间。
外侧虚拟平面逐谐波乘 exp(iκₘ)，选择出射或衰减根。kz_step_rad 给出 κₘ。
离散通量用 sin κₘ / sin κ₀ 代替 qₘ/q₀，离散吸收按上式换算。
discrete_balance_error 检验离散能流。正 S 采用 Yee 时间差分及时间
居中电导率，无脉冲或有限时窗。

Align period, thickness and ridge boundaries to h. Require 4 ≤ N=P/h ≤ 96,
D=depth/h ≥ 1, (D+2)N³ ≤ 8×10⁶, 0 ≤ S ≤ 1/√2 and ≥8 cells per
vacuum wavelength divided by the maximum index magnitude. Cutoffs and
disagreements on propagating orders between lattice and continuum are
rejected. Refine independently before using near anomalies.

周期、厚度和脊边缘须对齐网格。遵守上述格数和计算预算，真空波长除以
最大折射率模后至少覆盖 8 格。截止或格点与连续传播级集合不一致时拒绝。
异常点附近须另行加密复算。

Tests change period to 960 nm and depth to 160 nm. Against independent
Fourier discretizations (harmonics 8, slices 64), the maximum absolute
order error over complex r,t and powers R,T decreases as follows.
测试将周期改为 960 nm，厚度改为 160 nm。以下为与独立傅里叶离散
（harmonics 8，slices 64）比较的各级复振幅及功率最大绝对误差和吸收误差。

| Polarization / 偏振 | h=40 nm | h=20 nm | A error / 吸收误差 40 → 20 nm |
|---|---:|---:|---:|
| s | 0.03496 | 0.01085 | 0.00260 → 0.00091 |
| p | 0.02288 | 0.00607 | 0.00232 → 0.00046 |

The Fourier comparison is also discretized. No convergence guarantee
or measured data. 傅里叶对照也有离散误差。无收敛保证，未用实测数据。
