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

## Per-period heating / 单周期热源

A common period and spacing can cover several rectangular layers. Replace
the five profile keys (thickness_nm, fill, shift_nm, ridge, groove) with
layers in +z order. Each layer must align independently. Optional
absorption works with either representation and limits N D to 65536.
多层共用周期和网距。可把厚度、占空比、平移及两种材料改放到沿 +z 排列的
layers 中。每层须独立对齐。单层及多层均可选 absorption，限 65536 格。

```js
const stack = {task:'harmonic',wavelength_nm:600,period_nm:480,spacing_nm:40,
  angle_deg:15,polarization:'p',layers:[
    {thickness_nm:80,fill:0.5,shift_nm:120,ridge:{n:1.3,sigma_S_m:4000},groove:{n:1}},
    {thickness_nm:40,fill:1,ridge:{n:1.5,sigma_S_m:2000},groove:{n:1}}
  ],absorption:{source:'synthetic',incident_W_m2:1000,length_y_m:0.001,center_m:[0,0,0]}}
const map = solve(stack).absorption
console.log(map.layer_W, map.column_W, map.cell_l1_error_W, map.grid)
```

For this synthetic stack layer_W ≈ [1.6930e−8, 1.1133e−8] W.
Incident irradiance I is perpendicular to propagation. incident_period_W
is I cos θ times one period in metres times length_y_m. This length
scales invariant y and introduces no end diffraction. center_m locates
the volume center on the bench with aligned x,y,z axes. The optical
phase still references x=0 and the entrance. The periodic result describes
an interior repeat far from finite-array edges.

合成算例逐层功率约为 [1.6930e−8, 1.1133e−8] W。辐照度 I 按垂直光束
截面定义，单周期入射功率为 I cos θ 乘周期与 length_y_m（均用米）。
y 长度只缩放功率，不引入端面衍射。center_m 为与光学坐标轴平行的
bench 体积中心，光学相位仍参考横向原点和入射面。周期解只代表远离
有限阵列边缘的重复单元。

grid has lower corner origin_m, shape [N,1,D], spacing_m and cell-average
generation_W_m3. Flatten with x fastest (index z N + x). power_W and
conductivity_S_m follow that order. depth_W and column_W integrate rows
and columns, layer_W follows the input stack. The field arrays are peak
phasors [real,imaginary] indexed [z][x]. Ey_V_m or Hy_A_m is at centers.
Ex_V_m has D+1 rows on z faces, Ez_V_m has N+1 columns on x faces.
The last and first x faces differ by the Bloch factor exp(i k₀ P sin θ).

grid 的 origin_m 为最小角点，shape 为 [N,1,D]，spacing_m 用米。
体热源 generation_W_m3、逐格 power_W 和 conductivity_S_m 按 x 最快
铺平，索引 z N + x。depth_W、column_W 分别按行和列积分，layer_W
对应输入层。field 为 [z][x] 排列的峰值复相量 [实部,虚部]。Ey 或 Hy
在格心，Ex 在 D+1 行 z 面，Ez 在 N+1 列 x 面。两侧 x 面相差 Bloch 相位。

TE deposition is σ|Ey|²/2. TM uses σ|E|²/4 for each of four half-cell
contributions (half_cell_W after multiplying by cell volume). The two
sides of an interface share the tangential electric field, each using
its own conductivity. For a directed bond from u to v use g = v−u in
TE and g = 2(v−u)/(ε_left+ε_right) in TM. The real flux is proportional
to Im(conj(mid) g), with mid = u+g/2 for TE or u+ε_left g/2 for TM.
This reconstructs a common interface value even with conductive contrast.
flux_x_W and flux_z_W are signed toward increasing coordinates. They use
the Joule normalization, dividing lattice power by discrete_scale =
K q₀ cos(π S h/λ) / sin κ₀. For positive S this audits the centered
conductivity stencil at the chosen frequency.

TE 体热源为 σ|Ey|²/2。TM 的四个半格各贡献 σ|E|²/4，乘体积得到
half_cell_W。界面两侧共享切向电场，各自使用本格电导率。按上式从
两格心场 u、v 及差分介电常数重建公共界面值 mid，独立计算实通量。
flux_x_W、flux_z_W 以坐标增大方向为正，离散功率除以 discrete_scale
后与焦耳热同归一。正 S 时检查给定频率下的时间居中电导离散式。

cell_l1_error_W sums absolute differences between net inward face power
and deposition. seam_error_W sums absolute flux differences across the
periodic seam. mapping_error_W compares total_W with A times incident
power, while flux_error_W compares net lattice order power after scaling
with total_W. These check discrete consistency. Refine to resolve local
hot spots. In a homogeneous two-layer film limit the largest layer
absorption fraction discrepancy is below 0.0003 at 10 nm spacing.

cell_l1_error_W 累加各格净流入与焦耳热之差的绝对值。seam_error_W
核对周期两端通量。mapping_error_W 比较总热功率与 A 乘入射功率，
flux_error_W 核对按比例换算的离散衍射级净流入。离散一致性无法保证
局部热点精度，需加密。均匀双层膜极限在 10 nm 网距下逐层吸收率与
独立膜系解的最大差异小于 0.0003。

## Periodic thermal exchange / 周期热学联算

After installing the [paired Physics snapshot](../README.md), run
`python examples/periodic_heat.py`. Pass the absorption object to
`os_photonics.subcell.periodic_strip(heat, k_W_mK=1, bath_K=300)`.
The returned problem goes to the Physics solve function. The bench grid
is quartered in x and z, preserving staggered power placement. The x faces
are joined by one conductance per depth row, k Δy Δz/Δx W/K, between
the rightmost and leftmost centers. The rear z+ face is fixed, the
remaining faces insulated. Bloch phase cancels in time-averaged heating.

Check the incident projection, layer powers, integrated heat, bath flux,
mean front-face rise from the independent z moment, and a quarter-period
translation. Compare to leaving the x faces insulated. The optical
structure has a patterned and a uniform layer. The **synthetic thermal
medium is homogeneous** including optically empty regions. This tests
mapping and periodicity, not a prediction for a suspended structure.

沿 x 周期的光学平均热源不含 Bloch 相位。每个深度行的左右格心通过
一个跨周期热导连接，后面恒温。对照平移四分之一周期前后的温度场，
同时检验总功率、两层功率及深度一阶矩。合成热学介质在光学空隙中也
有相同热导率，不能推断悬空条纹的真实温升。

## Dispersive heating / 色散热源

Binary layers accept the same [Lorentz terms](yee2d.md#lorentz-dispersion--洛伦兹色散).
For the case there, use
`solve(dict(case, task="harmonic", courant=.68, spacing_nm=20, absorption=dict(source="synthetic", incident_W_m2=1000, length_y_m=.001, center_m=[0,0,0])))`.
conductivity_S_m includes equivalent pole loss at the lattice frequency.
Use courant=0 for the continuous-time limit. The synthetic checks in
tests/yee_dispersion.py give summed absolute cell flux errors below
1.4e−20 W for both polarizations. This tests internal consistency only.

二元层可用同一组洛伦兹振子。沿用所链接算例，按上述调用读取热源。
conductivity_S_m 包含离散等效振子损耗，连续时间极限用 courant=0。
两种偏振的合成逐格通量绝对残差之和均小于 1.4e−20 W，仅表示内部一致性。
