# One-dimensional Yee pulse check / 一维 Yee 脉冲对照

Run `node tests/yee.cjs` with Node 18+ from the checkout.
在仓库根目录用 Node 18+ 运行上述测试。以下参数为合成示例。
The example uses synthetic parameters.

```js
const yee = require('./os_photonics/yee.cjs')
const input = {
  task:'yee',wavelength_nm:600,spacing_nm:10,incident_n:1,substrate_n:1,
  layers:[{n:1.5,thickness_nm:100}],cycles:16,courant:0.9,tolerance:0.01
}
const g = yee(input)
console.log(g.status,g.reasons,g.r,g.t,g.R,g.T,g.grid_change,g.window_change)
```

## Model / 模型

Use nonmagnetic media and real positive n. Optional constant conductivity
is confined to layers. Both lossless exterior indices default to one. Only normal incidence along +z is supported.
At normal incidence s and p give identical fixed tangential electric
ratios. Enter up to 128 layers from front to back. An empty list gives
a single interface. spacing_nm is the coarse step and must divide each
positive thickness_nm. Vacuum wavelength and lengths use nm.

全域使用正实 n 和非磁介质，各膜层可指定恒定电导率。无损外介质折射率默认 1。仅支持沿 +z
正入射，此时 s 和 p 的固定切向电场比值相同。按前至后顺序输入至多
128 层，空列表表示单界面。粗步长 spacing_nm 须整除各层正厚度
thickness_nm。真空波长与长度均用 nm。

Electric nodes are at cell centers. Magnetic nodes sit on faces, including
interfaces, half a time step later. Write H for Z₀H_y and E for E_x.
For zero conductivity with S = c Δt/h = courant × min(n), update H at i+1/2 by adding
S(E_i − E_{i+1}), then E_i by adding S(H_{i−1/2} − H_{i+1/2}) / n_i².
Here h is the grid step. Require 0 < courant ≤ 1 (default 0.9), at
least eight samples per shortest wavelength and optical period, and
12…128 cycles (default 16) measured in vacuum periods λ/c. Each grid
allows at most 4000 steps, 2048 layer cells and 34 million cell updates
counting both passes. Rejected settings raise an error.

电场节点在格心，磁场节点在格面（包括界面），时间交错半步。取
H = Z₀H_y、E = E_x、S = c Δt/h = courant × min(n)。零电导率时先在 i+1/2
处给 H 加 S(E_i − E_{i+1})，再给 E_i 加 S(H_{i−1/2} − H_{i+1/2}) / n_i²。
h 为网格步长。courant 取 (0,1]，默认 0.9。最短波长及光学周期至少
各采样八次。cycles 为 12 至 128 个真空周期 λ/c，默认 16。每组网格
最多 4000 个时间步、2048 个膜内单元，两次推进共 3400 万次单元更新。
超限报错。

## Reference planes and boundaries / 参考面与边界

Add exp(−(t−5)²/(2 × 0.7²)) cos(2πt) to one E node at each step,
with time t in periods. The source sits four cells upstream of the front
monitor. Record that monitor first in the uniform incident medium.
Repeat with the stack and subtract the reference waveform there. At
the rear monitor record the outgoing field directly. Fourier sums use
exp(+i2πt) for the exp(−iωt) convention and divide by the same complex
incident_dft at the front monitor.

每步在单个 E 节点叠加 exp(−(t−5)²/(2 × 0.7²)) cos(2πt)，t 以周期计。
源在前监测点上游四格。先以均匀入射介质记录前监测点波形，再加入膜系
重算并在该点减去参考波形。后监测点直接取出射波。采用 exp(−iωt) 约定，
傅里叶求和乘 exp(+i2πt)，两路均除以前监测点复参考谱 incident_dft。

Move the monitors to the physical faces by removing propagation over
4.5 cells in each exterior for transmission and 9 incident cells for
reflection. Phase per cell is 2 asin(n sin(π c Δt/λ)/S) from Yee
dispersion. The resulting r and t are [real,imaginary] at the same
planes as [film](../os_photonics/film.cjs). R = |r|² and T = n_s |t|²/n₀. In a finite
grid the staggered face flux includes cos(phase/2) from averaging E.
discrete_T multiplies T by the exit to entrance ratio of these cosines.
Both balance errors are 1 − R minus the corresponding transmission
and absorption. Residuals represent numerical errors.

透射去除两侧各 4.5 格、反射去除入射侧共 9 格传播相位，参考面移至
两侧物理界面。每格相移由 Yee 色散关系 2 asin(n sin(π c Δt/λ)/S)
给出。r、t 以 [实部,虚部] 表示，参考面与 film 一致。R = |r|²，
T = n_s |t|²/n₀。有限网格中，交错格面通量因电场平均引入 cos(相移/2)，
discrete_T 为 T 乘该余弦的出射与入射之比。两种平衡残差均为 1 − R
再减对应透射率和吸收率。残差反映数值误差。

Both ends fix E to zero beyond a causal buffer. A disturbance travels
at most one cell per update. earliest_boundary_step is a lower bound
on the first possible source to boundary to monitor return, strictly
later than the record. No absorbing boundary approximation is used.

两端固定 E 为零。一次更新最多影响相邻一格。earliest_boundary_step 是
源经边界返回监测点所需步数的下界，缓冲区保证该值严格晚于记录终点。
无需引入吸收边界近似。

## Diagnostics / 诊断

Top-level results use h = spacing_nm/2 relative to the request. coarse
uses the requested step. grid_change compares both. window_change compares
the full record with its first 80%. Both use complex distance for r,t
and absolute differences for R,T,A and individual layer absorptions. tail_relative is the largest magnitude
of the incident, reflected or transmitted signal in the last 20% relative
to the overall peak. The same absolute tolerance (default 0.01) applies
to these checks and both power balances. A pulse center delayed by the
one-way optical thickness plus four Gaussian widths must fit within the
short record. unresolved flags failures. Increase cycles separately for
delayed echoes and narrow resonances. Passing cannot exclude late returns
from inside a cavity or establish a rigorous error bound.

顶层结果用输入格距的一半，coarse 用原格距。grid_change 对照两组网格，
window_change 对照完整记录与前 80%。r,t 取复数距离，R,T,A 与逐层吸收率取绝对差。
tail_relative 为入射、反射、透射三路末 20% 的最大绝对幅值除以全程
峰值。这些检查和两种功率平衡均用绝对容差 tolerance（默认 0.01）。
短记录还需覆盖脉冲中心、单程光程延迟与四个高斯宽度，否则标记
unresolved。对迟到回波及窄带共振应另行增加 cycles。通过以上检查仍
不能排除腔内晚回波或给出严格误差上界。

The quarter-wave example has exact r = −5/13 and t = 12i/13.
The 10 and 5 nm grids give R ≈ 0.149058 and 0.148210 against 25/169.
The fine grid records 2134 steps with earliest boundary return ≥ 2142.
Tests also compare a two-layer asymmetric stack to the film recursion.

四分之一波膜解析解为 r = −5/13、t = 12i/13。10 和 5 nm 网格反射率
约为 0.149058 和 0.148210，参考值为 25/169。细网格记录 2134 步，
边界回波最早在第 2142 步。测试还用膜系递推核对非对称双层结构。

## Ohmic layers / 导电层

```js
const conductive = yee({...input,spacing_nm:20,substrate_n:1.3,layers:[
  {n:1.5,sigma_S_m:5000,thickness_nm:100},
  {n:2,sigma_S_m:2200,thickness_nm:60}
]})
const film = require('./os_photonics/film.cjs')
const optical = film({wavelength_nm:600,polarization:'s',
  substrate_n:1.3,layers:conductive.equivalent_layers})
console.log(conductive.layer_absorption,optical.fields.map(l => l.A))
```

A layer has constant relative permittivity n² and optional sigma_S_m
in S/m (nonnegative, default 0). At the requested wavelength λ in
meters and exp(−iωt), equivalent_layers gives the passive square root
of n² + i σ Z₀ λ/(2π), Z₀ ≈ 376.730314 Ω. For a desired complex index
a + ib with a > b ≥ 0 at this one wavelength, use n = √(a² − b²)
and σ = 4πab/(Z₀λ). The time-domain model assumes constant σ across
the pulse bandwidth. This single-frequency mapping cannot represent
arbitrary dispersive media or negative real permittivity.

各层背景相对介电常数为 n²，可选非负电导率 sigma_S_m（S/m，默认 0）。
λ 以米计，采用 exp(−iωt)，equivalent_layers 给出 n² + i σ Z₀ λ/(2π)
的被动平方根，Z₀ 约为 376.730314 Ω。若目标单频复折射率 a + ib 满足
a > b ≥ 0，可取 n = √(a² − b²)、σ = 4πab/(Z₀λ)。时域模型在脉冲带宽内
假设电导率恒定，单频映射无法表示任意色散或实部为负的介电常数。

Average the electric field across a time step for J = σ E. With h in
meters, b = S σ Z₀ h/2. Use the same H update followed by
E_new = ((n² − b) E_old + S (H_left − H_right))/(n² + b).
For each layer integrate the target-frequency Joule loss directly at
cell centers. With F_i the electric Fourier sum divided by incident_dft,
layer_absorption = σ Z₀ h Σ |F_i|² / n₀. A sums these incident power
fractions. Multiply by incident watts to get absorbed watts at the
target frequency. The result is independent of a subtraction of port powers.

J = σ E 采用时间步两端电场的平均值。h 以米计，令 b = S σ Z₀ h/2。
磁场更新不变，电场更新为
E_new = ((n² − b) E_old + S (H_left − H_right))/(n² + b)。
各层在电场格心直接积分目标频率焦耳耗散。F_i 为格心电场傅里叶和除以
incident_dft，逐层吸收率为 σ Z₀ h Σ |F_i|² / n₀。A 为各层之和，乘
目标频率入射瓦数得到吸收瓦数。计算不依赖端口功率相减。

Centering the current contributes cos(π c Δt/λ) to discrete_A, which
also divides by the incident face factor cos(phase_inc/2). The discrete
closure check is 1 − R − discrete_T − discrete_A. For the two synthetic
layers above at 10 nm fine spacing, the integrated fractions are
0.1211785 and 0.0249754 against film flux differences of 0.1206809 and
0.0248510. Continuum balance error is −7.49e−4 and discrete closure
error is below 1e−12. Close discrete balance alone cannot establish
continuum accuracy. Refine the spacing and record length independently.

电流时间居中使 discrete_A 等于 A 乘 cos(π c Δt/λ)，再除以入射格面
因子 cos(入射每格相移/2)。离散残差为 1 − R − discrete_T − discrete_A。
上述合成双层例在 10 nm 细网格上积分吸收率为 0.1211785、0.0249754，
膜系界面通量差为 0.1206809、0.0248510。连续公式残差 −7.49e−4，
离散残差绝对值低于 1e−12。离散闭合本身无法保证连续解精度，需独立
加密空间网格与延长时窗。
