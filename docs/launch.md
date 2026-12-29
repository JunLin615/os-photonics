# Gaussian beam projection / 高斯束模态投影

```js
const launch = require('./os_photonics/launch.cjs');
const result = launch({wavelength_nm:1000,n_core:1.6,n_clad:1.45,
  thickness_nm:800,polarization:'TE',
  beams:[{waist_nm:1800,power_W_m:1,medium_n:1.5}]});
console.log(result.modes[0].forward_W_m, result.modes[0].forward_disagreement);
```

The synthetic centered beam gives 0.58255 W/m in the forward fundamental
and a complex amplitude difference of about 4.45e−9 √(W/m) between
two integration methods. Run `node tests/launch.cjs` for phase, parity,
direction and sampling checks.

合成居中高斯束投影到正向基模的功率为 0.58255 W/m。两种积分给出的复振幅
相差约 4.45e−9 √(W/m)。运行上述测试可核对相位、奇偶性、传播方向及采样。

## Prescribed fields / 给定场

Use the [symmetric slab](modes.md) inputs and one or two coherent beams
at the same z = 0 plane. Use exp(−iωt), vacuum wavelength in nm and
invariance along y. For each beam supply positive waist_nm r (the 1/e
tangential field radius along x on the port plane), positive medium_n
and isolated forward or backward power magnitude power_W_m. Optional
direction defaults to forward (+z). backward means −z. angle_deg is
signed toward +x relative to the selected axis with |angle_deg| < 90°.
offset_nm shifts the beam center toward +x. phase_rad references x = 0
even for a shifted beam. Angle, offset and phase default to zero.

    E(x) = A exp(−((x−offset)/r)²) exp(i(kx x + phase))
    kx = (2π n / λ) sin(angle)
    A² = 2 power_W_m / (Y r √(π/2))

Use metres in the amplitude formula. Y = n cos(angle)/Z0 for TE,
n/(Z0 cos(angle)) for TM. Forward fields use Hx = −Y Ey for TE
and Hy = Y Ex for TM. Reverse propagation changes the transverse H sign.

按[对称平板](modes.md)约定输入波导参数，在同一 z = 0 面叠加一束或两束
相干光。时间因子 exp(−iωt)，真空波长用 nm，沿 y 不变。waist_nm 为端面上
沿 x 的切向场 1/e 半径，medium_n 为正实折射率，power_W_m 为单束独立照明的
正功率大小。direction 默认 forward（+z），backward 表示 −z。angle_deg
相对所选轴向 +x 倾斜为正，绝对值小于 90°。offset_nm 为沿 x 的中心位移。
phase_rad 始终以 x = 0 为参考。角度、位移和相位默认零。振幅公式中使用米，
反向传播改变横向磁场符号。

## Flux and independent comparison / 通量及独立对照

The spatial method samples E and H on intervals equal subintervals
(default 2048, even) over ±half_width_nm. The default window includes
at least five radii beyond every center. Signed reciprocity projection
returns forward and backward power waves [real, imaginary] in √(W/m).
net_W_m is the total signed normal flux including interference. Equal
opposite beams can have zero net flux and finite modal powers.
unprojected_net_W_m is the difference after subtracting signed guided
power. Do not divide by small net flux to infer efficiency.

The independent spectral method expands each Gaussian using
exp(−v²) = ∫ exp(−s²) exp(2isv) ds / √π. It integrates the analytic
sine or cosine core transform and both exponential tails, including
the distinct core and cladding TM field weights. The outer midpoint
integral spans −7 ≤ s ≤ 7 with spectral_panels (default 512) and twice
that count. spectral reports finer coefficients and step differences.
The disagreement fields compare complex amplitudes with the spatial
method. Refine both quadratures separately. TM interface jumps,
near-cutoff tails and large offsets can demand extra samples.
The loose angular spread warning at 0.3 rad is only a heuristic.

This uses central-ray admittance across each beam. Accuracy deteriorates
for broad angular spectra or grazing incidence. Both methods use the same
prescribed tangential fields. They do not solve facet scattering.
A backward coefficient from forward input can arise from admittance
mismatch. Missing flux cannot be assigned to absorption.

空间法在 ±half_width_nm 内均匀划分偶数个区间，intervals 默认 2048。
默认窗口覆盖每个中心外至少五个半径。按互易积分计算正反向功率波，
复振幅为 [实部,虚部]，单位 √(W/m)。net_W_m 为含干涉的有符号净通量，
反向等功率束可使净通量为零而模态功率仍非零。unprojected_net_W_m
为扣除导模净通量后的差额。净通量接近零时不宜据此计算效率。

独立频谱法按上式展开高斯函数，解析计算芯区三角函数和两侧指数尾场的变换，
TM 分别计入芯层与包层权重。在 −7 至 7 区间采用中点积分，spectral_panels
默认 512 并另行加倍。spectral 报告细网格系数与加密变化，disagreement 项
比较两种方法的复振幅。两种积分应独立细化。TM 界面跳变、近截止尾场或较大
位移可能需要更多采样。角展宽达到 0.3 rad 的警告仅为经验提示。

各束采用中心光线导纳，宽角谱或掠入射时准确性下降。两种方法均投影给定
切向场，不求端面散射。正向激励产生的反向系数可能源于导纳不匹配，
缺失通量不能直接解释为吸收。
