# Propagating a periodic complex field

Run `node tests/waves.cjs` from the checkout with Node 18 or newer.
For a synthetic three-pixel periodic slit, run this JavaScript from the same directory.

```js
const waves = require('./os_photonics/waves.cjs');
const result = waves({
  wavelength_nm: 600, n: 1, dx_nm: 200, dy_nm: 200, z_nm: 150,
  field: [[[1, 0], [0, 0], [0, 0]]]
});
console.log(result.field, result.diagnostics);
```

The propagated real parts are 2/3, −1/3 and −1/3. The imaginary parts
are all 1/3. The two grazing orders retain their phases while the DC
order advances by π/2.

## Contract

Use a right-handed frame, exp(−iωt), propagation from z = 0 to z_nm ≥ 0
in an infinite uniform, lossless nonmagnetic medium with positive real
index n (default 1). Wavelength is in vacuum. Pitches and distances are
in nm. Row y, column x samples the point (x dx, y dy). Each sample is a
[real, imaginary] pair. Pass one scalar `field` or two tangential electric
field arrays `ex` and `ey` of identical shape in the same amplitude units.
The result uses the same grid and units, returning `field` or `ex`, `ey`,
`ez`. A complex aperture or phase mask can be multiplied into the input
samples. Propagate each coherent field separately before summing mutually
incoherent intensities.

For a forward Fourier series with coefficients normalized by the sample
count, let u and v equal the signed spatial frequencies times λ_medium.
At even-length Nyquist bins choose the negative frequency. Each plane
wave gains exp(i k z w), with k = 2π/λ_medium and w = sqrt(1−u²−v²)
on the positive real or positive imaginary branch. The vector solver
uses Ez = −(u Ex + v Ey)/w. Within |w²| < 10⁻¹⁴, take w = 0 and choose
the undetermined Ez = 0. Reject grazing bins whose combined longitudinal
constraint residual exceeds 10⁻¹² of the input transverse RMS. Near grazing
the reconstruction is ill-conditioned, so vary the period and sampling.

## Reading diagnostics

- `input_transverse_mean_square` and `output_transverse_mean_square` average
  squared amplitudes over the cell, excluding Ez. Evanescent components
  can reduce this measure even in a lossless medium.
- `evanescent_fraction` and `nyquist_fraction` are fractions of the input
  transverse mean square in decaying bins and on either Nyquist line
  respectively. Both are null for a zero input.
- `normalized_forward_flux` sums Re(w) times full squared field amplitudes,
  including Ez in vector mode. For peak phasors in V/m, multiply the vector
  value by n/(2 Z₀) for cell-averaged W/m², where Z₀ is vacuum impedance.
  The scalar value is a relative direction-weighted measure only.
- `undersampled_propagating_disk` flags pitches larger than λ_medium/2.
  A false value cannot exclude aliasing of evanescent content or wraparound.

Use 1–128 samples per axis. Each axis independently uses a radix-2 FFT
for a power-of-two length and direct DFT sums otherwise. No padding or
resampling is performed. For H×W grids the cost is O(HW(C(H)+C(W))),
where C(N) is 1+log₂(N) for FFT lengths and N otherwise. For instance,
a 32×45 field uses a length-32 FFT down columns and length-45 direct
sums across rows. Pick a physical extent and pitch before tuning grid
length. Changing only the length changes the periodic replicas.

A single row means no
y dependence. Periodic replicas are part of the model. For isolated
apertures, increase the zero padding at fixed pitch and compare the same
region. Then decrease pitch at fixed physical width and resample the
source. Retain the input, diagnostics and observed differences alongside
the output. No automatic error bound, material interfaces, back waves
or measurement data are provided.


## 中文说明

取 exp(−iωt)，沿 +z 在均匀无损介质传播。真空波长、网格间距及传播距离
均用 nm，实折射率 n 默认 1。输入标量 field 或矢量切向分量 ex 和 ey，
按行 y、列 x 排列，每项为 [实部,虚部]。矢量模式由横向条件重建 ez。
倏逝分量随距离衰减，奈奎斯特频率按负频处理。掠入射附近的纵向分量
对误差敏感。请检查频谱、法向能流及采样诊断。

每轴支持 1 至 128 点，独立选择变换方式。长度为 2 的幂时使用基 2
快速傅里叶变换，其他长度直接求和，不自动补零或重采样。例如 32 行
45 列网格采用列向快速变换和行向直接求和。正变换除以采样点总数，
逆变换不缩放。固定采样间距时改变点数会改变周期。应按物理范围和
采样要求选择网格，分别扩大窗口和减小间距验证收敛。

## Vector power through a finite rectangle / 有限矩形的矢量能流

```python
import cmath, math
from os_photonics import solve

ey = [cmath.exp(2j * math.pi * j / 5) - 0.8 for j in range(5)]
case = dict(task="waves", wavelength_nm=600, dx_nm=150, dy_nm=200, z_nm=0,
            ex=[[[0, 0]] * 5], ey=[[[e.real, e.imag] for e in ey]],
            vector_flux=dict(field_unit_v_m=1,
                             rectangle_nm=dict(center=[0, 0], size=[60, 200])))
flux = solve(case)["result"]["vector_flux"]
print(flux["cell_flux_w"], flux["rectangle_flux_w"])
```

Pass vector_flux with a positive field_unit_v_m for vector input only.
It multiplies each electric sample to give the **peak** phasor in V/m.
The original ex, ey, ez outputs retain their input units. In each spectral
bin H = (n/Z₀)(u,v,w) × E including the imaginary w for evanescent waves,
with Z₀ = 376.730313 Ω. The field maps h_a_m (A/m) and complex_flux_w_m2
(W/m²) are indexed [row][column][xyz component][real, imaginary].
Complex flux is E × conj(H)/2. The real part is time-averaged power per
area. The imaginary part describes reactive flux with the stated time
convention. Only the real part contributes to net delivered power.

cell_flux_w is the complex normal flux integrated over one full period.
Its real part minus forward_w from the independently summed propagating
orders gives closure_w. All normal components use the +z normal.
Optional rectangle_nm takes center [x,y] and size [width,height] in nm
at the propagated plane. Positive lengths must fit within one period per
axis. Centers wrap periodically, including windows that straddle a seam.
rectangle_flux_w is the signed complex flux in W through that window.
Even a single row has physical height dy_nm per period.

For orders i,j on one axis, integrate the cross term using the factor

    exp(2πi (i−j) center / period) sinc(π (i−j) size / period)

with sinc(x) = sin(x)/x and signed orders before differencing. Multiply
the x and y factors. This integrates the represented finite Fourier series
without aliasing the products onto the original sample grid. Rectangle
cost is O(H W (H+W)). The calculation cannot restore missing source
frequencies or resolve uncertainty near grazing. Strongly evanescent
components can make magnetic reconstruction sensitive to cancellation.
This measures flux across a mathematical surface with no absorbing
boundary, detector response or feedback.

In the synthetic example the normalized real normal flux is
1.24 − 1.28 cos(2πx/750 nm), in units of 1/(2Z₀) W/m². Two forward waves
produce local backflow. One period carries +2.4686094×10⁻¹⁶ W and the
small rectangle carries −4.2312276×10⁻¹⁹ W. Tests also check opposite
reactive flux signs for TE and TM evanescent waves and a beat frequency
above the sample Nyquist limit.

矢量输入可选 vector_flux，field_unit_v_m 为每个电场单位对应的峰值 V/m。
电场输出沿用原单位。h_a_m 和 complex_flux_w_m2 依次按行、列、xyz 分量、
实虚部排列，分别为 A/m 和 W/m²。采用复坡印廷矢量 E × H* / 2。实部为
时间平均能流，虚部为无功能流。法向取 +z。cell_flux_w 为整个周期的复法向
功率，closure_w 为其实部与独立传播阶功率 forward_w 之差。

rectangle_nm 的 center 和 size 分别给出传播面中心 [x,y] 和宽高，单位 nm。
窗口每边最多一个周期，跨边界时按周期延拓。rectangle_flux_w 为通过该窗口的
复功率，单位 W。按有符号频率差直接积分傅里叶交叉项，避免对场乘积重新采样
造成混叠。仍需检查原场采样、掠入射及强倏逝分量的相消误差。窗口没有引入
吸收边界或探测器反馈。

上例是两束正向平面波的合成计算。整周期净功率为 +2.4686094×10⁻¹⁶ W，
局部矩形为 −4.2312276×10⁻¹⁹ W。负号表示局部能流反向，不能当作探测器读数。
