# Propagating a periodic complex field

For successive masks or Jones planes use [screens](screens.md). 多面薄屏传播见该指南。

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
index n (default 1, or the transparent model below). Wavelength is in vacuum. Pitches and distances are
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

## Closed observation box / 闭合观察盒

Reuse the vector power example above and add a depth in nm.

```python
case["vector_flux"]["box_depth_nm"] = 300
box = solve(case)["result"]["vector_flux"]["box"]
print(box["outward_w"], box["electric_j"], box["magnetic_j"], box["closure_w"])
```

The rectangle at z_nm is the lower face. Its upper face lies at z_nm
plus box_depth_nm. Use finite positive depth, vector input, a rectangle
and at most 256 samples in the entire transverse grid. This optional
calculation costs O((H W)²) for the pairs of angular spectrum bins. It
uses the propagated field at the lower face and only forward evolution.

outward_w gives signed complex powers [real, imaginary] in W with **outward**
normals at xmin, xmax, ymin, ymax, zmin and zmax. Thus zmin has the opposite
sign from rectangle_flux_w. net_w sums all six. For peak electric and
magnetic phasors and a source-free, lossless, nondispersive nonmagnetic host,

    electric_j = ∫ ε |E|² dV / 4
    magnetic_j = ∫ μ |H|² dV / 4
    reactive_w = 2 ω (magnetic_j − electric_j)
    closure_w = net_w − i reactive_w .

Energies are cycle averages in joules, using c₀ = 299792458 m/s,
ε = n²/(c₀ Z₀), μ = Z₀/c₀. The complex Poynting theorem for exp(−iωt)
predicts zero real net power and the displayed imaginary term. No
surface loading, dissipated power or source inside the box is included.
The phase-index terms above retain their definitions for a dispersive host. The imaginary flux is not an absorbed power.

For each pair integrate the lateral Fourier factors as for the rectangle,
substituting point phases on fixed-coordinate faces. Write
g = i (kzᵢ − conj(kzⱼ)) depth using consistent length units. The axial
average is (exp(g)−1)/g, with limit one. Evaluate it with a decaying
exponential and a half-angle identity. Surface and volume terms come from
separate field products. Compare the absolute closure to the individual
face powers. Subtracting nearly equal fluxes or energies can lose relative
accuracy. Good closure alone cannot detect missing input spatial orders.

In the synthetic 300 nm box the lower and upper faces both carry positive
outward real power, 4.23123×10⁻¹⁹ and 1.35154×10⁻¹⁷ W. The x faces supply
the difference with combined outward power −1.39385×10⁻¹⁷ W. The net
imaginary flux is 2.39809×10⁻¹⁷ W. Tests independently check a normal
plane wave's energy against transit time and a TE evanescent wave against
exponential integration.

在上方矢量窗口算例中增加正值 box_depth_nm。下表面位于 z_nm，上表面位于
z_nm 加盒深。该选项需要 rectangle_nm，横向网格总点数最多 256。每对角谱
分量在横向使用解析傅里叶积分，沿 z 积分复指数，计算量与总点数的平方成正比。

outward_w 的六个面均取外法向，单位 W，格式为 [实部,虚部]。因此 zmin 与原
rectangle_flux_w 反号。net_w 对六面求和。electric_j 和 magnetic_j 为无源、
无损、非色散、非磁介质盒内的周期平均电能和磁能，单位 J。按 exp(−iωt) 约定，
总实功率应为零，虚部为两倍角频率乘磁能减电能的差。closure_w 返回两项残差。
虚部不代表吸收。比较残差时应参考各面功率的绝对量级。近相消时相对误差可能
较大，收支闭合也不能证明输入采样充分。

示例的上、下表面均向外输运实功率，由两个 x 侧面合计约 1.39385×10⁻¹⁷ W 的
流入补足。测试另用均匀玻璃中的渡越时间与倏逝场的指数衰减解析积分核对储能。

## Energy in a transparent dispersive medium / 透明色散介质储能

```python
from os_photonics import solve

host = dict(model="sellmeier", source="synthetic transparent oscillator",
            valid_nm=[500, 700], terms=[[0.75, 90000]])
case = dict(task="waves", wavelength_nm=600, n=host,
            dx_nm=200, dy_nm=200, z_nm=0, ex=[[[1, 0]]], ey=[[[0, 0]]],
            vector_flux=dict(field_unit_v_m=2, box_depth_nm=300,
                             rectangle_nm=dict(center=[0, 0], size=[60, 200])))
out = solve(case)["result"]
box = out["vector_flux"]["box"]
print(out["diagnostics"]["host"], box["stored"])
print(box["stored"]["total_j"] / box["outward_w"]["zmax"][0])
```

Use the [materials](materials.md) Sellmeier model as n for a local,
isotropic, transparent nonmagnetic host. Require nonnegative B and C in
each [B,C] term, C in nm², a source, a valid vacuum wavelength interval
and all poles outside that interval. This limited undamped oscillator
model excludes absorbing media and sampled tables. Keep the original
model with the result. diagnostics.host records the source, range, phase
index, analytic derivative per nm and group index n_g = n − λ dn/dλ.
A numeric n retains the original nondispersive interface.

At the operating frequency use the phase index for propagation and all
surface fluxes. For a model input and an observation box, stored reports
the cycle-averaged field and material energy in joules in the transparent
narrowband limit. With peak phasors and real permittivity ε = ε₀ n²,

    stored.electric_j = ∫ ∂(ω ε)/∂ω |E|² dV / 4
                      = (2 n_g/n − 1) electric_j
    stored.correction_j = stored.electric_j − electric_j
    stored.magnetic_j = magnetic_j
    stored.total_j = stored.electric_j + stored.magnetic_j .

The single-frequency complex power identity uses the original electric_j.
Inserting stored.electric_j in reactive_w would create a spurious imbalance.
The example gives n = √2 and n_g = 7/(3√2). With frequency ratio r = 1/2,
the independently computed oscillator kinetic plus potential energy
contributes B(1+r²)/(1−r²)² times the vacuum electric energy. The total
is about 1.48750×10⁻³¹ J. For **this normally incident traveling plane wave**
dividing by the upper-face power gives n_g depth/c₀ = 1.65106 fs.
Do not apply that ratio to arbitrary finite windows, interference or
evanescent fields. An evanescent wave can have positive stored energy
and zero normal active power. This monochromatic calculation does not
propagate a pulse.

将 n 设为上例 Sellmeier 模型，使用非负 [B,C] 项，C 的单位为 nm²，
提供来源与真空波长有效范围，极点须在范围之外。适用于局域、各向同性、
透明且非磁的无阻尼振子模型。这里不接受有损材料或离散表格。请保留原始模型。
diagnostics.host 给出相位折射率、每 nm 的导数和群折射率。数值 n 保持原行为。

相位折射率决定传播和单频复功率收支。观察盒内另以 stored 返回透明窄带
极限的周期平均储能，单位 J。stored.electric_j 使用频率导数修正，包含介质
响应。reactive_w 仍由原 electric_j 与 magnetic_j 计算。上例为合成法向行波，
总储能约 1.48750×10⁻³¹ J，除以上表面功率得到群渡越时间 1.65106 fs。
一般有限孔径、干涉场或倏逝场不能据此推断传播时间。倏逝场可储能而无轴向
实功率。这里没有执行时域脉冲传播。

For a finite vector array pass [detector](screens.md#vector-detector-planes--矢量探测面)
inside vector_flux alongside field_unit_v_m. Read result.vector_flux.detector.
有限像元阵列放在 vector_flux.detector，坐标、覆盖和单位同多面薄屏。

## Oblique carrier / 斜入射载波

Set optional `carrier_uv=[u0,v0]` with u0²+v0²<1. Input and output
fields, including magnetic fields, are periodic **envelopes**. Multiply
by exp(i 2π (u0 x + v0 y)/λ_medium) to recover the physical field,
using the same origin as the samples. Keep the carrier when propagating
again. Every Fourier bin uses its own shifted direction (u+u0,v+v0)
for propagation, longitudinal reconstruction and power. This allows
an arbitrary tilt without folding it onto the sampled grid. The common
factor cancels in local flux, rectangle, box and pixel readings.
For coherence with method=waves, two-point correlations are between
envelopes. Only use carrier_uv in tasks supporting it.

The disk sampling warning now tests the shifted bandwidth on each axis,
e.g. dx ≤ λ_medium/(2(1+|u0|)) to cover the entire propagating disk in x.
Even a coarser grid can represent a single constant envelope exactly.
Check convergence of the envelope spectrum separately. In tests/waves.cjs
a shift by (+1,−1) bins reproduces the explicitly sampled flux and detector.

给出载波的两个横向方向余弦，输入与返回的电场和磁场都是周期复包络。
在首点相位为零，再传播时沿用同一载波。各级次按平移后的横向波矢
重建纵向分量并传播。功率积分中公共相位抵消，跨点相干量针对包络。
斜入射平面波可用常数包络精确表示，通带采样告警针对完整传播圆盘。
对有空间结构的包络仍需加密检查。
