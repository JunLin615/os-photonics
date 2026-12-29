# Alignment and scalar coupling / 对准与标量耦合

```js
const coupling = require('./os_photonics/coupling.cjs');
const grid = f => Array.from({length:15},(_,j) =>
  Array.from({length:15},(_,i) => f(i-7,j-7)));
const result = coupling({
  wavelength_nm:1000, spacing_nm:500, n_clad:1.45,
  index_grid:grid((x,y) => Math.hypot(x,y)<4 ? 1.47 : 1.45),
  field:grid(() => [1,0]),
  cases:[{}, {offset_nm:[500,0], direction_cosines:[0.02,0], aperture_radius_nm:3000}]
});
console.log(result.cases.map(c => c.coupled_fraction));
```

This synthetic uniform field fills the finite input grid.
The aligned fraction in the first mode is about 0.3718.
Run `node tests/coupling.cjs` for the complex modal superposition,
point probe, phase cancellation and aperture tests.

合成示例中均匀场充满有限输入窗口。对准时基模耦合比例约为 0.3718。
运行上述测试可复算复数模态叠加、点探针、倾斜相位抵消和孔径截断。

## Contract / 输入约定

Pass the [channel inputs](channel.md) and an equally shaped field[y][x]
of complex [real, imaginary] pairs at the z = 0 input plane. Use a
single coherent scalar polarization, +z and exp(−iωt). Input amplitude
units cancel. The solver computes modes once and reuses them for each
alignment in cases. Omit cases for the aligned, unobstructed case.

1. Translate the field along +x,+y by offset_nm (default [0,0]).
   Interpolate real and imaginary parts bilinearly with exterior zero.
2. Apply a circular stop centered on the guide with inclusive
   aperture_radius_nm (default open). The finite output grid also clips.
3. Apply exp(i k n_clad (u x + v y)) with vacuum k and transverse
   direction_cosines [u,v] (default [0,0]). The phase origin is the
   grid center. This is a phase ramp with unchanged envelope. Use
   small tilts in the weak-guidance regime. An added phase step of π
   or greater along either axis is rejected. Input bandwidth may still
   cause aliasing.

输入[二维通道参数](channel.md)和同形状的复数场 field[y][x]，每点为
[实部,虚部]。输入面为 z = 0，取单一相干标量偏振、+z 和 exp(−iωt)。
场的单位经归一化消去。各对准工况共用一次模式计算。省略 cases 时默认居中、
无附加倾斜、无孔径遮挡。

先沿 +x、+y 平移 offset_nm，窗口外补零，实部和虚部分别双线性插值。
再按网格边界和以波导中心为圆心的孔径裁切，圆周计入 aperture_radius_nm。
最后按横向方向余弦 direction_cosines 加上线性相位，参考点为网格中心，
折射率取 n_clad。此近似保持包络不变，适合弱导小倾角。任一轴的附加相位步长
达到 π 时拒绝求解，原始场带宽仍可能导致混叠。

## Fractions and diagnostics / 归一化及诊断

For original samples E, transformed samples F, pitch h in metres and
area-normalized mode ψ, amplitude = h Σ ψ* F / √(Σ |E|²).
fraction is its squared modulus. All fractions except conditional_fraction
refer to the original sampled norm. The following terms sum to one
up to roundoff when a mode is resolved.

- interpolation_loss measures numerical norm loss on the full shifted support.
- window_loss measures subsequent clipping by the guide grid.
- aperture_loss measures additional blocking inside the grid.
- coupled_fraction sums projections onto the returned bound candidates.
- unprojected_fraction is the remaining passed_fraction.

conditional_fraction divides coupled_fraction by passed_fraction and is
null for zero throughput. With no bound candidate, projection totals
are null. Check projected_orders and diagnostics for missing orders.
A partial mode set cannot establish total guided power. Omitted modes
and radiation can both contribute to the unprojected fraction.

输入原始场 E、变换后场 F、以米计的间距 h 和面积归一化模式 ψ 按上式得复振幅。
fraction 为其模平方。插值损失、窗口裁切、孔径遮挡、已耦合和未投影比例均以
原始采样场范数平方为分母，存在可解模式时五项之和约为 1。conditional_fraction
另以通过比例为分母，零通光时为空。无束缚候选模时投影总量为空。
检查 projected_orders 和 diagnostics，未投影部分可能包含遗漏导模和辐射。

edge_fraction reports passed intensity in the outer grid ring relative
to original intensity. Per-mode edge_fraction instead uses the mode norm.
decimation_delta is the largest absolute change in a modal fraction when
approximating the overlap on each of four stride-two subgrids with area
weight 4h², retaining the full-grid normalization. It does not include
the mode solver's mesh error. Refine pitch and enlarge the window
separately. This scalar projection omits reflection, impedance mismatch
and polarization conversion. Do not interpret deficits as heat.

工况的 edge_fraction 为外圈通过强度占原始总强度的比例，模式的同名量则按模式
自身归一化。decimation_delta 在四组隔点子网格上以 4h² 权重复算重叠，
保持原归一化，报告模态比例变化绝对值的最大值。该指标不含模式本身的离散误差。
应分别细化网格并扩大窗口。标量投影忽略反射、阻抗失配及偏振转换，
不能将差额当作热源。
