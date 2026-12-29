# Coherent focal-plane launch / 复焦场耦入光纤

```js
const fiberlaunch = require('./os_photonics/fiberlaunch.cjs');
const axis = Array.from({length:121},(_,i) => (i-60)*0.25e-6);
const w = 5e-6;
const focal = {frame:'bench',source:'synthetic Gaussian',x_m:axis,y_m:axis,
  field_per_m:axis.map(y => axis.map(x =>
    [0,Math.sqrt(2/Math.PI)/w*Math.exp(-(x*x+y*y)/(w*w))]))};
const r = fiberlaunch({focal,phase_reference:'plane',wavelength_nm:1550,
  n_core:1.45,n_clad:1.444,radius_nm:4100,offset_m:[0,0],tilt_xy:[0,0]});
console.log([r.window_amplitude,r.window_coupled_fraction,r.full_fraction_interval]);
```

This synthetic field carries an overall +π/2 phase. Expect an imaginary
amplitude near 0.99648i and a window contribution near 0.99296 in power.
Run `node tests/fiberlaunch.cjs` to compare against [fiber](fiber.md)
radial quadrature, verify cancellation, tilt sign, displacement reversal,
and test [psf](psf.md) integration and phase restoration.

合成高斯场整体相位为 +π/2，重叠振幅约 0.99648i，窗口贡献的振幅模方约
0.99296。测试含独立径向积分、反相相消、倾角与偏移符号，以及 psf 接入。

## Input and phase / 输入与相位

Use the bench +z direction, exp(−iωt) and one linear polarization.
`focal.field_per_m[y][x]` contains complex [real, imaginary] amplitudes
normalized to unit power over the **whole plane**. Supply strictly increasing
metre axes (two or more points each). Intensities alone cannot fix the phase.
The fiber uses the [LP01 model](fiber.md), real and positive on its axis.
`offset_m` is the fiber center (x₀,y₀). `tilt_xy` gives transverse direction
cosines (tₓ,tᵧ) of an extra small **incident** tilt about the origin. Both
default to zero. n is the incident-medium index (default 1).

沿 bench +z，时间约定 exp(−iωt)，采用同一线偏振。输入全平面单位功率归一的
复振幅，按 y 行、x 列排列，两轴均以米计且严格递增。仅有强度不能确定相位。
offset_m 为光纤中心位置，tilt_xy 为绕原点附加的入射小倾角的横向方向余弦，
均默认零。入射介质折射率 n 默认 1。

- For a field at the facet use `phase_reference:"plane"`.
- Set focal to the complete psf output. Current results carry
  phase_reference, focal_length_m, n and wavelength_nm. Conflicting
  overrides raise an error. For older files explicitly supply
  phase_reference="psf" and the original focal length, medium index and
  vacuum wavelength. This restores the Fresnel quadratic phase. The common
  propagation phase removed by psf remains omitted. Retain the original
  request to track phase and normalization. With a partial pupil the result
  concerns only the included aperture.
- 端面实际复场用 plane。当前 psf 结果自带相位约定、焦距、折射率和真空波长。
  外部重复指定时必须一致。旧文件请明确指定 psf 约定及原参数。恢复菲涅耳二次相位，公共传播相位仍省略。请保留原请求。
  若瞳面缺测，归一和投影仅针对已知区域。

The trapezoidal sum approximates ∫ F(x,y) m*(x−x₀,y−y₀) exp(iφ) dA,
where φ = 2πn[tₓx + tᵧy + (x² + y²)/(2f)]/λ₀. Drop the quadratic term
for plane input. No facet reflection, vector correction, projection
foreshortening or coupling into other modes is modeled.

用二维梯形法近似上述积分，plane 输入去掉二次项。忽略端面反射、矢量修正、
倾斜投影缩短及其他模式耦合。

## Window and uncertainty / 有限窗口与不确定度

Let P and M be the sampled field and mode power fractions within the
rectangle. The output C = window_amplitude is never locally renormalized.
Cauchy–Schwarz bounds the unknown complex contribution by
B = √[(1−P)(1−M)]. The full coupling fraction lies between
max(0, |C|−B)² and min(1, |C|+B)² **conditional on correct integrals**.
This excludes sampling, missing pupil and model errors. If P or M exceeds
unity, the interval and bound are null. Refine both axes, the pupil and
the window size. The undersampling warning checks supplied psf warnings
and the added phase gradient over a step. Arbitrary unresolved field
oscillations cannot be detected from samples alone.

P、M 为窗口内焦场和模式的功率占比。C 不做局部重归一。假定积分准确时，
柯西不等式给出窗外振幅上界 B 和全平面耦合区间。该界不包含离散误差、
瞳面缺测或模型误差，任一功率占比超过 1 则返回空界限。应加密瞳面与焦面、
扩大窗口。欠采样警告检查 psf 提示及额外相位梯度，不能排除采样点间的未知振荡。

The example illustrates why this interval alone cannot certify accuracy.
At 0.25 μm spacing its lower endpoint is about 0.9929654, above the
radial reference 0.99296487. The amplitude change on retaining alternate
samples and both endpoints exceeds B. Inspect
`diagnostics.coarsening_amplitude_delta` and `mesh_delta_exceeds_tail`.
This sensitivity check is not a discretization error bound.

示例网格间距 0.25 μm，区间下端约 0.9929654，高于径向参考值 0.99296487。
保留端点并隔点取样引起的振幅变化超过 B。降采样差值用于提示网格敏感性，
不能充当离散误差上界。

## Reflection and parity / 反射与奇偶性

Run `python examples/fiber_parity.py` with the installed package.
A 1 mm square pupil delivers 1 W normally onto an air to glass interface
at 1550 nm. Insert an extra 387.5 nm air path before reflection on
the right half. The extra round trip reverses the field sign with
unchanged 40 mW total reflection. The resulting odd field has zero
overlap with a centered even LP₀₁ mode. Equal positive and negative
fiber offsets give opposite complex amplitudes.

For f = 5 mm, 24×24 pupil cells and a ±12 µm window with 0.5 µm
steps, the flat case contributes 30.53 mW on axis. The odd case
contributes 9.65 mW at a 4 µm offset. Use psf_power_W to scale
the normalized overlap and report the tail-only interval separately.
This scalar local reflection model does not resolve scattering from
a physical step edge or facet mismatch.

运行上述脚本。1 mm 方瞳以 1 W、1550 nm 正入射玻璃。右半边空气
厚度增加 387.5 nm，往返相位反转，总反射仍为 40 mW。奇对称场
与居中的偶对称基模正交。正负相同偏移量的复振幅互为相反数。
焦距 5 mm，瞳面 24×24 格，焦面 ±12 µm、步长 0.5 µm。平面反射
居中时窗内贡献约 30.53 mW，奇对称场偏置 4 µm 时约 9.65 mW。
用 psf_power_W 换算功率，另报截窗影响。未计算台阶散射或端面失配。
