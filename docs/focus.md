# Vector Debye focus · 矢量 Debye 聚焦

Run `node tests/focus.cjs` from the checkout. This synthetic uniform
x-polarized pupil has peak amplitude 1 V/m. It gives Ex ≈ −60.81675 i V/m
at focus, with about 4.003 × 10⁻¹³ W incident. 在仓库根目录运行上述测试。
下例合成入瞳沿 x 线偏振，峰值 1 V/m，焦点 Ex 约为 −60.81675 i V/m，
入瞳功率约为 4.003 × 10⁻¹³ W。

```js
const focus = require('./os_photonics/focus.cjs');
const grid = x => Array.from({length:64}, () => Array.from({length:8}, () => [x,0]));
const result = focus({
  wavelength_nm:500, n:1.5, na:1.2, focal_length_nm:10000,
  ex:grid(1), ey:grid(0), points_nm:[[0,0,0]]
});
console.log(result);
```

## Sampling a pupil

Assume exp(−iωt), a monochromatic coherent field, and an ideal lossless
aplanatic lens in the same homogeneous, nonmagnetic medium on both sides.
Use real n (default 1), 0 < na ≤ n, vacuum wavelength and positive focal
length f in nm. The pupil radius is f na/n. Light travels toward +z.
Use the right-handed origin at geometrical focus for points_nm [x,y,z].
The model is intended near focus, with focal length large compared with
the wavelength, no interfaces or evanescent illumination.

ex and ey are peak Cartesian electric phasors [real,imaginary] in V/m
on an identical polar grid. For N rings and M azimuths with zero-based
indices i,j, use

    Δc = (1 − sqrt(1 − (na/n)²))/N
    c = cos θ = 1 − (i+½) Δc
    φ = 2π j / M
    pupil position = f sin θ (cos φ, sin φ).

Provide arbitrary complex illumination, apodization or aberration at these
locations. For radial polarization use (cos φ, sin φ). Avoid duplicating
the endpoint at 2π. The ideal lens focusing phase is already included.

## Normalization

Let ρ and φ̂ be the radial and azimuthal pupil unit vectors. A pupil ray
travels along s = −sin θ ρ + c ẑ. Rotate its electric field to
E′ = Eρ (c ρ + sin θ ẑ) + Eφ φ̂. With k = 2π n / wavelength_nm, the
reference sphere has the common optical path phase removed and

    E(r) = −i k f/(2π) ∫ sqrt(c) E′ exp(i k s·r) dΩ
    H(r) uses (n/Z₀) s × E′ in place of E′
    P_in = n f²/(2 Z₀) ∫ c (|Ex|² + |Ey|²) dΩ.

Use f in metres for power, Z₀ ≈ 376.730313 Ω, and dΩ = Δc 2π/M
per sample. The square-root factor follows from the sine-condition
area mapping. Results contain e_v_m and h_a_m as complex [x,y,z]
components, poynting_w_m2 = Re(E × H*)/2 as a real vector, and
pupil_power_w. Local flux must be integrated over a surface for power.

The direct sum costs N × M evaluations per point. Refine both counts
and resample the pupil function. Compare complex fields and input power.
outer_ring_power_fraction tracks rim illumination. phase_step_bound_rad
bounds propagation phase variation along either angular coordinate within
a cell, with a warning above π. It cannot detect unresolved pupil structure
or guarantee convergence. Preserve inputs, diagnostics and differences
under refinement. No measured data or optical efficiency factors are used.

## 模型和数值检查

采用 exp(−iωt)，沿 +z 传播的单色相干光，两侧为同一均匀、非磁、无损
介质，实折射率 n 默认 1。取 0 < na ≤ n，真空波长与正焦距 f 均用 nm。
假设理想消球差、满足正弦条件的透镜，焦距远大于波长，在几何焦点
附近求场。points_nm 为以焦点为原点的右手坐标 [x,y,z]。未计介质
界面、倏逝照明和实际光学损耗。

入瞳半径为 f na/n。ex、ey 分别为 x、y 分量的电场峰值相量，单位 V/m，
每项为 [实部,虚部]。按上式对 cos θ 取 N 个中点，方位取 M 个等距点，
行列索引 i、j 从零开始。可在入瞳坐标处指定复振幅、像差或偏振，
径向偏振取 (cos φ, sin φ)。不重复 2π 端点，也无需叠加理想透镜相位。

上述积分把径向偏振转入光线子午面，保持方位偏振不变，按面积映射
乘以 √c，并去除参考球面公共光程相位。功率公式的焦距用米。
e_v_m、h_a_m 返回三分量复电场和磁场，单位为 V/m、A/m。
poynting_w_m2 为时间平均能流实矢量，单位 W/m²，需对曲面积分才能
得到功率。pupil_power_w 为入瞳功率，单位 W。

每个焦区点的计算量与 N×M 成正比。分别加密径向和方位采样，重新
计算入瞳函数并比较复场及入瞳功率。检查最外环功率占比及单元内
沿任一角坐标的传播相位变化上界。超过 π 时报警。报警无法覆盖入瞳
本身欠采样的情形。请保留输入、诊断和加密差值。本例无实测数据。
