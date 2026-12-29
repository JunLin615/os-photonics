# Apertures and far fields · 孔径与远场

Run `node tests/farfield.cjs` in a checkout. This synthetic 2 µm wide
slit gives intensities 1, 4/π² and 0 at the three requested directions.
在仓库根目录执行上述测试。下例合成狭缝宽 2 µm，三个方向的归一化强度
依次为 1、4/π² 和 0。

```js
const far = require('./os_photonics/farfield.cjs');
const result = far({
  wavelength_nm: 500, dx_nm: 250, dy_nm: 250,
  field: Array.from({length:4}, () => Array.from({length:12}, () => [1,0])),
  aperture: {shape:'rectangle',width_nm:2000,height_nm:1000},
  directions: [[0,0],[0.125,0],[0.25,0]]
});
console.log(result.samples, result.diagnostics);
```

## Conventions

Assume scalar coherent illumination, exp(−iωt), propagation along +z in
a homogeneous lossless medium of real n (default 1). Use vacuum wavelength
and all lengths in nm. Write λ = wavelength_nm/n. Each field[row][column]
is a complex [real,imaginary] amplitude. The origin is the grid center
including half-pixel offsets for even lengths. Increasing row and column
mean +y and +x. The grid is dark outside its extent.

Optionally clip to a centered rectangle or
`{shape:'circle',diameter_nm:5000}` by pixel centers, including boundaries.
Optionally set focal_length_nm = f for the thin paraxial lens factor
exp(−iπ(x²+y²)/(λf)). Positive f converges. The returned pupil includes
this phase and can be used as field in [waves](waves.md) with appropriate
padding for its periodic boundaries. The far field **after** a lens differs
from its finite-distance focal plane. For a paraxial back focal plane
intensity pattern transform the field **before** the lens, evaluating
u = X/f, v = Y/f at focal coordinates (X,Y).

For directions [u,v] = [sinθ cosφ,sinθ sinφ] on the forward hemisphere,
θ from +z and φ from +x toward +y, samples return degrees (null φ on
axis) and the Fraunhofer integral

    F(u,v) = ∫ pupil(x,y) exp(−2πi(ux+vy)/λ) dx dy.

amplitude_nm2 gives F in input amplitude × nm². Each rectangular pixel is
constant, so its exact integral includes both sinc factors.
relative_intensity = |F|²/(∫|pupil| dx dy)², null for a dark pupil.
The scale is independent of the directions requested. These values omit
distance, common propagation phase, obliquity and vector response. Use
near axis, far beyond the squared aperture size divided by λ. Do not
sum samples as powers.

## Sampling

Compare results after refining pitch at fixed physical size, then widen
the window. Track open_area_nm2, integrated pupil magnitude pupil_l1_nm2,
transmitted_fraction (output/input summed squared amplitude), and
edge_fraction (output share in the outermost rows or columns).
beyond_nyquist flags |u|dx or |v|dy above λ/2. lens_phase_step_bound_rad
bounds the lens-only phase change along one pixel axis inside illuminated
pixels. Above π, lens_undersampled is true. Check max_center_radius_over_f
against the small-angle approximation. Flags cannot bound arbitrary input
aliasing or edge errors. Direct evaluation costs pixels × directions.
Keep inputs and diagnostics with results. No measured data are used.

## 坐标与适用范围

采用相干标量场、exp(−iωt) 和 +z 传播方向，均匀无损介质的实折射率 n
默认 1，介质波长 λ 为真空波长除以 n。长度均用 nm。行沿 +y，列沿 +x，
每点为 [实部,虚部]。坐标原点取网格中心，偶数点时在像素之间，网格外
场为零。可选中心矩形或圆孔按像素中心裁剪，边界保留。可选薄透镜焦距
f 通过 exp(−iπ(x²+y²)/(λf)) 加入近轴相位，正焦距会聚。返回的 pupil
含透镜相位，可补零后交给周期角谱传播。透镜后的远场不同于后焦面。
求近轴后焦面相对强度时，对透镜前场在 u=X/f、v=Y/f 处求变换。

方向余弦 [u,v] 对应前半球，极角从 +z 起算，方位从 +x 朝 +y 起算，
均以度输出，轴上方位为空。上式对每个常值矩形像素精确积分，返回
复振幅乘 nm²。强度以孔径场模的积分平方归一化，暗场为空，未计传播
距离、公共相位、倾斜因子或矢量响应。适用于近轴、传播距离远大于
孔径尺寸平方除以 λ 的情况。各方向采样值不可直接相加作为功率。

固定物理尺寸加密网格，再扩大窗口。检查开口面积、透过比例、最外圈
场强占比及最大照明像素中心半径与焦距绝对值之比。任一方向频率超出
奈奎斯特范围时标记 beyond_nyquist。透镜沿单个像素轴的相位变化上界
超过 π 时标记 lens_undersampled。仍需检查入射场混叠和边缘离散误差。
请保留输入和诊断结果。本例无实测数据。
