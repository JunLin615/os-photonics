# Finite-aperture core–shell images / 有限孔径核壳球成像

```js
const run = require("./os_photonics/shellimage.cjs")
const input = {"task":"shellimage","source":"synthetic","sphere":{"wavelength_nm":532,"radius_nm":60,"core_radius_nm":32,"core_n":[1.7,0.03],"shell_n":[1.3,0.01],"diameter_cells":3},"na":0.8,"magnification":20,"irradiance_W_m2":1000000,"x_m":[-0.000001,0,0.000001],"y_m":[-0.000001,0,0.000001],"detector":{"shape":[1,1],"center_m":[0,0],"pitch_m":[0.000002,0.000002]}}
const image = run(input)
console.log(image.status, image.detector.active_W, image.voxel_difference)
```

The synthetic example uses a unit x-polarized plane wave along +z, time dependence
exp(−iωt), with the sphere centered at the origin. Incident irradiance sets the
power scale in W/m². Only scattered light is imaged. There is no transmitted plane
wave or external phase reference. Use a circular ideal sine-condition objective
collecting about +z and a paraxial image in the same host. Check
`diagnostics.image_sine` = NA/(host index × magnification) is small. No defocus,
interfaces or aberrations. Vacuum wavelength and radii in nm, focal coordinates in
m, complex indices [n,κ]. See [coatedsphere](coatedsphere.md) for radial limits.
`source` names the provenance. The optional analyzer is a unit complex Jones vector
in transported x,y coordinates. Projection conjugates the analyzer.

合成算例为球心位于原点、沿 +z 入射的 x 线偏振平面波，时间因子 exp(−iωt)。
入射辐照度单位为 W/m²。仅计算散射光，不含透过平面波或外参考。理想圆孔正弦条件物镜沿 +z
收集，同一背景介质内近轴成像。请确认 image_sine 足够小。忽略离焦、界面和像差。
真空波长和半径用 nm，像面坐标用 m，折射率为 [n,κ]，径向适用范围见 coatedsphere。
source 记录来源。可选 analyzer 为物镜旋转后 x,y 基底的单位复 Jones 向量，以其共轭作投影。

## Amplitude and power / 振幅和功率

For host wavenumber k in nm⁻¹, radial and tangential pupil fields are
i S2 cosφ/k and −i S1 sinφ/k in nm. Rotating them into the image basis gives

```
P = i(S2+S1)/(2k)           Q = i(S2−S1)/(2k)
X = P + Q cos(2φ)           Y = Q sin(2φ)
⟨|X|²⟩ = |P|² + |Q|²/2     ⟨|Y|²⟩ = |Q|²/2
```

The cross term averages to zero on each ring. Integrating these averages against
2π sinθ dθ gives x_nm2 and y_nm2. Multiply their sum by 1e−18 and incident
irradiance for collected_W, or weight them by analyzer component powers first
for selected_W. For coherent fields at image polar coordinates (r,α), the negative
Fourier phase replaces the two pupil components by their azimuthal averages

```
(P J0(u) − Q J2(u) cos(2α), −Q J2(u) sin(2α))
u = K r sinθ,     K = k × 1e9 / magnification
```

Integrate against 2π sinθ √cosθ dθ and multiply by √I × 1e−9 K/(2π), using
the [scatterimage](scatterimage.md) phase convention. This yields
`field_sqrt_W_per_m[y][x]` in √W/m before analysis. Project each coherent
sample before squaring for irradiance. [Detector](detector.md) integrates the
bilinear interpolant on active pixel rectangles. The normalization is selected_W
over the entire ideal image. The sampled window is never renormalized to unity.

k 为背景波数，单位 nm⁻¹。径向及切向场分别为 i S2 cosφ/k、−i S1 sinφ/k，旋转至横向基后
圆环平均交叉项为零。x_nm2、y_nm2 为两个分量在圆孔内的收集截面，相加并乘以 1e−18 与入射
辐照度得到 collected_W。先按分析器分量模平方加权则得到 selected_W。相干像面场按上式用
零阶、二阶贝塞尔函数解析积分方位角，采用 scatterimage 的负傅里叶相位。输出为分析器前
[y][x] 两分量复场（√W/m），投影后取模平方。detector 在像元有效矩形上积分双线性插值，
按全像面 selected_W 归一，保留窗口外和未覆盖区域。覆盖不足时 active_W 可为 null。

## Numerical checks / 数值检验

* Simpson integration in 1−√cosθ uses even `intervals` from 4 to 128 (default
  16), then doubles it. `polar_change` compares fine minus coarse. The Bessel
  power series requires u ≤ 12, limiting the window radius. The image grid has
  at most 16384 points, with 3 × intervals × points ≤ 2 million.
* `sphere.diameter_cells` requests an additional [shellgrid](shellgrid.md)
  solve and scatterimage of the ordered effective device, subject to both
  models' limits. Omit it for the radial calculation alone. Radial warnings
  give source_unresolved. Check grid.status and voxel_image.status separately
  before using voxel_difference (voxel minus radial). Comparisons include the
  maximum norm of the complex field difference and the sum of absolute covered
  pixel power differences. These are changes, not certified bounds.

极角采用 1−√cosθ 变量下的辛普森积分，intervals 为 4 到 128 的偶数，默认 16，再加倍。
polar_change 给出细减粗的差值。贝塞尔级数限定 u ≤ 12。像面最多 16384 点且
3 × intervals × 点数不超过两百万。指定 sphere.diameter_cells 后额外调用 shellgrid 和
scatterimage，适用两者的规模限制。省去它可单独算径向模型。径向警告会令状态为
source_unresolved。另查 grid.status 和 voxel_image.status。voxel_difference 为体素减径向，
另含最大复场差范数和已覆盖像元功率绝对差之和。差值不保证误差上界。

Run `node tests/shellimage.cjs` for a direct 48-azimuth complex-field sum, a
transverse dipole limit, analyzer and detector checks. With the input above, the
radial collected cross section is 104.83306 nm², including 0.78552 nm² in y.
For 9 evenly spaced samples on each axis over the same ±1 µm extent, the
covered pixel receives 7.06089 pW instead of 6.94070 pW on the 3×3 grid.
At 9×9, coarsening to 5×5 changes it by 0.02402 pW. For 2, 3 and 4 cells across
the sphere, the 9×9 pixel differences are −0.78424, −0.38311 and −0.21611 pW.

上述测试包括 48 方位角直接复场求和、横向偶极极限、分析器与像元检查。示例径向收集截面
104.83306 nm²，其中 y 分量 0.78552 nm²。保持各轴 ±1 µm 范围，将采样从 3×3 加密到 9×9，
单个像元功率由 6.94070 变为 7.06089 pW。9×9 粗化至 5×5 的变化为 0.02402 pW。
9×9 下球直径 2、3、4 格的像元偏差依次为 −0.78424、−0.38311、−0.21611 pW。均为合成结果。
