# Imaging through a dielectric substrate / 透过介质基底成像

```js
const run = require("./os_photonics/interfaceimage.cjs")
const sample = {"task":"interfaceimage","source":"synthetic","body":{"semiaxes_nm":[12,8,6],"n":[1.55,0.02],"wavelength_nm":800,"substrate_n":1.5,"height_nm":40,"angle_deg":30,"polarization":"p"},"na":1.4,"magnification":20,"irradiance_W_m2":1000000,"x_m":[-0.000001,0,0.000001],"y_m":[-0.000001,0,0.000001]}
const r = run({...sample, detector:{shape:[1,1],center_m:[0,0],pitch_m:[2e-6,2e-6]}})
console.log(r.status,r.collected_W,r.detector.active_W,r.diagnostics)
```

Supply an [interfacebody](interfacebody.md) request in body. Its assumptions
and limits apply, including the electric dipole approximation and transparent
substrate index at least that of the host. The objective below z=0 accepts
inner_na ≤ substrate_n sinθ ≤ na about −z. Default inner_na is zero. Set it
to background_n to isolate the supercritical annulus. Only the scattered field
is imaged. The uniform transmitted illumination is excluded. The objective
has ideal sine mapping, no losses or aberrations. Assume the same index on the
image side as the substrate and small image_sine = na/(substrate_n × magnification).

body 使用 interfacebody 输入，沿用其电偶极近似及全部适用条件。透明基底折射率不低于背景。
物镜位于 z=0 下方，沿 −z 收集。数值孔径范围为 inner_na 到 na，内孔径默认零。
把 inner_na 设为上方介质折射率可单独收集超临界环带。仅成像散射光，排除直通照明。
物镜满足正弦条件，无损无像差。假设像方与基底折射率相同，像方近轴。

## Reference and polarization / 参考面与偏振

Use exp(−iωt), incident unit field at the particle center before reflection.
The object reference plane is the interface z=0. Remove common objective and relay
phase. The lab x and y vectors remain fixed even for propagation toward −z.
With host wavenumber k in nm⁻¹, m the substrate/host index ratio, ray azimuth φ,
q = m sinθ, v = m cosθ and w = √(1−q²) on the outgoing branch, set
r = (cosφ,sinφ,0), t = (−sinφ,cosφ,0). For p = interfacebody.moment_nm3,

```
A = √m k² exp(i k height_nm w)
R = A [2mv/(v + m²w)] (w r·p + q p_z)
T = A [2v /(v + w)] t·p
F = R r + T t
```

The radial and azimuthal components use reciprocal Fresnel transmission.
The √m factor converts substrate to host irradiance normalization.
When q>1 the propagation factor decays with height. The objective transports
the ray p basis to r and its s basis to t. The longitudinal dipole contributes
through R. Integrate |F|² dΩ in substrate solid angle for collected_nm2.
With K = k m × 10⁹ / magnification, image position X in m and incident
irradiance I perpendicular to the incoming beam in W/m²,

```
E(X) = √I × 10⁻⁹ K/(2π) ∫ √cosθ F exp(−i K sinθ r·X) dΩ
collected_W = I × 10⁻¹⁸ collected_nm2
```

The negative Fourier sign gives an inverted image. The √cosθ weight makes the
whole-plane integral of |E|² equal collected_W by Parseval. The complex
field_sqrt_W_per_m[y][x] and Stokes [I,Q,U,2 Im(Ex Ey*)] precede the optional
unit Jones analyzer. The last component uses fixed lab axes, with no automatic
handedness change. Project with analyzer† for selected_W and irradiance_W_m2.
Ordinary and supercritical powers add across the pupil. Their complex fields
interfere within a finite [detector](detector.md) pixel.

时间因子 exp(−iωt)，反射前入射场在粒子中心取单位幅度。物平面参考为界面 z=0，
移去物镜与中继共同相位。传播沿 −z，仍使用实验室 x、y 轴。上述 k 为背景波数（nm⁻¹），
m 为基底与背景折射率之比。互易透射系数配合 √m 换算辐照度。q>1 时从粒子到界面的
相位因子转为指数衰减。物镜将 p、s 分量旋转至径向和方位向，纵向偶极通过 R 贡献。
负傅里叶相位对应倒像，√cosθ 权重保证全像面能量归一。输出分析器前的 [y][x] 复场
与 Stokes，第四分量固定为 2 Im(Ex Ey*)，不按传播方向自动翻转。可选单位 Jones
分析器作共轭投影。普通光与超临界光在瞳面功率可相加，在有限像元内需先作相干场叠加。

## Numerical checks / 数值检查

A failed source refinement gives source_unresolved. Separate radial quadratures
at q=1 use eight Gauss nodes per panel. Defaults radial_panels=3 and
azimuth_nodes=16 are both doubled. Compare diagnostics.radial and azimuth
against halving one at a time, shifting the azimuth grid. These are changes,
not certified bounds. Check the intensity step limit λ₀ M/(4 na), finite
window and pixel coarsening separately. The grid allows up to 16384 points,
radial_panels 1–48, azimuth_nodes 6–96 and at most 20 million fine ray-point pairs.

合并临界角两侧的积分之前分别求积。源积分未通过加密检查时返回 source_unresolved。
默认径向每段 3 个面板、每面板 8 个高斯点，方位角 16 点。两者各加倍并分别粗化比较，
方位网格同时错位。变化量不保证误差上界。另查强度采样间距 λ₀ M/(4 na)、有限窗口和像元粗化误差。

Run `node tests/interfaceimage.cjs` to check the on-axis complex field against
forward transmission integrated in host coordinates, full-hemisphere power
against interfacebody and the homogeneous dipole cone limit. In the synthetic
example the collected power is 1.07246 fW, of which 60.22% is supercritical.
The central 2 µm square pixel receives 0.04490 fW. Coarsening changes it by
0.00232 fW. The window is not renormalized to the collected power.

测试由上方介质坐标下的正向透射独立积分校验轴上复场，并检查基底全半球功率和均匀介质
偶极极限。合成样例收集功率 1.07246 fW，其中超临界分量占 60.22%。中心边长 2 µm 的
像元接收 0.04490 fW，粗化变化 0.00232 fW。保留窗口外的功率。
