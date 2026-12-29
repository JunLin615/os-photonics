# Coherent scattering image / 散射场相干成像

```python
from os_photonics import solve

case = dict(task="scatterimage", source="synthetic", irradiance_W_m2=1e6,
            device=dict(task="voxeliter", wavelength_nm=532, pitch_nm=20,
                        cells=[dict(ijk=[0,0,0], n=1.5)]),
            axis=[0,0,1], x_axis=[1,0,0], na=0.8, magnification=20,
            x_m=[-1e-6,0,1e-6], y_m=[-1e-6,0,1e-6],
            detector=dict(shape=[1,1], pitch_m=[2e-6,2e-6], center_m=[0,0]))
out = solve(case)["result"]
print(out["collected_W"], out["detector"]["active_W"])
case["device"] = dict(task="voxeliter", wavelength_nm=532,
                      sphere=dict(radius_nm=50, diameter_cells=3, n=[1.5,0.01]))
case["analyzer"] = [[0,0],[1,0]]
print(solve(case)["result"]["selected_W"])
```

## Optical assumptions

Use a [voxeliter](voxeliter.md) device with its original right-handed coordinates,
host, phase origin, transverse incident polarization and vacuum wavelength.
Irradiance I in W/m² is measured normal to the incident ray. Only the scattered
wave is imaged. The incident wave and its interference, near-field pickup,
interfaces, aberrations and detector responsivity are excluded. Exciting fields
at dipoles are not detector-plane measurements. A failed source solve returns
source_unresolved without image or pixel powers.

An ideal lossless sine-condition objective collects outward rays around axis,
with 0 < na ≤ host index n. Provide an orthogonal unit x_axis. The image-plane
y_axis is axis × x_axis. Use the same medium on both sides with magnification
magnitude M. The tube lens uses a paraxial Fourier transform. Check that the
image sine na/(n M) is small. The supplied x_m,y_m are strictly increasing
physical image positions in metres (at least two each). A displacement along
x_axis by Δ maps to −MΔ in the image. The optical origin maps to image zero.

For each direction u the code reevaluates the coherent moment sum at its
own quadrature nodes. This avoids interpolating a sampled intensity pattern.
With exp(−iωt), k in nm⁻¹ and r in nm, the far-field vector in nm is

```text
F(u) = k² (Id − u uᵀ) Σ pⱼ exp(−ik u·rⱼ)
P = eθ · F,  S = eφ · F
B = (P cosφ − S sinφ, P sinφ + S cosφ)
A(X,Y) = √I × 10⁻⁹ × K/(2πM) ∫ B √cosθ exp[−i K (uₓX + uᵧY)/M] dΩ
```

K=10⁹ k in m⁻¹. Direction cosines uₓ,uᵧ use the image axes. The lens transports
local p,s to radial and azimuthal pupil components. The sine-condition pupil
area Jacobian contributes cosθ and the power-preserving amplitude transport
contributes 1/√cosθ. Omit a common lens phase. field_sqrt_W_per_m stores A in
√W/m as [row y][column x][component x,y][real,imaginary]. Parseval gives
collected_W = I × 10⁻¹⁸ ∫ |B|² dΩ. The image is formed coherently across angles.

stokes_W_m2 uses [I,Q,U,V] with U+iV=2 Aₓ conj(Aᵧ) before the analyzer.
[solidangle](solidangle.md) instead reports rotating p,s channels using
conj(P) S. Compare their total collected_nm2 directly. Their V sign and
axes must be converted for polarization comparisons. An optional analyzer
is a fixed complex unit Jones vector a. selected_W integrates |a†B|² with
the same power scale. Output irradiance_W_m2 is |a†A|², or |A|² if omitted.
[detector](detector.md) takes this density divided by selected_W and uses
selected_W as full-plane power. The sampled window retains its missing power.

## Sampling checks

For cone_polar N (default 6, range 2…48) and cone_azimuth L (default 12,
3…96), use 2N Gauss nodes in √cosθ and 2L azimuth midpoints. diagnostics.changes
reports absolute changes when halving one count at a time with coarse azimuths
starting at zero. Inspect image changes as well as integrated powers. Check
the optical balance, angular refinement, spatial discretization and image
extent separately. Image height times width is limited to 65536 samples
and 4NL times that count to 10⁷. step_limit_m = λvac M/(4 na) uses the
intensity bandwidth. Sampled status alone does not certify convergence.

Run `node tests/scatterimage.cjs`. For one transverse dipole the cone fraction
is (4−3c−c³)/8 with c=cosθmax. The example gives 0.248, about 12.755 fW
collected and 0.843 fW in the central pixel. Tests also check the independent
on-axis amplitude integral π∫(1+μ)√μ dμ from c to 1, the orthogonal analyzer
power, complex translation phase, circular handedness and an off-axis sphere.
Increasing a 40 µm square image from 25×25 to 49×49 samples with N=8,L=24
changes its captured fraction from 0.93479 to 0.93498.

## 中文说明

输入 [voxeliter](voxeliter.md) 器件，沿用其右手坐标、背景折射率、相位原点、横向入射
偏振和真空波长。输入辐照度 I 是垂直入射方向的 W/m²。此模型只对散射光成像，不含入射波
及其干涉、近场耦合、界面、像差与探测器响应率。偶极点激励场不能直接作为探测器读数。
源求解失败时返回 source_unresolved，省略图像与像元功率。

理想无损正弦条件物镜绕 axis 收集出射方向，0 < na ≤ 背景折射率 n。给出与 axis 垂直的
单位向量 x_axis，以二者叉积定义 y_axis。物像两侧同介质，放大倍率大小 M。筒镜采用近轴
傅里叶变换，请检查像方正弦 na/(n M) 足够小。x_m、y_m 是严格递增的像面坐标（米），
每轴至少两个采样点。原点成像在零点，沿 x_axis 的位移 Δ 对应像面位移 −MΔ。

按上式从复偶极矩重新计算收集方向的矢量远场。物镜把局部 p、s 分量转为径向和方位分量，
积分时乘 √cosθ，保证全像面功率归一。各方向相干叠加，省略共同透镜相位。
field_sqrt_W_per_m 单位为 √W/m，顺序为 [y 行][x 列][x 或 y 分量][实部、虚部]。
检偏前 stokes_W_m2 采用 U+iV=2 Aₓ conj(Aᵧ)。solidangle 的局部基随方向旋转，
用 conj(P) S，故可直接比较收集总截面，比较偏振时须转换基与符号。
可选 analyzer 为固定复单位琼斯向量 a，selected_W 是检偏后总功率。输出
irradiance_W_m2 为 |a†A|²，省略检偏器则为 |A|²。detector 使用全平面归一密度
与实际功率，保留有限窗口漏失。

极角在 √cosθ 上用高斯求积，方位角用等距中点。diagnostics.changes 分别报告两轴
节点数减半引起的绝对变化。应分别核查光学平衡、角采样、空间离散和像面窗口。
像面强度采样步长上限为 λ真空 M/(4 na)。示例单横向偶极收集比例 0.248，
约 12.755 fW，中心像元约 0.843 fW。测试另核对轴上解析积分、正交检偏功率、
平移复相位、圆偏振符号与偏轴球体。40 µm 方窗在 N=8、L=24 时从 25×25 加密至
49×49，窗口收集比例由 0.93479 变为 0.93498。
