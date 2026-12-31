# Modal RCWA / 分层条纹本征模

With NumPy installed / 安装 NumPy 后

~~~sh
python -I -m os_photonics --python-example rcwa | python -I -m os_photonics.rcwa
python -I tests/rcwa.py
~~~

Use rcwa.solve(**arguments) or archive the same request as utility rcwa.
Give vacuum wavelength_nm, period_nm along x, layers in +z order, and
positive real incident_n and substrate_n (default air). Each layer lists
segments [width_nm, n] from −period/2 to +period/2, then applies optional
shift_nm in +x. Supply positive n or [n,k] for n+ik, k≥0 at this wavelength.
A unit plane wave travels toward +z at signed angle_deg toward +x in the
xz plane. Infinite periodic, y invariant, isotropic, nonmagnetic material.
Use exp(−iωt). Re-evaluate dispersive indices for every line.

从周期左端向右依次给出各段宽度及单频折射率，宽度之和等于周期。
整层平移不改变相位原点。沿 +z 逐层输入，外部介质透明，入射角向
+x 为正。仅限各向同性非磁性、沿 y 不变的无限周期结构，各波长另算材料。

For cutoff M, retain orders −M through M. Analytic interval integrals
give the convolution E of ε and B of 1/ε. With K diagonal in kx/k0,
the squared longitudinal indices are eigenvalues of E−K² for s and
B⁻¹(I−K E⁻¹ K) for p. Match U,V at each interface and eliminate
reflection from the exit back to the entrance using only decaying or
propagating factors. U,V are Ey,−Z0 Hx for s or Z0 Hy,Ex for p, with
unit incident U. samples request these complex Fourier coefficients
in increasing order at local_nm from the top of zero-based layer.
Layer absorption is the difference of net normalized boundary fluxes.
For a propagating order, amplitude is a power wave [real,imag] with
s=+y, p=s×direction and origin x=0 at the entrance (R) or exit (T).
Square its modulus for power fraction. The reflected p has negative Ex.

对各段解析积分得到介电常数及倒数的卷积，沿 z 作本征分解。
从出口回推反射，再前推各层复场。内部场为从负到正级次的傅里叶系数，
层号从零开始，深度相对本层上表面。层吸收为净通量差。传播级复振幅
以功率归一，反射 p 轴朝负 x，首末界面 x=0 为相位参考。

Supply two increasing harmonic cutoffs. tolerance gates the largest
complex order change, total R,T,A changes, individual layer absorption
changes and fine balance residual. This sampled check excludes internal
field convergence. Inspect conditioning near resonances or repeated
eigenvalues. Exact cutoffs can be unsupported. Dense work grows cubically
with order count per layer. Keep source and numerical settings with both
solutions. No measured data enter the example.

双截断对照不保证局部场、共振和未采样波长的精度。截止附近可能拒绝求解。
合成测试与有损平膜对照误差小于 1e−12。换算切向场后，以各自示例
对照独立 harmonic 网格和 yee2d 细网格，逐级复振幅、功率及总吸收最大差
分别为 s 0.006995 / 0.011084、p 0.008711 / 0.004400。两个时域原判据
仍为 unresolved。The Yee records remain unresolved under their own tests.

## Conical incidence and material loss / 锥形入射与分材吸收

Use `rcwa.conical(**case)` in Python or add `polarization="jones"` to
the same case for `rcwa.solve`, utility rcwa or the module CLI. The original
s and p interface remains in-plane. This synthetic example needs NumPy.

~~~sh
python -BI -m os_photonics.rcwa <<'JSON'
{"source":"synthetic","wavelength_nm":600,"period_nm":690,
 "angle_deg":23,"azimuth_deg":41,"incident_n":1.08,"substrate_n":1.3,
 "polarization":"jones","harmonics":[8,16],"tolerance":0.000001,
 "layers":[{"thickness_nm":73,"shift_nm":45,
            "segments":[[71,1.2],[183,[2.3,0.07]],[436,[1.7,0.013]]]},
           {"thickness_nm":98,"shift_nm":-101,
            "segments":[[477,[1.9,0.03]],[213,1]]}],
 "samples":[{"layer":0,"local_nm":73},{"layer":1,"local_nm":0}]}
JSON
~~~

Use the same centered segments, phase origin, time sign and transparent
half-spaces as above. The signed angle θ is now toward (cos φ,sin φ,0)
with φ = azimuth_deg. Incident s = (−sin φ,cos φ,0). Each propagating
order specifies its direction, s perpendicular to the lateral wavevector
in the incident s hemisphere (incident s at normal emergence) and
p = s × direction. For complex unit input v in p,s order, multiply
`jones` by v to get the two power waves. `power` lists pure p and s
incident efficiencies. All complex numbers end in [real,imaginary].

给出方位角 φ（从 +x 向 +y），入射角 θ 沿该方位有符号。沿用上文的
相位原点、时间符号与透明外介质。入射 s 取 (−sin φ,cos φ,0)，出射 s
与横向波矢垂直且朝向入射 s 所在半球，法向出射沿用入射 s。两侧均取
p = s × 传播方向。传播级给出本地轴、复功率波矩阵（行列均按 p,s）及
两种纯偏振的效率。所有复数末维为实虚部对。

In `fine.fields`, E and Z0H have indices [order,xyz,incident] before
complex packing, from order −M to M, with unit incident peak electric
field per input column. At x,y in nm multiply each order by
exp(i k₀ (kx_over_k0 x + ky_over_k0 y)) and sum. For local normal
electric field within a segment, synthesize Dx_over_eps0 instead of
Ex and divide by that segment's relative permittivity. Choose material
side explicitly at a wall. Scaling the incident amplitude to E₀ V/m
gives incident normal irradiance |E₀|² incident_flux_factor / (2 Z₀).
For any power matrix F (R,T,A, field flux, layer_absorption or
segment_absorption at a given layer and segment), use v†Fv for the
fraction of incident normal power on the **whole** period.

细网格内场 E、Z₀H 按 [级次,笛卡尔分量,入射偏振] 排列，每列入射电场
峰值为一。按给出的横向波数比和真空波数恢复横向相位，再对级次求和。
局部 Ex 应由 Dx_over_eps0 重建后除以所在段相对介电常数，界面自行选侧。
入射电场峰值 E₀ 对应法向辐照度 |E₀|² incident_flux_factor / (2 Z₀)。
R、T、A、层内通量、分层和逐段吸收均为厄米矩阵，单位入射向量 v 的
功率份额是 v†Fv，分母为整个周期入射法向功率。

Let K stack the diagonal x,y wavevector ratios and J stack −Ky,Kx.
For tangential e and h = Z₀(Hy,−Hx), the derivatives with respect
to i k₀ z are (I−K E⁻¹ Kᵀ)h and (diag(B⁻¹,E)−J Jᵀ)e using the
convolutions above. Diagonalize the product and match both tangential
vectors by the backward reflection sweep. Layer losses use boundary
flux differences. Segment losses integrate k₀ Im(ε) |Efield|² using
the reconstructed normal field, exact interval Fourier products and
pairwise modal exponential integrals through z. The two calculations
share one truncated field. `layer_joule_error` compares their sums.

沿用上文介电常数与倒数卷积。求切向麦克斯韦算子乘积的本征模，匹配
切向电磁场，逆序递推反射。逐层吸收取边界净通量差。逐段耗散独立用
重建电场积分，横向解析积傅里叶基，深度解析积双向模指数乘积。两者
共用同一截断解，layer_joule_error 为逐层两法偏差。

Run `python -BI tests/rcwa_conical.py` after installation with Node.
It checks normal and signed in-plane incidence, uniform films, a thick
layer, tangential continuity, 24×24 Gauss integration per segment and
the independent [crossed](crossed.md) Padé propagation at M=2. At that
cutoff the largest Jones entry and layer loss entry gaps are about
1.0e−12 and 2.0e−12. For v=(1,i)/√2, A changes from 0.1120590 at M=8
to 0.1121111 at M=16. The largest change is 0.0007925, unresolved at
1e−6. The gate uses matrix spectral norms for order, R/T/A, layer and
segment changes, fine balance and fine layer Joule gaps. Segments are
flattened in layer order in changes only. This excludes pointwise field
convergence. Refine separately near walls and resonances. Cutoffs and
singular mode bases may be unsupported. Limited to infinite 1D periodic,
scalar passive nonmagnetic layers. No finite edges or measured fields.

安装后按上述命令核对法向、面内入射、均匀膜、厚层、切向连续性、逐段
高斯求积和 crossed 独立轴向传播。合成算例 M=8 到 16 最大差 0.0007925，
按 1e−6 仍未决。取各传播级、总反透吸、逐层逐段矩阵变化以及细网格
守恒和逐层两法偏差的最大谱范数，changes 中各段按层顺序展开。未核
点值收敛，界面和共振附近须另行加密。截止与奇异模基可能无法求解。
限一维无限周期、标量无源非磁性分层，不含有限边缘和实测场。

## Finite gates over Jones orders / 角谱合成与逐级开窗

After installation run `python -BI tests/rcwa_receiver.py`. Use
`rcwa_receiver.expose(**job)` or pipe the same JSON job to
`python -BI -m os_photonics.rcwa_receiver`. Keep the original trusted
responses and job for replay. For example, let r be the complete result
from the conical example above.

~~~python
from os_photonics import rcwa_receiver
beam = dict(response=0, normal_W_m2=1000, phase_rad=0, jones=[[.6,0],[0,.8]])
gate = dict(side="T", center_nm=[31,-48], size_nm=[325,240], distance_nm=300,
            start_fs=1.5, duration_fs=18, analyzer=[[.8,0],[0,-.6]])
job = dict(responses=[r], beams=[beam], windows=[gate, dict(gate, orders=[0])])
print(rcwa_receiver.expose(**job)["results"])
~~~

Approximate a spot with a caller-sampled coherent angular spectrum. Each
beam selects a zero-based response for one direction and frequency on
the same device. Supply unit p,s complex pairs and phase at x=y=z=t=0
on the front surface. normal_W_m2 is the beam component's separate
normal irradiance. Include angular quadrature weights in amplitude
before squaring. Equal group names (default shared) interfere. Different
names add energies. To normalize a spot, integrate side I over the
reference aperture first. Finite angular sampling can repeat the spot
outside the window. Vary directions and aperture size independently.

以多方向、多频离散角谱近似光斑，每束按从零起的 response 选同一器件的
一个入射工况。给出单位 p,s 复向量、前表面时空原点相位与单分量法向
辐照度，求积权重先乘振幅再平方。同名 group 相干（默认 shared），异组
能量相加。先用 I 面参考窗标定总量。有限角采样可能使光斑周期重复，
须单独改变角采样和窗口。保留完整原响应及输入用于复算。

I and R observe before the front surface, T after the last surface at
nonnegative distance_nm. Use independent axis-aligned rectangles in x,y
and box shutters. Optional orders select integer m across all beams
before coherent addition. Missing propagating orders contribute no waves.
An optional unit complex analyzer projects each ray onto its own local
p,s combination before propagation. The code integrates signed outward
(incident for I) cycle-averaged normal Poynting flux using exact space
and time sinc products for every pair. It retains beat terms and drops
optical sum frequencies. self_J sums single waves, interference_J retains
cross terms, and change_J is fine minus coarse total energy. Cost grows
quadratically with selected waves. Check response_status separately.
No evanescent terms, finite grating edges, detector feedback, spectral
envelopes or automatic angular error bounds.

I、R 在首面之前，T 在末面之后，距离为非负数。矩形窗平行器件表面，
按 x,y 给中心和全宽，快门按起点和时长。可先选共同级次，再逐方向投影到
各自局部 p,s 复检偏轴。只含传播级，逐对解析积时空拍频项，忽略光频
和项，保留带符号法向能流，I 取入射为正，R、T 取出射为正。分列自项、
干涉项、细减粗能量差，另查原响应状态。计算量随波数目平方增长。
不含倏逝场、有限器件边缘、接收回扰、谱包络或角采样误差界。

Synthetic three-beam test at 600 and 605 nm, 18 fs gate / 合成三束双频
18 fs 曝光。Independent 18³ Gauss integration / 独立时空高斯求积核验。
T 5.21738e−26 J, T(m=0) 2.57139e−26 J, R 4.36027e−24 J. Input
truncations remain unresolved / 原谐波加密仍未决。
