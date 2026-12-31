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

### Finite cut with physical edges / 有限条阵列的真实边缘

```sh
python -BI -m os_photonics.rcwa_patch <<'JSON'
{"source":"synthetic","wavelength_nm":600,"period_nm":120,"layers":[{"thickness_nm":40,"segments":[[40,1],[80,[1.4,0.03]]]}],"angle_deg":25,"azimuth_deg":35,"periods":2,"length_y_nm":80,"pitch_nm":40}
JSON
```

Use `rcwa_patch.solve(**case)` with NumPy. The first six keys above also
feed `rcwa.conical` with harmonics and tolerance in vacuum. Repeat the
shifted periodic profile along x, then cut at cell boundaries. Period
index floor(periods/2) has center x=0, even for an even count. Clip y
symmetrically to length_y_nm, start z at zero and include all layers.
Every face and shift must align with pitch_nm relative to the box.
origin_nm locates cube [0,0,0]. All exterior space is vacuum. Edge
currents interact via the open3d outgoing Green function. Compare
different physical widths separately from resolution. A window on
periodic orders retains the infinite device and misses this interaction.

上例前六项加谐波截断和容差可直接供真空中 rcwa.conical 使用。
先平移周期剖面再切割，沿 x 从零起编号，第 floor(periods/2) 周期以
x=0 为中心。y 关于零对称，首面 z=0。层厚、各段宽、平移、y 全长均为
格距整数倍。origin_nm 给出首格格心，盒外真空。开放格点格林函数
联立两端及侧边电流。分别扫描物理宽度和网格密度。无限周期的角谱
曝光窗无法改变结构边缘。

For unit incident electric Jones v in basis_ps (p,s), exp(−iωt),
phase zero at the origin, contract each complex power matrix as
v† M v. Cross sections in nm² multiply the irradiance normal to the
beam times 10⁻¹⁸ for watts. Cell loss uses the 12 staggered edges per
cube with one quarter weight. See period_layer_segment for the zero-based
mapping to period and original layer/segment totals. edge_E retains each
fine edge component for both inputs. All complex pairs are real, imaginary.
For each unit lattice direction u in rays, amplitude_nm @ v gives the
scattered Cartesian shell vector F. Its squared norm gives nm²/sr.
Phase uses the transform exp(−i q·r/h), q=2 asin(π h u/λ) componentwise,
h=pitch_nm. F includes the positive square root of the lattice solid-angle
Jacobian. This excludes the incident beam. Only the small-h limit has
the continuum spherical wave convention F exp(ikr)/r.

入射电场按 basis_ps 的 p,s 单位向量 v 组合，时间 exp(−iωt)，原点零相位。
复数末维实虚对。用 v† M v 求截面 nm²，乘垂直于光束平面的辐照度及
10⁻¹⁸ 得瓦。逐格吸收取十二条棱各四分之一权重，period_layer_segment
关联从零编号的周期、原层和原段。edge_E 保留两种输入的细阶棱场。
每个单位格点方向 u 对应三行两列 amplitude_nm，乘 v 得散射矢量 F，
模方为 nm²/sr。按上式格点波矢保留相位，含正雅可比平方根，排除入射波。
仅连续极限对应自由空间球面波。

Require 0.15 ≤ 2πh/λ ≤ 1. Dense limits are 10 pitches per axis,
128 cells including air and 640 edges. backend=fft uses SciPy ≥1.12
and allows 20 pitches per axis. nodes (8–48) doubles contour and
radiation quadrature. Compare max_change with rtol for absolute edge
field change, residual and normalized power, balance and amplitude
errors. Normalize matrices by the fine total scattering plus absorption
operator norm (square root for amplitude, unit fallback at zero).
Failed iterative solves remain unresolved. This does not test grid
dispersion or material discretization.

格距约束同上，稠密限各轴十格、含空气共 128 格及 640 棱。FFT 需
SciPy ≥1.12，各轴最多二十格。nodes 加倍检查轮廓与角积分。rtol
检查棱场绝对差、残差、截面与平衡归一误差及复振幅差，截面按细阶
散射加吸收矩阵谱范数归一，振幅用其平方根，零时取一。迭代失败仍
未决。未验证网格色散和材料离散误差。

Synthetic test / 合成检验 `python -BI tests/rcwa_patch.py` with Node and
SciPy. Analytic stripe translation phase and independent cubewave
Galerkin cubes, v=(0.6,0.8i), forward/backward rays ±z. Relative gaps
at h=40 → 20 nm / 解析平移相位与独立体积分法，格距减半的相对差。

| periods 周期数 | scatter 散射 | absorption 吸收 | complex F 复振幅 |
|---|---|---|---|
|1|17.45% → 7.59%|22.84% → 8.99%|8.92% → 3.71%|
|2|16.58% → 7.40%|21.85% → 8.77%|8.54% → 3.62%|

Two pitches give no convergence certificate / 两级网格未证收敛。

### Finite-array spectral gates / 有限阵列多色远场门

```python
from os_photonics import rcwa_patch

# case is the finite JSON above / case 为前述有限阵列字典
responses = [rcwa_patch.solve(**dict(case, wavelength_nm=w)) for w in (600, 611)]
beams = [dict(wavelength_nm=w, angle_deg=25, azimuth_deg=35, phase_rad=0,
              irradiance_W_m2=1e6, jones=[[.6,0],[0,.8]]) for w in (600, 611)]
gate = dict(ray=[0,0,-1], distance_nm=300000, solid_angle_sr=.0002,
            start_fs=999, duration_fs=19, analyzer=[[1,0],[0,0],[0,0]])
report = rcwa_patch.expose(responses=responses, beams=beams, detectors=[gate])
```

The module CLI also accepts this job with responses, beams and detectors.
Keep the original trusted responses for replay. Use one geometry and grid,
one response per exact (wavelength_nm, angle_deg, azimuth_deg), both angles
defaulting to zero on beams. Indices may vary with wavelength. Supply a
unit p,s jones pair and phase at the origin at t=0. irradiance_W_m2 is
perpendicular to each incident ray. Within a group (default shared),
sum F times the square root of irradiance, with phase
phase_rad − 2π(c t − distance_nm)/λ. Each detector uses a common Cartesian
unit transverse complex analyzer a (optional projection a†), a ray present in
the responses and a small solid angle about it. Integrate the squared norm
over a rectangular time gate with exact difference-frequency sinc factors.
Different groups add energies. Pair work is quadratic, scratch storage linear.

模块 CLI 同样接受 responses、beams 和 detectors。复算保留可信原响应。
同一几何和格距，按波长、角度和方位角精确匹配，两角默认零。不同波长
可用不同材料折射率。各束给单位 p,s 复向量、时空原点相位及垂直光束
截面辐照度。探测器按响应中的方向选一小立体角，可指定三分量复单位
横向检偏轴并取共轭投影。同组（默认 shared）按上式加场，异组加能量。
矩形门用差频 sinc 解析积分。计算量随束数平方增长，临时存储线性增长。

Only scattered light with vacuum far-zone propagation is included.
Distance is radial from the origin. Hold solid angle fixed, so the
inverse-square dilution cancels the area growth. Verify the far-field
limit, angular sampling and grid separately. No direct beam, optical sum
frequencies or detector dispersion. Check unresolved_beams separately from
coverage. Missing frequency, incidence or ray makes energy_J null.
covered_J retains all known self, same-frequency and beat terms. It
need not bound the full signal. missing_irradiance_W_m2 sums missing input
self terms, since plane waves have no finite total power.

仅散射光，按原点至真空远场径向距离延迟。固定立体角时面积增长抵消
距离平方衰减。需另核远场条件、角采样与格距。不含直射光、光频和项或
探测器频散。未决输入另查 unresolved_beams。缺频、缺角或缺出射方向时
energy_J 为空，covered_J 只含已知自项、同频干涉与拍频，不能作总量界。
平面波无有限总功率，缺失量以各束自项辐照度之和报告。

Synthetic / 合成 `python -BI tests/rcwa_patch_gate.py` checks 600/611 nm
against independent 48-node direct time integration. With a transverse
elliptical analyzer and a 19 fs shutter starting at 999 then 1035 fs,
beat_J changes from +1.18751e−28 to −1.82698e−28 J. 独立 48 点时域积分核对
同频与异频交叉项，椭圆检偏后 19 fs 门移后 36 fs，拍频项反号。

### Supported finite stripes / 分层支撑上的非贴格有限条阵列

```python
from os_photonics import rcwa_patch_stack as patch
case = patch.example()
report = patch.solve(**case)
print(report["status"], sum(report["fine"]["heat_W"]))
```

With NumPy installed, pipe this input dictionary as JSON to
`python -BI -m os_photonics.rcwa_patch_stack`. Use the same physical
stripe layers and period as conical, cutting periods in x and length_y_nm
in y as for rcwa_patch. A plane wave in vacuum travels toward +z with
exp(−iωt), zero phase at the origin on the first stripe face. basis_ps
lists its real unit electric axes. Give a unit complex jones pair and
positive incident irradiance_W_m2 normal to the beam. After gap_nm of
vacuum (default zero), support starts at support_z_nm. Each laterally
infinite slab has integer cells of pitch_nm and passive epsilon_r (real
or [real,imaginary], real part ≥1). End with a real half-space without
cells. reflection_ps and transmission_ps relate tangential electric
components of the bare support at support_z_nm and substrate_z_nm.

安装 NumPy 后也可按上式将字典用 JSON 交给模块命令行。与 conical
共用物理条纹层序，沿 x 截取 periods 周期、沿 y 截取 length_y_nm，
原点与 rcwa_patch 一致。真空平面波朝 +z，首面原点零相位，时间因子
exp(−iωt)。按 basis_ps 给单位复偏振 jones 与垂直光束辐照度。
末层后可留 gap_nm 真空间隙，默认贴合。无限分层支撑从 support_z_nm
开始，每层给整格 cells、实部至少为一的无源相对介电常数 epsilon_r
（实数或实虚对），末项为透明半空间，省略 cells。裸支撑反透系数按
两端界面的切向电场定义，透射参考面在 substrate_z_nm。

Cell (0,0,0) is centered at origin_nm, half a pitch past the first support
plane. Stripe cells have negative z indices. Each parts entry gives
opposite corners of an actual material intersection, zero-based period,
layer, segment and index into cells. The solver volume-averages dielectric
contrast with air, splitting it equally among the four parallel Yee edges
per component. part_absorption_nm2 and heat_W use the same weights and
edge fields, in parts order. Heat assumes complete local thermalization.
Sharp-interface fields inside mixed cells are unresolved.

格心 (0,0,0) 位于 origin_nm，在支撑首面之后半格。条纹格 z 为负。
parts 逐块给出相交长方体两角坐标及从零起的周期、层、段和格索引。
相对真空介电差按体积平均，每分量均分到四条平行棱。分块吸收矩阵
和热功率按同一权重与棱场计算，顺序同 parts，假定吸收就地全部转热。
混合格内未解析界面场跳变。

Matrices in nm² act as v†Mv on incident p,s. Extinction against the
bare-support field equals patch absorption plus scattering up to balance.
Scattering counts only the induced field, including vacuum, substrate
within and beyond the vacuum cone, guided channels and loss of that field
in support slabs. This loss excludes background and interference and
cannot give total substrate heating. amplitude_nm uses the vacuum F
convention above with negative-z rays only, including reflected radiation.
For integer probe cell centers above all stripes or in the substrate,
read centered Cartesian E and Z0H (3×2 complex pairs), each relative to
incident electric amplitude. flux_ratio uses Re(E×Z0H*) for the supplied
drive. Interference is total minus background minus scattered flux.
Center averaging introduces pitch error.

截面矩阵按入射 p,s 计算 v†Mv。以裸支撑场求消光，与阵列吸收和散射
之和比较。散射只计感应场，含真空、基底普通及超临界辐射、导模和该场
在支撑层中的损耗。此损耗不含背景和干涉，不能推断支撑总发热。
amplitude_nm 用上文真空 F 定义，限负 z 方向，含支撑反射的辐射。
在阵列上方或基底内部给整数格心 probes，读取归一到入射电场的三维
E、Z0H 双列复振幅。按给定偏振求实部通量比，干涉项为总场减背景及
散射自项。格心平均有格距误差。

Use 0.15 ≤ 2πh/λ ≤ 1 and (2πh/λ)√max|ε_support| < 1.9. Dense limits
are 12 pitches per axis including gap, 128 cells, 640 edges, 8192 parts
and 512 support intervals. nodes (12–48) doubles the background and
radiation quadrature. Check changes against rtol as above, including
absolute scattered probe component changes. Test pitch separately.
Weak-loss peaks and previous grid failures remain open in #1990.

格距与预算见上。nodes 加倍检查背景及辐射求积，另查探头散射分量
绝对变化。格距须另验，弱损峰和旧格距差仍见 #1990。Synthetic / 合成
`python -BI tests/rcwa_patch_stack.py` checks normal-interface admittance,
first Born backscatter, equivalent vacuum spacer references, vacuum finite
body and probe interference. 双周期示例吸热 1.03729e−10 W，归一平衡残差
1.25e−9。已核法向导纳、一阶弱散射、真空间隙参考面、真空有限体与
探头干涉，未证网格收敛。

### Patch temperature return / 有限条阵列温度回读

Use workflow --example hot_patch with NumPy, SciPy and OS Physics
4862671c18c468db0846ba8eb2bf9dbadef81f23. patch_thermal.steady assumes
transparent support, steady illumination and full local conversion of patch
absorption to heat. Use a bench grid in metres with prescribed conductivity
and boundary conditions. origin_m locates the optical coordinate origin in
that frame, with parallel axes. Each piece generates uniform heat. Exact box
overlaps give both fractions of watts into cells and cell temperature weights
back to pieces. Incomplete coverage halts the loop, even for transparent pieces.

For each zero-based layer and segment named in laws, average temperature
over its volume across all periods. Add (dn_per_K + i dk_per_K) times the
change from reference_K to the input index. valid_K applies to that mean.
Unlisted segments stay fixed. Each iteration solves the entire array.
Inspect used_K, proposal_K, mapping powers and unrelaxed maximum residual.
Optical quadrature failure stops before the thermal solve. Convergence
does not certify spatial resolution, a unique equilibrium or thermal stability.
See tests/patch_thermal.py for an independent resistance chain.

用透明分层支撑，假设阵列吸热全部局部转热。origin_m 给光学原点在
同向热网坐标中的米制位置，热导和边界独立输入。按分片交叠体积双向
传递功率和温度，缺格即停。按从零起的层和材料段索引跨周期求体均温，
相对参考温度线性更新复折射率，未列段固定。适温范围针对均温。
按未松弛最大残差判停，求积失败不送热。几何固定，未计局部温差
导致的周期间失配，仍需检查格距、稳定性和多解。

### Finite emitters over lossy substrates / 有限照明与有损基片

Use NumPy and an installed copy. The steady example also uses OS Physics
(tested with 223ad8d6bdf02816ecc7521b261350a09e0aed25). Synthetic inputs only.

```python
from os_photonics import patch_beam as beam
out = beam.solve(**beam.example())
print(out["results"][0]["fine"]["states"]["interference"]["support_W"])
hot = beam.steady(**beam.hot_example())
print(hot["status"], hot["history"])
```

`python -BI -m os_photonics.patch_beam` accepts the solve arguments as stdin
JSON. Use 1–256 nonoverlapping boxes (low_nm to high_nm, arbitrary spacing,
one per period or split into segments). Vacuum z ≤ 0 faces a stack along +z.
The grid corner at [0,0,0] is on the first interface. Each of 1–32 incoherent
lines specifies vacuum wavelength_nm, one passive n or [n,k] per box, and
support layers with common interval counts and line-specific relative
permittivity. End in an absorbing half-space. The pitch and dense limits
above apply with coordinates inside ±12 pitches and total sampled support
depth ≤24. Boxes are cut at pitch boundaries, with volume-weighted
susceptibility for each direction on four surrounding Yee edges.

On each line use 1–32 coherent electric dipoles in vacuum above the array.
ijk gives the integer starting corner of an edge along +axis. The peak complex
P_over_eps0_V_m pair ([real,imaginary], exp(−iωt), common time origin) times
ε₀h³ gives dipole moment in C m, with pitch h in metres. Back-action changes
source work. The outgoing power plus total support dissipation and box heat
should match source_W. For each channel read the empty stack (background),
induced dipoles alone, coherent total and signed interference. layer_W covers
each slab, halfspace_W includes all flux entering the final medium. The
independent local edge sum window_W is [z,y,x], starting at xy corner first,
with xy shape, all slabs and depth intervals into the half-space. tail_W
is the full plane residual at depth. outside_xy_W subtracts both window and
tail from support_W. Do not add interference twice. Returned edges are in
half-pitch offsets from the centre of cell zero, paired with axis 0,1,2.

Compare nodes and twice nodes. Changes use L1 powers divided by the larger
fine source work (with or without array), field differences and linear
residual divided by peak drive. Include fine energy balances. No relative
guarantee for faint terms. The hot loop stops on unresolved quadrature.
Keep the bench grid and origin convention above. Give one law per box,
using its own volume-mean temperature. Move each corner by
(corner − anchor_nm) × alpha_per_K × ΔT componentwise, remesh and remap.
This prescribes free strain. Mechanical coupling, overlap after dilation and
support displacement are unsupported. Conductivity stays fixed. Only the
boxes and local window enter the thermal solve. Supply max_omitted_W to
stop when the absolute omitted power exceeds this budget. A converged local
iteration alone cannot establish a whole-substrate temperature.

用无重叠长方体逐周期或逐段给出实际位置，真空在 z≤0，向 +z 入射，
支撑末层为吸收半空间。每谱线独立给各段复折射率与支撑介电常数。
有限电偶极阵列在条带上方，ijk 是正向格边起点，峰值复极化除以 ε₀
按 V/m 输入，时间约定 exp(−iωt)。线内相干、线间功率相加。核对源功、
上行辐射、条带热和支撑总热。空支撑背景、感应场自项、总场和有符号
干涉项逐线分列。局部热窗按 z、y、x 存放，另列横向漏热及深层余热。
按较大源功归一化求积变化，微弱项相对精度须另验。每个条带独立按
体均温改复折射率并绕指定锚点三向自由伸缩，重新切格并双向传热。
未计约束力、支撑位移与导热系数变化，热态重叠拒算。

Synthetic check / 合成复算 `python -BI tests/patch_beam.py` checks the
uniform-substrate vertical dipole against a separate angular integral,
splitting an identical medium and six-neighbour thermal balance. 均匀极限
竖直偶极上行功率独立积分约 1.08940944 nW。同材拆层及六邻域热平衡已核。
两谱例 12→24 节点差 0.003784、0.008574 超过 0.001，停热。24→48 时
局部热回读两步，仅映射约 0.383 nW、窗外约 16.06 nW。可设 max_omitted_W
限制漏热。局部迭代收敛不能证明整片温度或格距精度。旧 20 nm 误差见 #1990。

### Integrate to the heat grid / 按热网接收支撑热

```python
from os_photonics import patch_support
job = patch_support.example()
result = patch_support.solve(**job)
print(result["status"], result.get("ledger"), result["mechanics"])
```

This uses the finite emitters above and OS Physics (tested at
1d6bcf4b501c8363d1d39e8699383ac269babc1c). The registered bench grid must
contain the original window, cover the moved stripes and fit the optical
sampling limits in xy and positive z. The interface point origin_m is
the lower corner of optical cell [0,0,0]. Supply thermal properties and
boundary conditions, without generation. The code enlarges the optical
window to enclose the grid, solves the fields again and integrates uniform
voxel work over exact intersections. Temperatures are cell averages.
The original window is a reporting region. added_lateral_W covers
additional area down to its bottom and added_depth_W includes the entire
footprint below it. The outermost fractional cells leave fringe_W.
outer_layer_W is full-plane slab absorption minus the enclosing box,
including the sampled interval in the final medium. tail_W is the flux
still entering the deeper half-space at the enclosing box bottom.

The sum of absolute omitted contributions across layers and lines bounds
the signed unassigned power **for this discrete calculation**. Pass
max_omitted_W to check that sum at both quadratures before heating.
mapped_change_W compares deposited support arrays. Neither check bounds
physical discretization error or temperature. Compare optical balance_W
(source less radiation, stripe heat, mapped support and unassigned power)
with thermal_balance_W (mapped heat plus prescribed boundary input less
net bath removal). The thermal solve covers the finite footprint only.

Supply support_laws in stack order after the stripe laws in the temperature
vector. Each plane uses its volume mean over the grid. Use the sampled
physical thickness for mechanics, including only the part of the last
medium above the grid bottom. A flat isotropic laminate with curvature
suppressed has a common equibiaxial strain e. Each layer has plane stress
E_Pa × (e − alpha_per_K × ΔT)/(1 − nu). Its stress times thickness summed
over layers plus restraint_N_m × e vanishes. Each point attachment moves
by e times its in-plane offset from mount.center_nm. Stripes expand freely
around those shifted anchors. For each line, add (dn_per_K + i dk_per_K) ×
ΔT + dn_per_Pa × stress to the reference support index. The scalar stress
coefficient is for equal biaxial loading. Conductive geometry and optical
layer thicknesses stay fixed. No bending, stripe reaction, anisotropy or
lateral variation of support index is resolved. The final effective index
extends to infinity optically. valid_K limits apply to means.

热网须包含原窗，坐标原点仍为首界面格角。按热网外边缘扩展光学格，
对非对齐热格求分片常量体热的交叠积分。原深度的新增横向热和更深处
全足迹热分列。未接入热包括边格余量、分层横向漏热和底面以下整面通量。
max_omitted_W 对两次求积分别检查各项绝对值之和，仅为当前离散账的界，
不保证连续解或温度精度。另列光功差、边界输入、净散热及热平衡差。

每层用热网覆盖体积的均温，最后一层的力学厚度截到热网底面。平板不弯曲，
各层平面应力与边缘弹性约束按单位宽度平衡。条带锚点随共同双轴应变移动，
条带自身仍自由伸缩，不反作用于支撑。各层复折射率随温差和等双轴应力
更新，末层光学上延拓至无穷远。未计面内折射率差、弯曲、各向异性和
层厚变化，热网固定。温度向量先列条带再列支撑，适用区间针对均温。

Synthetic / 合成 `python -BI tests/patch_support.py` independently checks
voxel intersections, face fluxes, optical work, plate equilibrium and
feedback. 两步例原窗约 0.348 nW，新增横向 1.198 nW、深层 1.388 nW，
连同条带共散热 2.969 nW，仍有约 13.473 nW 未接入。1 nW 限额停算。
前述 12→24 求积失败和 20 nm 格距差仍保留。

### Bonded stripes and thermal curvature / 贴合条带与热弯曲

```python
from os_photonics import patch_bend
job = patch_bend.example()
result = patch_bend.solve(**job)  # NumPy and OS Physics
print(result["status"], result["mechanics"]["curvature_per_m"])
```

Use the support_grid inputs above with bonded boxes ending at z=0.
Give each stripe the same scalar law fields as a support layer, including
E_Pa, nu, scalar alpha_per_K and dn_per_Pa. Arrays in mechanics list stripes
first, then support layers. The independent laminate() routine uses cold
thicknesses, center depths and footprint fractions. Its equibiaxial strain
is e + k z, z positive into the stack. Force per width and moment per width
vanish after integrating plane stress over each component, including the
restraint at z=0 and each stripe weighted by projected area fraction.
Through-thickness strain is alpha ΔT − 2 nu × mean stress / E.

The optical solve uses each hot stripe thickness and its mid-depth in-plane
stretch about center_nm. Finite support layers are resampled by overlap on
the original Yee pitch, using scalar volume-averaged complex permittivity.
outer_layer_W follows these planes and the remaining sampled half-space.
The last medium still extends infinitely in depth and all planar layers
extend infinitely sideways. Only the finite bench volume sets the mechanical
thicknesses and reference temperature averaging regions.

mount.tiles gives two counts (1–16) across the thermal footprint. Sample
−k r²/2 at tile centers relative to the deepest sample, fixed at z=0.
Represent this relief with boxes of the upper support material and cut
the stripes to sit on them. box_owner identifies each stripe from zero,
with the next integer reserved for relief. ledger.relief_W and stripe_W
together give the finite boxes' work. Heat from relief is included once
in mapped_W and its volume contributes to the first layer mean. Check
max_slope, tile and pitch refinement and the omission budget separately.
This small-strain, small-slope reduction neglects local edge stresses,
buried-interface bending, absolute piston, and changes of conductive geometry.
A single tile suppresses relief. Dense patch limits still apply.

条带底面贴 z=0，与支撑采用相同字段的标量材料律。力学数组先列条带，
再列支撑。取向下为正，等双轴应变 e + k z，按条带投影面积占比积分
平面应力，连同表面弹性约束令合力与力矩为零。厚向应变包含泊松项。
条带按中面应变和热厚度变形，有限支撑层按热态界面在原格距重采样，
交界格用复介电常数体积平均。outer_layer_W 按重采样面及末层采样段列出。
平层面内无限，末层光学上向下无限，力学厚度和参考均温只取有限热域。

mount.tiles 在热网足迹两轴各分 1–16 片，中心采样 −k r²/2，最深处固定
在零面，用首层材料填出有限台阶，分割条带随面移动。box_owner 从零
编号，条带后的编号代表台阶。台阶热 relief_W 只计一次，和条带热
stripe_W 分列，台阶体积参与首层均温。限小应变小斜率，未算局部边缘
应力、埋层随弯、整体轴移和热网变形。单片不产生台阶。应另查
max_slope、分片与格距收敛、漏热限额和稠密求解规模。

Synthetic / 合成 `python -BI tests/patch_bend.py` checks a free bilayer,
stress quadrature, optical geometry and bath flux. 5 × 4 × 9 格例中曲率
约 −0.1104 m⁻¹，首层厚度 40.000013 nm，有限散热约 0.979 nW，未接入
15.463 nW。No whole-support thermal balance or sub-grid accuracy is implied.
不代表全片热平衡或亚格精度。保留原 1 nW 限额停算、求积和格距失败。

## Finite patterned body / 有限支撑体和埋界面

After noneditable installation run `python -BI tests/patch_body.py` with
NumPy and [OS Physics](https://github.com/JunLin615/os-physics/tree/ae64bb6c37002a2db4ed9701c142424a7f87e5e2).
Reproduce or modify the synthetic case with

```python
from os_photonics import patch_body
job = patch_body.example()
s = patch_body.solve(**job)
print(s["status"], s.get("ledger"))
```

The same job as JSON on stdin runs with `python -BI -m os_photonics.patch_body`.
List increasing x,y,z cell boundaries in case.axes_nm, relative to origin_m
in the bench frame. Each occupied site has zero-based ijk and material
indices. Omitted sites are vacuum. Use bonded faces and clamp sufficient
vertices (clamp_nodes, three fixed translations each) for each connected
solid. Up to 512 occupied sites, ±12 pitches, 128 occupied Yee cells,
640 edges, 8192 pieces. Both the patterned upper structure and the last
support end at the given faces. No periodic or semi-infinite continuation.

Each line uses one passive index per material and the patch_beam electric
drives in vacuum above the structure. Use vacuum wavelengths in nm, peak
P/ε₀ Cartesian phasors in V/m, exp(−iωt) with common time zero, coherent
within each line and independent across lines. Drive ijk locates a vertex
in pitch units, with a positive half pitch along axis to reach its edge.
The Green calculation uses half-pitch coordinates relative to the first
cell center. Positive z points into the plate. The optical-only
`patch_body.scatter` takes boxes and one index per box instead of sites
and laws. Replay it with the source, pitch_nm, boxes, lines, nodes and
rtol from optical. Degree n and 2n quadratures compare induced, direct,
total and interference powers in both vacuum hemispheres, edge fields
and work. This checks integration at one pitch only.

Grid heating uses the actual piece overlaps. Read site_coverage and
the mapped and omitted watts by material, site, depth index and line.
max_omitted_W checks both quadratures. A site with no thermal coverage
stops feedback. A partially covered site uses the covered volume mean
throughout that site. Specify the fixed thermal grid's conductivities
and external boundaries separately, including gaps and surrounding media.
The six linear tetrahedra of each site receive its mean ΔT from reference_K.
The next index adds (dn_per_K + i dk_per_K) ΔT and dn_per_Pa times
the mean tensile normal stress (one third of the trace).
Every horizontal face follows the exact area mean of its two displaced
triangles, including internal and rear faces. This staircase projection
ignores transverse motion and intraface tilt. Check ignored_xy_nm and
max_face_deviation_nm. Use only for small strains and rotations.
Convergence concerns the unrelaxed site temperature residual on this
fixed conductive grid. It does not establish stability or pitch accuracy.

合成例按 axes_nm 的 x、y、z 格边和 sites 指定有限图案及支撑，
相对台架 origin_m，编号从零起，缺格为真空。clamp_nodes 固定节点三向，
各连通体须充分约束。光源沿用 patch_beam 真空侧电边峰值相量，
真空波长 nm，P/ε₀ 单位 V/m，同线相干、异线非相干，正 z 向板内。
两侧真空辐射、材料及深度热量分列。热窗外功率不重新分配，粗细积分均查
max_omitted_W。全失覆盖停算，部分覆盖仅以覆盖部分均温代表该块。
固定热网的导热率和边界须另给。每块六个四面体共享温差，折射率按温差及
正应力均值更新，埋层及背面按两三角形的面平均位移重建台阶，限小变形。
另查忽略的横移与面内高差。例中映射 123.65 pW，漏热 13.32 pW，
10 pW 限额停算。12→24 点两线变化 0.001984 / 0.006134，超过 0.001。
32→64 点通过仍未验证格距。原无限支撑、热窗外功率和 20 nm 差值另保留。

### Moving tetrahedra / 有限体随动重网格

Install NumPy, SciPy and OS Physics (tested at
8e7ba769ef5b6a571e0d300c05f2d1a668448eca). Supply the actual
physics_source as provenance. Run `python -BI tests/patch_motion.py`.
The CLI `python -BI -m os_photonics.patch_motion` accepts the same
job as JSON on stdin. For local field storage use a fresh path.

```python
from os_photonics import patch_motion as p
job = p.example()
result = p.write("transient.zip", **job)  # or p.solve(**job) without fields
print(result["status"], result["history"][0]["ledger"])
hot = p.read("transient.zip", 1, line=0, power_scales=[2])
print(hot["frozen_ledger"])
print(p.angles("transient.zip", 1, 0, [[0,0,-1],[0,0,1]], power_scale=2))
```

Use patch_body conventions above. Keep the body bonded, small strain
and clear of self-contact. Supply initial_K per site and positive
k_W_mK and reference capacity_J_m3K per material. Each interval has
duration_s, nonnegative power_scales multiplying each line's power at
fixed relative drive phase, and a prescribed temperature_K bath on all
exposed triangles originally on axis at plane_nm. Other faces are
adiabatic. At interval start Physics returns constrained displacements and
stress on the reference solid. Clip each displaced tetrahedron to Yee
cells, mixing permittivity by volume. Rebuild the thermal network from
moving triangles. Connect the two site centers through each triangle
using normal distances and series resistances. Keep mass and heat
capacity fixed. Physics advances that frozen linear system exponentially.
Inspect max_skew_sine for neglected tangential gradients, reduce steps
and refine both grids separately. No elastic inertia, change of topology
or mechanical work in the heat equation. The final mechanics uses the
last end_K. No final optical solve.

Optional window is a pair of half-open x,y,z Yee **cell indices**.
Only optical heating inside is applied to the full moving network.
Omitted watts remain explicit. Set max_omitted_W to enforce a budget on
both quadratures. Without a window all optical losses heat their sites.
Inspect status before accepting results. computed alone makes no claim
about missing heat, temperatures between samples or grid convergence.

Use trusted ZIPs only. The final manifest contains inputs and history.
Each zero-based interval stores a mesh, with one separate member per
line for unit-scale coarse and fine fields. Reading one line still
loads the manifest, mesh and that line. A solve holds one interval's
spectrum plus history. read accepts scales in selection order.
angles uses unit vectors u with q = 2 asin(π pitch_nm u / wavelength_nm)
componentwise. It returns the transverse complex source plus induced
Fourier sum, referenced to the first cell center with negative Fourier
sign, normalized to W/sr after summing squared component magnitudes.
These are lattice modes in u solid angle. They omit any propagation
phase to an external plane. Reweighting a frozen interval does not
change its geometry or any later temperature. Rerun to change the
heating schedule. New scales do not recheck the original heat budget.

沿用 patch_body 的相量和坐标。各块给初温，各材料给正导热率与参考体热容。
每段给时长、各色功率倍率和参考坐标指定平面上全部外露三角形的恒温，
余面绝热。段首用 Physics 的三轴位移逐四面体裁切到光格，按体积混合介电
常数。随动三角面两侧按法距串联热阻，质量热容固定，段内热网指数推进。
仅限小变形、无自接触，忽略切向温差修正、机械功和惯性。另查网格、步长和
max_skew_sine。末态仅更新力学。可按光格序号左闭右开截断热源，漏热分列，
未给窗则全接。合成例首段映射 1.897 µW、遗漏 0.831 µW，三段末最高温
305.684、304.929、300.757 K。原 12→24 未决和 20 nm 差值不变。
可信新档按段按色读单位倍率场，仍需整份历史和当段网格。冻结重配或增角
只适用于该段几何，改变热史须重算。角谱按离散色散球立体角归一，复振幅
以首格中心为负号傅里叶参考，未传播到外部探测面。
