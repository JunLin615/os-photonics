# Three-dimensional sphere clusters / 三维小球簇散射

Use Node 18+ from the checkout. Run `node tests/dipoles.cjs`.
在仓库根目录使用 Node 18+ 运行上述测试。以下样例仅使用合成数据。
The example is synthetic.

```js
const dipoles = require('./os_photonics/dipoles.cjs')
const input = {
  wavelength_nm:532, background_n:1, direction:[0,0,1], polarization:[1,[0,1],0],
  spheres:[
    {center_nm:[0,0,0], radius_nm:10, n:1.5},
    {center_nm:[115,25,44], radius_nm:11, n:[1.4,0.003]},
    {center_nm:[20,280,75], radius_nm:9, n:1.6},
    {center_nm:[10,14,480], radius_nm:10, n:1.5}
  ]
}
for (const p of [2,4,8,12,16]) {
  const r = dipoles({...input,polar_nodes:p,azimuth_nodes:2*p})
  console.log(p,r.scattering_nm2,r.balance_error_nm2,r.diagnostics)
}
```

## Input and physics / 输入和物理约定

Use 1–64 separated, nonmagnetic dielectric spheres in a homogeneous
lossless host with real background_n (default 1). Lengths and vacuum
wavelength are in nm. Each sphere has an absolute index n or [n,κ] for
n + iκ, n > 0 and κ ≥ 0, at the specified wavelength. Keep the material
sources and full input with the results. Coordinates are right-handed
xyz. The unit direction defaults to +z. The transverse electric
polarization defaults to +x and accepts real or complex [real,imag]
components. It is normalized to unit magnitude. The incident wave is
E₀ exp(i k direction · r − iωt), referenced to the origin, with
k = 2π background_n / wavelength_nm.

在均匀无损介质中设置 1 至 64 个互不接触的非磁介质球。背景折射率
background_n 为实数，默认 1。长度和真空波长单位均为 nm。各球在给定
波长处的绝对折射率输入 n 或 [n,κ]，表示 n + iκ，n > 0 且 κ ≥ 0。保留
输入和材料来源。采用右手 xyz 坐标，单位传播方向默认 +z，横向电场
偏振默认 +x，各分量可为实数或 [实部,虚部]。求解器将偏振向量归一化。
入射场为 E₀ exp(i k direction · r − iωt)，相位参考原点，
k = 2π background_n / wavelength_nm。

Each sphere is one electric dipole. Let ε be the sphere permittivity
relative to the host, a its radius and E the local exciting field
(incident plus fields from other dipoles). The outgoing electric Green
tensor includes near, intermediate and radiation terms. The denominator
below includes radiation reaction. d is the physical dipole divided
by 4π times the absolute host permittivity and the incident field magnitude,
expressed in nm³. moments lists exciting, moment_nm3 and absorption_nm2
in input order.

每球以一个电偶极表示。ε 为球相对背景的介电常数，a 为半径，E 为局部
激励场，即入射场与其他偶极场之和。出射电场格林张量包括近场、中间场和
辐射项。下式分母包含辐射反作用。d 为物理偶极矩除以 4π、背景绝对介电
常数和入射场模，单位 nm³。moments 按输入顺序列出局部激励场 exciting、
偶极量 moment_nm3 和吸收截面 absorption_nm2。

```text
D = ε + 2 − (2i/3)(ka)³(ε − 1)
d = a³(ε − 1)E / D
C_abs = 4πk Σ 3a³ Im(ε) |E|² / |D|²
C_ext = 4πk Im Σ E_inc* · d
F(u) = k²(I − u uᵀ) Σ d exp(−ik u · r)
C_sca = ∫ |F(u)|² dΩ
```

With fields:true, far_field gives directions u, vector F_nm such that
E_scattered ≈ F exp(ikr)/r, differential_nm2_sr = |F|² and solid-angle
weights weight_sr. All three cross sections use nm². Multiply by 1e−18
and incident irradiance in W/m² for watts. balance_error_nm2 is extinction
minus scattering minus absorption. Scattering uses independent angular
quadrature with Gauss–Legendre nodes in cos θ (default 12, range 2–96)
and uniform azimuth (default 24, range 3–192).

设置 fields:true 后，far_field 输出方向 u、矢量 F_nm（散射远场近似
F exp(ikr)/r）、微分截面 differential_nm2_sr = |F|² 和立体角权重
weight_sr。三种截面均以 nm² 表示，乘 1e−18 和入射辐照度（W/m²）得到
瓦数。balance_error_nm2 为消光减散射再减吸收。散射独立采用 cos θ 的
高斯勒让德积分（默认 12，范围 2–96）和均匀方位角（默认 24，范围 3–192）。

## Evidence and limits / 证据与限制

| Polar × azimuth / 极角 × 方位角 | C_sca (nm²) | Balance residual / 平衡残差 (nm²) |
| --- | ---: | ---: |
| 2 × 4 | 0.03940372 | 0.0299911 |
| 8 × 16 | 0.06939487 | −6.73e−8 |
| 12 × 24 | 0.06939481 | −3.38e−14 |
| 16 × 32 | 0.06939481 | −3.77e−15 |

The example gives C_ext = 0.38689128 and C_abs = 0.31749648 nm².
Tests include the corrected Rayleigh sphere, the electrostatic dimer
for two polarizations, transversality and translation invariance.
Require both max_ka and max_internal_ka (largest exterior and internal
wave number magnitudes times the corresponding radius) much smaller
than one. Keep max_fill_ratio, the largest ratio of summed radii to
center distance, small. Refine angular sampling as phase_span, the
largest center separation times k, grows. These are diagnostics.
Energy balance cannot establish model accuracy. Close gaps, resonances,
magnetic or higher multipoles, dynamic depolarization, and interfaces
can require a higher-order or full-wave reference.

算例消光截面为 0.38689128 nm²，吸收截面为 0.31749648 nm²。测试包括
辐射修正后的瑞利球、两种偏振的双球静电极限、横向性和平移不变性。
max_ka 和 max_internal_ka 分别为外部、内部波数模乘对应球半径的最大值，
均应远小于 1。max_fill_ratio 为两球半径之和与球心距之比的最大值，
应足够小。phase_span 为最大球心距乘 k，增大时需加密角积分。这些量
仅供诊断。能量平衡无法证明模型精度。近接触、共振、磁偶极或更高阶
多极、动态退极化及界面效应可能需要高阶方法或全波对照。
