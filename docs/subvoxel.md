# Small voxel structures above glass / 透明基底上方的小型体素结构

```js
const solve=require("./os_photonics/subvoxel.cjs")
const sphere={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"sphere":{"center_nm":[0,0,90],"radius_nm":60,"diameter_cells":3,"n":[1.5,0.02]}}
const pair={task:"subvoxel",wavelength_nm:532,substrate_n:1.5,pitch_nm:20,
  origin_nm:[0,0,32],cells:[{ijk:[0,0,0],n:[1.5,.02]},{ijk:[2,1,1],n:1.7}]}
for (const input of [pair,sphere]) {
  const r=solve(input)
  console.log(r.status,r.diagnostics,r.history,r.scattering_nm2)
}
```

Use [voxeliter](voxeliter.md) cubic cells, or its partial-volume sphere
grid with center_nm. All lengths including vacuum wavelength are in nm.
Transparent background_n defaults to 1. The half-space z≤0 has real
substrate_n from one to four times the host index. Cubes and spheres
must lie strictly above it. Use passive absolute indices n or [n,κ].
Normal incidence from above along −z, polarization "x" (default) or
"y", unit field referenced to z=0, exp(−iωt). Cross sections refer to
incident irradiance. Multiply by irradiance in W/m² and 10⁻¹⁸ for W.
Scattered channels exclude the specular beam. Per-site absorption and
moments follow voxeliter. Shift the incident phase when comparing with
[interfacebody](interfacebody.md), which uses the center as origin.

采用 voxeliter 的整立方体列表或含 center_nm 的部分体积球网格。长度与真空波长均用
nm。上方折射率默认 1，下方透明半空间占 z≤0，折射率为上方的 1 至 4 倍。两种几何
均须整个物体在界面以上。材料用被动绝对折射率 n 或 [n,κ]。入射沿 −z，偏振 x
或 y，界面原点处入射前向场为单位幅值。截面乘入射辐照度和 10⁻¹⁸ 得 W。散射通道
不含镜面背景。与 interfacebody 对照复场时注意该模块以粒子中心为相位参考点。

## Feedback and far powers / 反馈与远场功率

Use the free-space GMRES solve with the incident plus Fresnel-reflected
drive. At each further step add the field of the previous moments
reflected from the interface, including self reflection. The host
wavenumber is k, index ratio m, q is transverse wavenumber in units k,
w=√(1−q²) and v=√(m²−q²) use outgoing roots. For source j, target i
put H=k(z_i+z_j) and r=k times their lateral distance. With u the
transverse propagation unit vector at azimuth φ relative to that
lateral displacement, s=ẑ×u, p±=∓w u+q ẑ, the reflected dyad is

```
Gij = i k³ ∫ dw exp(i w H) ⟨exp(i q r cos φ)
      [rs s sᵀ + rp p+ p−ᵀ]⟩φ
rs=(w−v)/(w+v)       rp=(m²w−v)/(m²w+v)
```

Integrate from i∞ through zero to one with a split at v=0. Pair
opposite azimuths and average the constant, cosine and cosine-squared
terms. The symmetry-reduced midpoint count is 8 ceil((qr+30)/16).
Cache by (r,H) before rotating the radial, transverse and normal
components into xyz. The off-diagonal radial-normal terms have opposite
signs. Stop the evanescent tail at H(Im w−√(m²−1))=40.

先在入射及镜面反射背景中用 GMRES 求自由空间体素问题。之后每轮在背景上加入上一轮
所有偶极经界面返回的场，含自反射。按上式在两个光线边界分段积分，角平均后按
横向间距和高度和缓存，转回 xyz 基。径向与法向的两个交叉项符号相反。高空间频率尾部
按上式截断，角平均节点随横向相位增长。

Independently sum moment spectra over sites for each direction. Integrate
upper direct plus reflected intensity coherently, and transmitted intensity
weighted by v/|w| over ordinary and supercritical channels. Work uses only
the original background, 4π k Im Σ E_bg*·p. The free-space far integral
inside voxeliter is discarded. Compare work against total radiated and
absorbed power. Modes still use point samples of the reflected kernel
within a cell. Partial volume improves curved geometry but cannot resolve
all near-surface gradients.

另按方向求和偶极谱，上方直接与反射散射相干叠加，下方按 v/|w| 加权分普通与超临界
辐射。做功只使用原始背景场，并与总散射加吸收核对。每格反射核仍采用点采样。部分
体积改善了曲面几何，靠近表面的强梯度仍需检查格距。

## Numerical limits / 数值限制

Maximum 64 occupied sites. Require 0.01≤H≤24, r≤6, r/H≤4 for all pairs.
The inner solve accepts rtol, max_iterations, restart as in voxeliter.
feedback_steps defaults to 12 (0–32). Stop when the largest site norm of
the change in reflected field is ≤feedback_rtol (default 10⁻⁷ in incident
amplitude units). Inspect history. Strong feedback may fail to converge.

Base panels 1–8 (default 3), azimuth_nodes 6–48 (default 12). Double
radial panels and far azimuth counts. green_change measures changes in
cylindrical dyad components divided by 1+norm in units k³. angular_change
uses far channel changes divided by total scattering. balance normalizes
work mismatch by scattering plus absorption. quadrature_rtol (default
10⁻⁵) tests all three. These estimates exclude grid bias, error from
the fixed azimuth rule in G, truncation of the high-q tail, and possible
amplification by ill-conditioned feedback. Check all statuses, including
over_budget, inner_unresolved, feedback_unresolved, quadrature_unresolved
and power_unresolved. A computed result never certifies grid convergence.

最多 64 个占用格点，所有格点对满足上述几何范围。内层容差沿用 voxeliter。
外层监测每点返回场变化的最大范数，强反馈可能不收敛。径向面板、远场方位节点加倍，
检查格林张量变化、辐射积分变化与做功闭合。误差估计不覆盖格距、反馈核固定方位规则、
高频截断和病态放大。须查看状态和迭代历史，computed 也不保证网格收敛。

## Synthetic checks / 合成检验

Run `node tests/subvoxel.cjs`. The single-cell volume-equivalent dipole
agrees with interfacebody. A noncoplanar pair tests rotations. Forced
iteration and quadrature failures retain warnings. The example sphere's
independent [submie](submie.md) reference is 836.370877 nm² scattering
and 486.482526 nm² absorption. Differences below are numerical minus
reference in nm². All partial grids reproduce the volume 904778.684 nm³.
At diameter 3, setting feedback_rtol to 10⁻¹⁰, panels to 4 and
azimuth_nodes to 18 changed scattering by 0.000003 nm².

| diameter cells / 直径格数 | partial Δsca | partial Δabs | full cube volume shift Δsca | full cube remainder Δsca |
|---|---:|---:|---:|---:|
| 2 | −6.952746 | −6.442565 | — | — |
| 3 | −2.742901 | −3.346929 | +664.289471 | −15.138289 |
| 4 | −1.674075 | −2.051275 | −73.218799 | −1.759538 |

For the separate full-cube raster put material wherever the cell center
falls inside the sphere. Volume shift is the exact equal-raster-volume
sphere minus target at fixed center. Remainder is raster minus that
equal-volume sphere. The gap changes with radius, so this sensitivity
cannot uniquely separate geometry from discretization.

单格与等体积偶极对照，非共面双格核对旋转对称性。表中偏差均为数值减独立球体
多极解，单位 nm²。部分体积球保持总体积。另用格心法生成整格球，体积项为等网格
体积球与目标球的多极解差，剩余项为整格结果减等体积球解。球心固定，半径变化也会
改变间隙，故该敏感性不能唯一分离几何误差与离散误差。
