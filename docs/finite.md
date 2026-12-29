# Finite 2D TE/TM scattering / 有限二维结构 TE/TM 散射

Run from the checkout with Node 18+. All inputs below are synthetic.
在仓库根目录使用 Node 18+ 运行，所有示例均为合成计算。
`node tests/finite.cjs`

```js
const finite = require('./os_photonics/finite.cjs')
const input = {
  wavelength_nm:532, pitch_nm:20,
  indices:[[1.5,[1.5,0.04]],[1,1.5]],
  background_n:1, angle_deg:0, directions:128
}
const result = finite(input)
console.log(result.scattering_nm, result.absorption_nm, result.balance_error_nm)
```

## Physical contract / 物理约定

The structure is finite in x,z and invariant in y. The centered rectangular
grid indices[z][x] contains square cells of side pitch_nm ordered by increasing
z and x. Each index is n or [n,k] for n + i k with n > 0, k ≥ 0, evaluated
at the vacuum wavelength. The exterior is infinite, lossless and homogeneous
(background_n defaults to 1). There are no magnetic materials or substrates.

结构在 xz 平面有限，沿 y 无限延伸。矩形网格的几何中心是原点，
indices[z][x] 的行列沿 +z、+x 排列，每格为边长 pitch_nm 的正方形。
每个折射率取真空波长处的 n 或 [n,k]，表示 n + i k，其中 n > 0、k ≥ 0。
外部为无限均匀无损介质，background_n 默认 1。仅支持非磁介质，无基底。

The following describes the default TE mode. Use exp(−iωt). The incident plane wave has Ey = 1 at the origin.
Incident angle_deg (default 0) and observation angles run from +z toward +x.
Let K = 2π background_n / wavelength_nm in inverse nm. Ey[z][x] is
the total field at cell centers. Complex outputs are [real,imag].
far_field samples directions equally spaced angles over [0°,360°)
(default 128), with dimensionless F defined by the large-radius limit

采用 exp(−iωt)。入射平面波在原点的 Ey 为 1。入射角 angle_deg（默认 0）
和观测角均从 +z 朝 +x 为正。K = 2π background_n / wavelength_nm，
单位 nm⁻¹。Ey[z][x] 是格心总场，复数用 [实部,虚部] 表示。
far_field 在 [0°,360°) 均匀取 directions 个方向（默认 128），
无量纲 F 按下式定义，r 是到原点的距离。

```text
Ey_scattered ~ F(angle) exp(i(Kr + π/4)) / sqrt(8πKr)
differential_nm_per_rad = |F|² / (8πK)
extinction_nm = Im F(incident angle) / K
balance_error_nm = extinction_nm − scattering_nm − absorption_nm
```

Cross sections are lengths. Multiply by 1e−9 and incident intensity in W/m²
to obtain W/m along y. scattering_nm integrates the differential cross section
over azimuth. absorption_nm sums cell_absorption_nm from the volume loss.

二维截面是长度量，乘 1e−9 再乘入射强度（W/m²）得到沿 y 的单位长度功率
（W/m）。scattering_nm 是微分散射截面的全角积分。absorption_nm 为各格
体损耗对应的 cell_absorption_nm 之和。

## Method and evidence / 方法与证据

For each cell j define Vⱼ = (2π pitch_nm / wavelength_nm)² (nⱼ² − background_n²).
The linear system E = E_inc + G V E uses the outgoing Green function
i H₀⁽¹⁾(K r)/4 between centers. At zero separation the real part is
averaged over an equal-area disk, with imaginary part 1/4 for the point
radiator. Each cell contributes Im(Vⱼ)|Eⱼ|²/K to absorption. The far field
sums Vⱼ Eⱼ with the outgoing direction's Fourier phase.

定义 Vⱼ = (2π pitch_nm / wavelength_nm)² (nⱼ² − background_n²)，
求解 E = E_inc + G V E。不同格心之间使用出射格林函数 i H₀⁽¹⁾(K r)/4。
自作用项的实部在等面积圆盘内平均，虚部取点源辐射值 1/4。每格吸收
截面为 Im(Vⱼ)|Eⱼ|²/K。远场是各格 Vⱼ Eⱼ 按观测方向的傅里叶相位叠加。

Synthetic 160 nm square, n = 1.5 + 0.04i in air at 532 nm, normal incidence.
合成算例为空气中边长 160 nm 的正方形，折射率 1.5 + 0.04i，532 nm 正入射。

| Grid / 网格 | scattering_nm | absorption_nm |
| --- | ---: | ---: |
| 2 × 2 | 167.221831 | 30.295793 |
| 4 × 4 | 163.179532 | 31.858771 |
| 8 × 8 | 162.276165 | 32.238081 |
| 16 × 16 | 162.044280 | 32.329085 |

The tests compare a displaced weak rectangle with its analytic Born
transform and check optical balance, angular sampling and mesh refinement.
The optical theorem can hold even on a coarse mesh. Refine pitch at fixed
geometry and increase directions separately. Check convergence near
resonances and high contrast. The dense solve costs O(cells³), limited to
256 cells. To control cancellation in the Green series, K times the
largest center separation and K pitch_nm must both be ≤ 12.
Unconverged cases need a different discretization or solver.

测试将偏心弱散射矩形与解析一阶 Born 结果对照，并检查光学定理、角采样和
网格加密。粗网格也可能满足能量平衡。保持几何不变分别减小格距和增加角
采样数，高对比度或共振附近尤其要检查收敛。稠密求解耗时随格数的三次方
增长，最多 256 格。为控制格林函数级数的相消误差，最大格心间距及格距
乘 K 均不得超过 12。未收敛时应更换离散方式或求解器。


## In-plane polarization / 面内电场

Set polarization="TM" for up to 128 cells. Incident electric field
is a unit vector (cos θ, −sin θ) along x,z at the origin. Ex and Ez
are total complex electric fields normalized to this incident amplitude.
Project the radiated field onto the corresponding local vector for
each observation direction. This gives the same F convention as
the normalized Hy far field in open2d. Keep absolute field units
separate when converting the primary fields.

In coordinates scaled by K, replace scalar G by I G + Hessian(G).
Away from the origin the radial part is −G′/u, transverse G+G′/u.
The equal-area disk average follows from rotational symmetry and
the distributional trace G−δ. Divide the scalar diagonal minus
1/(K pitch_nm)² equally between the two axes. In the small single-cell
limit this gives E/E_inc = 2 ε_background/(ε + ε_background).
The imaginary diagonal is 1/8 per component. Loss uses |Ex|²+|Ez|².

运行 `python benchmarks/open_cylinder.py`。TM 对照同一合成圆柱的柱谐波
解析解，4 格直径到 8 格时最大复远场偏差从 0.02120 降至 0.00942，
10 格时回升至 0.01021。等面积会改变格距，阶梯轮廓和奇异近邻积分
均影响结果。另用不对称 L 形保留直边与吸收区域，格距从 40 nm 降到
约 13.3 nm，和吸收边界差分法的 TE/TM 最大复差分别从 0.01551/0.02860
降至 0.00167/0.00622。细格 TM 吸收宽度仍相差约 0.0833 nm。两方法
差值不是误差上界。未验证无限长轴假设以外的三维端部效应。
