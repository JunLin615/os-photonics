# Triaxial electrostatic benchmark / 三轴椭球静电对照

```js
const run = require("./os_photonics/ellipsoid.cjs")
const sample = {"task":"ellipsoid","semiaxes_nm":[40,20,20],"n":[1.5,0.01],"wavelength_nm":10000,"diameter_cells":6}
for (const diameter_cells of [4,5,6,8]) {
  const r = run({...sample,diameter_cells})
  console.log(diameter_cells,r.status,r.geometry.volume_error_nm3)
  for (const row of r.runs) console.log(row.axis,row.differences)
}
```

A single homogeneous nonmagnetic ellipsoid centered at zero, aligned with xyz.
Use **semiaxes**, vacuum wavelength in nm, passive absolute n or [n,κ], real
background_n (default 1), exp(−iωt). Omit diameter_cells for the quasistatic
reference alone. For unit incident field along each principal axis, the response
is diagonal. With k the host wavenumber, χ = (n/host)² − 1 and V = 4πabc/3,

```
L_i = (abc/2) ∫₀^∞ ds / [(a_i²+s) √((a²+s)(b²+s)(c²+s))]
internal_i = 1 / (1 + L_i χ)
moment_i = V χ internal_i / (4π)
σsca = (8π/3) k⁴ |moment_i|²
σabs = k V Im(χ) |internal_i|²
```

Each L is integrated separately after scaling axes by their minimum and setting
s = 1/t² − 1. Compare Simpson with 512 and 1024 intervals, reporting the maximum
change and signed sum minus unity. No sum normalization. Moments in nm³ use the
[voxeliter](voxeliter.md) convention. Multiply cross sections in nm² by 1e−18
and incident irradiance in W/m² for power in W. Scattering and material loss are
leading terms, with retardation and radiation reaction absent from the reference.
Require both size parameters in size to be small and avoid resonant denominators.
No precision guarantee follows from solver convergence or this asymptotic expansion.

单个均匀非磁椭球位于原点，主轴沿 xyz。输入三个**半轴**及真空波长（nm），绝对折射率
n 或 [n,κ]，实背景折射率默认 1，时间因子 exp(−iωt)。省去 diameter_cells 可仅算静电对照。
三个方向分别以单位电场激励。上式 k 为背景波数。按最小半轴无量纲化，代换 s = 1/t² − 1，
分别积分三个去极化因子，报告 512 与 1024 区间辛普森结果的最大差、三者之和减一，未强行归一。
偶极矩按 voxeliter 约定用 nm³，截面乘 1e−18 和辐照度（W/m²）得 W。静电参考只给散射和
材料损耗首项，忽略迟滞与辐射反作用。应检查两个尺寸参数均远小于 1，远离极化率共振。
迭代收敛与低频近似本身均无法保证物理精度。

## Shape controls / 形状对照

Use 2–20 cells across the longest diameter, with the grid centered at zero.
Include whole cubes whose centers lie in or on the ellipsoid. An even coarse
grid may miss a thin body entirely (empty_grid). The returned device can be
run again with each row's direction and polarization. x,y use +z propagation,
z uses +y. Default angular nodes are 6×12. Other solver controls follow
voxeliter. Check individual runs for unresolved iteration, power or cell budgets.

Let A denote the original reference, B the same aspect ratio rescaled to the
actual cube volume, C an ellipsoid of this same volume with axes proportional
to the RMS coordinates of the filled cube union. Include h²/12 per axis for
within-cube variance. An ellipsoid has ⟨x_i²⟩ = a_i²/5, so C matches moment
**ratios**. For voxel result D, the signed differences are

```
total (D−A) = volume (B−A) + aspect (C−B) + remainder (D−C)
```

Use the net electric moment projected along the driving field for this comparison.
The residual includes finer shape features, grid interaction error and finite
frequency effects. The two geometric controls measure sensitivities, without
isolating all sources of error. Geometry estimates do not modify the numerical device.

最长直径跨 2 至 20 格，取中心位于椭球内或表面上的完整立方体。粗偶数网格可能完全漏掉薄体。
可把每行的方向和偏振与 device 组合重算。x、y 偏振沿 +z 传播，z 偏振沿 +y 传播。
默认角节点为 6×12，其余预算见 voxeliter。逐行检查收敛和功率状态。
A 为原椭球参考，B 保持原轴比缩放至体素实际总体积，C 在相同体积下匹配体素并集的
二阶矩比例。格内方差计 h²/12。D 为体素计算值。上式比较截面和沿激励方向的总偶极矩。
两种几何对照衡量敏感性，不改变实际求解器。剩余项仍含细节形状、网格相互作用与有限频率效应。

## Synthetic example / 合成算例

Signed relative errors (%) against A for the example above. Run
`node tests/ellipsoid.cjs` for prolate, oblate, spherical and wavelength checks.
下表为相对原始目标的有符号百分比误差。测试含长、扁旋转椭球闭式解、球极限和波长标度。

| D | cubes | volume | x scattering | y scattering | x absorption | y absorption |
|---|---|---|---|---|---|---|
| 4 | 8 | −4.51 | −32.10 | +5.45 | −28.60 | +10.88 |
| 5 | 17 | +3.90 | +6.97 | +13.34 | +3.44 | +11.40 |
| 6 | 24 | −15.12 | −18.11 | −29.94 | −2.77 | −16.90 |
| 8 | 64 | −4.51 | −8.17 | −6.97 | −3.12 | −1.78 |

The 4-cell representation is a cube with equal x and y response. At 8 cells
volume is unchanged while the aspect ratio returns to 2. Doubling wavelength
at 6 cells and fixed indices reduces scattering by a factor within 0.002 of
16 and absorption by a factor within 0.0003 of 2, despite the large shape bias.

4 格时形状退化成立方体，x、y 响应相同。8 格总体积未变，轴比恢复至 2。6 格保持折射率不变，
波长加倍后散射下降倍数与 16 相差小于 0.002，吸收下降倍数与 2 相差小于 0.0003。
标度检验通过仍可能存在显著形状误差。
