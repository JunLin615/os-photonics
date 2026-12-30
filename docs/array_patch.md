# Periodic cell and finite patch / 周期单元与有限阵列

Use the installed Python API or the JSON CLI with Node.js 18+.
The same pattern drives two full-wave calculations and can be
passed to a scattered-light receiver. No external data are needed.

```python
from os_photonics import solve
case = solve({"task": "guide", "model": "array_patch"})["example"]
for item in solve([dict(case, periods=[n, n]) for n in (1, 2, 3)]):
    r = item["result"]
    print(r["status"], r["periodic"]["absorption_W"])
    if r["status"] == "computed":
        print(r["finite"]["tiles"], r["finite_minus_periodic_W"])
```

```sh
echo '{"task":"array_patch","source":"synthetic","wavelength_nm":532,"pixel_nm":45,"indices":[[1,1],[1,[1.65,0.06]]],"periods":[2,3],"irradiance_W_m2":1000}' | python -I -m os_photonics
```

## Geometry and illumination / 几何与照明

Supply a source note, vacuum wavelength_nm, square pixel_nm, rectangular
indices[y][x] in increasing coordinates, and integer periods [Nx,Ny].
Each pixel is extruded along +z by depth_pixels times pixel_nm
(default one). Indices are absolute passive n or [n,k]. The same
transparent background_n (default 1) fills both ports and all exterior
space. No substrate interface, coating or discontinuity between copies.
The patch is centered in x,y with its front at z=0. Use exp(−iωt).

angle_deg and azimuth_deg follow [crossed](crossed.md), default zero.
Use normalized complex jones in incident [p,s] order, default
[[1,0],[0,0]]. Phases refer to the origin. Supply irradiance_W_m2
per area normal to propagation. cell_W is that irradiance times the
cell area projected normal to the incident direction. footprint_W
covers all tiles. Periodic order amplitude uses the outgoing p,s axes
and power normalization of crossed. Each fraction already includes
the angular flux factor. Transmitted amplitudes refer to the back.

输入来源说明、真空波长、正方像素边长（nm）、按 y 行和 x 列
递增的折射率矩阵、沿 x 与 y 的周期数。厚度为 depth_pixels
倍像素边长，默认一层。两侧同一透明介质。图案横向居中，前面
z=0，沿 +z 延伸。采用 exp(−iωt)，入射复振幅按 p、s 归一，
相位原点为坐标原点。辐照度按垂直传播方向的面积给定，入射
瓦数使用投影面积。透射参考面在背面。

## What to compare / 如何比较

The periodic result uses the flux deficit A = 1 − R − T over all
propagating orders. Multiply it by footprint_W to predict absorption
when ignoring edges. The finite result uses [cubewave](cubewave.md)
with a common plane wave and sums material absorption by tile. Compare
absorbed watts only. Finite scattering and extinction use cross sections
in nm². Their ratios to projected patch area need not lie in [0,1].
Boundary tiles have at least one outer edge. mean_interior_W is null
if none lie inside. Both means are per tile. Differences include both
termination effects and discretization errors.

Refine harmonics (default 1) for the periodic result and subdivision
(default 1 cube per pixel edge) for the finite result independently.
nodes, polar_nodes and rtol pass to cubewave. Computed reports its
linear and quadrature checks only. Unresolved retains its estimates.
An over_budget result preserves periodic predictions and the reason.
Use at most 64 tiles, 64 occupied cubes, a 256-pitch span per axis
and 128 distinct cube displacements up to symmetry. Outside 0.0001 ≤
2π background_n pitch_nm / wavelength_nm ≤ 2 the finite cube model
is unsupported. Host-matched
pixels need no cubes. A completely empty array has zero scattering
and no finite model. The periodic solver rejects missing propagating
orders and grazing cutoffs. Small signed flux roundoff is retained.

周期单元按各传播级总通量缺额求吸收，再乘整片投影入射功率。
有限阵列按体积分求逐单元吸收。仅比较吸收瓦数。有限散射截面
不能当作周期级次效率。外圈为边缘，均值均按单元计，无内部单元
时返回 null。差值同时含截断边缘效应和离散误差。分别加大
harmonics 和 subdivision，检查两种求解。computed 只表示
有限求解内部检查通过。超预算保留周期预测。最多 64 单元、
64 个有对比度的立方体，每轴跨度不超过 256 格距，独立位移
不超过 128 种，背景波数乘格距须在 [0.0001,2] 内。全空图案的有限模型为 null。

Set export_models=true for reusable periodic_model and finite_model
requests. Run `python -I examples/array_patch.py` in the checkout
for [cubereceiver](cubereceiver.md) with perfect direct-beam rejection.
The synthetic 3×3 example gives about 0.749 pW periodic prediction
and 0.792 pW finite absorption at the default grids. Run
`node tests/array_patch.cjs` for vacuum, uniform film, circular input,
one-cube, refinement and budget controls.

开启 export_models 可直接复用两个器件请求。上述脚本将有限
模型送到只接收散射光的相干接收面。合成 3×3 默认网格的周期
预测约 0.749 pW，有限吸收约 0.792 pW，未证空间收敛。
