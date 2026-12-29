# Volumetric absorption transfer / 体吸收功率映射

```python
from os_photonics import solve
request = solve({"task":"examples"})["volumegrid"]
mapped = solve(request)["result"]
assert mapped["status"] == "mapped"
print(mapped["total_W"], mapped["shift_m"], mapped["grid"])
```

Pass optical as a [voxelheat](voxelheat.md) request without sheet_z_m.
Each source cube carries uniform absorbed density. The receiver grid
uses the bench frame, minimum corner origin_m, positive integer shape
[nx,ny,nz] and positive spacing_m. Cubes must be aligned with the
receiver axes, which permits signed axis permutations. The default
max_cells budget is 100000 receiver cells. The mapping adds each
source wattage times the overlap volume fraction, then divides by the
receiver cell volume. Empty space has zero generation. In grid, the
generation_W_m3 array uses x + nx (y + ny z). Add conductivity and
boundary conditions separately in [OS Physics](https://github.com/JunLin615/os-physics/blob/bc789470e3305e43513e86fc8b3b9399725fafab/docs/thermal.md).

Inspect solver, total_W, mapped_W, unmapped_W and balance_error_W.
Volumes missing a fraction above 10⁻¹⁰ are listed in uncovered. An
incomplete mapping or unresolved optical solve returns a null grid.
Use coordinates near the origin to resolve small cells. shift_m is
the receiver center-of-power displacement relative to the optical
centroid. Conservation of watts alone does not preserve depth.

With both packages installed, run `python examples/volume_heat.py`.
Two synthetic absorbing cubes supply about 38.772 nW. The bottom
temperature is fixed, other faces insulated. For the 1D steady heat
equation the top rise is Σ Pᵢ(zᵢ−z₀)/(kA), about 1.63558 K. The same
formula for mapped centers follows by summing half-cell and internal
thermal resistances in the discrete stencil. One receiver cell moves
the centroid and biases this estimate by about +0.303 K. Two and four
aligned cells preserve the first moment. This is a numerical continuum
test. Nanoscale constitutive behavior and interfaces are unverified.

输入 optical 使用 voxelheat 体热源，不指定投影面。光学立方格内部
假设均匀吸收，轴线须与接收网格平行，可交换轴次序及反向。接收网格
使用 bench 坐标、最小角点和米制间距。默认至多 100000 个接收格。
各格按交叠体积分配功率，再除以接收体积。热源密度单位 W/m³，x 最快、
z 最慢。热导率和边界条件由接收端另行设置。覆盖不完整或光学求解
未通过时不导出网格。请保留未覆盖清单、功率平衡和重心位移。

安装两仓后运行上述联算脚本。两格合成吸收约 38.772 nW。底面恒温，
其余绝热。按一维稳态热方程，顶面温升由功率对底面的深度一阶矩决定。
单格接收虽保留总功率，仍使温升偏高约 0.303 K。对齐的两格和四格保留
深度一阶矩。此算例仅检验连续介质模型的离散与映射，未验证纳米尺度
本构和真实界面。
