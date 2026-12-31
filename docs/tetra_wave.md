# Driven tetrahedral Maxwell solve / 四面体频域电磁场

See [tensor media and surface fields](tetra_radiation.md) for permeability,
anisotropy, incident waves and reusable factorization. The scalar case below
uses the default permeability. 复张量、磁材、入波和分解复用见链接，下述为默认标量情形。

Install NumPy and SciPy alongside OS Photonics. This Python operation takes a
prevalidated conforming mesh. The synthetic single tetrahedron below has an
exact spatially constant electric field under magnetic walls.
安装 NumPy 和 SciPy 后可直接调用。输入须为已校验的共形网格。合成例为磁壁下
受均匀电流驱动的单元，电场解析解为空间常量。

```python
from os_photonics.tetra_wave import solve

mesh = dict(vertices_nm=[[0,0,0],[100,0,0],[0,120,0],[0,0,70]],
            tetrahedra=[[0,1,2,3]], regions=["film"],
            boundaries={"walls":[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]})
result = solve(mesh=mesh, wavelength_nm=600, epsilon_r=[[2,0.2]],
               current_A_m2=[[[1e5,0],[0,0],[0,0]]], boundaries={"walls":"pmc"})
print(result["field_V_m"], result["absorbed_W"], result["residual_W"])
```

Use peak phasors as [real, imaginary] with exp(−iωt), right-handed Cartesian
xyz and the imposed current as phase reference. Supply one scalar relative
permittivity with nonnegative imaginary part and one impressed xyz current
density in A/m² per tetrahedron, in mesh order. Include conductivity as
+iσ/(ωε₀) in permittivity. Relative permeability is one. Wavelength is in
vacuum. Each named exterior triangle group takes exactly one condition.
顶点坐标用 nm，顶点索引从 0 开始。按单元顺序给被动标量相对介电常数及
外加电流密度三分量。右手系，峰值复数用实虚对，以外加电流定相，
时间因子 exp(−iωt)，电导并入介电常数虚部，相对磁导率为一，波长取真空值。
逐组指定全部外表面条件。

* `pec` sets tangential E to zero / 电壁固定切向电场为零。
* `pmc` sets tangential H to zero / 磁壁取切向磁场为零。
* A positive real y sets H × n = y Eₜ/Z₀ with outward n. This first-order
  termination matches a normally outgoing vacuum plane wave for y=1.
  正实数为相对真空导纳。外法向，取 1 匹配真空正入射出射波，斜射和近场可反射。

Lowest-order first-family Nédélec functions use the voltage integral from
smaller to larger vertex id in `edges` and `edge_V`. To sample inside a cell,
sum each of its six voltages times λᵢ∇λⱼ − λⱼ∇λᵢ in metres, using barycentric
λ and the same edge orientation. The sparse direct solve uses curl-curl
minus k₀²εᵣ mass, boundary term −ik₀y tangential mass and drive iωμ₀J.
`field_V_m` gives centroid E and `magnetic_A_m` gives cellwise constant
curl E/(iωμ₀). Per-cell `source_W` integrates −Re(J*·E)/2 and `absorbed_W`
integrates ωε₀ Im(εᵣ)|E|²/2 with the full mass matrix. `boundary_W` integrates
y|Eₜ|²/(2Z₀) for each admittance group. `residual_W` is `input_W` less
`escaped_W` and all absorption. `relative_residual` divides the free-edge
equation residual norm by the load norm, using absolute error for zero load.

最低阶第一类边元，以小编号到大编号的电场线积分为自由度。输出单元重心电场、
单元内常磁场、带符号的源供功与耗散。吸热按完整质量矩阵积分，不能用重心场
平方代替。总输入减去各导纳面流出和各单元吸收即功率残差，另报自由边方程
相对残差。若电壁消除全部自由度或非零源投影完全消失则拒绝求解。

Run `python -BI tests/tetra_wave.py` after installation. A synthetic
150 × 150 × 300 nm vacuum channel at 600 nm has x electric walls, y magnetic
walls, matched z ends and Jₓ=iωε₀ times 1 V/m. For z measured from the middle,
Eₓ=1−i cos(k₀z) V/m. With 936 free edges the relative error in total outgoing
power is about 0.0000293 while the RMS centroid E error is 0.0702 V/m.
Check mesh and boundary refinement separately. Near resonances, nearly zero
permittivity and slivers can give unreliable fields despite small residuals.
Sparse direct factorization can exhaust memory on large grids.
合成半波通道核对解析解。功率误差很小仍可有明显场误差，需分别细化网格及改变
截断边界复核。谐振附近、近零介电常数和瘦长单元可能病态，大网格受直接法内存限制。
