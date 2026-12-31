# Tensor media and surface fields / 张量介质及外表场

Install NumPy and SciPy with OS Photonics. See [scalar conventions](tetra_wave.md).
This synthetic example uses an electric current in a small magnetic inclusion,
a surrounding vacuum and first-order outer admittance. Change the padding and
mesh before interpreting the fields. For an independent radiation check run
`python -BI tests/tetra_radiation.py` in the matching checkout after installation.

安装 NumPy 和 SciPy，沿用标量模型的右手系、真空波长与峰值实虚对。
合成示例在小磁性体内激励电流，外围真空，外界一阶导纳。需另做扩窗与网格细化。

```python
from os_photonics import tetra_mesh, tetra_wave, tetra_radiation
axis = [-180,-60,60,180]
mesh = tetra_mesh.box(axes_nm=[axis]*3, regions=[
    [["core" if i==j==k==1 else "air" for k in range(3)]
      for j in range(3)] for i in range(3)])
labels = mesh["regions"]
eps = [[[2,.2],[.1,0],[0,0]],[[.1,0],[3,.1],[0,0]],[[0,0],[0,0],[2,.2]]]
run = tetra_wave.prepare(mesh=mesh, wavelength_nm=600,
    epsilon_r=[eps if s=="core" else [1,0] for s in labels],
    mu_r=[[1,.1] if s=="core" else [1,0] for s in labels],
    boundaries=dict.fromkeys(mesh["boundaries"], 1))
wave = run(current_A_m2=[[[1e5 if s=="core" else 0,0],[0,0],[0,0]] for s in labels])
print(sum(wave["magnetic_W"]), wave["residual_W"])
print(tetra_radiation.solve(mesh=mesh, wave=wave,
    points_nm=[[500,0,500]], directions=[[0,0,1]]))
second = run(incident_V_m={"zmin":[[[1,0],[0,0],[0,0]]]*len(mesh["boundaries"]["zmin"])})
print(second["incident_W"], second["boundary_W"])
```

## Material and source inputs / 材料和驱动

Pass arguments of prepare and its returned callable together to tetra_wave.solve
for a single drive. Prepare reuses a sparse complex LU only for unchanged
mesh, wavelength, materials and terminations. Supply scalar pairs or 3×3
Cartesian matrices of pairs per cell for epsilon_r and optional mu_r (identity
by default). Use D=ε₀εᵣE, B=μ₀μᵣH with column vectors, exp(−iωt).
Each L(T)=(T−T†)/(2i) must be positive semidefinite within roundoff.
Permeability must be invertible. The curl form uses μᵣ⁻¹. Electric work
integrates ωε₀ E†L(εᵣ)E/2 by exact linear-element mass, magnetic work
ωμ₀ H†L(μᵣ)H/2 by constant H. Per cell, electric_W + magnetic_W =
absorbed_W = physical_W + absorber_W. Pass absorber_regions as a list
of region names to classify losses of user-supplied absorbing layers.
This option only labels losses. The user must design and check any such
layer separately. Use physical_W for sample heating.

单次用 solve，固定网格、波长、介质和端接时可复用 prepare 的复 LU。
每体给相对介电和磁导张量，三轴矩阵或标量均可，磁导默认单位阵且须可逆。
以反厄米部分判无源和积分，逐体电磁耗散之和等于总吸收。可指定人为吸收区
名称列表，按区分列样品和吸收层的功率，材料参数仍需外给。仅把样品部分
作为相应热源，未自动构造匹配层。

Specify optional incident_V_m as a mapping of admittance group names to
one xyz complex vector per triangle in mesh order. Normal components
are projected out. For outward normal n, the driven condition is
H × n = y(Eₜ−2a)/Z₀ with a the constant incident tangent vector on a face.
Use the actual phase at the face, coherent with any current_A_m2.
For oblique illumination derive a=(Eₜ−Z₀ H × n/y)/2 from the reference
solution. The incoming and outgoing characteristic powers are integrals of
y|a|²/(2Z₀) and y|Eₜ−a|²/(2Z₀), reported in incident_W and boundary_W.
Input includes incoming power plus signed current work. The boundary
approximates the exterior, so these characteristic powers need separate
interpretation at oblique incidence.

按导纳组和原三角形顺序给复电场，每面常量，去法向，与体电流按面上相位
相干合驱。斜入射须按上式由已知电磁参考场给入波。输入为入波与电流供功之和，
外流为总切向场减入波后的功率。此处入出波按给定导纳定义，斜射时须另核截断。

## Closed-surface projection / 闭面积分

tetra_radiation.solve extracts centroid tangential E from edge voltages and
interior H from adjacent cells on the outward surface of all cells or a
specified union of regions. Use the exact original mesh. Only edge indexing
is cross-checked. Alternatively, project takes triangles_nm [face,3,3] in
outward right-hand order and matching centroid field_V_m and magnetic_A_m
[face,3,2], plus wavelength_nm. Supply a closed surface in vacuum enclosing
all sources and scatterers, inside artificial absorbers. For external
illumination subtract the reference for scattered fields. Source-free
exterior vacuum and consistent outward orientation are caller assumptions.

按全部单元或指定区域并集取外表，电场由边电压求面重心切向分量，磁场取内侧单元。
必须用原网格，仅核边编号。也可直接输入按右手外法向排列的三角形与重心场。
调用者须保证真空闭面包围全部源和散射体，位于人工吸收区内侧。外照明求散射场
应先减去参考场。外域须为无源真空。

The midpoint sum propagates equivalent currents n × H and −n × E with
the outgoing free-space dyadic Green function. Supply exterior points_nm
only, well separated from faces. The routine rejects points inside any
face's centroid bounding sphere but does not classify interior points.
Directions are normalized. Far coefficients field_V and magnetic_A multiply
exp(ikr)/r with r in metres from the coordinate origin. W_sr is radiant
intensity. Boundary reflection, discontinuous H traces and centroid sampling
can all affect results. No self-consistent exterior feedback is computed.

近场点须在外部且远离表面，仅排除各面重心包围球内点。以等效电磁流作真空格林
函数重心求积。远场方向自动归一，系数乘以原点起算的 exp(ikr)/r，距离用米。
不回馈外场。分别检查导纳反射、磁场跳变和面求积。

Synthetic checks at 600 nm give relative centroid E errors 0.395, 0.214,
0.145 across three meshes for a 30° TE vacuum to index 1.5 interface.
For analytic electric dipole traces supplied directly to project, the
largest tested near or far error falls from 0.0678 to 0.00478. This isolates
surface quadrature. 张量恒场、旋转和功率另核。斜射场仍有明显空间误差，
偶极对照只核面求积，以上均非实测。
