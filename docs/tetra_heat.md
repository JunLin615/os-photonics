# Conduct heat on an optical mesh / 光学网格稳态导热

Install NumPy and SciPy with the package. A synthetic 1 µm right
tetrahedron heated uniformly at 8 µW gives a cell mean of 301 K.
安装本包及 NumPy 和 SciPy 后运行。合成直角四面体三条直角边各长 1 µm，
均匀体热源共 8 µW，单元平均温度为 301 K。

```python
from os_photonics.tetra_heat import solve

mesh = dict(vertices_nm=[[0,0,0],[1000,0,0],[0,1000,0],[0,0,1000]],
            tetrahedra=[[0,1,2,3]], regions=["A"],
            boundaries=dict(base=[[0,1,2]], wall=[[1,2,3],[0,2,3],[0,1,3]]))
out = solve(mesh=mesh, conductivity_W_mK=[3], absorbed_W=[8e-6],
            boundaries=dict(base=dict(temperature_K=300), wall={}))
print(out["cell_K"], out["fixed_out_W"], out["residual_W"])
```

Use a validated conforming mesh with zero-based indices and every exterior
triangle named exactly once. In tetrahedron order give the total absorbed
power in W (nonnegative, uniform density inside each cell) and a positive
scalar or real symmetric positive definite 3×3 conductivity in lab xyz axes
in W/(m K). Each surface group takes one of

* `{}` for insulation,
* `{"temperature_K": 300}` for fixed temperature,
* `{"ambient_K": 300, "h_W_m2K": 4000000}` for convection.

Use positive temperatures and coefficients. Each connected component needs
a temperature reference. Intersecting fixed groups must agree at shared nodes.
The continuous linear tetrahedral method enforces perfect thermal contact.
It integrates the face mass matrix for convection, solves a sparse linear
system relative to one bath temperature per body and returns nodal and
cell-average temperatures (`node_K`, `cell_K`) and cell flux
`flux_W_m2` equal to −K grad T. `residual_W` is total `absorbed_W`
minus the sum of outward nodal reactions `fixed_out_W` and outward
`convection_out_W` by group. A negative outward power means heating.
`max_free_residual_W` checks the largest absolute free-node imbalance.
These checks do not assess discretization error. Refine near interfaces and
sources and check conditioning for weak convection. No transient storage,
radiation or interface resistance is included.

输入须经验证，共形网格从零编号，每个外表三角形恰属一组。按单元顺序
给非负总吸热功率 W 和正标量或实验室 xyz 坐标下的实对称正定导热张量
W/(m K)。边界依上例为绝热、恒温或对流，绝对温度和换热系数须为正，
每个连通体需有温度参照，共节点恒温条件须相容。连续线性四面体假设单元内
均匀生热和界面理想接触，对流使用一致面质量矩阵。按连通体减去参考温度
求解稀疏系统，返回节点温度、单元均温及热流密度矢量。总吸热减去恒温节点
合计外流及各组对流外流得到热平衡残差，负外流代表加热。另报自由节点最大
绝对残差。未计储热、辐射或接触热阻。守恒不能代替界面和热源附近网格细化
及弱对流时的条件数检查。

Run `python -I tests/tetra_heat.py` after installation to compare with a
sheared two-layer thermal resistance and independent simplex equations.
安装后可据此核对剪切双层热阻及单元解析方程。
