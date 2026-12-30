# Probe a loaded optical surface / 联合载荷下的反射面

Use [film_loads](film_loads.md) or a replayed film_window sample's
loads. Install [OS Physics c02eef56](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
alongside Photonics. Run `python examples/film_probe.py` from this
checkout for the mesh builder, input units and independent controls.

```python
from os_photonics.film_probe import film_probe
from os_photonics.film_loads import film_loads
from examples.film_probe import fixture  # from checkout, see script
patches, model = fixture(2)
report = film_probe(film_loads(source="synthetic", patches=patches), **model)
print(report["wavefront"]["joint"]["plane_removed"]["rms_m"])
```

Use one bench frame in metres. Supply an unloaded linear tetrahedral
structure with fixed zero displacement constraints, constant elastic
and expansion properties. Give exterior receiving triangles, projection
tolerance_m and max_angle_deg for outward normals. Use thermal
conductivity_W_mK by material and a common stress-free and bath
reference_K at bath_nodes. All other faces are insulated outside the
applied heating. Both transfers must select the same unique triangle
for every patch. Avoid shared-edge hits. Compare projection distances,
covered centroid and moment shifts, balance_W, residual_W and residual_N
against the relevant scales. Supply both blocks from the same exposure.
Matching point and source labels alone cannot prove this.

The joint assembly includes the mapped nodal forces and thermally
induced strain. Two static controls use the same temperature without
applied force, and the same force without heating. Supply observe
indices on one xy plane, positive quadrature area_m2 in matching order
and vacuum wavelength_nm for an independent weak normal probe along
+z. [Wavefront](wavefront.md) uses twice the physical z displacement,
without adding pose. Inspect opd_closure_m for the largest absolute
difference between joint OPD and the sum of both controls. After
removing the fitted plane, the joint mean square equals the sum of
the two control mean squares **plus** plane_removed_cross_m2, twice
their weighted residual product. Coherent intensities are nonlinear.

## Four synthetic tiles / 四块合成支承

Separate cubes of side L=100 µm have perfectly guided x and y
displacements (both zero throughout), zero Poisson ratio, E=1 MPa,
α=1.5×10⁻⁸/K and k=100 W/(m K). Fix the rear z=L at 300 K and zero
axial displacement. Each front tile receives 0.75 or 0.25 W, alternating
on the two diagonals. A 532 nm normally incident pump sees a synthetic
2 µm layer of index 1+2i. Transmission is negligible. Use the opaque
interface R=1/2 as a control. For incident P the heat Q=P/2 and
force F=1.5P/c along +z are uniform over A=L². One centroid per
triangle integrates the constant flux and traction against linear
shape functions exactly.

The temperature rise Q(L−z)/(k A) is linear. With tensile stress
−F/A, integrate the axial strain α ΔT−F/(A E) from the fixed rear
to the front. The double-pass optical path change is

    OPD = 2 F L/(A E) − α Q L²/(k A)

The area mean also holds for the linear tetrahedral approximation.
Use the virtual displacement 1−z/L in the axial direction. The strain
test integrates the axial displacement gradient to the difference
of the two face integrals, and integrates the linear temperature
exactly. Individual front nodes need not reproduce the exact solution.

| OPD in pm / 光程差 | heat / 热 | force / 力 | joint / 联合 |
|---|---:|---:|---:|
| Bright minus dim tile mean / 亮暗均值差 | −37.500 | +50.035 | +12.535 |
| Continuum plane-removed RMS / 连续去平面均方根 | 18.750 | 25.017 | 6.267 |
| Sampled RMS, 4 divisions / 四等分节点均方根 | 18.766 | 25.017 | 6.316 |

For equal tiles the continuum checkerboard has zero fitted tilt.
The joint sampled RMS for 1, 2 and 4 divisions per axis is 11.087,
6.900 and 6.316 pm. Both displacement and optical sampling change.
The area means agree on all three grids while local shape errors
remain. The script also rejects reversed normals and mismatched sources.

This is a synthetic one-way sensitivity study. The ideal support
receives integrated loads and has no optical effect. Film depth, film
stiffness, support optics, differential reflection phase, temperature
feedback, probe loading, edge diffraction and instrument noise are
omitted. The picometre differences are predictions of the model.
No resolution of a real instrument is assumed.

用同一次照明的点热源和点力，按外法向在相同三角面上唯一投影。
指定右手 bench 坐标、线性四面体、零位移约束、各材料导热率和恒温
节点。参考温度等于热浴温度。另用独立弱探针沿 +z 法向入射，以
同一组平面节点及面积权重计算双程光程差。联合热弹性解与仅温升、
仅外力两组对照分别求解。检查投影距离、质心和力矩变化、热平衡及
自由度残差。去平面后的均方值需要保留两组残差的交叉项，不能直接
相加两组均方值或光强。

四块立方体的横向位移处处为零，背面恒温并固定轴向位移，前表面
均匀受热受压。每个三角形取一个质心样本。由线性温升场和轴向应变
得到上式，取 1−z/L 为虚位移可知面积均值对线性单元也成立。
单独计算热膨胀会把亮暗光程差方向算反，漏算热膨胀则高估约四倍。
三档网格联合均方根分别为 11.087、6.900、6.316 pm。面积均值正确
仍会有局部面形偏差。位移网格和光学采样同时改变。

仅限合成单向联算。支承在光学上假定不可见，忽略膜厚力臂、膜刚度、
差分反射相位、温度反馈、探针载荷、边缘衍射及仪器噪声。数值不代表
真实仪器分辨率或实测结果。

## Separate field and pupil errors / 分离场误差与瞳积分误差

```python
from os_photonics.triangle_pupil import pupil_rule, triangle_pupil
surface = dict(nodes_m=model["structure"]["nodes_m"], triangles=model["triangles"])
rule = pupil_rule(**surface)
integral = triangle_pupil(**surface, observe=model["observe"],
                          opd_m=report["wavefront"]["joint"]["opd_m"],
                          points_m=rule["points_m"])
print(integral["plane_removed_rms_m"])
```

Use the model and report from the first snippet. Both functions also
work without Physics. Supply a nonoverlapping triangular tessellation
of the uniformly illuminated planar xy pupil in bench metres. Either
winding works. Vertices are global zero-based indices. Match the OPD
list to observe, including every pupil vertex. With linear interpolation
on each triangle the following normalized product integrates two
affine fields u,v exactly in arithmetic. Sum over faces of area A
and divide by the total area.

    ∫ u v dA = A [(Σ uᵢ)(Σ vᵢ) + Σ uᵢvᵢ] / 12

Use this product for the centered plane fit and residual RMS. This
handles piecewise linear OPD only. It does not integrate the exponential
of optical phase. The optional points_m request evaluates the same
field by barycentric interpolation, returning sample_opd_m in order.
Search cost is proportional to faces times points. Uncovered or
ambiguous queries fail. Adjacent faces may share an edge or vertex
with identical node indices. The barycentric edge tolerance is 10⁻¹².
Repeated faces are rejected. General mesh overlap is not checked.

For a second integration use pupil_rule. Three interior samples per
triangle have barycentric coordinates (2/3,1/6,1/6) and permutations,
each weighted by A/3. This integrates degree two, including the square
of a linear residual. For comparisons between meshes, keep the same
query points and weights for every field. Exactness requires the rule
triangles to subdivide every field triangle without crossing its edges.
Unrelated meshes need a common refinement or a quadrature error study.

Run the same example. The common 384 probes on the finest mesh satisfy
this condition for all three nested grids. The JavaScript wavefront
fit with these probes reproduces the integrated RMS within 10⁻²³ m.
A separate unit-square crease |x−y|+2x−3y has fitted gradient (2,−3)
and residual RMS √(1/18) from moments 1/3 and 1/6 of |x−y|.

| Divisions / 分段 | Integrated RMS / 积分值 | Integration bias / 积分偏差 | Field bias / 场偏差 | Field distance / 场距离 | Change / 相邻场差 |
|---|---:|---:|---:|---:|---:|
| 1 | 7.98333 | 3.10417 | 1.71602 | 5.10179 | — |
| 2 | 6.64854 | 0.25131 | 0.38123 | 2.29008 | 2.82401 |
| 4 | 6.30618 | 0.00980 | 0.03887 | 0.72123 | 1.57856 |

All values in pm. Integration bias is the original vertex-weighted
RMS minus integrated RMS of the same field. Field bias is integrated
RMS minus the analytic continuum RMS. Both fit a plane independently.
Their signed sum recovers the original RMS discrepancy. Distance is
the RMS of pointwise OPD differences from the analytic field before
plane removal. Change compares consecutive meshes in that same norm.
The small bias in an aggregate does not bound the field distance.

表中以 pm 计。分片线性光程差按三角形面积及顶点值作乘积积分，
用于拟合平面和计算残差均方根。另用最细网格每个三角形内三个等权点，
对三档位移场在完全相同的 384 个位置按重心坐标插值。公共网格在此例
逐面细分所有粗网格，所以二次精确求积能独立核对均方值。不共形网格
需要共同细分或另查求积误差。仅限均匀平面瞳，不保证相位指数积分精度。

积分偏差为固定场的顶点求积结果减去积分值。场偏差为积分值减去
连续解析均方根。两项带符号相加恢复原偏差。另用未去平面的逐点光程差
计算相对解析场及相邻网格的均方根距离。汇总指标接近仍会掩盖局部误差。
各面采用全局节点编号，调用方需保证无重叠。拒绝重复面和缺失或有歧义的
采样点，共边须共享节点编号。重心坐标容差为 10⁻¹²。

## Nonmatching pupils / 非嵌套三角瞳

```python
from os_photonics.pupil_overlap import pupil_difference
a = dict(nodes_m=[[0,0,0],[1,0,0],[1,1,0],[0,1,0]],
         triangles=[[0,1,2],[0,2,3]], observe=list(range(4)), opd_m=[0,1,0,1])
b = dict(a, triangles=[[0,1,3],[1,3,2]], opd_m=[1,0,1,0])
comparison = pupil_difference(a, b)
print(comparison["status"], comparison["common_m2"], comparison["difference"])
```

Compare two independent linear triangulations in the same registered
bench xy plane. Inputs have the same fields as triangle_pupil without
points_m. Each may use its own node numbering, connectivity and winding.
Check status first. full means both supplied domains coincide up to
zero-area boundaries. partial restricts every reported OPD statistic to
the intersection. Inspect a and b separately for uncovered_m2 and
zero-based uncovered_faces. Disjoint domains including edge-only contact
return disjoint and difference=None. A hole absent from **both** inputs
needs an external aperture reference. No extension or zero filling.

Within each input reject positive-area overlap, including a duplicated
region balanced by a gap elsewhere. For each pair of triangles find
the convex hull of all contained vertices and proper edge crossings.
Use exact rational geometry for the supplied binary coordinates after
the original input conditioning checks. This preserves even small
registration gaps. Over each intersection polygon fan, evaluate OPD
a−b at its vertices, then integrate the affine field and its square.
Metrics and output areas use floating point. rms_m retains piston,
piston_removed_rms_m removes it, and plane_removed_rms_m subtracts
the best fit plane on the common area. An ill-conditioned plane fit
returns null gradient and plane-removed RMS. Geometry comparisons are
quadratic in face counts with bounding box rejection. Use small grids.

The snippet is an arithmetic control in SI units. On the unit square,
u=x−y and v=x+y−1 range over |u|+|v|≤1. Difference |u|−|v| has
zero mean and tilt by symmetry. Its mean square is twice the integral
of (u−v)² over the positive quadrant triangle, giving 1/6. Shift b
by +0.5 in x. Common area drops to 0.5 m² and raw RMS to 0.25 m.
These scale choices have no instrument meaning.

Run `python examples/film_probe.py`. For the synthetic checkerboard
with three and four divisions, the common area is 4×10⁻⁸ m². The raw
OPD difference RMS is 0.476229 pm and the plane-removed value is
0.461526 pm. The independent Physics overlap calculation clips by
half planes, then a three-point rule and JavaScript wavefront fit
reproduce both within 10⁻²³ m. This checks the field comparison on
these meshes. It does not establish convergence of either field.

两套网格须在同一个已配准的 bench 平面，可分别编号和绕序。
先检查状态。full 表示两套输入的覆盖区域在面积意义下相同，
partial 仅比较交集，disjoint 无公共面积且不给光程差。分别读取
两侧遗漏面积及逐面遗漏信息。两套输入都没有的区域需外部口径参照。
同一网格内有正面积重叠就拒绝，即使另有相同面积的空洞也不抵消。

将输入的二进制坐标转为有理数，对双方包含的顶点和相交边交点求凸包。
在交叠多边形上计算 a 减 b 的光程差，分别给出原始、去活塞和去平面
均方根。面积输出与积分使用浮点数，病态平面拟合返回空值。面片对数
随网格规模平方增长，适用于小网格。示例用相反对角线的折面核对解析
均方值 1/6，另验半幅错位和局部重叠。三、四等分的合成联算结果与
独立 Physics 半平面裁剪和三点求积相符，不能据此认定场已收敛。
