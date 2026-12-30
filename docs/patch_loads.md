# Finite heat and traction patches / 有限光斑热流与牵引

```python
from os_photonics.patch_loads import patch_loads
source = dict(frame="bench", nodes_m=[[0,0,0],[1,0,0],[1,1,0],[0,1,0]],
              triangles=[[0,1,2],[0,2,3]])
target = dict(frame="bench", nodes_m=[[0,0,0],[.75,0,0],[.75,1,0],[0,1,0]],
              triangles=[[0,3,1],[1,3,2]])
r = patch_loads(source="synthetic", footprint=source, receiver=target,
                flux_W_m2=[0,2,2,0], traction_Pa=[[0,0,z] for z in (-1,-1,1,1)],
                origin_m=[0,0,0], normal_z=-1)
print(r["status"], r["unmapped"])
```

Supply two registered coplanar triangulations in the bench xy plane
(z may be nonzero). Use nonnegative absorbed heat flux in W/m² and
signed xyz traction **on the receiver** in Pa at every footprint
vertex. Both fields interpolate linearly but may vary independently.
Specify the moment origin in metres and the outward z sign of the
receiving faces. Use a single receiving surface with matching winding.
Subdivide a rectangle into two triangles. The input densities require
a spatial model. An integrated force alone cannot identify them.

Check status before using covered_loads. full covers the entire source,
partial reports only its covered part and disjoint returns no loads.
The receiver may extend beyond the illuminated footprint. Both surfaces
report missed areas by face. No load is redistributed outside the
intersection. [Point power and force](film_loads.md) use exactly the
same quadrature points, one weight already included per value. Pass
the heat and force blocks separately to OS Physics with the original
receiving mesh and returned target_normals, or pass covered_loads to
[film_probe](film_probe.md). Keep the parent report for omitted loads.
Check the returned triangle indices against receiver_faces, projection
distances, ambiguity, coverage and moments after transfer. Very thin
intersections or distant origins can lose precision in point coordinates.

Use the [intersection geometry](film_probe.md#nonmatching-pupils--非嵌套三角瞳)
and a degree-two three-point rule on each common triangle. Linear
density times a linear receiving shape or lever arm integrates exactly
in arithmetic. For source shape functions Nᵢ the matrix of integrals
of NᵢNⱼ on a source triangle is area × (1+δᵢⱼ)/12. Subtract covered
products to get the uncovered matrix M. With rᵢ relative to origin_m,
traction tⱼ and flux qⱼ, the omitted quantities are

    Q = Σ Mᵢⱼ qⱼ                 F = Σ Mᵢⱼ tⱼ
    H = Σ Mᵢⱼ rᵢ qⱼ              T = Σ Mᵢⱼ (rᵢ × tⱼ)

H is the heat first moment in W m, T the torque in N m. Because
Mᵢⱼ ≥ 0, replacing each vector term by its componentwise absolute
sum bounds even the integral of its Euclidean norm before cancellation.
Both mapped and unmapped report signed values and conservative upper
bounds. Accumulate these products in rational arithmetic for the supplied
binary inputs and round each bound upward when converting to float.
These bounds exclude density model error, position uncertainty and
downstream rounding or projection errors.

Install [Physics c02eef56](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
and Photonics, then run `python examples/patch_loads.py`. The snippet
uses q=2x and t_z=2y−1. For 0≤x≤w, 0≤y≤1 the mapped heat is w²,
resultant force zero and x torque w/6. At w=3/4 both triangle
centroids are covered. Point lumping reports no missing loads and
torque (1/18,1/18,0) N m. The finite patch gives (1/8,0,0) N m
and misses 7/16 W and (1/24,0,0) N m. These unit-square values are
arithmetic controls.

A separate synthetic vacuum film uses 600 nm normal s illumination,
20 nm of n=2+0.3i, 1 W/m² each side and coherence
γ=0.4(2x−1)+0.5i(2y−1) at the outer interfaces. A one-square-metre
normalization converts [film_loads](film_loads.md) into nodal densities.
Here the optical quadratic averages are affine in γ. Heat varies along
x and normal traction along y. The left half receives 0.144101 W of
0.359314 W and half the total x torque of 2.45840×10⁻¹⁰ N m.
Check point transfer against independent Physics overlap integration
and direct optical solves at the generated points. No measured loads.

在同一 bench 水平面输入光斑与接收网格。每个光斑顶点分别给定非负
吸收热流密度和作用于接收面的有符号牵引，面内各自线性插值。指定
力矩原点和接收面外法向的 z 符号。仅有积分合力无法反推局部分布。
矩形可拆为两三角形。先检查光斑是否完整覆盖。部分覆盖时
covered_loads 仅包含公共区域，完全错开时无载荷。点功率和点力已含
积分权重，传递后需再查目标面编号、投影误差及歧义。

在两网格交叠子三角形上用二次精确三点求积。由整面形函数乘积积分
减去已覆盖部分，得到遗漏矩阵 M。上式分别给出热功率、合力、
热源一阶矩和力矩。用各向量项分量绝对值之和求保守模界，避免漏项
正负抵消。按输入值作有理数累积，界转浮点时向上舍入。界不含密度
模型误差、配准误差或后续点投影误差。

单位方形的接收宽度为 3/4 时，两个质心均命中，点近似却漏报了
7/16 W 和绕 x 轴 1/24 N m，遗漏合力恰为零。另用双侧真空薄膜
复验沿 x 变化的吸热和沿 y 变化的法向牵引。左半幅只接收约 40.1%
的热功率和 50% 的 x 轴力矩。两者均为合成对照。

## Local load and probe check / 局部载荷与面形核对

Use `from os_photonics.film_probe import patch_probe, projection_error`.
The guided example in `python examples/patch_loads.py` supplies
`patch_probe(**density, **model)`. Use the patch_loads inputs above
without receiver. Add the [film_probe model](film_probe.md) including
structure and receiving triangles. The solver derives the receiver
from that structure. It returns mapping, probe and projection_error
after checking unique receiving faces. Missing footprint area gives
status incomplete with the ledger and no probe. Status computed
reports a replay. Inspect the residuals before interpreting it.

For each overlap triangle of area A, let u and v be the three values
of one source and one receiving shape function at the triangle's
vertices. Their integrated product is

    A [(Σ uᵢ)(Σ vᵢ) + Σ uᵢvᵢ] / 12

Sum this matrix times the prescribed flux and traction to obtain
nodal_reference. The point transfer and this integral use the same
intersection geometry. The latter avoids sample generation, lookup
and downstream projection. The script also compares independent
Physics overlap clipping for the nonuniform fields above.

Use `projection_error(mapping, probe)` for an alternate probe result
on the **same receiving mesh and node order**. The differences are
candidate minus reference. power_l1_W sums absolute nodal watt
differences. force_norm_sum_N sums nodal force difference magnitudes.
Both include constrained nodes. Multiplying the latter by a bound on
nodal virtual displacement magnitude bounds the virtual work error.
Neither residual by itself bounds the actual displacement.

### Conserved moments, wrong local response / 守恒但面形仍错

Use one of the 100 µm [guided cubes](film_probe.md), with 0.5 W at
532 nm uniformly covering the entire front. Use the same two source
triangles on both mechanical grids. Compare integrating each covered
piece with applying half the total power and force at each source
triangle centroid. Both methods preserve 0.25 W, heat centroid,
0.75 W/c along +z and torque about the bench origin. No point misses.
The nodal reference for a uniform density is simply the sum of
one third of each incident receiving triangle area times the density.

| Divisions / 分段 | Input / 输入 | Nodal L1 / W | Force discrepancy / nN | Peak / K | Joint OPD RMS / pm |
|---|---|---:|---:|---:|---:|
| 2 | integrated / 面积 | <1e−13 | <1e−12 | 325.000 | 0.168 |
| 2 | centroids / 质心 | 0.1250 | 1.251 | 327.208 | 4.517 |
| 4 | integrated / 面积 | <1e−13 | <1e−12 | 325.000 | 0.089 |
| 4 | centroids / 质心 | 0.3125 | 3.127 | 329.800 | 7.913 |

Use the integrated plane-removed RMS of the linear front OPD for a
weak 633 nm reflected probe. The exact continuum solution is a piston
with zero residual. Area transfer recovers the linear temperature
and the pressure-only affine compression. The linear displacement
elements still approximate a quadratic thermal displacement. With
fixed point lumps the finer mesh resolves localized loads instead
of the intended uniform pressure. Neither the mesh trend nor the
synthetic material law establishes accuracy for an actual support.

直接调用 patch_probe 时，由结构模型提供接收网格。光斑有遗漏就保留
账目并停止面形求解。用交叠子三角形顶点处的两侧形函数乘积积分得到
节点参考值，和点投影共用几何，但不依赖求积点搜索和下游投影。
在同一接收网格及节点顺序下，可另传候选面形联算结果，检查节点功率
差绝对值之和、节点力差模长之和，含约束节点。由此不能直接推断位移界。

合成均匀泵浦固定为 0.5 W。两种加载的总功率、热源质心、合力和力矩
相同。连续解为纯活塞，去平面光程均方根为零。面积积分恢复了线性
温度和恒压引起的仿射压缩，但线性位移单元仍有热弹性离散误差。
固定两处质心集中加载后，加密网格反而使面形偏差增大。表中比较的是
同一光斑模型的离散差异，不代表实际仪器精度。
