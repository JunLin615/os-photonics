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
