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

## Omitted load in a linear readout / 遗漏载荷的读出影响

```python
from os_photonics.patch_observable import patch_observable
# Use source and target from the first example. Constant response of
# 2 K/W with no force sensitivity, tabulated on a separate diagonal.
s = dict(source, triangles=[[0,3,1],[1,3,2]], source="synthetic", unit="K",
         heat_per_W=[2]*4, force_per_N=[[0,0,0]]*4)
r = patch_observable(source="synthetic", footprint=source, retained=target,
                     flux_W_m2=[0,2,2,0], traction_Pa=[[0,0,z] for z in (-1,-1,1,1)],
                     sensitivity=s)
print(r["omitted"]["power_W"], r["omitted"]["value"])  # 0.4375 W, 0.875 K
```

Use three registered, independently triangulated bench xy surfaces.
footprint describes the entire potential load. retained is a mask
selecting which part was applied. Keep the body, supports, thermal
boundary conditions and observation fixed. The sensitivity mesh gives
one signed scalar response per watt and an xyz response per newton
at each of its vertices, all for one named scalar readout unit. These
can be influence coefficients from unit-load solves, adjoint weights
or an explicitly calibrated linear model. Use zero coefficients only
for known insensitive directions. The calculation itself needs no
Physics installation.

For source basis functions Nᵢ and sensitivity functions Bⱼ integrate
their products over the common area. Clip these intersections again
against the mask to form the retained matrix. Subtraction gives the
omitted matrix M. With heat flux q, traction t and coefficients h,g,
the signed missing response (full minus retained) is

    Δ = Σ Mᵢⱼ (qᵢ hⱼ + tᵢ · gⱼ)

Each region reports power_W and force_N independently of the
sensitivity. If any positive area in that region lacks sensitivity,
value is null with status unresolved. The other regions are evaluated
separately. Check each status. In the output unit, heat and force_xyz
separate the contributions. absolute_contribution_bound sums absolute
terms by axis before cancellation using nominal coefficients.

Optional sensitivity.absolute_error has heat_per_W and force_per_N
arrays with the same shapes and nonnegative absolute half-widths.
The independent box interval first combines all incident contributions
to each sensitivity vertex and component. For a coefficient multiplying
a net weight w with half-width e, add |w|e to coefficient_radius.
Interpolate one common coefficient per node. Intervals for different
regions need not attain their extrema together. Bounds use rational
products of supplied inputs with outward rounding of interval endpoints.
No error allowance is inferred for omitted physics, interpolation,
calibration bias outside the given limits or changes of operating point.
A linear OPD prediction cannot directly stand in for coupled intensity.

### Independent forward replay / 独立正向回放

Run `python examples/patch_observable.py` with the same pinned Physics
checkout. The unit-square polynomial control retains x≤1/2. For q=2x,
t_z=2y−1, h=x and g_z=y, integration gives 7/12+1/12=2/3 K omitted.
A synthetic ±0.1 K/W limit on each h gives ±0.075 K. Removing the
right half of the sensitivity mesh retains the known 0.75 W omission
but makes its temperature effect unresolved.

The guided cube uses two divisions and mirrored xy tetrahedral splits.
Read twice the right-minus-left displacement along z at the front edge
midpoints with the 633 nm probe. Compute heat and axial force influence
at nine front vertices by separate 0.1 W and 1 nN responses divided
by their loads. The transverse directions are constrained. For the
same uniform 0.5 W pump, remove either the left or right 3/8 strip
without changing the support. Compare the matrix prediction with
direct full and retained patch_probe solves. Both routes share the
linear Physics discretization. Forward projection uses point loads
instead of applying the response coefficients.

| Omitted side / 遗漏侧 | Power / W | Heat / pm | Force / pm | Total / pm |
|---|---:|---:|---:|---:|
| right / 右 | 0.09375 | −3.0891 | +20.3425 | +17.2534 |
| left / 左 | 0.09375 | +3.0891 | −20.3425 | −17.2534 |

Both signed components agree within 10⁻²¹ m in this synthetic replay.
This checks the discrete linear surrogate. It gives no continuum,
instrument resolution or measured accuracy guarantee.

面源、保留掩模和读出灵敏度可分别划分共面三角形。保留掩模只改变
加载区域，结构与边界必须固定。各灵敏度顶点给出每瓦和每牛顿三分量
对同一标量读出的有符号响应。由源与灵敏度形函数乘积积分后再裁剪，
获得全部、保留及遗漏部分。遗漏读出按全部减保留计。各区域独立检查
覆盖，缺少灵敏度时仍报功率与力，读出为未决。可指定各节点各分量的
绝对误差半宽，先按共享节点合并权重，再按独立区间求读出范围。
此范围不含网格、配准或未建模的标定偏差。

原导向立方体在左右前边中点读取双程光程差，采用九个节点的分次热源
和力响应作为离散灵敏度，与整面和截断加载的正向联算分别核对。
左右遗漏功率相同，表中热和力的贡献却分别反号。两条路径共用线性
物理离散模型，不能由此推断连续解、实测精度或非线性相干功率误差。

## Two-beam power with a common pump gain / 共用泵浦增益的双束读出

```python
from os_photonics.patch_fringe import patch_fringe
print(patch_fringe(full_opd_m=-17.2534e-12, retained_opd_m=-17.8086e-12,
                   wavelength_nm=633, bias_turns=0, pump_gain=[.9, 1.1],
                   subdivisions=8))
```

Use two equal, mutually coherent, polarization-matched weak probe arms.
Each OPD is the signed right-minus-left path change at nominal pump
power, including both thermal and mechanical response and the reflection
factor. A pump multiplier g scales **both** power deposition and force on
a fixed linear structure. Bias b (cycles) includes all fixed path and
reflection phases. The output port subtracts fields. For OPD d the
fraction of total probe power is sin²(π(b + gd/λ)). Use a positive
vacuum wavelength and nonnegative ordered gain limits. This is an ideal
two-point readout without spatial averaging, phase drift or feedback.

full_fraction and retained_fraction enclose the individual powers.
independent_delta subtracts those intervals, allowing two different
pump gains. shared_delta bounds full minus retained at the same gain.
For the latter, multiply sine ranges for arguments in half turns
2b + g(d_full + d_retained)/λ and g(d_full − d_retained)/λ in each
equal gain subdivision. Take the hull and intersect with the independent
bound. Double subdivisions to reduce dependency overestimation.
An interval containing zero leaves the sign unresolved.

Reduce the supplied binary inputs in rational arithmetic. Include all
interior sine extrema. On [0, π/2] round the angle down to a multiple
of 2⁻⁹⁶ radians using a lower decimal approximation to π. Allow two
steps for the angle error by the unit slope bound. Enclose sine by
alternating partial sums through degrees 31 and 33 and round outward.
These bounds treat supplied OPDs as exact. A missing or uncertain
sensitivity requires a separate analysis.

Run `python examples/patch_fringe.py` with
[Physics 29aba356](https://github.com/JunLin615/os-physics/tree/29aba3565a57575e12641019502b8d84563d8936)
and installed Photonics. On the mirrored guided cube above illuminate
x/L from zero to 5/8 (full) or 9/16 (retained) at the same incident
density. The differential OPDs are −17.2534 and −17.8086 pm. Repeat the
point power and force solves at gains 0.9, 0.95, 1.05 and 1.1 and
subtract complex fields directly. The check allows 10⁻¹⁴ absolute
fraction for numerical replay. It shares the discrete solid model.

| Bias / 偏置 (turns) | Independent / 独立 Δ | Shared / 共用 Δ |
|---|---:|---:|
| 0 | [−3.514, 2.545] ×10⁻⁹ | [−5.802, −3.883] ×10⁻¹⁰ |
| 0.25 | [−1.465, 2.016] ×10⁻⁵ | [2.479, 3.032] ×10⁻⁶ |

At zero bias, adding separate nominal thermal and force port changes
gives −7.4271 ×10⁻¹⁰, outside the joint interval. Synthetic only.

等功率、同偏振、互相干的弱探测光在端口作场相减。输入标称泵浦下
右减左的双程光程变化，先合并热和力的位移。静态偏置以周为单位。
同一增益同时缩放两次加载的点功率和点力，结构线性且边界固定。
两次各自的端口功率份额区间直接相减得到独立增益范围。共用增益时，
利用平方正弦差的积化形式，在每个等分增益段分别包围相位和与差的
正弦，再合并并与独立界取交。范围跨零则符号未决。二进制输入按
有理数处理，计入内部极值和正弦级数余项。界只针对给定光程，
不含光程模型误差、探测光斑平均、偏置漂移或反馈。

合成导向立方体按相同密度照亮左侧 5/8 或 9/16。在四个增益点
重新投影载荷并正向求解，以复场相减复核表中范围。零偏置下把
热和力各自引起的端口功率变化直接相加，结果落在联合范围外。
两路径共用离散结构模型，未作实测或连续体精度认证。

### Shared OPD influence errors / 共用光程灵敏度误差

Use `from os_photonics.patch_fringe import patch_fringe_box` with
all [patch_observable](#omitted-load-in-a-linear-readout--遗漏载荷的读出影响)
arguments and wavelength_nm, bias_turns, pump_gain and optional
subdivisions as above. The sensitivity must describe differential OPD
in m. The nominal load includes both density fields. Do not rescale
the loads a second time. Inspect readout even if missing sensitivity
makes fringe null and status unresolved.

For every coefficient i let Fᵢ and Rᵢ be its incident weights for full
and retained exposure, eᵢ its absolute half-width. A single unknown
coefficient is used across both exposures. Bound the sum and difference
of paths directly with radii Σ|Fᵢ ± Rᵢ|eᵢ. The returned opd_intervals_m
include both combinations (sum and omitted) at nominal pump power.
Use these intervals before sine evaluation. The independent_delta
comparison allows both gains and coefficients to change independently.
shared_delta may overestimate since the extrema for sum and difference
can require different coefficients. Gain subdivision cannot remove
this dependence.

Run `python examples/patch_fringe_box.py` with the same Physics checkout.
For a 1% strip omitted from a unit square, constant 1 W/m² and 1 nm/W
at every vertex with ±0.5 nm/W errors, even exact gain gives ambiguous
ordering under independent calibration. At 500 nm and zero bias,
sharing the coefficients gives a positive change above 1.96 × 10⁻⁷.
A signed traction control cancels the summed weight at one vertex.

For the guided cube and zero bias, use independent half-widths equal
to 25% of each nominal coefficient magnitude. At gain 0.9–1.1 the
shared change stays in [−1.094, −0.152] ×10⁻⁹. At 75% it spans zero.
A witness subtracting 74% of each coefficient's magnitude gives
[1.128, 1.686] ×10⁻¹⁰. The opposite signs therefore occur within
the specified box. These are synthetic stress cases. The perturbed
coefficients need not correspond to any realizable solid.

使用 patch_observable 的全部参数和前述干涉参数，灵敏度必须给出以米
计的差分光程。缺少覆盖时保留载荷账目，干涉读出未决。两次曝光共用
同一组灵敏度系数，分别在节点上先合并两次的载荷权重，再按上式取
绝对值得到光程和、差的误差半宽。增益分段不能消除和与差之间的相关性，
因此界可能偏宽。独立比较允许两次增益和系数各自变化。

单位方形遗漏 1% 时，即使增益精确，独立灵敏度也不能判定方向，
共用后可判为正。导向立方体的零偏置算例中，给各系数独立的标称模值
25% 误差半宽时，共用结果仍为负。放宽到 75% 的压力测试中，
每项减去其模值的 74% 即得正值。这只证明误差盒内可反号，不保证
存在对应的实体结构或标定数据。

## Independent guided-strip reference / 独立导向条带参考

```python
from os_photonics.guided_strip import guided_strip
L = 1e-4
result = guided_strip(width_m=L, depth_m=L, strip_m=[0, 5*L/8], probe_m=[0, L],
                      flux_W_m2=.25/L**2, pressure_Pa=.75/299792458/L**2,
                      conductivity_W_mK=100, E_Pa=1e6, alpha_per_K=1.5e-8,
                      modes=50000)
print(result["opd_m"], result["tail_m"])
```

Use a homogeneous isotropic slab of width W along x, depth H along z,
zero Poisson ratio and vanishing lateral motion throughout. At the
front z=0, supply a uniform absorbed heat flux q and signed pressure
p along +z over an x interval [a,b] spanning all y. The rear is fixed
at the reference temperature and zero displacement. Side faces have
zero heat flux and axial shear. Read twice the front displacement
at the second probe minus the first, without tilt removal. Superpose
adjacent strips by adding OPDs and adding absolute tail estimates.

Expand in cos(kx), k=nπ/W. The constant term cancels. Multiply each
modal surface displacement below by 2[cos(k x₂)−cos(k x₁)] and
by the indicator coefficient 2[sin(k b)−sin(k a)]/(nπ).
For unit indicator coefficient and s=H−z, conductivity κ, r=k/√2,

    T(z) = q sinh(k s)/(κ k cosh(k H))
    v(z) = sinh(r s)/(r cosh(r H))
    u(0) = (p/E) v(0) + α ∫₀ᴴ T(z) v′(z) dz

Here v is the elastic test field with v(H)=0 and v′(0)=−1. In the
weak form its shear term uses μ/E=1/2, giving the factor r. The
temperature term is negative for heating with positive expansion.
Integrate sinh(k s) cosh(r s) by the half sum of sinh((k±r)s).
Use scaled exponentials for large kH and expm1 for small kH.
This route uses no discrete loads, displacement elements or fitted
influences.

For J interior strip edges the absolute optical multiplier is bounded
by 8J/(nπ). Use |v(0)| ≤ √2/k and |v′| ≤ 1, so the thermal integral
is bounded by q/(κ k²). Sum tails beyond N modes by integrating
n⁻² and n⁻³ from N to infinity. These are truncation estimates in
exact arithmetic. They exclude input, floating-point, model and
probe placement errors.

Run `OPENBLAS_NUM_THREADS=1 python examples/guided_strip.py` with
SciPy, Node and the same pinned Physics. Check the thermal integral
by direct quadrature over six kH values and compare the two masks
above with mirrored tetrahedra. Follow the
[fixed 5% criterion](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8222755437).
Each column gives the larger relative error upper estimate over
the two masks, including the 50000-mode tail. Count both masks
separately in all three components.

| Divisions / 分段 | Heat / 热 | Force / 力 | Joint / 联合 | Pass / 通过 |
|---:|---:|---:|---:|---:|
| 2 | 40.19% | 17.08% | 10.95% | 0/6 |
| 4 | 13.38% | 4.31% | 1.89% | 4/6 |
| 6 | 6.35% | 1.90% | 0.72% | 4/6 |
| 8 | 3.70% | 1.09% | 0.40% | 6/6 |

Continuum joint paths are −19.37383 and −19.92080 pm with truncation
below 0.000574 pm each. The shared zero-bias port difference over
gain 0.9–1.1 lies in [−6.420, −4.279] ×10⁻¹⁰ including those tails.
Both paths individually and the port interval fit the two-division
25% influence bounds, as do all listed meshes. Separate containment
does not establish one common fitting coefficient vector. Coverage
of these two masks gives no general spatial error guarantee.

均匀各向同性平板的泊松比为零，横向位移处处锁定，背面恒温且固定。
侧面绝热、轴向剪应力为零。前表面的吸收热流与沿 +z 的有符号压力
在贯穿 y 的条带内均匀。返回第二探测点减第一点的双程光程。展开成
横向余弦级数后，常数项抵消。上式由温度解和轴向弹性虚功给出表面
位移，热项通过双曲函数积求积。用条带内部边界数和模态衰减率求
绝对尾和，未计入浮点误差与模型误差。

两种掩模的连续模型联合光程约为 −19.37383 和 −19.92080 pm，
各自级数截断小于 0.000574 pm。表中每列取两掩模中较大的相对误差
上估计。按预登记的 5% 目标，四分和六分网格仍有两项热响应失败。
零偏置端口差和两个联合光程各自落在二分网格的 25% 灵敏度范围内，
这不能证明存在同一组系数拟合全部结果，亦非通用网格精度保证。

## One calibration for many footprints / 多次加载共用标定

```python
from os_photonics.patch_influence import patch_influence, verify_patch_influence
# With sensitivity and observations as described below
fit = patch_influence(sensitivity=sensitivity, observations=observations)
if fit["status"] in ("compatible", "incompatible"):
    checked = verify_patch_influence(sensitivity=sensitivity, observations=observations,
                                     certificate=fit)
    print(checked["status"])
```

Supply the same linear sensitivity mesh as patch_observable. Give
a nonempty observation list in a fixed order. Each row contains
source, footprint, flux_W_m2, traction_Pa and an ordered pair interval
in the sensitivity unit. Use the actual loaded area as footprint.
Keep the body, support and readout unchanged. Include any applicable
target error in the interval. Omitted coefficient errors mean zero
width. No pump multiplier is fitted.

For load i form a row Aᵢ of the integrated watts and xyz forces at
the sensitivity vertices. A single coefficient vector x with nominal
c and absolute half-widths e must satisfy every interval constraint
on Aᵢx. SciPy's HiGHS dual simplex proposes a vector by minimizing
the largest signed interval violation. A compatible result includes
heat_per_W and force_per_N inside the box with all predictions checked
using rational arithmetic on the supplied binary data. This gives one
solution, which may vary with solver version. It need not describe
a physically realizable body.

An incompatible result supplies separator.weights w in observation
order. For u = Σ wᵢ Aᵢ the model range is u·c ± Σ|uⱼ|eⱼ. Compare
with the weighted sum of target intervals, swapping endpoints for
negative weights. Strict separation after outward rounding excludes
all common coefficients. verify_patch_influence recomputes these
checks from the proposed coefficients or weights alone, without SciPy.
Missing sensitivity, unresolved rounding or a failed search leaves
status unresolved. Inspect that status before using any fit.

### Frozen strip transfer / 固定条带见证

Run `python examples/patch_influence.py` in the environment above.
The [fixed protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8222831095)
uses the two-division model with 25% coefficient half-widths, unit
gain and continuum joint targets including absolute tails plus
10⁻²⁰ m. The archived examples/patch_influence.json contains the
nominal sensor and one witness for 5/8 and 9/16. The script regenerates
the nominal response, verifies the saved witness and replays it on the
six other widths. A separate test allows a fresh common fit for each
training pair plus one additional row.

| Width / 宽度 | Frozen / 固定 pm | Target center / 目标中心 pm | Refit / 重拟合 |
|---:|---:|---:|---|
| 1/8 | −10.3041 | −12.1112 | incompatible / 不相容 |
| 1/4 | −16.4141 | −16.9935 | incompatible / 不相容 |
| 3/8 | −19.3397 | −19.3738 | compatible / 相容 |
| 1/2 | −20.0906 | −20.0993 | incompatible / 不相容 |
| 3/4 | −16.9230 | −16.9935 | incompatible / 不相容 |
| 7/8 | −12.2872 | −12.1112 | compatible / 相容 |

The frozen witness misses all six. Even a refit cannot cover all
eight. For 47 times the half-strip response minus 128 times the
eighth-strip response the model gives [222.22, 412.65] pm and
the targets give [605.46, 605.67] pm. This excludes the stated
coarse box. It does not select a unique error source or invalidate
other spatial bases.

在同一结构、约束和读出下，依固定次序逐次输入来源、实际受载网格、
热流、牵引及目标区间。未知量为共用的各节点热与三轴力灵敏度。
线性规划只提供候选。相容时以有理算术复核盒内系数和全部预测。
不相容时返回观测加权系数，先按权重合并节点载荷，再比较模型与
目标的加权区间。向外舍入后严格分离即可排除整盒。无需优化器即可
复核给定证据。覆盖不全或未核实证据时报告未决。

二分网格固定增益为一，两个训练条带可共用一套系数。保存的见证在
六个新条带上通过 0/6。允许训练两例与单个新条带重新共拟合时通过
2/6。八例合并不相容，半宽响应乘 47 减八分之一宽响应乘 128 的
模型与目标区间已严格分离。此处仅排除指定粗网格和灵敏度盒，
不能单凭这个合成对照判定实际误差来源。

### Unrestricted spatial basis / 不限幅的空间基底

Use `from os_photonics.patch_basis import patch_basis` followed by
`patch_basis(sensitivity=sensitivity, observations=observations, max_subsets=28)`.
Keep the same inputs as patch_influence. This separate diagnostic
ignores all limits on coefficients. It asks whether the chosen linear
triangles could represent the observations even with arbitrary real
coefficients. Never substitute this test for the original calibration
limits.

Let A contain the m load rows and let [l,h] be the product of target
intervals. Find the least t≥0 such that the column space of A
intersects [l−t,h+t]. In a direction w with Aᵀw=0 the model gives
zero. The projected interval expands on each side by t Σ|wᵢ|. Thus
each direction requires at least the distance from zero to its
projected interval divided by Σ|wᵢ|. The maximum suffices since
a disjoint compact box and closed subspace admit strict separation.

Compute d=m−rank(A) exact row relations by elimination. For d>0
the ratio is piecewise linear on Σ|wᵢ|=1 within each orthant.
At an extremum one can impose d−1 independent zero coordinates.
Enumerate the binomial(m,d−1) subsets and skip dependent restrictions.
max_subsets controls this combinatorial stage. Missing sensitivity
or exceeding the budget returns unresolved. minimum_expansion is an
outward interval in the readout unit. Incompatible results include
separator_integer_strings in observation order. Parse each as an
arbitrary-precision integer. Rounding them can break exact cancellation.
Expressible includes unconstrained coefficients of any magnitude.
Exact rank of the supplied binary geometry gives no conditioning test.

The [eight-strip check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8222912012)
runs with `python examples/patch_basis.py`. Keep the same targets.
The two-division mesh has rank 5. Even unrestricted coefficients
require additional uniform half-width 0.28495456 pm. Independently,
integrating the continuous piecewise linear sensitivity along y
gives a continuous piecewise quadratic in x. Its cumulative response
is a continuously differentiable cubic on either side of W/2.
The returned separator cancels x, x², x³ and the positive-part
powers (x−W/2)²₊, (x−W/2)³₊ at the supplied strip boundaries.
Both four and eight divisions have rank 8. These checks leave the
original box and held-out failures unchanged.

沿用前节观测输入，单独研究允许任意实系数时空间基底的表达能力。
在载荷矩阵左零空间的任一方向上，模型投影恒为零。目标区间投影到
零的距离除以方向向量的一范数，给出必须增加的公共半宽。若列空间
与目标盒不交则存在严格分离方向，因此所有方向的最大值也充分。
在 d 维左零空间内逐一枚举 d−1 个独立零坐标，使用有理数消元。
超过组合预算或灵敏度覆盖不全时未决。分离权重为十进制整数字符串，
复核时需用任意精度整数。

八个固定条带在二分网格上只有五个独立载荷方向。取消系数限制后，
各目标区间还需额外扩展约 0.284955 pm 半宽才能共同相容。按分片
三次响应的五个基函数另行核对分离权重。四分、八分网格均满行秩，
这只检验给定几何的表达能力，不保证条件数、系数物理可行性或预测精度。

## Guided thermoelastic adjoint / 导向热弹性伴随

```python
from os_photonics.guided_adjoint import guided_adjoint
# Given the forward model and two front vertex indices
keys = ("structure", "triangles", "observe", "bath_nodes", "conductivity_W_mK")
sensor = guided_adjoint(source="synthetic right minus left",
                        opd_weights=[(i == right)-(i == left) for i in model["observe"]],
                        **{k: model[k] for k in keys})
```

Use NumPy and SciPy. Supply a conforming bench mesh of linear
tetrahedra, constant isotropic materials with E_Pa, nu and alpha_per_K,
one conductivity per material and the original zero displacement
constraints. Fix both transverse components throughout. Each connected
body must have axial and thermal constraints. Temperature increments
at bath_nodes vanish. Other thermal boundaries are insulated apart
from the incoming heat. Observe each vertex of the loaded exterior
triangles on the lowest z plane exactly once. The output is a
patch_observable sensitivity grid, with zero transverse force response.

The scalar optical readout is twice the weighted sum of z displacements.
The factor two assumes normal vacuum reflection from the −z side.
Use dimensionless opd_weights in observe order. For an area average
supply area fractions. For a difference include negative weights.
The operation does not normalize these weights or account for local
reflection phase. It computes derivatives on the given mesh without
an OS Physics installation.

For shape gradients G on a cell of volume V, let μ=E/[2(1+ν)] and
M=2μ(1−ν)/(1−2ν). Assemble

    K = Σ V G diag(μ,μ,M) Gᵀ       H = Σ κ V G Gᵀ
    Bᵢⱼ = E α V (∂z Nᵢ) / [4(1−2ν)]    per cell

Then K u = f + B T and H T = q for nodal axial force f and heat q.
After eliminating fixed degrees, solve Kᵀ v = 2w and Hᵀ h = Bᵀv.
Thus 2w·u = v·f + h·q. Two sparse solves give all coefficients for
one readout. The nominal rows returned by patch_influence and
verify_patch_influence split heat and force_xyz before any fitting.

Run `OPENBLAS_NUM_THREADS=1 python examples/guided_adjoint.py` with
the same pinned Physics. A uniform pressure and heat check uses ν=1/4.
The mean reflected path on a guided cube is

    2pL/M − [α(1+ν)/(1−ν)] qL²/κ

On the zero-Poisson-ratio strip case, the largest differences from
the nine separately loaded columns are below 4×10⁻²⁵ m/W and
4×10⁻¹⁷ m/N in the recorded run. Forward path components for the
two original widths agree within 10⁻²⁰ m. Both calculations share
the mesh. Apply the [declared comparisons](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8222979171)
against the independent continuum targets separately.

| Divisions / 分段 | Nominal joint within 5% / 标称联合 | Largest relative error upper estimate / 最大相对误差上估计 | One 25% box / 共用盒 |
|---:|---:|---:|---|
| 2 | 0/8 | 25.05% | incompatible / 不相容 |
| 4 | 6/8 | 8.76% | incompatible / 不相容 |
| 8 | 8/8 | 2.84% | compatible / 相容 |

The four-division failures are the 1/8 and 7/8 strips. The eight-division
fit uses all eight observations. It supplies no independent prediction
for another width and does not change the frozen two-division misses.

使用一阶四面体，各材料给定常数弹性模量、泊松比、热膨胀系数与导热率。
全域约束横向位移，每个连通体都需轴向和热约束。前表面节点按 observe
顺序输入无量纲权重，自动计入真空正入射反射双程因子。按上式先求
轴向虚位移，再用热弹性耦合的转置求温度伴随量。两次稀疏求解即可得到
一项读出的全部节点灵敏度。未计入反射相位随温度变化等附加效应。

泊松比 1/4 的均布载荷控制核验面积平均光程。原零泊松比条带模型另与
固定 Physics 的逐点加载和正向读出核对。两者共用离散网格。独立连续
目标下，四分网格虽满行秩，原系数盒仍不能共同拟合，标称的 1/8 与
7/8 条带也未过 5% 目标。八分网格拟合使用全部八例，无新留出证据。

## Predicting a new footprint / 新光斑预测

Use `from os_photonics.patch_forecast import patch_forecast` and
`patch_forecast(sensitivity=sensor, observations=train, forecasts=new)`.
Use the patch_influence inputs for training. Each new row describes
another load in the same format **without** interval. Supplying a
forecast target raises an error. Check training.status first and
then each forecast status. Missing coverage of a new load leaves
only that row unresolved. The nominal field uses the original
coefficients, which can lie outside the compatible set.

For new load row g, bound s g·x with signs s=−1 and +1. For any
weights w on the training rows A, write

    s g·x = w·(Ax) + (s g − wᵀA)·x

Maximize the first term over the training intervals and the second
over the original coefficient box. The outer range uses this
inequality with rational arithmetic and outward rounding. SciPy
provides candidate weights. With no useful candidate, zero weights
recover the original bound. The two witnesses give checked feasible
coefficients near the lower and upper predictions. Convex combinations
remain feasible. The inner range rounds their span inward and can be
null if no representable interval remains. Compare inner and outer
endpoints to assess tightness. Different rows can use different
witnesses. To test a common fit, include the new observations and
their intervals in patch_influence separately.

### Seven withheld strips / 七条带留出

Run `OPENBLAS_NUM_THREADS=1 python examples/patch_forecast_check.py`.
Use the same eight training loads on the eight-division mesh, ±25%
coefficients and unit pump gain. The [protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223057211)
and [prediction ranges](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223093451)
preceded the new continuum evaluations. The frozen script is
[examples/patch_forecast.py](https://github.com/JunLin615/os-photonics/blob/e78d2b8/examples/patch_forecast.py).
All quantities below are differential path changes in pm.

| Width / 宽度 | Nominal / 标称 | Outer / 外界 | Continuum center / 连续目标中心 |
|---:|---:|---:|---:|
| 1/16 | −7.3746 | [−8.0486, −7.3776] | −7.9279 |
| 3/16 | −14.7752 | [−15.1034, −14.8632] | −14.9660 |
| 5/16 | −18.3282 | [−18.4592, −18.3770] | −18.4215 |
| 7/16 | −19.8500 | [−19.9320, −19.9155] | −19.9208 |
| 11/16 | −18.3282 | [−18.4481, −18.4057] | −18.4215 |
| 13/16 | −14.7752 | [−15.0653, −14.8778] | −14.9660 |
| 15/16 | −7.3746 | [−8.6932, −7.0211] | −7.9279 |

The inner and outer endpoints differ by less than 10⁻²⁰ m in the
recorded run. All seven target intervals lie inside their individual
inner ranges. Both nominal and worst-case 5% checks pass 5/7. At
1/16 and 15/16 the nominal paths miss and there are compatible
witnesses missing the target by more than 5%.

A subsequent refit to all fifteen intervals is incompatible.
In order of widths (2,4,6,8,1,3,5)/16, combine paths with weights
(33,24,8,−2,−20,−32,−16). The model upper endpoint is below
9.63 pm while the target lower endpoint exceeds 9.83 pm. The
separation excludes simultaneous agreement even though every held-out
interval can be reached individually. This is a synthetic model
comparison with the original discretization, load law and box.

以原观测格式提供训练集。新载荷禁止附带目标区间。先检查训练状态，
再逐个检查新光斑。线性规划给出候选权重，将正负预测量拆成训练
读数加权和与剩余载荷项，分别按训练区间和原系数盒取上界。
可行见证之间的凸组合给出内界。两端点内外界之差用于评估紧致性。
标称值沿用原始系数，可能不属于训练相容集合。

先冻结八分网格七项预测，再求连续条带目标。每个目标区间均完整落在
各自内界内。按 5% 目标，标称与全族保证均只通过 5/7，1/16 和
15/16 两例失败。事后把全部十五例共同拟合则不相容，上述七项整数
加权和即可分离。逐项见证不一定能由同一组系数实现。

## Changing the heat-to-force ratio / 改变热力比

Use `from os_photonics.patch_span import patch_span`, then
`patch_span(sensitivity=sensor, observations=train, forecast=row)`
for a single unlabeled load. This operation checks linear dependence
on the given triangular basis with unrestricted coefficients. Check
training consistency separately. spanned gives one exact relation
g = Σ wᵢ Aᵢ between the new and training load rows and the corresponding
outer interval. Dependent training rows may allow tighter combinations.
unspanned gives a sparse shift satisfying A δ = 0 and g δ = 1.
Each node index refers to the sensitivity mesh. heat increments have
readout units per watt, x, y, z increments per newton. Parse weights
and increments as rational strings, for instance with fractions.Fraction.
Scaling the shift preserves every training readout with arbitrary
change to the new prediction, **before** any coefficient bounds.
The unit shift can be much larger than a physically plausible change.
Missing coverage leaves status unresolved. Registration and geometry
are taken as exact.

### A third wavelength / 第三个波长

Run `OPENBLAS_NUM_THREADS=1 python examples/patch_pumps_check.py`.
Keep the eight 532 nm calibration strips, the eight-division model,
unit gain and the 25% box. Add one 450 nm left-half strip. Predict
the 700 nm left-half response before and after the addition.
See the [protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223154310)
and [frozen ranges](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223177794).

At each wavelength use normal front s polarization, 0.25 W over
half the cube and vacuum ports. A synthetic 2 µm film has index
1+iκ with κ=0.5, 2, 4 at 450, 532, 700 nm respectively. No interpolation
or measured dispersion is assumed. At each wavelength, film_loads
agrees with the opaque heat and axial force within 8.45×10⁻¹³
relative in this run. Use the opaque limit in the transfer model:

    R = κ²/(4+κ²)     Q = P(1−R)     Fz = P(1+R)/c

All 532 nm strips have the same force-to-heat ratio. Arbitrary
spatial sampling with this ratio cannot separate heat and pressure
sensitivities. With the additional pump the 700 nm load follows
from 1.68 times the 532 nm half-strip minus 0.68 times the 450 nm
half-strip, since both Q and Fz are affine in reflectance. The
script checks this independently against exact load-row elimination
and the bounded forecast.

| Training / 训练 | Outer OPD / 光程外界 (pm) | Worst relative error upper estimate / 相对误差上估计 |
|---|---:|---:|
| 532 nm | [−29.42104, −27.29917] | 4.285% |
| +450 nm | [−28.52185, −28.51936] | 0.00676% |

The independent continuum target [−28.52130, −28.51991] pm
is covered in both cases. The nominal −28.27224 pm and both
families meet the 5% check. The outer width shrinks by a factor
of about 856. The synthetic comparison fixes the mechanics and
spatial shape, omits film stress, and uses no device measurements.

对一个无目标标签的新载荷检查线性张成关系。需另行确认训练相容性。
若张成，给出有理系数和加权区间。否则返回一组节点灵敏度增量，
使训练输出不变且新输出增加一个单位。该方向不受原系数盒约束，
不代表真实器件能实现如此大的扰动。请按有理字符串读取权重和增量。

合成泵浦使用同一正入射功率密度和三个离散折射率。有限薄膜计算先
核对不透明极限的吸热和轴力。单一波长改变条带宽度仍不能分离热力
灵敏度。补充 450 nm 左半条带后，700 nm 载荷可由同位置 532 nm
载荷的 1.68 倍减去 450 nm 的 0.68 倍。冻结后再核对连续留出响应，
两种训练均满足 5% 判据，预测区间宽度约缩小 856 倍。未计入膜厚
机械效应、测量误差或实际材料色散不确定度。

### Grouped pump gain / 分组泵浦增益

For positive unknown power multipliers shared across observations,
see [pump gain and prediction](patch_gain.md). On the same 700 nm
comparison, letting just the new pump drift independently by ±3%
can break the 5% criterion when training also carries ±3% uncertainty.

[分组增益](patch_gain.md)允许多次观测共用未知正功率乘数。
训练与预测各有 ±3% 增益误差时，独立漂移可以突破 5% 目标。

For a sinusoidally modulated pump use
[guided_modulation](guided_modulation.md). Complex thermal response
can change cancellation with a quasistatic pressure load.

调制泵浦可用[导向时谐读出](guided_modulation.md)。热响应的相位
会改变它与准静态压力响应的抵消。
