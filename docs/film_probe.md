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

## Coherent receiver / 相干接收

Pass `wavelength_nm` to `pupil_difference(a, b, wavelength_nm=633)`.
Let a be the incoming scalar field and b the fixed receive mode,
both uniform in magnitude over their own apertures and zero outside.
Give their OPDs at this same vacuum wavelength and reference plane.
For common area S and input areas A,B, coherent.amplitude is the
[real, imaginary] pair for

    C = ∫ exp(i 2π (OPD_a − OPD_b)/λ) dA / S

Keep piston and tilt. The common-area power is |C|² and loss is
1−|C|². For two unit-power modes on the full domains the coupled
fraction is aperture_factor × power, with aperture_factor=S²/(A B).
Two identical flat square modes offset by half a side have power 1
on their overlap and coupled_fraction 0.25. Disjoint pupils return
coherent=None because S is zero. Unknown missing data must not be
interpreted as physical stops. No polarization, amplitude variation,
detector noise, propagation between planes or peak search is included.

Sort each common subtriangle's vertex phases and remove the lowest.
Let the remaining phases be 0,u,v in radians. Put E(t)=(exp(it)−1)/(it)
with E(0)=1. Integrating over the two barycentric coordinates gives
the mean phasor

    2 [exp(iu) E(v−u) − E(u)] / (i v)

The denominator uses the widest gap. Evaluate exp(it)−1 with real
part −2 sin²(t/2) and imaginary part sin(t). Reduce angles in turns
before trigonometry, keeping the full phase gap in denominators.
For v≤π/8 use the series 2 Σ hₙ(iu,iv)/(n+2)! through n=16.
Here hₙ is the sum of all monomials of degree n in its two arguments.
The averaged exponential remainder is at most (π/8)¹⁷/17! in exact
arithmetic. This also handles three equal phases.

For high power, evaluate loss as the average local variance plus
the variance of the triangle means. With local mean 1+δ after
rotation, local variance is −2 Re δ−|δ|². Retain the increment δ
separately. A 10⁻¹¹ turn ramp has power rounded to one and loss
3.28987×10⁻²². At low power use the squared complex mean directly.
near_null flags |C|≤128 machine epsilons. This is a numerical warning
only. Avoid inferring an extinction ratio or reliable phase from
such a cancellation. Input OPD errors remain even when the exponential
integral is accurate.

Run `python examples/film_probe.py`. The separable unit-square ramp
with p piston turns and x,y turns across its sides gives
exp(iπ(2p+x+y)) sinc(πx) sinc(πy), with sinc(t)=sin(t)/t. Controls
include repeated phases, a large piston and the exact one-turn null.
At 633 nm the three- and four-division checkerboard solutions differ
by a common-area mode loss of 2.23452×10⁻¹¹. The independent Physics
overlap samples agree in this weak phase case. Keeping the **same
flat receiver** gives losses of 4.01050×10⁻⁹ and 3.92128×10⁻⁹.
The continuum checkerboard gives sin²(π ΔOPD/λ)=3.87003×10⁻⁹
for the bright-minus-dim path difference. Agreement between mesh
fields alone does not determine coupling to an instrument.

指定真空波长后，在同一参考平面以 a 为入射场、b 为接收模式，
两者在各自口径内等幅，口径外为零。保留活塞和倾斜。amplitude
是交集上的平均复振幅，power 是模平方，loss 为相干损失。整口径
单位功率模式的耦合效率 coupled_fraction 另乘交叠面积平方与两侧
面积乘积之比。两平面方瞳横向错开半边长时分别为 1 和 0.25。
实测缺失区域不能直接视为实体遮挡。无公共面积时不返回相干结果。

在交叠子三角形内按相位排序，用最大相位间隔作分母。相同相位的边
取连续极限。跨度不超过 π/8 时使用十六阶级数。高功率时用子三角形
内与三角形间的复振幅方差保留微小损失，避免从一减去已舍入的功率。
相消时直接求复均值的模平方。near_null 警示数值近零，不能据此断定
消光比或相位精度。脚本另验重复相位、整周零点和大活塞。

三、四等分网格在 633 nm 下彼此的模式损失约 2.23×10⁻¹¹，而同一
平面参考接收器得到的损失约 4.01×10⁻⁹ 和 3.92×10⁻⁹。解析连续面形
给出约 3.87×10⁻⁹。仅为合成标量对照，不含振幅不均、偏振和探测噪声。

## Different pump and receiver profiles / 区分泵浦与接收分布

```python
# Use the two opposite triangulations defined above, now with flat phase.
r = pupil_difference(dict(a, opd_m=[0]*4), dict(b, opd_m=[0]*4),
                     wavelength_nm=633, irradiance_a_W_m2=[1,9],
                     irradiance_b_W_m2=[4,1])
print(r["a"]["power_W"], r["b"]["power_W"], r["coherent"]["coupled_fraction"])
```

Supply both lists in the respective triangle orders. Each entry is
a constant nonnegative normal irradiance in W/m² over that triangle.
Mode b is a reference, so its absolute power sets no optical load.
The example returns 5 W, 2.5 W and 0.72. Each pair of faces shares
a quarter square, making the unnormalized amplitude overlap 3 W.
Scaling either mode by a positive constant preserves the fraction.
Both full modes must have positive total power. Each side also reports
uncovered_W outside the other geometric aperture. Area-based OPD
statistics and aperture_factor remain geometric.

For each intersection subtriangle compute the fractions u,v of both
full mode powers on it. The amplitude weight is √(uv). Let ρ be
the sum of these weights. The conditional amplitude C averages the
analytic triangle phasors using these weights normalized by ρ.
coupled_amplitude is ρC and coupled_fraction is |ρC|². Separate
the contributions as follows.

    mode_factor = ρ²
    mode_loss = 1 − ρ²
    loss = 1 − |C|²
    total_loss = mode_loss + mode_factor × loss

For nearly equal normalized amplitudes, accumulate 1−ρ as half the
sum of (√u−√v)² including uncovered power fractions. Compute each
difference by dividing u−v by √u+√v when positive. The example tests
a contrast of 2⁻³² where total_loss remains positive after the
fraction rounds to unity. Disjoint bright regions can have full
geometric overlap. With ρ=0 the coupled fraction is zero and C and
its phase-only loss are undefined. Geometrically disjoint pupils
still give coherent=None.

### Fixed exposure control / 固定总功率对照

Use `python examples/film_probe.py`. Keep the four guided cubes,
2 W pump total, 532 nm stack and 633 nm weak probe. Change the pump
between U=(0.5,0.5,0.5,0.5) and D=(0.75,0.25,0.25,0.75) W.
Both give 1 W absorbed and 3 W/c net force. Verify each tile's
mapped power and force independently. Choose the 1 nW reflected
probe's intensity shape separately, with the receiver amplitude
matched to it and receiver phase flat. Treat the probe as passive.

| Pump / 泵浦 | Probe and receiver / 探针与接收 | Loss ×10⁹, 2 divisions | 4 divisions | Continuum / 连续解 |
|---|---|---:|---:|---:|
| U | U | 0.41337 | 0.04100 | 0 |
| U | D | 0.41337 | 0.04100 | 0 |
| D | U | 4.38675 | 3.92128 | 3.87003 |
| D | D | 3.62592 | 2.97427 | 2.90252 |

The continuum uniform pump gives a common piston. The checkerboard
has two phases with bright-group weight w, so loss is
4w(1−w) sin²(π ΔOPD/λ). For matched U and D, w is 1/2 and 3/4.
Compare each result with independent sampled phasor variance from
the fixed triangle rule. The residual under uniform pumping shows
discretization error even though the tile means are exact.

Now keep the receiver uniform while using probe D. Even at zero OPD
difference the mode factor is (2+√3)/4 ≈ 0.933013. The amplitude
mismatch dominates the phase effect. The four-division D pump gives
coupled_fraction ≈ 0.9330126985. These synthetic results assume ideal
independent probe shaping and a constant reflected amplitude within
each specified patch. They exclude calibration and detection limits.

按两侧各自的三角面顺序提供法向辐照度，单位 W/m²，面内恒定。
两侧先分别按整个口径的总功率归一化，再取交叠子三角形上功率分数的
几何平均作为振幅权重。模式 b 为参考，不重复施加载荷。mode_loss
计幅度及口径失配，loss 计按交叠权重归一化后的相位损失。总损失
total_loss 按上式合并。几何重合也可能亮区互斥，此时耦合为零，
条件相位损失无定义。另报两侧几何遗漏功率。原面形统计仍按面积。

表中损失数值须乘 10⁻⁹。两种 532 nm 泵浦总功率、总吸收及合力相同，
各支承的分配不同。633 nm 探针总功率为 1 nW，另行选择分布。
均匀泵浦的连续面形仅有活塞，表中非零损失保留了网格误差。
对角泵浦下，探针和接收模式同步改为对角分布时，相位损失降低。
若只改变探针、保留均匀接收模式，则约 6.7% 的幅度失配损失远大于
相位效应。仅为合成对照，不含实际校准及探测极限。
