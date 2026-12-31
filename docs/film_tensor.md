# Coupled coatings on two faces / 双面各向异性膜内回返

Install NumPy and SciPy alongside OS Photonics. Supply every finite layer,
including the glass, in front-to-rear order. Use a common transverse basis on
both sides. 另装 NumPy 和 SciPy。沿前向后依次输入前膜、有限基板和背膜。
前后两侧使用相同切向基，角度以空气或指定前介质定义。

```python
from os_photonics import film_tensor

coat = dict(n_u=2, n_v=1.5, n_z=1.6, thickness_nm=90, axis_deg=[44.999,45.001])
glass = dict(n_u=1.52, n_v=1.52, n_z=1.52, thickness_nm=710)
rear = dict(coat, axis_deg=12, n_u=[1.8,0.01])
r = film_tensor.solve([coat, glass, rear], wavelength_nm=[599.99,600.01],
                      angle_deg=[14.999,15.001], incident=[[1,0],[0,0],[0,.2],[0,0]])
print(r["S"], r["resolved"], r["radius"], r["layer_range_W"])
```

For exp(−iωt), s = Ey and p = Ex tangential, real and imaginary pairs in
√W for a fixed strip. S rows and columns use front s,p then rear s,p at the
outer faces. The front angle fixes kx/k0 = incident_n sin θ even for a rear
drive. Both ports are isotropic, lossless, propagating. By default u rotates
from s toward p and z stays normal. Each index accepts a positive
number, [n,k] or a sourced linear samples table as in film_accept. A layer's
index_error bounds independent real additive errors on all three indices.
Thickness, wavelength and angles take scalars or closed intervals.

采用负时间指数，s、p 分别沿 y、x。复数按实虚对输入，固定光条振幅单位为
√W。S 行列均按前 s,p 后 s,p，在外表面定相。后向驱动也沿用前介质角度
确定切向动量，两端须为透明各向同性传播端。默认 u 轴从 s 朝 p 旋转，z 轴垂直。
折射率支持正数、[n,k] 或有来源的线性 samples 表。index_error 给出三主轴
独立实部加性误差半宽。厚度、波长和角度可为单值或闭区间。

The tangential Maxwell exponential includes all internal reflections. Disk
radii use a short-section exponential perturbation bound, repeated squaring
and a Neumann bound on the boundary solve. S, outgoing and layer_W are
center values. radius encloses element changes, layer_range_W uses successive
flux differences for the given coherent drive. These are model bounds ignoring
roundoff. When resolved is false the S bound uses passivity only. Subdivide
wide domains. Ill-conditioned scattering connections still raise an error.
No lateral variation.

切向 Maxwell 指数传播保留所有内反射。用短段指数扰动界、倍增和边界线性
方程的 Neumann 界求 S 元素误差圆盘。中心输出含逐层吸收，连续吸收范围
按相邻面通量差求得。界未计浮点舍入。resolved 为假时 S 仅用无源界，
宽域需细分。散射连接病态仍显式报错。不含横向变化。

## Thick layers and six components / 厚层与六分量内场

```python
opaque = dict(n_u=[1.5,.3], n_v=[1.5,.3], n_z=[1.5,.3], thickness_nm=1e6)
r = film_tensor.solve([coat, opaque, rear], wavelength_nm=600, angle_deg=21,
                      incident=[[1,0],[0,0],[0,.5],[0,0]],
                      depth_fractions=[0, .0001, .5, .9999, 1])
print(r["profiles"][1]["slice_W"], r["balance_W"])
```

Each short transfer section becomes a scattering matrix in auxiliary
unit-admittance coordinates before doubling. Prefix and suffix networks
solve for both waves at each cut without dividing by transmission.
The 1e11 conditioning guard applies to each connection. Long paths can
accumulate phase roundoff. Wide parameter disks can remain unresolved.
Each layer repeats the same strictly increasing fractions including 0 and 1.
More cuts change disk dependency and roundoff. Storage scales linearly
with the number of cuts. See tests/film_depth.py.

Profiles use center values, local depth_nm from each front face and
the same phase reference as the drive at x=0. E and Z0H give complex
xyz pairs scaled so Re(E × conj(Z0H)) along +z equals flux_W.
For physical peak phasors multiply both by sqrt(2 Z0 / area_m2).
Tangential fields are shared across a contact. Normal components use
each layer's own constitutive law. loss_W_nm uses the local dielectric
loss quadratic. slice_W uses signed flux differences between adjacent
cuts, independent of quadrature or sampling resolution.

短段转为单位导纳辅助波散射矩阵后再倍增，前后缀联立求切面双向波，
无需除以透射。每次连接保留 1e11 条件数检查。长程相位受舍入影响，
宽域仍可能未解。各层共用严格递增、含 0 和 1 的深度比例，切分会改变
误差圆盘及舍入，内存随切面数线性增加。profiles 仅给中心值，depth_nm
从各层前表面量起，沿用 x=0 处入射相位基准。E 与 Z0H 按 xyz 排列实虚对，
叉乘后者共轭的实部沿 +z 得 flux_W，乘 sqrt(2 Z0 / area_m2) 转峰值相量。
界面共用切向场，法向场按各自介质重建。loss_W_nm 是局部介质损耗二次型，
slice_W 是相邻切面的有符号通量差，无需采样积分。

## Tilted biaxial axes / 斜置双轴膜

For example, use `dict(rear, axis_deg=23, tilt_deg=[29.99,30.01], roll_deg=-67)`.
Start with (u,v,z) aligned to (y,x,z). Rotate u toward v by axis_deg, then
z toward the new u by tilt_deg, finally the tilted u toward v by roll_deg.
Each rotation holds the third axis fixed. The three principal indices may
differ and absorb independently. Eliminating the normal electric field requires
a nonzero lab εzz disk (zero excluded). Narrow the ranges if necessary.
Transverse momentum enters linearly as well as quadratically. Reciprocity
compares S(kx) with the transpose at −kx. See tests/film_tilt.py.
Use tilt_offset_deg and roll_offset_deg in a deposition candidate for
additional angular shifts.

从 (u,v,z) 对齐 (y,x,z) 开始，先按 axis_deg 将 u 转向 v，再按 tilt_deg
将 z 转向更新后的 u，最后按 roll_deg 将倾斜后的 u 转向 v。每步保持
另一主轴不动。三轴可分别有损。消去法向电场时实验室坐标的 εzz 误差
圆盘须排除零，必要时缩小区间。切向动量同时出现一次项和二次项，
互易性需反转切向波矢再取转置。工艺候选可用 tilt_offset_deg 和
roll_offset_deg 叠加倾角和滚转偏差。

## Independent transfer / 独立工艺转移

See tests/film_tensor.py for an installed example. Pass a film_instrument
calibration to film_tensor.transfer(model, candidates, exposures,
witness_limit_A=...). Each candidate maps layer group names to scale
(thickness multiplier), rotation_deg and delta_n (real index shift). Each
exposure has a new id, split witness or product, and states containing layers,
scalar wavelength_nm, angle_deg and incident in air on both sides. For partial
coherence use incoherent states with amplitudes already scaled by square root
of weight. The reflection arm reads front output, transmission reads rear.
Use current_A, kind (synthetic or measured) and source for observations.
Only absolute witness residuals filter candidates. Missing witness data
cannot certify a candidate. This uses center values and calibration covariance,
without a continuous current guarantee or verification of source independence.

按 tests/film_tensor.py 接入标定模型。候选按膜层 group 共用厚度倍率、
轴角偏移和实折射率平移。每条曝光须独立编号，标记 witness 或 product，
states 给出各自膜系、单值波长角度和双侧空气入射。部分相干按振幅预乘
权重平方根后非相干求和。反射端读前侧，透射端读后侧。观测需记录电流、
合成或实测及来源。仅按见证片绝对残差筛选，缺测不能确认通过。此处使用
中心值与标定协方差，不保证连续电流界，来源独立性仍需使用者核实。

## Continuous calibrated current / 连续标定电流

Call film_tensor.current_range(model, states, process=...) or the same
workflow entry. Pass one optional process hypothesis and the incoherent
states described above, now allowing intervals as in solve. The incident
vectors are fixed. Use air on both sides. The port is set by the calibration.
This does not change the witness selection rule in transfer.

For each state propagate the S disks to two output amplitudes. Bound the
four detector quadratics by the triangle inequality. At fixed field the
fitted detector and each covariance coordinate are bilinear in every
spectral and angular cell. Evaluate all clipped cell vertices, including
interior grid knots. Add the states in the common calibration coordinates
with one dark term. The Euclidean norm of the outer coordinate box gives
calibration_sigma_upper_A. It is a separate upper estimate of fitted standard
deviation, outside the deterministic current_range_A. Both can overestimate
variation by dropping dependencies. Floating point is not outward rounded.
No measurement, statistical coverage or model discrepancy bound is implied.
See tests/film_current.py.

以 transfer 中单个候选作为可选 process，输入非相干状态列表，双侧空气，
入射振幅固定，谱角与膜系参数可用 solve 的连续区间。传播复散射误差圆盘
到检偏二次型，在谱角标定网格逐个检查裁剪后单元的顶点，包括内部节点。
多状态共用标定协方差坐标，暗流只加一次。电流范围不包含单列的标定标准差
上估计。忽略相关性可能使区间偏宽，浮点无向外舍入。缺域、未解或标定
不可用时不给区间。此入口不改变见证片筛选规则，不代表统计覆盖或真实测量。
