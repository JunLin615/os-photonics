# Coherent film heating · 相干膜系吸收热源

Run `node tests/pupilheat.cjs` from a checkout. This synthetic coating
matches its absorbing substrate. The coating alone dissipates about
38.6384% of incident power. 在仓库根目录运行上述测试。下例合成膜层与
吸收性基底匹配，约 38.6384% 的入射功率耗散在有限厚度膜层中。

```js
const solve = require('./os_photonics/pupilheat.cjs');
const result = solve({
  device:{
    wavelength_nm:600, dx_nm:200, dy_nm:400, ex:[[[1,0]]], ey:[[[0,0]]],
    substrate_n:[1,0.3], layers:[{n:[1,0.3],thickness_nm:80}]
  },
  origin_m:[0,0,0], axes_bench:[[1,0,0],[0,1,0],[0,0,1]],
  source:'synthetic', subdivisions:2
});
console.log(result.heat, result.layer_error_W);
```

## Physical model

Use [pupil](pupil.md) input as device. The coherent periodic incident
field has peak V/m phasors on the entrance plane, exp(−iωt), illumination
toward +z, lengths in nm. Restrict this reference integral to at most
16 × 16 samples, propagating incident bins and isotropic passive films.
Assume all dissipation in finite layers becomes local heat. Substrate
dissipation and lateral thermal transport are excluded.

Within each layer sum forward and backward complex electric fields over
all directions **before squaring**, including longitudinal components.
Integrate the time-averaged loss density in W/m³,

    k₀ Im(n²) |E|² / (2 Z₀),  k₀ = 2π/λ_vac in m⁻¹, Z₀ ≈ 376.730313 Ω.

The pairwise expansion integrates exponentials through the layer
analytically, anchoring each product at the less attenuated end. Lateral
Fourier differences carry rectangular sinc factors for exact cell averages
of the represented field. Cost grows quadratically with active wave count
per absorbing layer. Incident sampling, material assumptions and numerical
roundoff remain sources of error.

## Bench exchange

origin_m locates **sample (0,0)** on the entrance surface in bench metres.
axes_bench gives three orthonormal right-handed bench vectors for local
+x,+y,+z. Each sample represents a cell centered there, extending half
a pitch each way. subdivisions (integer 1–8, default 1) divides each
cell along both axes without changing the incident spectrum.

Pass only result.heat to the [bench point exchange](https://github.com/JunLin615/os-photonics/issues/7).
It has frame "bench", the supplied source label, points_m at subcell
centers, integrated power_W at each point, and total_W over one period.
Each point collapses depth to the entrance plane. shape gives rows and
columns, with x fastest. layer_maps_W uses the same flattened order for
each layer. layer_power_W stores their sums. centroid_m is the mapped
power-weighted centroid, null for no absorption. Cell-center displacement
is bounded laterally by diagnostics.cell_radius_m and axially by
diagnostics.max_projection_m. Compare centroids under subdivision.
Check downstream coverage, projection distance and power conservation.

layer_error_W compares dissipation with input_power_w × layer_A from
independent normal flux differences. balance_error_W is the total
difference. The solver rejects a summed absolute layer mismatch plus
clipped negative power above balance_rtol × incident power (default
balance_rtol 1e−8), or an optical closure residual above the same fraction.
Inspect diagnostics.clipped_W and the individual differences especially
for weak losses. No renormalization is applied. Preserve device, axes,
source and diagnostics with the exchange. No measured data are used.

## 模型及交接

device 输入沿用 pupil。首界面电场为峰值 V/m 相量，取 exp(−iωt)，沿
+z 入射，长度单位 nm。周期网格每轴最多 16 点，仅接受传播波入射和
各向同性被动膜系。假设有限膜层的全部耗散就地转热，不计基底内损耗
及横向导热。

膜内各方向及前后向电场含纵向分量，先相干相加再求模平方。按上式
将体耗散密度沿膜厚和横向矩形单元解析积分，保留干涉项。每层计算量
随有效波数量的平方增长。仍需检验入射场采样、材料参数和舍入误差。

origin_m 是第 (0,0) 个采样点在首界面的 bench 米坐标。axes_bench 为
局部 +x、+y、+z 在 bench 下的三个右手正交单位向量。每个单元以采样点
为中心，各向延伸半个间距。subdivisions 默认 1，可取 1 到 8，沿两轴
分别细分，不改变原光场频谱。

向 Physics 传递 result.heat，其中 frame 为 bench，source 为给定来源，
points_m 为压缩至首界面的单元中心，power_W 为每单元积分功率，total_W
为一个周期的总功率。shape 为行列数，按 x 优先展开。layer_maps_W
为同序逐层功率，layer_power_W 为逐层总和。centroid_m 为映射功率质心，
无吸收时为空。检查单元半径和最大深度压缩距离，比较细分前后质心，
并核对接收端覆盖情况、投影距离和功率差。

layer_error_W、balance_error_W 分别与法向能流差所得逐层和总吸收比较。
逐层绝对误差之和加负功率截断量超过入射功率的 balance_rtol 倍，或
光学闭合残差超过该比例时拒算，默认 1e−8。弱吸收时需特别检查截断量
及各项误差。未做强制归一化。请保存输入、坐标、来源和诊断。本例无实测数据。

## Finite-area transfer / 有限面积传递

Set footprints=true to include cell_edges_m in heat. The vectors are the full x and y pixel edges in right-handed bench coordinates (m), accounting for subdivisions. The center and integrated watts still describe each pixel. Feed the result to the Physics transfer operation footprints. The edge cross product points into the stack and must oppose the receiving face normals. Check uncovered_indices, unmapped_W and area coverage. Point transfer is unchanged by default.

[The area test](../examples/area_heat.py) integrates a triangle's nodal weight min(x/L,y/W) analytically over rectangles. With one subdivision, treating cells as points assigns 438.58 µW to that node. Integrating each cell's uniform density instead gives 376.72 µW. At four subdivisions, the latter is 378.45 µW. Even an exact overlap integral cannot reconstruct within-pixel illumination. Refine the source grid separately.

有限面积输出保留中心及每个像素的积分瓦数，并给出两条完整边向量（米）。叉积指向膜系内部，须与接收面外法向相反。接收端采用均匀像素功率密度，能消除点采样跨越网格边界时的部分分配偏差，无法恢复像素内部的照明变化。仍需检查细分与覆盖。

## Direct nodal loads / 连续分布的节点积分

Optionally set diagonal="02" or "13" for a rectangular two-triangle
thermal receiver spanning one periodic cell. continuous reports its
bench nodes_m, triangles (outward normal opposite the incident axis),
nodal_power_W, layer_nodal_W, centroid_m and balance_error_W. Nodes
are (0,0), (1,0), (1,1), (0,1) in normalized coordinates u,v starting
half a native pixel before the first sample in both directions.
Use this load vector on that exact mesh only. Do not add it to the
ordinary heat map.

For diagonal 02 the four linear shape functions are 1−u−v+m,
u−m, m, v−m, where m=min(u,v). Integrate each Fourier difference
order before pixel averaging. With exp(2πi(ku+lv)) the integral
against m is 1/3 at DC. If just k is nonzero it is
−1/(2πk)²−i/(4πk), likewise for l. For both nonzero it is
−(1+δ[k+l=0])/(4π²kl). This follows by integrating over the
nested squares [t,1]² from t=0 to 1. Reflect v for diagonal 13.
This removes the finite-area uniform-density approximation for
the supplied spectrum. It cannot restore unsampled optical modes.

运行 node tests/fourierheat.cjs。两束横电波对应 (1,−1)、(−1,1)
级次，深度响应相同，归一横向吸收为 1+cos(4π(u−v))。
对角线 02 的两端各得 1/3+1/(8π²)，换对角线 13 后两端
各得 1/3−1/(16π²)。另用 python examples/area_heat.py 比较
Physics 均匀像素映射。原非均匀例右上节点连续积分值为
378.554753 µW，改变像素细分不会改变这个积分。吸收热源仍被
压到入射面，未约束深度投影误差。

### General receiver triangles / 自定义三角网格

Instead of diagonal, pass receiver_uv with vertices in the
closed normalized unit square above and zero-based triangles
counterclockwise in u,v. Output triangles reverse the winding for
the receiving surface. Use nonoverlapping faces. Shared vertices
and edges are allowed. Up to 384 vertices, 128 faces and 125000
face/order pairs. Twice each normalized area must exceed 10⁻⁹.
Very thin faces or roundoff-scale gaps require independent refinement.

For a nonzero spatial frequency q use the divergence theorem along q.
Integrate exp(i q·x) on the three edges to obtain its area integral.
For each affine shape function repeat with its endpoint weights
and subtract its constant directional derivative times the first
area integral. Straight edges use sinc and its derivative at the
half phase change. Zero order contributes one third of the area
per corner. See tests/fourierheat.cjs for independent 2D quadrature.

continuous.covered_area is the area fraction. An area deficit above
10⁻¹² gives status incomplete and balance_error_W=null. Preserve
mapped_W and unmapped_W separately. Neither the partial centroid
nor the load vector estimates missing material response.

在上述示例中追加内部节点 (0.4,0.6)，依次连接四边，中心节点
积分约 518.600 µW。移除左边对应三角形后，覆盖面积为 80%，
漏掉约 402.114 µW，超过总功率的 20%。不能按面积比例补齐。

### Quadratic fields / 吸收加权温度起伏

For receiver_uv let Bᵢ denote the linear nodal functions and
Q the integrated absorbed power density. continuous.diagonal_W gives
∫ Q Bᵢ². Each edge_products_W entry [i,j,w] contributes ∫ Q Bᵢ Bⱼ
on one triangle. Include both contributions on shared edges. The
coefficients are moments in watts, not additional heat loads.
For nodal temperatures T, compute their absorption-weighted mean
with nodal_power_W and subtract it to get deviations z. The variance
over mapped power P is

    [Σ nodal_power_W[i] zᵢ² − Σ w (zᵢ−zⱼ)²] / P.

The second term corrects the bias from assigning all power at vertices.
The edge integrals use (1−u²)/4 on −1≤u≤1 and the already computed
linear area moments. Independent checks use a uniform triangle and
two-dimensional quadrature on the oblique partial face.

同一脚本把四角固定在 300 K，中心与每角之间各接 0.0001 W/K。
用 OS Physics 求五个节点温度，再按三角形线性插值计算吸收加权
温升。均值约 0.47944 K，标准差 0.32245 K。若把功率当作集中
在顶点的点源来统计，标准差约 0.62589 K。这里只对规定温度插值
积分，没有求解连续面内热传导。部分网格只描述覆盖区，P=0 时
不可归一化。


### Absorbed power at or above a specified temperature

With receiver_uv, supply thermal_cut containing temperature_K in vertex order,
limit_K, source and optional error_K (default zero). This last scalar is a
common absolute bound on each vertex error. The result gives lower, nominal
and upper area fractions of the **whole period** and absorbed power_W in the
covered region where the interpolated temperature reaches the limit.
Equality includes flat faces. For incomplete coverage, the missing region
could contribute anywhere from zero to continuous.unmapped_W in addition.

Each CCW triangle is clipped against the linear temperature field. Integrate
each nonconstant harmonic over the resulting polygon using its edge flux
with vector q exp(i q·r)/(i |q|²). For the constant use polygon area.
Nonnegative intensity and barycentric weights make simultaneous downward
and upward shifts extremal. The bounds condition on fixed optical fields,
linear interpolation and the specified errors. They exclude interpolation,
mesh, optical feedback and floating point errors. Very small cut powers
within numerical balance tolerance may have unresolved sign.

在 examples/area_heat.py 的合成热网络中，取 300.65 K 为统计阈值，
各节点温度误差至多 0.05 K。名义覆盖面积占周期约 24.87%，
吸收约 433.80 µW，温度误差对应 377.10 至 493.22 µW。
这只是规定温度区域的功率统计，不推断材料损伤。独立对照用
1+cos(4π(u−v)) 在 u−v≥d 上的一维解析积分及反向切割的互补和。
