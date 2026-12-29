# Angle and wavelength Jones tables / 角度与波长 Jones 表

Run `node tests/jonestable.cjs` with Node 18+ in the checkout.
在仓库根目录用 Node 18+ 运行上述测试。以下均为合成算例。
The following synthetic example writes plain JSON.

```js
const solve = require('./os_photonics/jonestable.cjs')
const table = solve({
  task:'jonestable',source:'synthetic',
  device:{task:'oblique',incident_n:1,substrate_n:1.3,
    layers:[{axis:[1,1,0],n_o:[1.4,0.02],n_e:1.7,thickness_nm:150}]},
  wavelengths_nm:[530,534],angles_deg:[19,21],
  tolerance:0.001,phase_floor:1e-8
})
require('node:fs').writeFileSync('plate.json',JSON.stringify(table))
const ray = solve({table,wavelength_nm:531,angle_deg:19.5})
console.log(ray.status,ray.t[0][1],ray.loss,ray.interpolation_gap,ray.evidence)
```

## Contract / 契约

[response](response.md) stores scalar powers at categorical angles.
[spectralports](spectralports.md) represents both incidence sides for a
single polarization. This table stores **front incidence only**, with
full complex 2×2 reflection and transmission, including cross polarization.
It does not provide a reverse matrix or inter-device feedback.

response 按离散角度存储标量功率。spectralports 表示单偏振双侧入射。
本表保存**仅从前端入射**的完整复数 2×2 反射与透射矩阵，含交叉偏振。
不提供反向矩阵或器件间反馈。

Build from a [film](../os_photonics/film.cjs) or [oblique](oblique.md)
device. Keep source and all material specifications. Layer principal
indices support [materials](materials.md) tables and analytic models.
Both exterior indices are positive real constants (default one).
Use strictly increasing vacuum wavelengths in nm and signed incidence
angles in degrees from +z toward +x, each with at least two samples.
Limit the product to 1024 nodes. Both ports must propagate throughout.
The table domain is the closed rectangle bounded by the supplied axes.

以 film 或 oblique 器件建表。保留 source 和材料规格。层内主折射率
支持 materials 表及解析模型。外介质折射率为正实常数，默认 1。
真空波长用 nm，入射角用度，从 +z 朝 +x 为正。两轴均须严格递增且
至少两个样点，节点总数至多 1024。全域两侧端口都需为传播波。
有效域为采样轴端点围成的闭矩形。

Schema os-photonics/jones-rt/1 uses exp(−iωt), field references at
z = 0 for incidence and reflection and z = total thickness for transmission.
Each matrix entry is [real,imaginary], indexed by output then input.
Follow [polarchain](polarchain.md) with power waves in √W, s = +y and
p = s × propagation direction, ordered p,s. Reflection reverses p's
tangential sign. The local bases follow Snell refraction. Lookup returns
the port axes. Use the same convention for the incident vector.
No additional admittance factor is needed.

格式 os-photonics/jones-rt/1 采用 exp(−iωt)。入射与反射参考面为
z = 0，透射为总厚度处。矩阵按出射行、入射列存储 [实部,虚部]。
沿用 polarchain 的 √W 功率波，取 s = +y，p = s × 传播方向，按 p,s
排序。反射 p 切向分量反号。出射局域基跟随折射方向，读表返回各
端口基矢。入射向量应使用同一约定，无需另乘导纳因子。

## Interpolation and weak channels / 插值与弱通道

nodes[angle][wavelength] stores r,t and loss = I − r†r − t†t.
For a coherent amplitude vector v the quadratic form v† loss v gives
the calculated power deficit, including any numerical error. Interpolate
all three matrices bilinearly in the real and imaginary components.
Then interpolation_gap = I − r†r − t†t − loss measures extra apparent
loss due to averaging complex amplitudes. Both matrices are positive
semidefinite up to roundoff for consistent passive nodes. Do not attribute
the interpolation gap to heating. The loss matrix cannot locate dissipation
within the stack.

nodes[角度][波长] 存储 r、t 和 loss = I − r†r − t†t。相干振幅向量 v 的
二次型 v† loss v 为计算功率缺额，包含数值误差。对三个矩阵的实部和
虚部分别双线性插值。interpolation_gap = I − r†r − t†t − loss 记录复振幅
平均额外产生的表观损耗。一致的被动节点下两矩阵应在舍入精度内半正定。
插值缺额不可视为热源，loss 也无法定位层内耗散。

cells[j][i] covers the next angular and wavelength intervals. Each
diagnostic is the maximum Frobenius discrepancy over r,t,loss against
fresh solves. wavelength checks both wavelength edge midpoints. angle
checks both angular edge midpoints. interior checks the center and
(u,v) = (1/√2,1−1/√2) in local wavelength, angle fractions. These
are sampled errors, without a global bound. Refine both axes separately
and add points at material knots and near spectral resonances.

cells[j][i] 覆盖相应角度和波长的下一段。每个诊断为 r,t,loss 三矩阵
相对直接求解结果的最大 Frobenius 差。wavelength 在两条波长边中点
核对，angle 在两条角度边中点核对。interior 检查中心和局部波长、
角度分数 (1/√2,1−1/√2)。这些抽样误差无法给出全域上界。应独立加密
两轴，在材料表节点和窄共振附近增设采样。

Lookup returns exact_node, interpolated, unresolved or outside. Only
sampled cells meeting tolerance (default 1e−3) allow interpolation.
An internal grid line uses its lower neighboring interval. Exact nodes
remain accessible. A phase_rad entry is null at or below phase_floor
(default 1e−8). For interpolation also suppress it when any tested point
in that cell is weak for this entry or its interpolated magnitude is no
greater than the worst sampled cell discrepancy. The complex matrix
remains available. Unseen phase wraps and zeros are still possible.

读表返回 exact_node、interpolated、unresolved 或 outside。仅抽样通过
tolerance（默认 1e−3）的单元允许插值。内部网格线取较低侧区间，
精确节点仍可读。振幅不超过 phase_floor（默认 1e−8）时 phase_rad 为
null。插值时若单元内任一检查点的该项过弱，或该项插值模长不超过单元
最大抽样差，也不输出相位。复矩阵仍可用，未采到的相位绕转和零点
仍有可能存在。

## Independent read of the example / 独立读取算例

This Python example reads the exported cell with no solver dependency.
It reproduces t_ps ≈ −0.129505 − 0.215294i at a point outside the
validation samples. Its cell errors are 0.00010527 in wavelength,
0.00023889 in angle and 0.00022195 in the interior.

以下 Python 示例独立读取上文导出的单元，无需求解器。在验证样点之外
得到 t_ps 约 −0.129505 − 0.215294i。该单元的波长、角度和内部抽样
误差分别为 0.00010527、0.00023889、0.00022195。

```python
import json
with open("plate.json", encoding="utf8") as stream:
    table = json.load(stream)
assert table["schema"] == "os-photonics/jones-rt/1"
assert table["basis"] == "local transverse p,s; p = s cross direction; s = +y"
assert table["normalization"] == "sqrt(W) power waves"
assert table["time_convention"] == "exp(-iwt)"
assert table["reference_planes_nm"] == [0, 150]
assert table["cells"][0][0]["status"] == "sampled"
w0, w1 = table["wavelengths_nm"]
a0, a1 = table["angles_deg"]
u, v = (531-w0)/(w1-w0), (19.5-a0)/(a1-a0)
assert 0 < u < 1 and 0 < v < 1
weights = [(1-u)*(1-v), u*(1-v), (1-u)*v, u*v]
corners = [node for row in table["nodes"] for node in row]
t_ps = sum(f*complex(*node["t"][0][1]) for f, node in zip(weights, corners))
print(t_ps)
```
