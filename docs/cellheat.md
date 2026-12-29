# Finite TE absorption to heat / 有限结构 TE 吸收热源

Run `node tests/cellheat.cjs` at the repository root using Node 18+.
本仓库根目录使用 Node 18+ 运行上述命令。下面的算例仅为合成计算。
All data below are synthetic.

```js
const cellheat = require('./os_photonics/cellheat.cjs')
const input = {
  source:'synthetic',
  device:{wavelength_nm:532,pitch_nm:20,indices:[[1.5,[1.5,0.04]],[1,1.5]]},
  irradiance_W_m2:1e6, width_m:0.001,
  origin_m:[0,0,0], axes_bench:[[1,0,0],[0,1,0],[0,0,1]]
}
const result = cellheat(input)
console.log(JSON.stringify(result.heat))
```

## Independent exchange example / 独立交换样例

The heat object follows [Photonics #7](https://github.com/JunLin615/os-photonics/issues/7).
Here the local and bench frames coincide. The grid center is the origin,
+x follows columns, +y is invariant and +z follows rows. The absorbing
cell is in the first row and second column. Its absorption cross section
is 0.635209097261842 nm. The centroid is [1e−8,0,−1e−8] m.

heat 对象采用上述 #7 格式。本例器件坐标与 bench 重合，原点为网格中心，
+x 沿列递增，+y 为不变方向，+z 沿行递增。第一行第二列吸收截面为
0.635209097261842 nm，功率质心为 [1e−8,0,−1e−8] m。

```json
{
  "frame": "bench",
  "source": "synthetic",
  "points_m": [[-1e-8,0,-1e-8],[1e-8,0,-1e-8],[-1e-8,0,1e-8],[1e-8,0,1e-8]],
  "power_W": [0,6.35209097261842e-7,0,0],
  "total_W": 6.35209097261842e-7
}
```

## Assumptions and units / 假设和单位

Pass the full [finite TE case](finite.md) in device. Use a homogeneous
background and a uniform plane wave with irradiance_W_m2 measured normal
to propagation. The 2D solution assumes translation invariance in y,
so width_m is the illuminated length in that direction. Edge effects,
lateral beam variation, re-emission and nonthermal losses are excluded.
The calculation assumes local conversion of all absorbed power to heat.
Keep the full inputs with the output and identify the model and data
origin in source. This calculation does not infer temperature.

device 使用完整的[有限二维 TE 输入](finite.md)。假设均匀背景和均匀平面波，
irradiance_W_m2 定义于垂直传播方向的截面。二维解沿 y 平移不变，width_m
为该方向受照长度。未考虑端部效应、光束横向变化、再发射和非热损耗。
假定全部吸收功率在当地转为热量。保留完整输入，在 source 中注明模型和
数据来源。此处未计算温度。

```text
scale = 1e−9 × irradiance_W_m2 × width_m
total_W = absorption_nm × scale
power_W per sample = cell_absorption_nm × scale / width_samples
balance_error_W = extinction_W − scattering_W − total_W
mapping_error_W = sum(power_W) − total_W
```

These cross sections already integrate the cell response. Do not multiply
by area or an extra cosine. Optical imbalance relative to the larger of
absolute extinction and scattering plus absorption must not exceed
balance_rtol (default 1e−8). Point sums must match total_W within relative
1e−10. Refine angles and grid independently even when both checks pass.

截面已包含格内积分，无需再乘面积或余弦因子。光学平衡残差相对于消光
绝对值和散射加吸收两者中较大者不得超过 balance_rtol（默认 1e−8）。
点功率之和与 total_W 的相对差不得超过 1e−10。两项都通过后仍应分别
加密角度采样和网格。

## Spatial mapping / 空间映射

Supply bench coordinates of the local center in origin_m and local
unit axes [ex,ey,ez] expressed in bench coordinates in axes_bench.
The basis must be orthonormal and right-handed. Map each sample by
origin_m + x ex + y ey + z ez. Traverse z rows, x columns, then y
strips in increasing order, retaining zero powers. Use width_samples
equal strips (default 1, maximum 256) with midpoint sampling.
cell_radius_m is the half diagonal of a sampling volume. It bounds
the geometric displacement to its center before projection. One strip
in the example represents 1 mm of width, so a point can stand for
absorption up to about 0.5 mm away. Increase sampling to resolve that
extent. centroid_m is power weighted and null for zero heat.

origin_m 为器件中心的 bench 坐标，axes_bench 是局部三条单位轴
[ex,ey,ez] 在 bench 中的向量，必须为右手正交基。各点坐标为
origin_m + x ex + y ey + z ez。按 z 行、x 列、y 分条顺序递增输出，
保留零功率点。沿 y 等分 width_samples 条（默认 1，最多 256），取中点。
cell_radius_m 为采样体半对角线，表示投影前位置到中心的最大几何距离。
本例 1 mm 宽度只用一个中点，最远约 0.5 mm 处的吸收也由该点表示。
可增加分条数改善空间分辨率。centroid_m 是功率质心，零功率时为 null。

Depth is preserved unless sheet_z_m specifies a local z plane.
Projection then discards depth and may create coincident samples.
max_projection_m reports the largest absolute shift of a cell center.
For a receiving surface at local z = 0 in the example, sheet_z_m:0
moves all four centers by 10 nm. Check frame definitions, tolerance,
uncovered points, unmapped watts and projection distances on the
[receiving mesh](https://github.com/JunLin615/os-physics/blob/main/docs/transfer.md).
This example checks the sender only.

默认保留深度。显式指定局部平面 sheet_z_m 后投影会丢失深度，可出现
重合点。max_projection_m 是格心最大绝对位移。本例接收面若在局部
z = 0，设 sheet_z_m 为 0 会将四个格心各移动 10 nm。接收端还需核对
坐标定义、容差、未覆盖点、未映射瓦数和投影距离。本例仅检查发送端。
