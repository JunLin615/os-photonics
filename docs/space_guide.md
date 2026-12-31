# Spatial guides / 三维导波

With NumPy installed, pipe this synthetic case into
`python -I -m os_photonics.space_guide` or pass it as keywords to
`os_photonics.space_guide.solve`. Coordinates and vacuum wavelength are nm.
安装 NumPy 后，以下合成输入可经标准输入或 Python 关键字调用。坐标和真空波长单位为 nm。

```json
{
  "points_nm": [[0,0,0],[0,0,500],[500,0,500],[500,500,500]],
  "up": [0,1,0], "roll_rad": [0,0.2,1.5707963267948966],
  "wavelength_nm": 1000, "modes": ["x","y"],
  "segments": [
    {"n_eff": [[1,0],[1,0]]},
    {"n_eff": [[1,0],[1,0]]},
    {"n_eff": [[1,0],[1,0]]}
  ],
  "incident": [[1,0],[0,0],[0,0],[0,0]]
}
```

`frames(points_nm, up, roll_rad=None)` projects up onto the initial normal
plane to set local y. Columns of local_to_world give right-handed x,y,tangent.
The shortest rotation between consecutive tangents transports the frame.
Each roll is absolute relative to that unrolled transport. Subdivide sharp
bends, reversals have no unique transport. Origins are edge starts.
初始 y 轴取 up 的横向投影，逐段最小旋转平行输运。每段滚角相对未扭转标架给出，
非累积。矩阵列为右手局部 x、y、切向，原点为段首。折返需增设过渡点。

Use [real,imaginary] pairs and exp(-iωt). Each segment has modal n_eff
for matched propagation exp(i 2π n_eff length / wavelength), or a full
S **including propagation**, mapping incoming to outgoing waves ordered
left then right in the given mode order. Optional unit_W per S channel
gives W per squared raw amplitude, identical for both directions, default
one. The solver applies D S D⁻¹ with D = diag(sqrt(unit_W)). Only passive
orthogonal propagating modes are supported. Incident and returned waves
are always in √W. Reference planes use path distance from the first point.
Use samples[0] channels, reference_planes_nm and exact frequency_Hz with
[port_receiver](touchstone.md).

每段可给复有效折射率或已含传播的完整 S，复数为实虚对，采用 exp(-iωt)，传播相位为正。
矩阵按左侧全部再右侧全部排列，作用于入射列向量。可给每通道双向一致的单位振幅功率
unit_W，默认 1 W，仅适用正交传播模和无源器件。归一化后输入输出均为 √W。
参考面为沿路径距离。可将报告交给 port_receiver，使用样点中的通道、参考面及精确频率。

By default only the x,y vector pair is transported through corners without
reflection, using the same transverse axes for backward waves. For other
bases or physical discontinuities supply joints, one S block per interior
vertex expressed directly between the two rolled frames. This replaces
the ideal transport there. No bend radiation or mode overlap is inferred
from geometry. Check segment and modal refinement independently. Singular
connections return unresolved_connection. Inspect connection_condition
and max_amplitude_gain before using ill-conditioned results.
With incident supplied, blocks lists local drives and deficits including
all internal returns. Missing power can include scattering and is not
automatically heat. The example sends 1 W into right/y after three half waves.

默认仅对 x,y 矢量对作无反射几何输运，反向共用横轴。其他基或真实不连续面须给
joints，每个内顶点一组两端扭转标架间的完整 S，替代默认输运。几何本身不预测
弯曲辐射或模式重叠。需分别检验分段及模态加密。奇异连接返回未决，注意条件数和最大增益。
给出 incident 后逐块回算所有内反射，功率缺额可能含散射。上例三段半波后右侧 y 为 1 W。

```python
from os_photonics import space_guide
grid = space_guide.heat(report["frames"], [
    dict(segment=2, center_nm=[5,10,100], size_nm=[2,4,8], power_W=0.4)])
```

Given the example result as report, this independent heat input has bench
center [495,100,510] nm. Boxes preserve orientation, lengths in m and
integrated W. Check corner overlaps and gaps before remeshing.
以上例结果为 report，另给独立热源。第 2 段（从零计）热砖中心转换到台架为
[495,100,510] nm。输出保留方向，长度 m、积分功率 W。重网格前须另查转角重叠与缺口。

## Bench heat transfer / 台架热交换

With NumPy and SciPy, use `space_grid.project(boxes=grid["boxes"], target=target)`.
Supply a bench frame, origin_m at the low corner, positive spacing_m and
shape in xyz order as in hybrid_heat.assemble. Each uniform box contributes
integrated W independently, even if volumes overlap. Six tetrahedra per
candidate cell are clipped to the oriented box. Sparse rows give flat
x-fastest indices and fractions of box volume. Inspect covered_fraction
and signed remainder_W for missing power and roundoff. full_extent checks
geometric containment only. Only full extents yield grid with generation_W_m3.
Add conductivity and boundary conditions for OS Physics. Pass the returned
flat temperature_K back to project for box means assuming cellwise constants.
The synthetic tests/space_grid.py also needs OS Physics (tested e719253).
Check thin intersections independently at extreme aspect ratios.

台架格以最小角点为原点，三轴依次给 xyz，展平时 x 最快。每个均匀热砖按相交
体积投到各格，重叠源相加，不推断材料占比。逐格拆六个四面体裁切。检查
covered_fraction 与带符号余量 remainder_W，几何全覆盖时才给体热源网格。
温度按单格常量回读，部分覆盖只给 covered_mean_K，整砖 mean_K 留空。
极薄相交需另核。上述合成测试含 OS Physics 热平衡和回读。
