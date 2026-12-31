# Plate channels / 平板通道

Install locally, then run `python -I tests/focus_slab.py`. For a finite
`array_patch` illuminated through air set `support.n=1`, `background_n=1`,
`support.glass_pupil` with NA up to one, and one `support.support_layers`
entry with real n > 1, optional axial n_z > 1 and thickness_nm. The plate extends laterally to
infinity. The pupil launches from the rear toward +z' with exp(−iωt),
Jones x', y' and phase reference at the rear face. Near probes use the
front origin. No wave is launched through an edge.

`finite.beam.modes` lists TE and TM order, effective index, normalized
transverse frequency q, air decay u in host k units, reflection residue
in u and laterally outgoing watts integrated over azimuth. The dipoles
excite these modes. Their sum `guided_W` is included in scattering and
separate from reflected, transmitted and absorbed watts. Read total
guided power offline with `cubepolar.read_focus`. Modal powers in the
stored probes refer to the original test polarizations.

从空气后侧照明有限阵列，板厚有限，横向无限，前表面为探针零点，
相位参考在后表面，坐标同 subvoxel。合成用例和入口见上。
逐极点在局部区间减去奇项、解析积分主值并加 iπ 倍留数，参与
反射反馈和透射近场。导波功率按各模式的偶极角谱投影独立求和。
`guided_W` 属于散射，与两侧辐射和吸收分列。只支持对称包层的透明单板，允许法向单轴，
无侧边反射。限制为 k d sqrt((n/host)²−1) ≤ 64，近截止可能未决。
须检查积分、偶极网格和板厚变化，能量平衡不保证场精度。

## Layer probes / 层内探针

Use `support.near_nm` with negative z' inside the layers. In
`finite.near` or `cubepolar.focus_near`, total_h, empty_h and scattered_h
are peak magnetic phasors scaled by host impedance and divided by the
reference electric amplitude. The latter is sqrt(2 Zhost reference_W_m2).
The offline reader also gives the time-averaged Poynting vector in W/m².
Older electric-only archives omit these quantities.

`cubepolar.focus_layer_heat` takes an existing packet, wavelength in nm,
normalized Jones state, passive imaginary relative permittivity pairs
[transverse, axial] per layer, [dx,dy,dz] in nm per interior probe and a
source string. It returns powers at box centers in the local subvoxel frame.
Only disjoint boxes within layers are integrated. Refine the probe grid
and check weak loss before use. No self-consistent depletion is included.
See `python -I tests/focus_magnetic.py` for a synthetic SI check.

层内磁场采用与电场一致的峰值相量，归一化前乘宿主阻抗。
离线读取另给平均坡印廷矢量。热源输入各层相对介电常数虚部
[横向,轴向]，按内部探针顺序给出不相交的盒宽，单位 nm。
透明场一阶微扰，中点积分，仅限局部弱吸收，不回扣原透明能量账，
不可外推为整板吸收。与热学模型联用须将前表面局部坐标配准到台架。

## Finite bent supports / 有限弯曲基底

`cubepolar.curved_focus` accepts ordered `faces_nm[interface][y][x]` in
the array_patch frame (centered x,y and +z toward the pupil), increasing
from the outermost coating through the substrate to the rear, and one
material per interval. Set `reference_nm` to the fixed pupil origin z
at or beyond the rounded rear surface. Use air, no support.n, gap_nm
or support_layers. Adjacent step heights are resolved with cubic pitch
pixel_nm. Inspect surface.max_snap_nm, refine pitch and compare results.
Collapsed layers are rejected. Limit 12 axial slices and 64 occupied
cubes. Both faces and edges scatter. The map prescribes the deformed
shape and excludes overhangs and mechanical equilibrium.

Run `python -I tests/focus_curved.py`. To export feed a JSON object
with key curved_focus and its arguments to `python -I -m os_photonics.cubepolar`.
Give the saved packet filename to `python -I -S os_photonics/cubepolar.py`
and an exposures object on stdin. The independent read returns material_W
per physical layer, flux and the volumegrid device. For a planar layer
probe packet use the focus_layer_heat arguments excluding packet on stdin.

以给定逐点前后表面描述空气中有限宽度的弯曲膜层和基底，沿 +z
朝入瞳依次给各界面高度。高度圆整到立方格，需检查台阶误差及网格收敛。
限 12 个轴向切片、64 个占用单元。该模型含边缘散射和材料吸收，
无无限板导模出射端口。离线读回的 material_W 按物理层汇总，
device 按原始体元接 volumegrid。曲面是输入，未求机械平衡。

## Guided sectors / 导模方位接收

With export_models enabled call `cubepolar.focus_guided` or pass
wavelength_nm, jones and sectors to the independent reader. Use ascending
[start,end] degree pairs from +x' toward +y', at most one turn each.
Each bin is independent and may overlap. Powers integrate all lateral
flux crossing that angular sector at infinity, with no edge or receiver
efficiency. Double the Simpson panel count and check change_l1_W.
Both ordinary and axial indices must exceed the ambient index.

支持法向单轴透明板的普通和非常光，两个折射率均须高于外界。
保存偶极矩后可离线读指定方位的分模功率。各区间独立，从 +x'
向 +y' 递增，角度为度。按无限远角谱积分，未计端面与接收器
损失。请加密 panels 并检查逐模功率变化绝对值之和。

## Bench deformation / 台架位移

`focus_solid.project` clips linear OS Physics tetrahedra against each
reference optical cube and integrates the nodal displacement interpolant.
Pass origin_m for array_patch (not the pupil), axes_bench in x,y,z row
order, and tolerance_m to compare the supplied deformed nodes with the
reference nodes plus displacement. The host tetrahedra must be nonoverlapping
and cover every occupied cube. For a packet with common occupied sites,
`focus_solid.return_focus` repeats the solve at the shifted centers.
A saved solid and result suffice, with NumPy and SciPy. Run
`python -B -I examples/focus_solid.py` with OS Physics installed for
a synthetic heated plate and independent affine displacement check.

在台架米制坐标中对光学立方体与一阶四面体求交，按体积平均位移。
宿主网格不得重叠，所有频率须共用占用格点。位移作用于偶极中心，
材料、体元尺寸和热网格保持参考态，不含应变光学。位移后体元不可
交叠。有限板的 surface 仍为参考几何，实际偏移见 solid_projection。

## Self-heating / 自热弯曲

With OS Physics installed, call `cubepolar.steady_focus` with an additional
`mechanics` object containing the unheated bench solid and tolerance_m.
The finite optical volume supplies heat to a fixed cell grid. Grid temperatures
are linearly interpolated at vertices with constant extension from the outer
cell centers to the boundaries. The reference temperature is stress-free.
Each iteration updates temperature-dependent indices and volume-averaged
dipole shifts from the undeformed lattice. The residual includes every
thermal cell. Inspect mechanical_temperature_K for the applied state,
thermal.temperature_K for the resulting state, and packet.solid_projection
for the solved solid. Export packet for standalone optical replay.
Run `python -B -I examples/focus_bow_loop.py` for a synthetic check.

给 steady_focus 增加 mechanics，其中 solid 为未加热的台架固体，
tolerance_m 为配准容差。以 reference_K 为无热应变态，从固定网格
插值温度到固体节点，每轮从参考几何重算体元位移。只移动有限体元，
不移动入瞳和无限界面，不可同时指定 support_layers。折射率斜率按
轴向切片给定。须检查网格、温度残差和总散热，仅 converged 表示
已满足给定阈值。
