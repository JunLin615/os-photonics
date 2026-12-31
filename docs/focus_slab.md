# Plate channels / 平板通道

Install locally, then run `python -I tests/focus_slab.py`. For a finite
`array_patch` illuminated through air set `support.n=1`, `background_n=1`,
`support.glass_pupil` with NA up to one, and one `support.support_layers`
entry with real n > 1 and thickness_nm. The plate extends laterally to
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
`guided_W` 属于散射，与两侧辐射和吸收分列。只支持对称透明各向同性单板，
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
