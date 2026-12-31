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
