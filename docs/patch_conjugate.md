# Moving anisotropic finite body / 随动各向异性有限体

Use NumPy and an independently installed [OS Physics](https://github.com/JunLin615/os-physics/tree/16165e48c177889d799c9574dc83cb5779d1b6f4)
for linear tetrahedral mechanics. The example is synthetic. The archived receiver
uses NumPy alone. Run in an empty working directory.

安装 NumPy 和上述只读 OS Physics 后在空目录复算。合成例由 Physics
计算线弹性四面体形变，热学和电磁在 Photonics 计算，读档投影只需 NumPy。

```python
import json
from pathlib import Path
from os_photonics import patch_conjugate as c, patch_motion

job = c.example()
Path("input.json").write_text(json.dumps(job))
print(c.nodes_nm(**job)[0])
first = c.write("fields", pairs=1, **job)
print(first["status"], first["attempts"])
run = c.resume("fields", **job)
print(run["status"], max(run["state"]["node_K"]))
hot = patch_motion.read("fields/000000000.zip", 1)
print(hot["part_K"][:3], hot["step"]["ledger"]["material_omitted_W"])
sample = c.receive("fields", directions=[[0,0,1]], weights_sr=[.01],
                   mode=[[[1,0],[0,0],[0,0]]], source="synthetic x sample")
print(sample["status"], sample["complete"], sample["sampled_mode_J"])
```

`python -m os_photonics.patch_conjugate < input.json > run.json` calls
`solve(**job)` without storing spectra. `write` creates a new directory.
Each numbered ZIP holds two accepted half steps (indices 0 and 1), all lines
and a restart state. Stop after an optional number of pairs. Resume with
identical inputs and software in a trusted directory, single writer, hard links
required. The reader checks the ZIP CRC, input, clock and node continuity.
Use `patch_motion.angles` to query frozen line amplitudes. A changed drive
requires a fresh coupled run. Only complete pairs are saved. Check the
returned status for rejected trials. History and one field pair must fit in RAM.

命令行不存场。write 新建目录，每个编号 ZIP 保留两个接受的半步和续算状态，
可按 pairs 限次。单写者、支持硬链接、可信目录、相同输入和软件，续算时核
CRC、输入、时钟与节点接续。用 patch_motion.angles 逐线读冻结角谱。
改激励须重算。只保存完整接受对，拒步见返回状态。历史与一对场需能放入内存。

## Registration and heat / 配准与热量

Use the finite vacuum case and half-open Yee cell window of
`patch_motion.example()`. The Cartesian lattice origin is `origin_m` in bench
metres. Reference site edges and `nodes_nm` are local nm. Supply
`initial_node_K` in this node order. Six tetrahedra share each occupied box.
Each material requires a symmetric positive definite `tensor_W_mK` in fixed
bench axes and a reference volumetric heat capacity in J/(m³ K). At every
accepted half-step start, apply mean tetrahedral temperature minus material
reference to the solid. Use linear shape gradients on displaced tetrahedra
for the full conductivity form. Lump capacity on reference volumes. The
bath acts with `film_W_m2K` on displaced exterior triangles selected by
reference axis and plane in nm. Lump this convection equally to triangle
nodes. Other surfaces are insulated. At most 512 thermal nodes.

沿用 patch_motion 的真空有限体及半开 Yee 热窗。台架原点以 m 给出，局部参考
坐标为 nm，初温按 nodes_nm 顺序。每格六个四面体，逐材对称正定导热张量
固定在台架轴，热容取参考体积集中质量。逐半步以四面体均温相对参考值驱动
形变，在变形单元上积分完整线性形函数梯度。按参考平面选外露三角形，按
变形面积及换热系数均分对流到三节点，余面绝热。热节点上限 512。

For each tetrahedron clipped by a Yee cell, integrate its basis by the
volume centroid. Read the local temperature with this matrix B. Update the
isotropic complex index by linear temperature slopes and mean normal stress
(trace/3), then scatter. Transpose B onto the nodal power from covered
pieces only. Compare T·(BᵀQ) to (BT)·Q in W K. The optical solve still
includes the entire body. Separate mapped and omitted material volumes
and absorbed watts are in each ledger. The window has no effect on the
conductivity mesh. The original `max_omitted_W` and `rtol` checks apply.

每个四面体与光格相交片用体积形心积分得到 B。由 BT 回读局部温度，
用线性温变与应力迹的三分之一更新各向同性复折射率。仅窗内热源用 B
的转置回送，记录共轭差 W K。全体参与散射与导热，分材单列映射及
遗漏体积和功率。截窗预算及光学求积阈值仍有效。

Evolve a frozen thermal operator by mass-scaled eigendecomposition. Compare
one full step with two half steps including renewed motion, conduction and
illumination at the midpoint. Bisect if the maximum endpoint difference
exceeds `tolerance_K`. At `max_depth` (0–20) report `unresolved_time`.
Carry fractional step size between intervals. Double on aligned boundaries
when the difference is at most a quarter tolerance. This estimates local
splitting sensitivity only. No global time or spatial convergence, positivity
guarantee on skew elements, self-contact, moving-interface work or mechanical
inertia. The solid and deposited power are frozen within each half step.

冻结热算子经质量缩放本征分解推进，整步与中点更新热光力的两半步比较。
末态最大差超差就二分，达到深度上限仍超差报 unresolved_time。跨段沿用
步长占比，对齐边界且差不超过容差四分之一则倍增。仅估局部分裂误差。
未证明全程时间和空间收敛或斜网保正，未计自接触、运动功或惯性。

## External mode / 外部接收模

Use discrete dispersion-sphere unit directions, positive solid-angle
weights and a common transverse complex Cartesian profile (real/imaginary
pairs, phase at lattice origin, exp(−iωt)). Normalize by the weighted
L² norm, take its conjugate inner product with the total outgoing field
in √(W/sr), and integrate squared modulus incoherently over lines and
half steps. Check `complete` before using a prefix. Sampled angular power
above total outgoing power gives `unresolved_gain`. Coarse/fine refer
to optical quadrature only. A sampled receiver needs its own angular
refinement. There is no receiver return path.

按离散色散球单位方向给正立体角权与公共横向复矢量实虚对，格原点定相，
时间约定 exp(−iωt)。按带权二范数归一后与总出射场共轭内积，逐线逐半步
非相干累计模方能量。检查 complete。采样角功超总出射报 unresolved_gain。
粗细仅指光学求积，接收角须另加密，接收器无回扰。见 tests/patch_conjugate.py。
