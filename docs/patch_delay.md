# Time of flight and vacuum probes / 外回路延迟和真空探针

Run with NumPy and [OS Physics](https://github.com/JunLin615/os-physics/tree/a89b69d4d307524824dad1acfd6e9ee6ccf8e33d)
for the displaced tetrahedra. This synthetic finite plate uses the modes
of [patch_return](patch_return.md) and material mesh, units and clipping
of [patch_conjugate](patch_conjugate.md). Run in a new directory.

合成有限板使用上述版本只读 Physics 计算四面体位移。需 NumPy，沿用链接中
的矢量角谱、材料热网、形变、单位和半开裁窗约定。在空目录复算。

```python
import json
from pathlib import Path
from os_photonics import patch_delay as p
job = p.example()
Path("delay.json").write_text(json.dumps(job))
print(p.write("flight", pairs=2, **job)["energy"])
run = p.resume("flight", **job)
print(run["status"], run["sampling"], run["energy"])
near = p.probe("flight/000000004.zip", 0, 0, cells=[[0,0,-2],[0,0,-3]])
print(near["fine"]["total"], near["max_change"])
job["intervals"][0]["drives_sqrt_W"][0] = [[0,0],[.004,.002]]
new = p.redrive("flight", intervals=job["intervals"][:2], destination="different")
print(new["status"], max(new["state"]["node_K"]))
```

`python -m os_photonics.patch_delay < delay.json > run.json` calls
`solve(**job)` without saving fields. Each interval specifies a positive
integer `steps`, a bath and absolute complex `drives_sqrt_W` in ordered
mode coordinates per line. A step is an accepted pair of half steps.
Specify common delay τ = `delay_steps` × `step_s`, positive integer
count and seconds. The optical body and coupler are instantaneous.
The path from body output b to coupler input z is lossless. Supply its
total carrier phase φ per line in `external.phase_rad`, with positive
ωτ for pure delay under exp(−iωt), phase referenced at the lattice
origin. With R = `external.return_matrix` and source d,

    z(t) = exp(iφ) b(t−τ)       b(t<0) = 0
    a = sqrt(I − R R†) d + R z
    b = S(T) a
    reflected = sqrt(I − R† R) z − R† d

命令行不存场。每段含整数步数、热浴及逐谱线有序复振幅实虚对，单位 √W。
每步含两个半步。公共延迟为正整数步数乘以步长（秒）。外路自体出射到
耦合器无损，逐线给出格原点处总载波相位（弧度，纯延迟取正 ωτ）。
散射体及耦合器瞬时响应。初始在途场为零。

Coarse and fine queues carry separate complex waves at half-step resolution,
on the same fine temperature history. State `flight` is oldest first, then
coarse/fine, line and mode, omitting leading unfilled time slots. A dark
interval can still heat the body. `flight_change_W` is outgoing minus
arriving power. The integrated source equals reflection, orthogonal escape
(both hemispheres), omitted absorption, stored thermal change, bath exchange,
remaining in-flight energy and signed residual. Mapped heat is internal.
The window clips heat transfer only. Report it separately from pitch.
The optical check uses source plus arriving power for normalization.
Compare the pair against frozen initial geometry and thermal operator
with the same two arrivals. Exceeding `tolerance_K` returns
`unresolved_time` with the accepted prefix. To refine, halve the step
and double delay and interval counts. This local thermal check cannot
certify temporal convergence of optical phase or pulse edges.

粗细两列各存半步复波，共用细档温度。flight 从旧到新，依次为粗细、谱线、
模式，略去未填空槽。关源后仍可能加热。在途功率变化等于发出减到达。
总源能量分为反射、正负半球正交逸出、遗漏吸收、热储量变化、热浴交换、
剩余在途及有符号残差。窗只裁热回送，单列格距。光学归一用源与到达功率
之和。同一对到达波按步初冻结算子另算，末温差超限返回已接受前缀。
复核时间误差须步长减半且延迟和各段步数倍增。局部温差不能证明光相位
及脉冲边沿收敛。

Resume with identical job and software in a trusted single-writer directory.
The ZIP pairs include the two sets of edge fields, banks, mechanics, power,
nodes and delay state. Redrive uses only the first pair's initial optical
columns and original setup. Supply a whole replacement schedule. It starts
at the original temperature with empty paths, rebuilding subsequent fields,
motion and heat from scratch. Omit destination for an in-memory run.
Use `probe` for a zero-based half and line. It reconstructs the regular
incident field by angular summation and the scattered field by the outgoing
lattice dyadic including reactive terms. Specify 1–128 empty cell triples
within the 20-pitch kernel range. Coordinates are local integer multiples
of pitch. The twelve edges per cell follow open3d._edges. Cell-centre E
and impedance-scaled H use averaging and staggered curl. Local cycle-mean
Poynting samples are in W/m². Inspect absolute coarse/fine differences in
V/m independently. No aperture integration, receiver feedback, path dispersion,
Doppler shifts, moving-boundary work or convergence guarantee.

可信单写者目录、相同输入和软件续算。每档两个半步含边场、响应列、形变、
功率、节点与在途状态。换驱使用第一档初态响应列和原配置，替换完整时程，
自原温度与空回路重建后续场、位移与热史。省略目标目录则只在内存运行。
探针按半步、谱线从零编号，给 1–128 个空格，局部坐标按整数格距，
限核范围 20 格。入射由角谱叠加，散射由含无功近场的格林张量求得。
每格十二边按 open3d._edges 顺序，用均值和交错旋度求中心 E 和阻抗乘 H。
坡印廷矢量为局部周期平均，单位 W/m²。另查粗细场绝对差 V/m。
未积分孔径，无探针回扰、路径色散、多普勒或运动功，未证明收敛。

In tests/patch_delay.py, an independent block solve checks all port histories.
At 3 ns, 17.9725 fJ of 272 fJ remains in flight. The dark final half step
maps 65.7693 nW. Changing the first drive shifts the 2 ns peak from
301.15173 to 300.84760 K. Cropped 40 nm first absorption maps 536.924 nW
and omits 262.383 nW. Full-window 40/30/25 nm give 799.307/794.872/762.454 nW.

独立块方程核查逐步端口，暗段仍有热源和在途能量。换驱后与独立命令行新算
对照。以上首步裁窗及完整窗格距差仍须精度复核，见 #1990。
