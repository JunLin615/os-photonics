# Dispersive flight with a scattering receiver / 色散延迟与近场接收体

Use NumPy and [OS Physics](https://github.com/JunLin615/os-physics/tree/e9cf20f7f88c7a686d5ab54d9f195a32586a1c78)
for the same [moving P1 material](patch_conjugate.md), [vector mode
basis](patch_return.md), incident axes, complex power waves in √W and
[pair clock](patch_delay.md). The following synthetic example runs offline.

安装 NumPy 与链接版本只读 Physics。在仓外运行下列合成示例。沿用上列
P1 热网和形变、矢量模式基、入射轴、√W 复功率波和成对半步时钟约定。

```python
import json
from pathlib import Path
from os_photonics import patch_link as p
job = p.example()
Path("link.json").write_text(json.dumps(job))
print(p.response(path=job["paths"][0][0], step_s=job["step_s"],
                 offset_rad_s=[-1e9,0,1e9]))
print(p.write("link", pairs=2, **job)["energy"])
run = p.resume("link", **job)
print(run["status"], run["energy"])
print(run["history"][-1]["ledger"]["receiver"])
```

Run `python -BI -m os_photonics.patch_link < link.json > run.json` for
`solve(**job)` without the archive. Use a fresh trusted directory for write.
Resume with identical input and software. As in patch_delay,
`p.redrive("link", intervals=new_schedule)` starts cold with empty paths and
reuses only the first frozen optical columns. Use patch_delay.probe on
archived **empty** cells. This probe never adds material.

命令行不写档。新建可信目录存档，相同输入和软件续算。换驱替换完整时序，
只复用初始响应列，冷态空回路重算。原真空探针仍限空格，不加材料。

### Optical and thermal coupling / 光热耦合

Insert the receiver as occupied prisms in case.sites with its own indices,
material laws, constraints and initial temperatures. Obtain node order from
patch_conjugate.nodes_nm. Select their distinct zero-based site numbers in
receiver_sites for reporting. Every site contributes to the *same* open
Yee dyadic solve including near fields and repeated scattering. The
receiver selection only labels the subtotal. Its absorbed_by_line_W includes
both mapped and omitted absorption. Only mapped heat enters the material
network. Each half step updates optics using local temperature, stress and
displaced geometry from the last thermal state. The example places an
independently clamped, thermally isolated 40 × 34 × 40 nm prism across
a 40 nm vacuum gap. It has no electrical readout. A numerical vacuum
control sets its index to one and its index slopes to zero.

把接收体作为实占棱柱加入 case.sites，提供逐谱线折射率、材料律、约束和
初温。节点顺序用 patch_conjugate.nodes_nm。receiver_sites 选取不重复、
从零编号的格体，只标记小计。全部实体同时参与开放 Yee 张量求解，
含近场和重复散射。逐谱线吸收含映射和遗漏，只有映射部分回送热网。
每半步按上步温度、应力和位移更新光学。例中独立夹持绝热接收体与板
真空间距 40 nm，不含电读出。真空对照将接收体折射率置一，各斜率清零。

### Delays and storage / 延迟与储能

Replace delay_steps by paths[line][mode]. With exp(−iωt) at the lattice
origin, add path.phase_rad to external.phase_rad at each carrier. For
envelope offset Ω, let Δ = step_s/2 and w = exp(iΩΔ). Set delay_s ≥
step_s so both arrivals are known before updating a pair. Decompose
delay_s/Δ = k + f. Apply an integer FIFO w^k, then if f > 0 a first-order
Thiran section of pole (f−1)/(1+f), then the supplied poles (real/imaginary
pairs inside the unit disk). Each section contributes

    H = (w−conj(p))/(1−p w) × (1−p)/(1−conj(p))

With x the input and u the previous state, unphased output and new state
are −conj(p)x + a u and a x + p u, where a = sqrt(1−|p|²).
This unitary operation preserves the sum of wave and memory energies.
response returns the complex transfer including the path phase only,
phase slope and curvature versus angular frequency. Extra poles add
group delay **on top of** delay_s. Pole values are discrete. Refit them
when changing step size to represent the same physical dispersion.

用 paths[谱线][模式] 代替公共整步数。按格原点 exp(−iωt)，载波相位
为公共相位加路径相位。以半步 Δ 分解秒延迟为整数队列和分数 f，
至少两个半步。上式 w 为包络角频偏 Ω 的正相位因子 exp(iΩΔ)。
分数非零时先用一阶 Thiran 极点 (f−1)/(1+f)，再串接给定单位圆内复极点，
按实虚对输入。酉更新同时保持波与记忆能量总和。response 输出含路径
相位的复传递及相位一、二阶导数，不含公共相位。额外极点另加群延迟。
改变步长时须重拟离散极点。

State flight holds separate coarse and fine tables by line and mode,
with oldest FIFO sample first (leading empty slots omitted) and memory
in cascade order. Fine state norms squared times Δ give energy. in_flight_J
includes FIFO and fractional section. dispersive_J includes the extra
poles only. Their sum should equal flight_change_J. stored_J remains
thermal. Receiver subtotals are already included. No optical residence
inside a frozen scatterer, mechanical work, Doppler, contact or radiative
heat exchange. Fractional group delay matches at zero offset only. Sharp
pulses can have large phase errors. The pair tolerance checks thermal
freezing only. Inspect the occupied bandwidth, refine time, pitch and
window separately and retain unresolved cases.

在途状态分粗细、谱线、模式。队列从旧到新略去空前缀，记忆按级联顺序。
细档模方乘 Δ 为能量。整数队列和分数节计在途，额外极点计色散储能，
两者之和对照 flight_change_J。stored_J 仍为热储量。接收量已计入总账。
不计冻结散射体内光驻留、运动功、多普勒、接触或辐射换热。
分数延迟只在零频偏匹配群延迟，陡边沿可有大相位误差。成对温差只查
热冻结，须另查带宽并分别细化时钟、格距与窗口。

tests/patch_link.py uses SciPy transfer functions and independent receiver
enthalpy integration. At 1.5 ns the 136 fJ synthetic drive leaves 25.109 fJ
in flight and 22.200 fJ in dispersive memory. The receiver absorbs 0.23963 fJ.
The first plate absorption changes from 799.307 nW in the vacuum control
to 787.615 nW with the receiver. These checks do not establish convergence.

测试用独立传函与接收体焓积分。上述合成结果显示在途、色散储能、
吸收及接收体反扰，未证收敛。原裁窗和格距差异保留在 #1990。
