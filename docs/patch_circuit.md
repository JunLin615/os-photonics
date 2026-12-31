# Passive modal circuit and receiver / 无源混模回路与近场电流

Install NumPy, SciPy and read-only [OS Physics](https://github.com/JunLin615/os-physics/tree/36020b17e8504c69ea899087ecb98389385d1471)
with its dependencies. This synthetic experiment uses the [dispersive
receiver](patch_link.md), its coupled P1 heat and elasticity solve, ordered
shell modes, lattice origin, exp(−iωt) and real/imaginary √W pairs.

安装 NumPy、SciPy、上述只读 Physics 和依赖。合成案例沿用上链的色散接收体、
P1 热弹联算、有序壳层模式、格原点、负时相和 √W 复振幅实虚对。

```python
import json
from pathlib import Path
from os_photonics import patch_circuit as p
job = p.example()
Path("circuit.json").write_text(json.dumps(job))
print(p.response(paths=job["guides"][0], launch=job["launch"][0],
                 collect=job["collect"][0], step_s=job["step_s"],
                 offset_rad_s=[-1e9,0,1e9]))
print(p.write("circuit", pairs=1, **job)["status"])
r = p.resume("circuit", **job)
print(r["status"], r["energy"], r["charge"])
print(r["history"][-1]["ledger"]["receiver"])
net = p.thermal(r, initial_K=[300]*3, capacity_J_K=[1e-14]*3,
                edges_W_K=[[0,1,1e-5],[1,2,1e-5]], sink_W_K=[0]*3,
                bath_K=300, launch_nodes=[0,0], collect_nodes=[2,2],
                segment_nodes=[[[1,2],[1,1,2]],[[1,1,2],[1,2]]])
print(net["history"][-1], net["residual_J"])
```

Run `python -BI -m os_photonics.patch_circuit < circuit.json > result.json`
for solve without an archive. Write into a new directory and resume with
identical inputs and software. Current is reconstructed from accepted
optical samples on resume. Inspect status before using any partial prefix.

仓外运行上行即 solve，无存档。写入新目录，相同输入和软件续算，按已接收
步重建电流。先查状态，失败时积分只覆盖已接收前缀。

Each line independently maps the body's outgoing column through launch,
parallel guides, then collect. The existing common phase and return coupler
follow this circuit. response covers only collect × diag(guide transfer)
× launch. Square matrices may mix coherent modes arbitrarily within passivity
(singular values ≤ 1 to roundoff). Assume all missing power at each mixer
heats a matched termination. Compute it through the singular loss channels.
Each guide has patch_link timing. For k whole half-step delays supply k
length_m and alpha_per_m entries in travel order. Each tick crosses one
segment, depositing incident W × (1−exp(−αL)) at that location. Fractions
and extra poles are lumped lossless sections downstream. Choose physical
delays, lengths and phases consistently and repartition on refinement.

各谱线独立。物体出射列向量依次经 launch、并行 guides、collect，再接原公共
相位与返回耦合器。response 只含前三项。方阵按奇异值≤1 核查无源，
容许舍入误差。耗散奇异通道按匹配终端发热。每支沿用 patch_link 的 timing，
整数半步数 k 对应 k 个按行进顺序排列的段长 m 与功率衰减系数 1/m。
每半步跨一段，在当地沉积入射功率乘 (1−exp(−αL))。末端分数及附加色散节
无损。需自行匹配长度、时延、相位，细化时重分段。

flight_change_J includes residual FIFO, fractional and dispersive storage
plus guide_J and junction_J. ledger.circuit records segment_W by line,
guide and segment. thermal maps these and the mixers onto zero-based nodes,
summing coincident heat, with [node, node, W/K] conductive edges and per-node
bath sinks. Its stored and exported energy replace the external dissipation
in a joint balance. The network has no feedback into optical parameters.

flight_change_J 包括剩余在途、色散储能及导路与混合器损耗。ledger.circuit 的
segment_W 按谱线、支路、段排列。thermal 将其和混合器映射至零起点节点，
同点相加，按 [节点,节点,W/K] 导热边及各节点浴热导积分。联账时以该网储热
与外排替换外回路损耗。外网不反调光参。

Each receiver line contributes e η λ P_abs/(hc) to generation_A using
all selected absorption, including any permitted unmapped part. Integrate
dQ/dt = generation_A − Q/collection_s exactly for constant inputs from
an empty reservoir. mean_current_A is the tick average of Q/collection_s.
Ideal zero-voltage readout exports zero work. All absorption is treated as
prompt heat. No carrier energy storage, saturation or inter-line beats.

每线按全部选定吸收功率（含允许的窗外量）与收集量子效率计算产生率。
零初值一阶收集模型按半步常值精确积分，报告平均电流与剩余电荷。
理想短路无外供电功，吸收全部立即计热。忽略载流子储能、饱和与谱线间拍频。

tests/patch_circuit.py checks delayed IIR waves independently with SciPy,
Beer attenuation, integrated survival and isolated heat capacity. The
synthetic 136 fJ pulse sequence deposits 16.450 fJ along guides and 17.798 fJ
at junctions by 1.5 ns, releasing 72.019 aC with 7.241 aC pending.
Window and optical failures remain explicit. Prior pitch and fractional
delay limitations in #1990 remain.

测试独立核查滤波回波、指数损耗、存活积分和绝热热容。上述合成脉冲给出
导路、接头热量及已释放与待收电荷。保留窗外及光学未决，格距和分数时延
原限制见 #1990。未证收敛。
