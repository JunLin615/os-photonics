# Heated modal circuits and finite loads / 热反馈混模回路与有限负载

Use [patch_circuit](patch_circuit.md) dependencies with read-only
[OS Physics](https://github.com/JunLin615/os-physics/tree/764f89b54e29fc1fdc2b8b5a288bfebc0af635ec)
for the solid deformation. Preserve its shell modes, sign exp(−iωt),
origin, W normalization and [delay](patch_link.md) conventions.
使用上述依赖和只读 Physics 求固体变形。沿用壳层模式、负时相、原点、
功率归一化及时延定义。以下为合成输入，非实测。

```python
from os_photonics import patch_feedback as p
import json
from pathlib import Path
job = p.example()
Path("heated.json").write_text(json.dumps(job))
print(p.response(temperature_K=[301.,302.,303.], offset_rad_s=[1.2e9], **job))
print(p.write("heated", pairs=1, **job)["status"])
r = p.resume("heated", **job)
print(r["status"], r["energy"], r["charge"], r["state"]["flight"]["temperature_K"])
```

Run `python -BI -m os_photonics.patch_feedback < heated.json > result.json` for
solve without an archive. Resume with identical software and input. Only
complete accepted pairs count, including on voltage, temperature, omitted
power, optical and time failures.
无存档可运行上行。新目录写入，相同输入和软件续算。电压、温度、漏热、
光学或时步失败均只积分完整已接收步对。

Each half-step freezes the external network at its starting temperatures.
Use the same network arguments and zero-based registration as
patch_circuit.thermal in network. Each segment multiplies its travelling
wave by exp[L(−(α + dalpha_per_mK ΔT)/2 + i phase_rad_mK ΔT)], with
ΔT relative to reference_K and L in m. Loss must stay nonnegative over
valid_K. rotations.launch and rotations.collect each hold, per line, an
ordered list of output rotations [j,k,rad/K] applied to the cold matrix.
The real rotation rows are (cos,−sin), (sin,cos) at local angle slope × ΔT.
Mixer loss channels stay fixed. The response function samples this circuit
frozen at a single temperature vector, by line then offset, excluding the
common phase and body. Actual in-flight samples use successive temperatures,
including the updated collector at arrival.

每半步用起始外网温度，network 沿用原热网节点与参数。上述段增益逐段作用于
在途复波，ΔT 相对参考温度，长度 m，全有效域内功率衰减须非负。两端按谱线
依次对冷态混模矩阵输出的第 j、k 行旋转，转角为当地温差乘给定斜率，耗散通道
不变。response 按谱线与偏移给冻结温度的复响应，不含公共相位与本体。瞬态到达
时使用当时接头温度。

Only mapped receiver absorption generates charge here. Remove carrier_J_C
times the local generation rate G in A from each absorbing piece before P1
transfer. For constant G over the tick, integrate Q′=G−I, I=Q/collection_s
and C V′=I−V/R from an initially empty device. Integrate products IV and
V²/R by matrix exponential, including equal time constants. The resistor
is external to the thermal model. The terminal_node receives average
conversion heat (carrier_J_C − V) I in addition to any optical losses.
Reject overvoltage even at an interior peak. Charge production must respect
the photon energy budget per line. The joint residual counts external
storage and bath loss, carrier and capacitor storage, and load dissipation.
Guide, junction, terminal and electrical work are internal transfers.

只对映射内的接收吸收计电荷，P1 投影前逐片扣除载流子能流。按上式从零初值
解一阶收集和并联电阻电容，产生率半步内固定。用矩阵指数积分电功与电阻耗散，
支持相同时间常数。电阻热在网外，平均转换热回到 terminal_node。检查步内
电压峰值与逐线光子能量。联账含外网储热和浴散热、载流子与电容储能和负载耗散，
导路、接头、转换热及电功均为内部转移。

tests/patch_feedback.py checks complex frozen response, independent IIR replay
and ODE integration. At 1.5 ns the synthetic 136 fJ example dissipates
6.114 aJ in the load and retains 5.034 aJ in carriers and 0.342 aJ in the
capacitor. Assume prescribed group delays and adiabatic envelope modulation
without frequency-conversion work. No voltage-dependent generation,
saturation or direct body-to-network heat conduction. The inherited time
criterion tests the solid with the actual second arrival. It cannot certify
external convergence. Keep the previous pitch and fractional-delay failures
in #1990.
测试独立核对冻结复响应、时变滤波回放和常微分方程。上述合成值未证收敛。
固定群延迟，慢变包络忽略变频功，无电压相关生成、饱和或外网到本体直接导热。
时步判据仅检查采用实际第二次到达波的固体，不能证明外网收敛。保留 #1990
原格距与分数延时失败。

With the same generation and optical heating, continuous terminal heating
in an independent ODE differs by up to 15.53 µK at tick ends, failing the
1e−13 relative temperature check. Tick-average heating passes that check.
同一光热源和电荷产生率下，连续转换热的独立积分与半步均热的温差达 15.53 µK，
连续热未通过 1e−13 相对判据，半步均热的独立积分通过。
