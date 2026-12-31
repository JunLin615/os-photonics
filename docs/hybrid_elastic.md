# Elastic guides with sampled coherent return | 弹性导波与采样相干回注

Install NumPy, SciPy, Shapely, OS Physics and OS Photonics. Run this synthetic
example from outside the checkout. The same dictionary goes to
`python -m os_photonics.hybrid_elastic` as JSON on stdin. The reference run
used OS Physics 36020b17e8504c69ea899087ecb98389385d1471.

安装 NumPy、SciPy、Shapely、OS Physics 和 OS Photonics，在仓外执行以下合成例。
同一字典的 JSON 可从标准输入交给上述模块。无实测。

```python
from os_photonics import hybrid_elastic as elastic
case = elastic.example()
run = elastic.solve(**case)
for s in run["steps"]:
    print(s["time_s"], s["port_power"], s.get("ledger"))
```

Each refined thermal plane has a mass and three independent xyz coordinates.
Successive planes couple via directional springs (N/m), omitted across stop
faces. Piecewise linear fixture motion ends at each interval's fixture_m.
The midpoint spring load on the driver integrated along that path gives the
opposite of fixture_J. Contact uses the block means for both the optical
snapshot and virtual work through the transpose of the averaging operator.
The prescribed transverse repositioning actuator supplies the change of P1
contact potential at frozen temperature relative to the predicted axial
potential. This geometry_work_J is separate from the moving fixture drive.
The thermal part of the reload exchanges heat with adjoining planes.
The independent endpoint check includes kinetic, spring, contact, CT and
neutral_K times the generalized thermal coupling dotted into displacement.
The force is force_N_K times plane mean temperature rise above neutral_K.
Each cell pays its reciprocal heat share at its own starting temperature.

每个细分热层有质量和三个独立位移，分体内相邻层通过三向弹簧传波，跨接触面不连弹簧。
夹具在每段线性移动至 fixture_m，按中点力计算夹具供功。分块均值驱动接触和光学，
均值算子转置回传接触力。横向重定位由外部执行器承担，几何功取旧温下重划接触势
与轴向预测势之差，另列夹具功。接触温变与邻层交换能量。端点复算动能、弹簧、
接触势、热量及参考温度势，热驱动力取层均温相对中性温度的变化乘 force_N_K，
各格按自身起温返还互易热。

advect transports each constituent and CT before local equilibration. Each
translated xy slab stretches between interpolated axial face displacements.
Inlet fills uncovered volume. Fractions after compression are reference
volumes per bench volume, so their sum can differ from unity. Conductivity
is linear in those amounts. This is a small-motion open thermal tracer model,
with fixed mechanical masses and optical materials. It excludes mass loading,
tangential friction, Doppler and optical modulation work. The three-dimensional
contact compliance is quasistatic. Refine the supplied time grid explicitly
for the elastic waves and heat splitting. max_step_K rejects excessive steps.
The inherited max_halvings validates snapshot settings only.

advect 将各材料和热量随横移和轴向面间伸缩搬运再局部平衡，未覆盖体积由入口填补。
压缩后 fraction 为单位台架体积内的参考体积，和可不为一，导热率按此线性加和。
仅小运动开放热示踪，机械质量和光学材料固定，不含变质量、切向摩擦、多普勒及光调制功。
三维接触柔度仍准静态。调用者细分时步检验波和热分裂，超温步拒绝，max_halvings 仅供快照校验。

For each line, exp(-iwt) H power waves in sqrt(W) at the moving exterior
planes are transported by rectangular polar overlap, truncated by min_cosine.
The real retained rotation transpose then selects the available incident
channels. reflection is a complex [real,imag] coefficient including phase
for one sample delay, added coherently to the specified incident drive.
This is externally driven sampled replay. The port balance applies to the
combined incident signal, with unmatched and excluded components reported
before reflection. No interpolation of missing frequencies or phase through
zero. See tests/hybrid_elastic.py for analytical slab checks and an independent
middle chain matrix solve.

各频率在移动外端面采用 exp(-iwt)、√W 磁场功率波，按矩形极分解与 min_cosine
投影，保留实旋转的转置选择可入射通道。reflection 为含相位的复数实虚对，延迟
一个采样与外驱相干相加。外驱回放按合成入射核算端口，反射前分列失配与排除项。
缺频不插值，零交叠无相位。专项测试含解析平流和中段独立矩阵核对。
