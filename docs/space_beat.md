# Multi-arm laboratory camera / 多路科研相机

Install OS Photonics, NumPy, SciPy and [OS Optics](https://github.com/JunLin615/os-optics/tree/b13db29eb43cc641a0f6746c14c2733fd69b2b44)
(tested revision). Run offline in a writable directory. The projects are read only.
安装上述软件后可在任意可写目录离线运行，工程只读。

```sh
python -BI -m os_photonics.space_beat --example > arms.json
python -BI -m os_photonics.space_beat < arms.json > image.json
```

```python
from os_photonics import space_beat
job = space_beat.example()
for n in (2, 4, 8):
    image = space_beat.solve(**dict(job, subdivisions=n))
    print(n, image["status"], image.get("interference_J"), image.get("readout"))
```

## Inputs and clocks / 输入与时钟

Each arm uses the [shutter](space_shutter.md) conventions for its native
project, source, R/T branch, wavelength, pulses and mask motion. Each input
port has its own incident energy budget. Split an upstream source before
assigning fields to arms. Keep overlapping pulses at the same port and
wavelength in a single arm. Give all projects the identical observation
in air, world coordinates, detector motion and square pixel grid. Separate
projects permit independent optical trains with differently oriented
shutters. There is no automatic search for obstructions in another arm.
Give each arm a nonempty coherence group string. Different groups add
intensities. Within a group, supply mutually locked phases at source planes
and global time zero, with carrier exp(−iωt).

各路的原生工程、光源、指定反透支路、波长、脉冲与遮挡位移沿用
[快门约定](space_shutter.md)。各端口单独计入射能量，共源分光应先分配复场，
同一端口同频重叠脉冲放在同一路。各工程共用世界坐标、空气中同一观测面、
旋转与平移时钟、相同方格。各臂可有独立方向的遮挡，不自动搜索其他臂的障碍。
每臂须给非空 group 字符串，组间强度相加，组内载波 exp(−iωt)
以全局零时刻各源面为锁相参考。

For each pixel the arm field is the complex vector at the middle crossing,
divided by the square root of the time between the leading and trailing
crossings. On overlapping intervals add twice the real part of
`(u · v*) exp(−i(ωu−ωv)t)` to isolated powers. Integrate the harmonics
analytically with and without the single-pole gate. The reported
`interference_J` compares detector energies with the isolated arm sum.
The input-pulse interference is recorded separately inside each arm.
Single-arm failure suppresses the joint readout. A combined excess over
available final-leg energy after rejected orders above 1e−10 times incident
energy also returns `unresolved_gain`. Keep the signed deficit.

逐像元取中点到达的矢量复场除以两沿到达时差的平方根。重叠时段内
按上式计算拍频，分别解析积分光能与单极门响应。总干涉能是探测能量
与各路独立探测能量之和的差，源面脉冲干涉另记。单路失败则不出联合读数。
若合计超过扣除被拒绝级后的末段总可用能量，超额大于入射能量的 1e−10，
同样保留增益未决和有符号缺额。

## Heat and decisions / 热回馈与判定

Use [row][column] matrices. Thermal times in seconds span the trajectory
from zero to the common read instant. At each step start, update absorptance
and A/W of absorbed light linearly from ambient using `d_absorption_K`
and `dA_W_K` per kelvin. Nonphysical coefficients stop evaluation.
Treat absorbed energy as heat, neglecting electrical extraction. Solve
the heat capacity and bath network by backward Euler with integrated optical
heat. Links are [row-major zero-based pixel i, pixel j, conductance W/K].
Bath loss is positive out. Sum gated photocharge from every thermal step
(including RC tails) and add constant dark current times gate width.

各量为行列矩阵。热时轴从零到轨迹终点的统一读出时刻，单位秒。
步首以环境温度为基准，线性更新吸收率和按吸收光功率计的响应度，
斜率按每 K 给出，非物理系数停止计算。吸收能量全部转热，忽略电抽取功。
以分段积分热量做后向欧拉热网求解。连接为从零起按行展开的两像元序号
和热导 W/K，流出到热浴为正。各步光电荷包括单极拖尾，另加门宽乘暗电流。

`calibrate(samples=..., slope_C_K=..., read_K=...)` intersects binary trials
under a known linear threshold slope. Each trial includes total test charge
in C, temperature in K and boolean trip labels. A trip bounds the threshold
from above inclusively, a miss from below strictly. Translate each bound
to the final read temperature before intersecting. Null bounds are missing.
`above_threshold` is true for definite triggers, false for definite misses
and null inside the remaining interval or for inconsistent labels.
Check `threshold.inconsistent` separately.

门限斜率已知时，用各次总测试电荷 C、温度 K 和触发布尔矩阵标定。
触发给闭上界，未触发给开下界，换算到最终温度后取交。缺界用 null，
确定触发为 true，确定未触发为 false。区间内或标定矛盾给 null，
矛盾另查 inconsistent。

## Evidence and limits / 证据与限制

Synthetic example, no camera measurements. The 3×5 rotating array sees
two ±0.14 rad inputs at 600 and 600.0000015 nm. At four subdivisions,
the 2 pJ budget gives 1191.334 fJ collected including 3.276 fJ interference,
359.554 fC photocharge, and three confirmed triggers, nine misses and
three uncertain pixels. See `tests/space_beat.py` for plane-wave quadrature,
an independent thermal ODE, missed arrivals, phase cancellation and
a duplicated input with 376.518 fJ excess. Refine motion, thermal steps
and spatial windows independently. The sampled projected fields assume
a common broadband detector response, paraxial envelopes and frozen
geometry within each slice. No moving-boundary work, optical return
from the sensor, thermal deformation, noise or drift inference.

仅合成，未用相机实测。3×5 转面接收 ±0.14 rad 双路，波长如上。
四等分时 2 pJ 入射，收光 1191.334 fJ（含干涉 3.276 fJ），光电荷
359.554 fC，3 个确定触发、9 个未触发、3 个未决。测试另核对平面波求积、
独立热方程、未追及、相消和重复输入超额。运动分段、热步和空间窗须分别细化。
限共用宽带响应、近轴包络及段内冻结几何，未计运动功、探测面光学回返、
热形变、噪声与漂移反演。
