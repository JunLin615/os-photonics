# Thermally bowed image sensor / 连续热弯曲科研相机

Use the [finite pixel](space_pixel.md) installation, beam conventions,
read-only OS Optics scenes and clocks. Run from a writable directory.
安装及光束、时钟、只读 OS Optics 工程约定见[有限像元](space_pixel.md)。
在可写目录运行下列命令。

```sh
python -BI -m os_photonics.space_plate --example > plate.json
python -BI -m os_photonics.space_plate < plate.json > image.json
```

```python
from os_photonics import space_plate as p
job = p.example()
image = p.solve(**job)
print(image["status"], image["feedback"], image.get("echo_J"))
print(p.calibrate(read_K=job["thermal"]["initial_K"], **job["calibration"]))
```

## Curvature / 热曲率

The rectangular plate spans the whole grid of square cells, including
inactive areas. Give two nonnegative sheet conductances in W/K along u,v
(conductivity times thickness). They couple adjacent cell centers across
each shared edge in addition to any explicit thermal links. The perimeter
is insulated laterally. The implicit heat solve retains local heat, net
lateral input, change in storage and bath loss in joules. Check both this
balance and the dependence on the thermal time step.

全矩形方格薄片含非感光区。`plate.sheet_W_K` 按 u、v 顺序给出导热率乘厚度，
单位 W/K。相邻格通过共边导热，另加显式 links，边缘横向绝热。
隐式求解逐格列出热源、横向净输入、储能变化和热浴损失，单位 J。
应核对局部平衡并改变热步长复算。

Supply signed `curvature_per_nm_K` for the effective law
−Δw = k(T − ambient), w zero on all edges. Positive k bows a uniformly
heated sensor toward its observation normal. This prescribed law models
a simply supported uniform thin plate driven by an isotropic thermal
moment with stiffness absorbed into k. Call `bend` with temperature
excess [time,y,x] and centered [point,2] coordinates in nm. For sine
orders 1 through `modes_xy` in each direction, integrate the piecewise
constant source exactly and divide coefficients by the squared transverse
wavenumber. The result contains coefficients [time,v order then u fastest],
displacements and analytical gradients. At each optical quadrature node
interpolate displacement and slope in thermal time. Rotate the local
polarization frame to the normalized u tangent and normal (−wᵤ,−wᵥ,1),
and multiply power by the surface Jacobian √(1+|∇w|²) as well as projected
incidence and flat node weight. Keep the aperture in material coordinates.
Each iteration traces arrivals at this geometry and recomputes the entire
heat history. Require both `pixel.tolerance_nm` and dimensionless
`pixel.tolerance_gradient` on sampled nodes. Use no piston field.
This small-slope model neglects inertia, elastic work, self-shadowing,
in-plane strain and upstream deformation. Refine orders, quadrature,
time slices and thermal knots independently.

以 nm 为长度单位，采用上式给定的等效曲率律，四边位移为零。
均匀简支薄片受各向同性热弯矩，刚度已折入系数，正系数使均匀升温的面
沿观测法线凸起。可独立调用 bend，温升按时间、行、列排列，点坐标相对
中心。两方向正弦阶数从一到指定上限，逐格解析积分常数温升，
投影系数除以横向波数平方，输出按 v 慢 u 快展开的模态系数、挠度和解析梯度。
热节点间线性插值，在每个光学积分点按局部 u 切向与法线转偏振基，
功率计入投影和曲面面积因子，孔径固定在材料坐标。
每轮重算到达时刻和全热史，节点挠度和梯度变化都达标才给读数，
不另设活塞位移。小斜率，不计惯性、弹性功、自遮挡、面内应变及上游形变。
模态阶数、求积阶、运动分段和热步需各自细化。

## Reflection / 反射回程

A calibrated phase-randomizing relay sends the fixed power fraction
`reflection × efficiency` from flat pixel i to `destination[i]` after
`delay_s` each pass. Supply a zero-based permutation, a positive delay
and a `max_returns` budget covering all arrivals in the thermal window.
The relay reproduces the intensity waveform including intra-pass beats,
without phase coherence between passes. Integrals use the destination
gate and read temperature history. This assumes fixed coupling despite
small motion. It does not trace reverse rays through the upstream scene.
Absorbed and transmitted fractions are α(T) and 1−α(T)−reflection.
A negative fraction withholds readout. Only the first incidence
`detector_J` is new energy. Sum heat, transmission, relay escape and
still-travelling light against it. `all_visits_J` includes echoes.

标定后的中继每程按上述比例传递功率，destination 是从零起行优先像元置换，
正延迟逐程累加。回程数预算须覆盖整个热窗。保留单程内拍频波形，
各程间不相干，按目的像元的门和温度积分。假定小形变下耦合不变，
没有逆向追迹上游光路。每程按温变吸收率和剩余透射率记账，负比例不给读数。
首次入射能量对照吸收、透射、中继逃逸和截止仍在途之和，
累计到达量含多次回程，不能重复算作外部输入。

## Binary scans / 分档二元扫描

Each sample gives a mode string, common positive trial count and arrays
of hits (`trips`), injected charge and temperature. At a pixel assume
independent Bernoulli trials within each row with probability
Φ((q−θ−s(T−Tread))/σ_mode). The mean threshold θ and slope s are shared
across settings. Each mode has its own unknown positive Gaussian scatter.
Invert two-sided Clopper–Pearson bounds with Bonferroni correction across
rows per pixel. A finite lower probit z imposes θ+s(T−Tread)+zσ ≤ q.
Reverse for upper. Linear programs in fC project this joint region onto
each parameter, allowing zero as a limiting endpoint. Null denotes
unbounded or inconsistent (check the mask). Slope and noise give lower
then upper arrays. The mean charge decision is per pixel, without an
array-wide or single-shot guarantee. Sparse or saturated scans can leave
parameters unidentified. LP precision limits apply near zero noise.

每行给档名、共同重复数以及触发数、电荷、温度矩阵。同一行各次独立，
概率见上式。各档共用读出温度阈值和温漂斜率，分别估计未知正高斯噪声。
逐像元对各行用 Bonferroni 修正的双侧精确二项区间，转为线性约束，
以 fC 为单位线性规划求联合可行域各边界，零噪声仅作极限。
斜率及噪声依次给上下界，null 表示无界或矛盾，需看掩膜。
均值判别不保证全片同时覆盖或单次触发。稀疏和饱和扫描可欠定，
近零噪声受求解精度限制。

## Synthetic checks / 合成验证

Run `python -BI tests/space_plate.py`. The 2 pJ example gives 751.758 fJ
first incidence, 820.166 fJ across visits, 5.407 fJ in flight, 11.555 nm
peak sampled displacement and 241.452 fC photocharge. Independent checks
include the long strip limit, a swapped rectangular echo and deterministic
probit scans. For σ = 3 fC, 100,000 trials per point leave a 0.1121 fC
interval, wider than 0.1 fC. At 400,000 the same criterion passes.
No camera measurements or convergence claim.

合成例首次入射、累计、在途、节点峰值挠度及光生电荷见上。
独立核对长条极限、像元交换矩形回程和确定性概率计数。
3 fC 噪声档每点十万次区间宽 0.1121 fC，超过 0.1 fC，
四十万次才通过同一判据。无相机实测，未证明离散收敛。

The synthetic repeated port still produces 379.438 fJ excess. The late
pulse leaves 1 pJ uncovered with one slice and 0.5 pJ with two. Each
adverse case withholds readout. 重复输入仍超额 379.438 fJ，晚脉冲单段
未追及 1 pJ，双段未追及 0.5 pJ，各例均不给读数。
