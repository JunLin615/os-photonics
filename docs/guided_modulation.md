# Modulated loads on guided supports / 导向支承调制载荷

## Installed thermal report / 安装后复算连续膜

For uniform illumination from vacuum at normal incidence, choose
a steady temperature check, a periodic exclusion check or a
periodic orbit with separate free recovery tests. Run these
synthetic 600 mW examples offline after installation.

```sh
for mode in steady weighted recovery
do
  python -I -m os_photonics.guided_thermal_report --example "$mode" |
    python -I -m os_photonics.guided_thermal_report
done
```

```python
from os_photonics.guided_thermal_report import assess, example
case = example("recovery")
result = assess(**case)
print(result["status"], result["physical_front_peak_K"], result["recovery"])
```

The request specifies a vacuum wavelength and thickness in nm,
complex index as [n, k], linear slopes per kelvin, substrate index,
thermal properties in SI, a fixed bath in K and mean incident_W
plus peak_W times a cosine at frequency_Hz. Keep the input and
checkout commit with the report. Calculation needs NumPy. Without
it, the module supplies examples and reports missing_dependency.

* steady uses the separate depth intervals below. The 64-segment
  example gives a front temperature between 317.4347 and 318.4237 K.
* weighted uses the phase-paired residual. The 60% example excludes
  a drive-periodic solution in the material range. The field
  projected_only_front_peak_K concerns an auxiliary map. The
  physical peak is unavailable.
* recovery uses the unweighted phase check. At 20% the peak is
  between 318.5976 and 318.8199 K. Read each recovery check
  individually. A computed report includes unresolved rates.

Run `python -I tests/guided_thermal_report.py` from the checkout
for [installed parity](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233145299).
These examples exclude rounding and experimental uncertainty.

恒载、分相位加权与自由恢复各有独立示例。仅在确认盒内物理解后
提供 physical_front_peak_K。辅助投影温度不能当作实际温度。
20% 调制示例须逐项查看衰减率判据。无 NumPy 时可取示例，
计算返回缺依赖。保留输入和代码提交号，不含实测或舍入误差。

## Small-signal guided loads / 小信号导向支承载荷

```python
from os_photonics.guided_adjoint import guided_modulation
# static contains the guided_adjoint arguments, including signed opd_weights.
result = guided_modulation(**static, capacity_J_m3K=[1e6],
                           frequencies_Hz=[0,100,1000,10000], capacity="consistent")
row = result["rows"][2]
print(row["frequency_Hz"], row["real"]["heat_per_W"], row["imag"]["heat_per_W"])
```

Use [guided_adjoint inputs](patch_loads.md#guided-thermoelastic-adjoint--导向热弹性伴随)
with positive volumetric heat capacity per material. Frequencies
are pump **power modulation** frequencies, including optional DC.
Take the physical variation as Re(A exp(+iΩt)), Ω=2πf. This convention
applies to slow thermal and force amplitudes only. Do not enter the
optical carrier frequency. A positive cosine has a real peak amplitude.
Apply absorbed-power and force amplitudes at the pump modulation
phase. For modulated illumination choose a DC level sufficient to
keep total power nonnegative.

Each row returns real and imaginary sensitivity grids with the
same vertices as the static solver. For real load amplitudes apply
[patch_observable](patch_loads.md) separately to both grids and
combine the two readouts as real + i times imaginary. For arbitrary
complex point amplitudes use the bilinear sum Σ(hⱼ Qⱼ + vⱼ·Fⱼ),
with heat sensitivity h in m/W, axial force sensitivity v in m/N.
Use integrated nodal load amplitudes on the receiving mesh.
Omitting unobserved loads changes this sum.

The mechanical guide remains fully constrained in x,y. For the
elastic adjoint v, conductivity matrix H, capacity C and thermal
coupling B, solve

    (H + s C)ᵀ h = Bᵀ v        s = i Ω

Use ordinary transpose. The sensitivity maps input phasors to
output phasors. At volume V and volumetric capacity c the consistent
linear tetrahedral storage matrix is c V (1+δᵢⱼ)/20. The lumped
choice places c V/4 on each diagonal. Select capacity="consistent"
or "lumped". Optional integer steps_per_cycle m≥3 replaces s with
mf(1−exp(−i2π/m)), the backward Euler symbol for right-end loads.
This gives the periodic discrete response. Startup transients are
absent. The result includes shift_per_s as [real,imaginary].

Use constant coefficients and steady periodic conduction. Mechanics
is quasistatic by default. See the inertial extension below. Thermally
dependent absorption, film stiffness, thermalization delays and
probe heating are outside this model. Frequency limits for an
actual specimen require independent evidence.

## Independent comparisons / 独立对照

Run `OPENBLAS_NUM_THREADS=1 python examples/guided_modulation.py` with
SciPy, installed Photonics and
[Physics 29aba356](https://github.com/JunLin615/os-physics/tree/29aba3565a57575e12641019502b8d84563d8936).
Use the [fixed study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223740422).
A guided 100 µm cube has ν=0, E=1 MPa, expansion 1.5×10⁻⁸/K,
κ=100 W/(m K), c=10⁶ J/(m³ K), and a fixed-temperature back.
The synthetic normal 532 nm pump deposits half its incident power
and 1.5 times power divided by light speed as +z force. Modulate
0.5 W by 1+0.5 cos(Ωt). Peak amplitudes are Q=0.125 W and
F=0.375 W divided by light speed. Read the mean reflected OPD of
a 633 nm normal probe over the full front.

For side L, area A=L² and k²=iΩc/κ, solve the one-dimensional heat
equation with front flux Q/A and zero rear temperature increment.
Integrating the thermal strain gives

    OPD_heat = −2 α Q (1−sech(k L))/(κ A k²)
    OPD_force = 2 F L/(E A)

At DC the thermal result is −α Q L²/(κ A). The table gives the
largest complex relative errors over 100, 1000 and 10000 Hz.
Check heat and joint response individually at each frequency.

| Divisions / 分段 | Capacity / 容量 | Heat / 热 | Joint / 联合 |
|---:|---|---:|---:|
| 2 | lumped / 集中 | 5.946% | 3.231% |
| 2 | consistent / 一致 | 4.779% | 2.243% |
| 4 | lumped / 集中 | 1.437% | 0.720% |
| 4 | consistent / 一致 | 1.268% | 0.612% |
| 8 | lumped / 集中 | 0.345% | 0.171% |
| 8 | consistent / 一致 | 0.328% | 0.161% |

At the 5% target, heat passes 17/18 and joint 18/18. The thermal
failure is the two-division lumped case at 10 kHz. There the joint
error is only 1.68%. A joint pass can hide thermal error.

### Time stepping / 时间离散

At 1 kHz on two divisions, transfer point heat and force from
the same area quadrature to Physics. Compare pressure separately,
using quasistatic scaling. Start conduction at the 300 K bath and
demodulate the final period of the two-period heating replay.
Check the mean thermal OPD both from displacement snapshots and
from the volume-averaged temperature rise times −2αL.

| Steps per cycle / 步数 | Error vs Euler symbol / 离散算子差 (m) | Error vs continuous time on same mesh / 同网格连续时间差 (pm) |
|---:|---:|---:|
| 16 | 2.712×10⁻¹⁸ | 0.906 |
| 64 | 1.233×10⁻²⁰ | 0.236 |

Only 64 steps meets the declared 10⁻¹⁸ m discrete comparison.
An additional third cycle reduces the two symbol discrepancies
below 2×10⁻²⁴ m. The continuous-time differences stay near the
listed values. More cycles remove startup error while leaving
the time-step effect. Both paths share the spatial discretization.

## 中文说明

沿用静态导向伴随的结构与读出设定，增加各材料体积热容量和调制
频率。按 exp(+iΩt) 处理慢调制峰值，机械响应默认采用准静态近似。
每个频率返回实虚两组灵敏度，可分别积分实载荷，或按复数双线性
叠加节点载荷。可选择集中或一致热容量矩阵。指定每周期步数时，
给出后向欧拉在步末加载下的稳态周期响应，不含起始瞬态。

均匀方形光斑下按一维导热解析解独立核对。热光程通过 17/18，
联合光程通过 18/18。二分集中热容量在 10 kHz 的热项仍超过 5%。
固定 Physics 正向回放中，两周期每周期 16 步未达到 10⁻¹⁸ m 的
离散算子目标，64 步通过。事后增加一个周期后离散算子差大幅下降，
同网格连续时间差依然存在。结果限于合成支承，没有验证机械共振、
薄膜热化延迟或实机频率范围。

## Axial inertia and damping / 轴向惯性与阻尼

```python
result = guided_modulation(**static, capacity_J_m3K=[1e6], capacity="consistent",
                           frequencies_Hz=[1000,10000,79056.9415],
                           inertia=dict(density_kg_m3=[1000],
                                        mass_per_s=19869.18, stiffness_s=0))
```

For each material specify positive density separately from volumetric
heat capacity. Supply nonnegative Rayleigh coefficients a=mass_per_s
and b=stiffness_s. Use a consistent tetrahedral mass matrix M even
when thermal capacity is lumped. At angular frequency Ω replace
the elastic stiffness for both load paths with

    Z = K − Ω² M + i Ω (a M + b K)
    Zᵀ v = 2 w                 (H+sC)ᵀ h = Bᵀ v

The thermal expansion load uses the elastic modulus. Damping acts on
actual motion. No thermal source from damping or feedback from strain
enters the heat equation. The optional backward Euler setting only
changes heat storage. The mechanical response stays in continuous
time. The solver does not establish adequate conditioning or frequency
resolution at poles. Avoid interpreting an undamped or poorly resolved
resonant solve as a finite physical amplitude.

### Modal and continuum comparisons / 模态和连续解对照

Run `OPENBLAS_NUM_THREADS=1 python examples/guided_inertia.py` with the
same Physics checkout. Use the [declared protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223827097).
The unit tetrahedron control at three frequencies leaves one axial
displacement and one temperature active. Stiffness 4 N/m, mass 1 kg,
conductance 1 W/K and thermal storage 1 or 2.5 J/K give a scalar
check of both complex paths with nonzero a and b.

The earlier cube example now has ρ=1000 kg/m³,
f₀=√(E/ρ)/(4L)≈79056.94 Hz, a=0.04×2πf₀ and b=0.
Use consistent heat capacity. For distance s from the rear and
q²=ρ(Ω²−iΩa)/E, the independent axial solution gives

    OPD_force = 2 F tan(qL)/(A E q)
    T(s) = Q sinh(k s)/(A κ k cosh(k L))
    OPD_heat = −2 α ∫₀ᴸ T(s) cos(q s)/cos(q L) ds

Here k²=iΩc/κ as above. Integrate the real and imaginary parts by
adaptive quadrature. On the two-division grid independently sum
all 18 free Physics modes under the same uniform pressure. For
mass-normalized modes with area average uⱼ, the contribution is
2 F uⱼ²/(ωⱼ²−Ω²+iΩa). The pressure discrepancy stays below
3×10⁻²³ m in this run. That grid's first mode is 80555.26 Hz.
Agreement on this mesh does not establish the resonance position.

Compare 1 kHz, 10 kHz, 0.9 f₀, f₀ and 1.1 f₀ separately. For each
row the pass count is the same for heat, force and joint response.

| Divisions / 分段 | Pass per path at 5% / 各项通过 | Heat error at f₀ / 热 | Force error / 力 | Joint error / 联合 |
|---:|---:|---:|---:|---:|
| 2 | 2/5 | 94.19% | 69.23% | 69.58% |
| 4 | 3/5 | 33.86% | 27.05% | 27.13% |
| 8 | 4/5 | 10.04% | 7.64% | 7.66% |

All grids miss all three checks at f₀. Even with continuum spatial
resolution the quasistatic joint approximation differs by about
1.44% at 10 kHz and 100.18% at f₀. These are synthetic comparisons
under prescribed damping, without measured bandwidth evidence.

设置 inertia 时，逐材料指定正密度，另给质量和刚度比例阻尼系数。
力学使用一致质量矩阵。阻尼作用于运动，热膨胀耦合仍用弹性模量。
未计入阻尼生热或应变反馈。可选后向欧拉步长仅作用于热算子。
未自动判定共振附近的病态程度或扫频充分性。

先用单自由度四面体核验实虚部，再对立方体用一维波动解和自适应
热积分核对。二分网格与固定 Physics 的 18 个自由模态叠加高度一致，
但其第一频率约为 80555.26 Hz，高于连续解的 79056.94 Hz。
在连续第一频率上，三种网格的热、力和联合光程均未满足 5% 目标。
给定阻尼仅供合成研究，不能由此推断真实带宽。

### Lowest-mode diagnosis

With inertia enabled, pass `first_mode=True` to `guided_modulation` to add a
`first_mode` contribution in the same real and imaginary mesh units per row.
It reports undamped `natural_Hz` and complex `denominator_per_s2` [real, imag].
For a mass-normalized axial eigenvector φ of eigenvalue λ, probe p (including
the factor two), the adjoint projected onto this mode is
φ(φᵀp)/(λ−Ω²+iΩ(a+bλ)). Feed this through the same thermal coupling and
storage solve. Multiplying the output by the denominator gives a numerator
that varies with frequency for heat. The mode must be simple (computed second
eigenvalue gap above 1e−9 times the first). Avoid undamped singular drives.

Run `python examples/guided_modes.py` in the same installed environment.
The independent continuum uses the normalized axial cosine with front
amplitude √(2/(ρL³)) and integrates its strain against the complex temperature.
[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223927360)
at 0.9, 1 and 1.1 times the first continuum frequency. Counts within 5%
are given as heat / pressure / joint, each out of three.

| divisions | frequency bias | original | analytic denominator only | analytic first term |
|---|---:|---|---|---|
| 2 | +1.895% | 0/0/0 | 0/0/0 | 2/3/3 |
| 4 | +0.560% | 1/1/1 | 1/3/3 | 3/3/3 |
| 8 | +0.153% | 2/2/2 | 3/3/3 | 3/3/3 |

At resonance, the first thermal numerator errors are 44.25%, 6.07%, 1.63%
versus 7.89%, 2.27%, 0.62% for pressure. The two-division frequency and
pressure numerator match pinned Physics within 1e−8 relative. Substituting
reference terms only diagnoses errors. At 0.9 on the coarse mesh changing
only the denominator actually raises heat error from 15.93% to 32.43%.

### 首阶模态诊断

启用惯性后给 `guided_modulation` 传入 `first_mode=True`，每行增加同单位的
首阶实部、虚部贡献以及无阻尼频率和复分母。质量归一化模态在探针方向投影后
再经过热耦合和储热求解，所以热通道分子也随频率变化。要求首阶为单根，
计算所得第二特征值相对间隔大于 1e−9。避免无阻尼奇异激励。

在相同安装环境运行 `python examples/guided_modes.py`。独立连续体按轴向余弦模态
的应变积分复温度。上表各列依次为网格、频率偏高量、原结果、仅替换解析分母、
替换整个解析首阶项。每组三数分别是热、压力、联合响应在三频点内满足 5% 的次数。
共振处热分子误差分别为 44.25%、6.07%、1.63%，压力为 7.89%、2.27%、0.62%。
两格首频与压力分子和固定 Physics 对照相对差小于 1e−8。参考替换仅供诊断，
保留全部原失败。两格在 0.9 倍频时仅换分母反而使热误差从 15.93% 升至 32.43%。

### Extrapolating the resonance

For the same scalar response, load, frequency and simple mode on both meshes,
`os_photonics.guided_refine.refine_response` accepts `coarse` and `fine`
triples (total phasor, first phasor, first denominator in s⁻²). With halved
spacing, R(c,f)=f+(f−c)/3 assumes quadratic leading error. `direct` applies R
to the total. `projected` applies R separately to the background (total minus
first), numerator (first times denominator), and denominator before division
and addition. Avoid crossings or near-zero extrapolated denominators.
A single pair supplies no error bound. No analytic response enters R.

[Plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223975396)
and [freeze](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223990517)
use 0.96, 0.98, 0.99, 1.01, 1.02 and 1.04 times the same reference frequency
to define synthetic drives. Run with the pinned environment:

```sh
python examples/guided_forecast.py > /tmp/guided.json
python examples/guided_forecast_check.py < /tmp/guided.json
```

Counts below or equal to 5% relative complex error per channel out of six,
with peak joint error. Direct extrapolation also passes all fine-pair tests.
The coarser pair still fails all heat tests.

| divisions | method | heat | pressure | joint | peak joint |
|---|---|---:|---:|---:|---:|
| 2→4 | fine | 0 | 0 | 0 | 28.50% |
| 2→4 | direct | 0 | 1 | 1 | 22.64% |
| 2→4 | projected | 0 | 5 | 5 | 5.14% |
| 4→8 | fine | 1 | 3 | 3 | 7.32% |
| 4→8 | direct | 6 | 6 | 6 | 1.79% |
| 4→8 | projected | 6 | 6 | 6 | 0.78% |

### 共振附近的网格外推

在上方命令所用的固定环境中，先生成预测再读入核对。粗细网格的载荷、频率、
读出和单根模态必须一致，间距减半。`refine_response` 输入两组三元组
（总复响应、首阶复响应、单位 s⁻² 的首阶分母）。假设主误差正比于网格间距平方，
直接法外推总响应，分项法分别外推剩余响应、首阶分子和分母再组合。
避开模态交叉和外推分母近零情形。单对网格无法提供严格误差界。

上表为六个新合成驱动频点热、压力和联合读出复相对误差不超过 5% 的次数，
最后一列是最大联合误差。两种外推在 4→8 格均过全部频点，但 2→4 格的热通道
全部未过。解析频率沿用来设置驱动与阻尼，预测未使用连续体响应。

### Thermal error cancellation

With `first_mode=True`, the top-level
`first_thermal_numerator_m_per_K_s2` gives one weight per input tetrahedron,
in m/(K s²). Multiply each by the complex cell-average temperature rise in K
and sum to form the thermal numerator. Divide by the modal denominator to
recover reflected path in metres. Each weight is the axial strain of the
probe-scaled mode times Eα/(1−2ν) and cell volume. This applies to prescribed
temperature fields too. It does not include feedback from strain to heat.

Run `python examples/guided_thermal_split.py`
([plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224023234)).
For two-depth tetrahedra, a uniform volume point has normalized depth with
beta distribution (k,4−k), k the number of high-z vertices. Integrate the
analytic temperature against it (A). Repeat with nodal interpolation (B),
then the computed temperature via the original adjoint (C). For continuum
numerator R, print (A−R, B−A, C−B)/R as complex numbers. These ordered
differences isolate modal strain and readout, temperature interpolation and
discrete nodal field error. Changing the order can reassign interaction terms.
Uniform temperature agrees with the end-face displacement identity to 1e−10
relative. 12 and 24 node Gauss rules agree within 1e−9 times |R|.

At 0.9, 1 and 1.1 times the first frequency and 2/4/8 divisions, **0 of 27**
individual magnitudes reach ≤5%. Yet the eight-division combined error at
resonance is 1.63%, from 5.84%, 6.51% and 10.87% terms with opposing phases.
The synthetic aggregate agreement depends on cancellation.

### 热误差抵消

开启首阶分解时，顶层 `first_thermal_numerator_m_per_K_s2` 按输入四面体顺序给出
权重，单位 m/(K s²)。权重为探针缩放后的模态轴向应变乘以 Eα/(1−2ν) 和体积。
乘每个单元的复平均温升再求和，除以首阶分母得到反射光程（米）。也可接入
外给温度场，未计应变对热场的反馈。

运行上方脚本。两层顶点的四面体有 k 个高处顶点时，均匀体积点的归一化深度
服从 Beta(k,4−k)。以此积分解析温度得到 A，用解析节点插值得 B，原离散求解得 C。
以连续体分子 R 归一化后，依次输出模态与读出、温度插值、节点场的复误差
(A−R, B−A, C−B)/R。更换拆分顺序可能改变交互项归属。均匀温升与端面位移
恒等式相对差小于 1e−10，12 和 24 点积分差不超过参考模的 1e−9。
三档网格三频点共 27 个分项均未达 5%，八格共振处 5.84%、6.51%、10.87%
三个分项却因相位抵消合成 1.63%。

### Layer spacing under uniform pumping

`os_photonics.guided_layers.redistribute_depth` accepts `nodes_m`, `tetrahedra`
and a strictly increasing list `depths_m` of new z coordinates matching
the number of distinct input levels. Keep both endpoints unchanged. The
piecewise affine depth map preserves connectivity and orientation on valid
cells spanning two adjacent levels. It returns new node coordinates. Keep
surface loads and probe indices, and recompute volume and transport operators.
It does not validate element quality or keep internal material boundaries fixed.

[Plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224064796)
and [frozen predictions](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224083885).
Use the same installed environment and read-only Physics checkout.

```sh
python examples/guided_layers.py | python examples/guided_layers_check.py
```

At 4×4 transverse divisions compare z/L=t, t^1.5 and 1−(1−t)^1.5
for t=j/n. Each table entry counts frequencies where **all six** complex
errors reach ≤5% (heat, pressure, joint, and the three thermal contributions
above). Drives are 0.9, 0.97, 1, 1.03 and 1.1 times the axial reference.

| depth layers | uniform | finer at front | finer at rear |
|---|---:|---:|---:|
| 8 | 0/5 | 0/5 | 0/5 |
| 16 | 5/5 | 5/5 | 3/5 |
| 32 | 5/5 | 5/5 | 5/5 |

At 16 layers all raw signals pass but rear grading leaves peak nodal field
contribution 5.43% versus 2.80% uniform and 2.35% front. This ideal axial
case does not check transverse resolution for a nonuniform pump.

### 均匀激励的分层间距

`redistribute_depth` 接收节点、四面体与严格递增的目标 z 坐标，层面数和两端位置不变。
相邻层间作仿射映射，返回新节点坐标。保留合法网格的连接和定向，沿用表面载荷和
探针索引，重新组装体积与传输算子。内部材料界面可能移动，不检验单元质量。

固定横向 4×4 格，比较均匀、前表面加密和后表面加密。上表计五频点中热、压力、
联合以及三项热误差均不超过 5% 的次数。16 层三种方案的总响应均通过，但后加密
节点场分项最大 5.43%，均匀和前加密为 2.80% 与 2.35%。本合成轴向对照未验证
非均匀激励的横向分辨率。

### Transverse pump and probe difference / 横向泵浦与差分探针

With inertia, set `mode_rank=4` to request the fourth mechanical mode
(one-based, mutually exclusive with `first_mode=True`). This computes low
eigenpairs through the next rank where available, with dense solution at
the upper end. Use low ranks on large meshes. Each row's `mode` has the
same response fields as `first_mode` plus rank, the mass-normalized axial
`front_shape_per_sqrt_kg` in observe order, and its signed probe projection
`readout_per_sqrt_kg` including the reflection factor two. The largest
absolute full-shape component is oriented positive. Align signs across
meshes before comparing factors. The top-level per-cell
`modal_thermal_numerator_m_per_K_s2` works as above. Ranks with a computed
neighbor within 1e−9 relative are rejected. Check the shape independently,
since frequency order can change.

[Registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224276687)
with installed Photonics, NumPy, SciPy and PYTHONPATH pointing to read-only
Physics 6640724d076beecd9e9057b9f5f305aaa5936d04.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python examples/guided_rank_check.py
python examples/guided_transverse.py
```

For c=cos(πx/L)cos(πy/L), illuminate with normalized 1+0.8c and take
half the difference between reflected paths under probes 1±0.6c. The
uniform pump term drops out by symmetry. Orthogonality gives overlap
0.8×0.6/4. In the continuum formulas replace k² by k²+2(π/L)² for
heat and q² by q²−(π/L)² for mechanics (shear modulus E/2).
The lowest pole in this channel has frequency √5 F0 and mass-normalized
shape √(8/(ρ L³)) c cos(πz/(2L)). The example requires absolute front
shape correlation ≥0.95 to identify it.

Each matrix gives complex errors divided by the full continuum path
for heat, force and sum in columns. First row is raw error, followed
by differences before minus after replacing the pole denominator, probe
projection and generalized load, then the residual from all other modes.
The four contributions sum to the first row. At 16 uniform layers and
the same five frequency ratios around this new pole, all three raw
columns fail 5% in all 15 synthetic cases. Peak absolute relative errors
over frequencies and columns are shown below. No measured validation.

| xy | pole Hz | raw | denominator | probe | load | other modes |
|---|---:|---:|---:|---:|---:|---:|
| 4×4 | 187646 | 214.6% | 247.7% | 0.573% | 14.48% | 52.64% |
| 8×8 | 179766 | 153.8% | 131.0% | 0.121% | 4.36% | 18.94% |
| 12×12 | 178180 | 86.0% | 89.3% | 0.028% | 3.08% | 10.80% |

启用惯性后传入从 1 开始的 `mode_rank`，与 `first_mode=True` 互斥。
各行 `mode` 增加阶次、按 observe 排列的质量归一轴向振型及含往返因子二的
有符号探针投影，顶层返回相应的逐单元热分子核。全振型绝对值最大处取正，
跨网格比较要对齐符号，检查振型是否换序。相邻计算特征值相对差不超过
1e−9 时拒绝。接近最高阶时转稠密求解，大网格宜只取低阶。

按上述命令复算。泵浦为 1+0.8c，两束探针 1±0.6c 的反射光程取半差。
均匀分量消去，横向重叠为 0.12。连续热波数平方增加 2(π/L)²，
机械波数平方减去 (π/L)²。该通道首峰为 √5 F0，前表面振型与 c
的相关系数绝对值须至少为 0.95。输出三列为热、力、总光程的复相对误差。
首行为原误差，后四行依次替换共振分母、探针投影、广义载荷后取前减后，
最后为其余模态残差。固定 16 层，三个横向网格各五频点，三列原误差
均未达 5%。表列跨频点与通道的峰值。仅为合成对照。

### Separate spacing corrections / 横向与厚度分别外推

`os_photonics.guided_refine.refine_axes(fine=F, coarse_xy=X, coarse_z=Z,
coarse_both=B)` uses the same triples and output fields as `refine_response`.
Keep the physical drive, readout, phasor convention, frequency and isolated
modal branch fixed. X doubles both lateral spacings, Z doubles axial spacing
and B doubles all three. For each component (total, background, pole
numerator and denominator), apply

    F + (F-X)/3 + (F-Z)/3 + (F-X-Z+B)/9

Omit B for the additive estimate without the final term. The tensor estimate
removes quadratic errors in each spacing and their product. First order,
non-smooth and higher order errors need not cancel. `direct` extrapolates
the total path. `projected` recombines extrapolated pole and background.
Neither returns an error bound.

[Trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224354625)
and [frozen prediction](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224371968).
Use the transverse example environment above.

```sh
python examples/guided_axes.py | python examples/guided_axes_check.py
```

The new held ratios are 0.94, 0.98, 0.995, 1.005, 1.02 and 1.06.
Count frequencies with heat, force and joint complex errors all ≤5%.
For projected methods the same counts also hold when requiring all
denominator, numerator and remaining-mode contributions ≤5% separately.
The diagonal method uses only B and F. Direct uses all four meshes.
The checker prints all complex residuals in that column order, total
error first followed by the three contributions for projected methods.

| fine | raw | direct | diagonal | additive | tensor |
|---|---:|---:|---:|---:|---:|
| 8×8×16 | 0/6 | 0/6 | 2/6 | 3/6 | 3/6 |
| 12×12×16 | 0/6 | 1/6 | 4/6 | 5/6 | 6/6 |

Peak tensor error drops from 18.81% to 4.59%. This is a synthetic
frequency holdout for a single spatial harmonic and damping value.
The original 0/15 remains unchanged.

上述函数沿用单极点三元组及输出。固定物理激励、读出、相量约定、频率与
孤立模态分支。以 F 为细网格，X 横向两轴间距加倍，Z 厚度间距加倍，
B 三轴都加倍。按上式分别外推总量、背景、分子和分母。省略 B 时舍掉
乘积项。直接外推取总量，极点外推重组背景和分式。非光滑或非二阶误差
可能保留，结果不提供误差上界。

上表按新留出频率统计热、力和联合复误差均不超过 5% 的次数。对角外推只用
B 与 F，直接外推用四档。三种极点外推同时要求分母、分子及余模各项也通过时
计数不变。程序逐频输出三列相对复误差，首行总误差，极点法随后输出三分项。
四网格极点外推最大误差由 18.81% 降至 4.59%。仅检验一个空间谐波和阻尼
下的合成新频点，原 0/15 不变。

### Complete modal groups / 完整模态组

For repeated eigenvalues, choose `mode_band=(2, 3)` with inertia and
without `first_mode` or `mode_rank`. The inclusive one-based interval
must leave relative eigenvalue gaps above 1e−9 to computed neighbors on
both sides where present. Each row's `band` gives `ranks`, `natural_Hz`,
`denominator_per_s2` in rank order and the combined `real` and `imag`
sensitivity grids. Each mass-normalized mode retains its own Rayleigh
denominator. Sum the mechanical adjoints before solving the thermal
adjoint. A common denominator on an exactly repeated eigenspace makes
the sum invariant to orthogonal rotations within that space. Check that
the computed group spans the intended physical modes on every mesh.
Use low ranks, as for single modes.

[Registered doublet](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224410402).
Run `python examples/guided_doublet.py` in the transverse environment.
Set cθ=cos θ cos(πx/L)+sin θ cos(πy/L) with θ=0°,31°,79°, pump 1+0.6cθ
and use the half difference of probes 1±0.5cφ. Rotate coefficients in
the two-mode basis, keeping the square fixed. Compare to the separated
continuum with lateral wavenumber π/L, aligned overlap 0.15 and zero
orthogonal overlap at 0.97, 1, 1.03 times √3 F0. Normalize both by the
aligned continuum for each channel. Rows are full and group, columns
heat, pressure and total. At 4², 8² and 12² lateral grids with 16 layers,
both rows pass orthogonal leakage ≤1e−8 in 27/27 cases, yet both pass
all aligned 5% targets in 0/27. The finest peak aligned errors are 38.51%
and 31.60%. The 4³ Physics modal pressure check agrees to 2.3e−13 of
aligned group pressure. This checks synthetic symmetry and projection,
with significant unresolved resonance error.

有简并时用 `mode_band=(2, 3)`，需启用惯性，与单模态选项互斥。
阶次从一开始且包含两端，与计算出的相邻组外特征值相对间隙须大于 1e−9。
各行 `band` 按阶次列出频率和分母，给出合并灵敏度的实部和虚部。
保留各自的阻尼分母，机械伴随先求和再解热伴随。严格简并时合并结果
不随组内正交基旋转而变，须检查每档网格是否覆盖预期模态。

用上方脚本在固定正方形上旋转泵浦与差分探针的模态系数。各列为热、力、
联合光程，两行为完整响应与第二三阶之和，同向和正交都按同向连续解归一。
三档各九例，两行正交泄漏均为 27/27 通过 1e−8，同向三列同时达到 5%
均为 0/27。最细网格同向误差峰值为 38.51% 和 31.60%。合成对称性检验
通过，共振精度仍未解决。

### Rectangular pump continuum / 矩形泵浦连续解

Use NumPy with a homogeneous box from (0,0,0) to (X,Y,H). The loaded
face is z=0. The rear face fixes temperature rise and axial motion.
Sides are insulated and shear free. All lateral motion is constrained.
The probe returns twice the mean axial displacement in metres. The
following uses real amplitudes under exp(+iΩt), including positive heat
into the front and force along +z. Both are **totals** uniform over the
pump. No optical phase, lateral traction or strain feedback is inferred.

```python
from os_photonics.guided_patch import guided_patch
p = guided_patch(size_m=[1e-4]*3, pump_m=[[9e-6,44e-6],[15e-6,61e-6]],
                 probe_m=[[13e-6,36e-6],[20e-6,47e-6]],
                 heat_W=.125, force_N=.375/299792458,
                 conductivity_W_mK=100., capacity_J_m3K=1e6,
                 E_Pa=1e6, nu=0., alpha_per_K=1.5e-8,
                 density_kg_m3=1000., mass_per_s=19869.,
                 frequency_Hz=80000., orders=[32,32])
print(p["heat"], p["force"], p["joint"])
```

Superpose rectangles by complex addition of returned paths. For each
axis average cos(nπx/X) over the pump and probe intervals, multiply
the two means and double for n>0. Multiply axis factors for the weight.
Orders are inclusive in x,y. For lateral wavenumber squared κ² and
positive shear and constrained axial moduli μ,M, set

    a² = H² (κ² + iΩ Cv/K)
    b² = H² (μκ² + ρ(−Ω²+iΩγ))/M

Here γ is mass-proportional damping in 1/s. The pressure compliance
uses tanh(b)/b. Thermal expansion uses the depth integral of
sinh(as) cosh(bs)/(a cosh(a) cosh(b)), s from rear to front on [0,1],
times the constrained coefficient α(1+ν)/(1−ν). Scaled exponentials
keep highly evanescent terms finite. An undamped included pole within
1e−12 in absolute cosine is rejected. Memory scales with the product
of order counts. Check both dimensions for convergence.

[Registered trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224474883).
Run `python -I tests/guided_patch.py` after installing. In the same
environment as the transverse example run `python examples/guided_patch.py`.
The latter uses γ=0.04×2πF0 and subtracts probe A from probe B.
The axial solution and a low-order independent depth quadrature agree
within 1e−9 relative plus 1e−25 m. At each of 8,16,32,64,128 maximum
orders per axis, all six frequencies pass 1% plus 1e−22 m in all
three channels against order 256. Changes to 384 meet 0.1% plus
1e−23 m. This is synthetic cutoff sensitivity, without a rigorous tail
bound. Narrower footprints can need many more orders.

上例使用均质长方体，前面 z=0，背面固定温升和轴向位移，侧面绝热且无剪切，
全域约束横向运动。泵浦和探针以米为单位给出两轴区间。热量向内、力沿 +z，
输入为均布在泵浦矩形上的实调制总功率和总力。返回热、力和联合反射光程的
复振幅，单位米，为探针区域平均轴向位移的两倍。多矩形可线性叠加。
不含光学相位推断、横向载荷和应变对温度的反馈。

逐轴取泵浦与探针上的余弦平均，相乘后非零阶乘二。两轴权重相乘。
上式中 μ 为剪切模量，M 为约束轴向模量，γ 为质量比例阻尼。按上式积分
虚应变与温度剖面的乘积。高阶采用缩放指数，未阻尼极点余弦绝对值小于
1e−12 时拒绝。两轴均含截止阶，内存随阶数乘积增长。

按上方命令复算。独立轴向解和低阶深度积分在相对 1e−9 加绝对 1e−25 米内
一致。按登记矩形取 B 减 A，五档截止阶与 256 阶对照，六频点三通道均满足
1% 加 1e−22 米，256 至 384 阶变化满足 0.1% 加 1e−23 米。这是合成算例的
截断敏感性，未给出严格尾界。更窄的光斑可能需要更高阶。

### Front-field sampling and point transfer / 前面场采样和点交换

For point samples, replace the `probe_m` argument in the rectangular
example with `sample_xy_m=[[0.,0.],[2e-5,3e-5]]`. Each returned path is
then a list of complex metres in the original point order. The pump
still has positive area. Batch large sets since storage also grows with
the point count times the sum of order counts. Point values can require
more terms near edges. Verify truncation for the actual observable.

[Registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224551902).
Run `python examples/guided_bridge.py` with the pinned Physics environment.
The same six drives and rectangles as above now use the Physics point
power and force transfers for the pump. Check each hit and compare
nodal loads against independent integrated linear basis products.
Normalized L1 errors stay below 3e−16. Use separately integrated basis
weights to read B minus A. Let C be the continuous average, I the
interpolated continuum field under those weights, and F the finite
element prediction. Each table entry counts heat / force / joint
errors ≤5% of the corresponding |C| plus 1e−22 m. Both C and I satisfy
the 256→384 order sensitivity check (0.1% of |C| plus 1e−23 m).

| lateral × 16 layers | F−C | I−C probe | F−I remaining field | all of six drives |
|---|---|---|---|---|
| 4² | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0/6 |
| 8² | 0 / 0 / 0 | 2 / 4 / 3 | 0 / 3 / 3 | 0/6 |
| 12² | 1 / 3 / 3 | 6 / 6 / 6 | 2 / 3 / 3 | 1/6 |

Residual field error includes the discrete source, thermal and
mechanical operators and pole shifts. This synthetic comparison keeps
the transfer check distinct from spatial accuracy.

将矩形例子中的探针参数改为上方采样坐标，按输入次序返回各通道光程复数列表，
单位米。泵浦仍需正面积。大批点宜分组，边缘附近另查截断。沿用六个频点与
光斑，运行上方脚本。Physics 接收点功率和力，与独立积分节点载荷的归一化
一范数误差低于 3e−16。以独立积分权重读取 B 减 A。C 为连续平均，I 为连续
场节点采样后经线性插值的平均，F 为有限元预测。C、I 的 256 至 384 阶变化
都在 0.1% |C| 加 1e−23 米内。上表列热、力、联合误差满足 5% |C| 加
1e−22 米的次数，末列为所有项目同时通过的频点数。余下场误差仍包含离散
源项、热与力算子以及共振漂移。点交换准确不能保证空间精度。

### Omitted orders / 未计算阶次

For rectangular averages only, `tail=True` adds `tail_m` with absolute
truncation estimates for heat, force and joint paths. It returns
`tail_m=None` if a nonzero omitted strip may propagate. Increase orders
before using this estimate. It excludes floating-point, model and
input errors. For a differential path add the bounds of both probes.

For the x strip n>N, let p,q be fractional pump and probe widths and
u,v the corresponding y fractions. The absolute x coefficient product
including normalization is at most 8/(π²pq n²) by the sine difference.
The sum of absolute y products is at most 1/√(uv) by Cauchy-Schwarz
and Parseval. Uniform coverage on either side in x kills the strip.
Define t=πH/X, a₀=t(N+1) and β²=(μ−ρΩ²H²/a₀²)/M. Require β²>0.
Then Re(a)≥tn and Re(b)≥βtn for all y orders. Bound the compliance
by coth(βa₀)/(βtn). In the thermal integrand, upper bound each
numerator hyperbolic function by the growing real exponential and
lower bound the absolute cosh denominator by sinh of the real part.
Integration gives an upper bound

    4 / [(tn)² (1+β) (1−exp(−2a₀)) (1−exp(−2βa₀))].

Sum n⁻³ and n⁻⁴ with their integral upper bounds starting at N+½
by convexity. Include dimensional scales and add the y strip
conservatively, counting the intersection twice.

[Plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224619869).
In the rectangular example environment run `python examples/guided_tail.py`.
All differences to 384 fit the sum of estimates plus 1e−24 m.
Requiring each estimate ≤1% of max(0,|computed path|−estimate) plus
1e−22 m gives 0/6, 0/6, 4/6, 6/6, 6/6, 6/6, 6/6 simultaneous passes
at 8,16,32,64,128,256,384 respectively. Insufficient bounds leave the
corresponding truncation accuracy unresolved. The earlier finite
differences remain unchanged.

矩形平均可传 `tail=True`，返回 `tail_m` 中热、力与总光程的绝对截断估计。
有非零遗漏区域可能传播时该字段为 None，须加阶。未包含舍入、模型与输入
误差。差分探针的两份界相加。

上式按 x 遗漏带估算。p、q 和 u、v 分别为泵浦与探针在两轴的宽度占比。
用正弦差限制 x 系数乘积，用柯西不等式与帕塞瓦尔等式限制 y 绝对乘积
总和。利用热和机械衰减下界限制深度积分，再按凸性从 N+½ 起积分估计
级数尾项。加上交换两轴后的结果，交叠处重复计入。按上述脚本复算，
七档三通道同时满足预算的频点数依次为 0、0、4、6、6、6、6（每档六例）。
预算为光程模下界的 1% 加 1e−22 米。上界过大时精度未决，保留原两档
差分记录。

### Aligned modal subspaces / 振型子空间对齐

Set `mode_band=(lo,hi)` and pass `band_drive` with real `power_W` and
`force_z_N` nodal amplitudes in observe order plus `landmarks`, one real
axial shape per selected rank in **full node order**. Keep the ordered
physical landmarks and their scaling fixed across meshes. Only movable
entries participate. With consistent mechanical mass M, symmetrically
whiten the landmark matrix X by multiplying by (XᵀMX)⁻¹ᐟ². The orthogonal
polar factor of its mass overlap with the eigenbasis aligns that basis
even when eigenvectors rotate in a degenerate group. The singular values
are the principal cosines. Reject poorly scaled landmark Gram matrices
(minimum eigenvalue ≤1e−12 times maximum) and minimum cosine ≤1e−10.
Choose a more discriminating physical overlap requirement for each study.

Each row's `band.drive` contains `principal_cosines`, real probe vector
`readout_per_sqrt_kg`, dynamic matrix `matrix_per_s2` and two-column
`load_N_per_sqrt_kg` (thermal, pressure). Matrix and load are
[real array, imaginary array]. Solve the matrix against both columns,
then left multiply by the probe to recover the band's two complex paths.
The extra thermal solve maps nodal power to volume temperature.

`os_photonics.guided_subspace.refine_subspace(fine=F, coarse_xy=X,
coarse_z=Z, coarse_both=B)` takes four pairs of (drive dictionary,
two complete complex paths in metres). Use the same spacing ratios as
`refine_axes`. It returns `direct`, `background` and `projected` path
pairs. Subtract the band before extrapolating the remaining background.
Separately extrapolate the aligned matrix, load and probe. Solve and
add back the extrapolated background. Check near-singular systems and
mesh sensitivity independently.

[Plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224678457)
and [frozen prediction](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224715754).
In the point-transfer environment run

```sh
python -I tests/guided_subspace.py
python examples/guided_group.py | python examples/guided_group_check.py
```

For rectangular B−A, use 6/12 lateral and 8/16 depth divisions, seven
modes and cosine landmarks with lateral indices (0,0), (1,0), (0,1),
(1,1), (2,0), (0,2) at the first axial harmonic and (0,0) at the next.
Minimum principal cosine exceeds 0.9992 (gate 0.85). Band reconstruction
agrees to 1e−20 m. Compare heat, force and sum at 0.92, 1.65, 1.75, 2.18,
2.28, 2.95, 3.05 times F0 to order 256. Add the analytic tail estimate
to the error and subtract it from the reference magnitude (floor zero)
for a 5% plus 1e−22 m budget. Raw, direct and aligned methods achieve
0/7, 3/7, 6/7 simultaneous passes. Heat at 1.75 F0 still misses with
complex residual (4.47+0.969i)×10⁻¹⁴ m. Synthetic holdout only.

指定振型组后，另传 `band_drive`。功率和轴向力为按 observe 排列的实振幅。
每阶一个参照振型，按全节点排列。各网格的参照函数、顺序和尺度保持一致。
取可动节点上的质量内积，对参照矩阵对称白化，用重叠矩阵的正交极因子
对齐振型。输出主角余弦、实探针向量、动力矩阵及热和力两列载荷。
矩阵与载荷分实部、虚部数组。解两列再左乘探针向量，得到组内两项光程。
需自行设置有物理区分力的主角余弦门槛。

按上方命令复算。四档输入均为 drive 字典及完整热、力复光程对。分别外推
组外背景、对齐后的矩阵、载荷与探针，解出响应并加回背景。矩形差分探针
采用七维子空间，最小主角余弦超过 0.9992。以 256 阶为参考，误差加尾界，
参考模减尾界并以零为下限，预算为 5% 加 1e−22 米。七个新留出频点三通道
同时达到预算的次数为原始 0、直接外推 3、对齐外推 6。1.75 倍基频的热
响应仍未通过。只覆盖合成算例。

### Coherent spatial readout / 空间相干读出

```python
from os_photonics.guided_fringe import guided_fringe
a = dict(weights=[.5,.5], static_m=[0,1e-9], modulation_m=[2e-9,3e-9j])
b = dict(weights=[1], static_m=[0], modulation_m=[0])
out = guided_fringe(arm_a=a, arm_b=b, wavelength_nm=633, bias_turns=.13,
                    sidebands=16, harmonics=3)
print(out["dark"], out["rejected"], out["port_tail"])
```

Use two equal-power, coherent, polarization-matched arms with scalar
phase-only modulation. Each weight is a nonnegative quadrature share of
the normalized probe mode intensity. Supply static path d and peak
complex path u with displacement already doubled for reflection. Use the
same clock in both arms. For vacuum k=2π/λ, project each local field

    exp(i k [d + Re(u exp(iΩt))])

onto the original probe mode. Average its Fourier coefficients
exp(ikd) iⁿ Jₙ(k|u|) exp(in arg u) over the arm. Add the bias to B
in turns. Dark and bright fractions are |A∓B|²/4. Rejected power is
the complement from modes outside the two projections. For each
fraction, `dc` is the time mean and `peak` lists complex amplitudes
at +Ω through the requested harmonic under the same real-part convention.

`sidebands=N` retains −N…N in each field. For z=max(k|u|)/2 bound the
two omitted sides by twice z^(N+1)/(N+1)! divided by 1−z/(N+2), using
the real-argument Bessel bound. Increase N if the ratio reaches one.
For the mean of the two field bounds δ, the per-port power error is
at most δ(2+δ). The peak harmonic limit doubles this. Rejected power
uses the sum of port limits. These analytic estimates exclude spatial
quadrature, input and floating-point errors.

[Plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224765168).
Run `python -I tests/guided_fringe.py` and `python examples/guided_fringe.py`
in the rectangular example environment. The latter uses the same rectangles,
60× reference DC and 48× peak AC loads at 0.95,1.70,1.75,2.21,2.97,3.03
times F0, 633 nm and +0.13 turn on B. At 256 spatial orders, 16² Gauss
nodes per arm and ±40 sidebands the 128-order and 24²-node checks pass
0.2% plus 2e−8. A 512-time direct calculation agrees within 1e−11.
The two mean paths meet 1% plus 1e−7 for dark DC and fundamental in 6/6
cases but for second and third harmonics in only 1/6 each. This tests
a prescribed synthetic linear response with constant properties. It
does not establish achievable temperature, deformation or detector noise.

两臂等功率、相干、偏振一致，假设只调相。各臂权重为归一化探针模强度的
积分份额。静态与复峰值光程均已含反射往返因子。使用同一时钟，按上式
先对局部场投影再干涉，B 臂另加静态偏置。输出暗端、亮端与未投影到
探针模的功率占比，分别给出直流均值与从基频起的峰值复振幅。
每侧保留 N 阶，按贝塞尔函数界估计省略边带。每端口直流误差界为
δ(2+δ)，峰值界加倍，未投影功率用两端口界之和。未含空间积分、输入与舍入误差。

按上方命令复算。两臂各取 16² 点，256 阶空间模，场边带 ±40 阶。
128 阶与 24² 点复查均通过，每周期 512 点直接计算的差异小于 1e−11。
按 1% 加绝对 1e−7 的暗端占比预算，直接采用两臂平均光程时直流与基频
均为 6/6，二次与三次谐波均为 1/6。仅为常物性线性合成对照，未验证
实际温度、形变可行性或探测器噪声。

### Peak temperature over a cycle / 周期温升峰值

```python
from os_photonics.guided_temperature import guided_temperature
r = guided_temperature(size_m=[1e-4]*3, pump_m=[[9e-6,44e-6],[15e-6,61e-6]],
                       dc_W=.0075, peak_W=.006, frequency_Hz=80000,
                       conductivity_W_mK=100, capacity_J_m3K=1e6,
                       order=64, divisions=256)
print(r["peak_rise_K"])
```

For the same homogeneous box with fixed rear temperature, use absorbed
power dc_W + peak_W cos(Ωt) ≥0 and positive modulation frequency.
`front_dc_K` and `front_peak_K` are NumPy arrays of mean and complex
peak rise in kelvin at (iX/d,jY/d), d=divisions, endpoints included.
The periodic maximum principle with insulated sides puts the maximum
on the loaded face. A uniform steady flux equal to the maximum local
flux bounds it above. The peak of the spatial mean gives a lower bound.

For each transverse cosine multiply the flux by H tanh(a)/(K a), using
the continuous limit at zero. To bound omitted terms, sum first where
n>N dominates the other index m≤n. For fractional widths p,q the
normalized source factors are at most C/n, D/m for positive indices,
C=4/(πp), D=4/(πq), and one for zero. A uniform axis has zero positive
orders. The transfer factor has magnitude at most
H coth(πH(N+1)/X)/(K nπH/X). Summing over m contributes at most
1+D(1+log n). Bound the remaining decreasing series by integrating
from N, then repeat with axes exchanged. This bounds DC and AC errors
uniformly. Add the bilinear interpolation bound for the truncated
series using each absolute term times π²(n²+m²)/(8d²). These analytic
estimates omit roundoff and model uncertainty.

[Plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224845694).
Run `python -I tests/guided_temperature.py` and
`python examples/guided_temperature.py` in the same installed environment.
The full-face solution and 64/128 order consistency checks pass. At
64 orders and 256 divisions, the synthetic fringe case above exceeds
an illustrative 25 K rise budget at all six drives, even at 0.1 times
the loads. The 0.001 multiplier meets it throughout. At 0.01 all six
remain unresolved under the registered 64-order rule. The 128-order
control gives upper estimates below 25 K for that multiplier. The
original fringe calculation tests a mathematical readout only.

沿用后面恒温的均质长方体，输入吸收功率均值与余弦峰值，总功率始终非负。
返回按 [x,y] 排列的前表面温升均值与复峰值数组，含两端。周期最大值原理
将全域峰值限制在前表面。取全表面均匀施加最大局部热流的稳态解作上界，
取面平均温升峰值作下界。按较大的余弦阶次分两区，以矩形系数衰减和
热传递因子界估计截断误差。另用二阶导数界估计双线性插值误差。
未计舍入和模型误差。

按上述命令复算。原空间干涉例的六个频点即便缩至十分之一功率，也全部
超过本例假定的 25 K 温升预算。千分之一功率全部满足。百分之一功率按
登记的 64 阶规则均未决，128 阶对照上界均低于 25 K。该预算仅为示例，
原干涉结果仅检验数学读出，未给出真实材料适用范围。

### Finite gates and shared clock / 有限曝光和共用时钟

```python
from os_photonics.guided_gates import gate_means, clock_regions
# Reuse the two arms above. Keep every power harmonic.
s = guided_fringe(arm_a=a, arm_b=b, wavelength_nm=633, bias_turns=.13,
                  sidebands=16, harmonics=32)
windows = [[0., .25], [.25, .5]]
print(gate_means(fringe=s, port="dark", windows=windows, offset=.01))
dark = dict(windows=windows, intervals=[[.1,.2],[.1,.2]],
            leakage=[0.,1e-5], absolute_error=1e-6)
print(clock_regions(fringe=s, channels={"dark": dark},
                    offset_cycles=[-.1,.1], subdivisions=128))
```

Supply exposure endpoints and common additive clock shift in cycles.
Each peak coefficient at n is multiplied by sinc(n times width) and
rotated by n times the center phase. The exposure mean has the same
absolute field truncation allowance as DC. For simultaneous fraction
intervals, include a nonnegative additive leakage range and an absolute
fraction allowance per port. `clock_regions` applies a derivative bound
2π Σ n |gated coefficient| times half the clock cell width. A cell is
discarded when any channel or gate is incompatible throughout. An empty
union excludes the hypothesis under the assumptions. Surviving cells
give only outer limits. Leakage and residuals may vary within bounds.
Use synchronized exposures and propagate count uncertainty separately.

[Registered trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224913940).
Run `python -I tests/guided_gates.py` and `python examples/guided_counts.py`.
Use the preceding case at 0.001× loads with zero bias. Eight bins per
period share an offset within ±0.01 cycle. Each channel gets a simultaneous
reference and blocked counts at four times the duration. Use
`count_limits` with a 5% family risk over all 192 synthetic Poisson
frames and ±1% unit ratio. With ±12 field orders the 64-node time
quadrature agrees within 1e−14. Spatial control changes stay below
2e−13, narrowly at 1.70 F0. The spatial truth survives at +0.006 cycle.
At 1e10 unit counts per bin neither channel combination excludes the
mean-path model. At 1e12 dark alone retains a common interval
[0.000625,0.00921875] cycle. Including the rejected port excludes that
model at five drives, leaving 0.95 F0 unresolved. This assumes ideal
collection of rejected modes, additive leakage ≤1e−10 of total probe
power and linear unsaturated counting. No measured data.

将曝光窗口端点和共用时移按周期输入。保留全部功率谐波，按窗口宽度
乘 sinc 并旋转到窗口中心。输入各端口的同时占比区间、加性漏光范围
及绝对误差。时钟子区间使用导数上界扩张，任一门无法相容即排除。
空集表示在假设下排除，剩余区间仅为外包。计数误差需另行传播。

按上述脚本复算。采用千分之一功率、零偏置、每周期八个门，
同步参考与四倍时长遮光计数。192 帧合成泊松数据共用 5% 风险，
响应比允许 ±1%。真值在 +0.006 周期相容。每门单位占比计数 1e10
时不能排除平均光程模型。1e12 时仅暗端仍有共同区间，联合未耦合端
可在六频点中的五个排除，0.95 倍基频仍未决。假设未耦合模全部收集，
加性漏光不超过探针总功率的 1e−10，响应线性且未饱和，无实测数据。

### Single-mode homodyne readout / 单模零差读出

```python
from os_photonics.guided_fringe import guided_homodyne
r = guided_homodyne(arm=a, analyzer=[1.,-1.], local_field=.01j,
                    wavelength_nm=633., sidebands=12)
print(r["bright"]["dc"], r["dark"]["peak"])
```

Use the two-sample arm A above or any normalized probe quadrature.
Provide complex analyzer samples relative to the incoming mode, with
unit weighted squared norm. Conjugate them in the projection to obtain
field E. The stationary oscillator L is specified relative to the
input probe amplitude. `bright` and `dark` now give |E±L|²/2 relative
to input **probe alone**, so values can exceed one. Both include the
full retained power spectrum for `gate_means`. If δ bounds the omitted
field, the per-port power allowance is δ(1+|L|+δ/2) by the unit projection
norm. Unobserved spatial modes need separate treatment.

[Plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224988832).
Run `python -I tests/guided_homodyne.py` and
`python examples/guided_homodyne.py`. At 0.001× loads use A alone
and the first odd x polynomial, with coherent fundamental leakage
amplitude |c|≤0.001 and L=0.01i. Under a spatially uniform path, the
projection is c times a phase factor. With peak phase β, its field
changes by at most 2|c|min(1,β). Only the cross term varies at the
port. Thus the largest difference of any two gate means is bounded
by 2|L||c|min(1,β), independent of timing. Include a 1e−7 rad allowance
in β. For a shared count scale within ±1% and common additive background,
compare this scaled limit with the largest lower count-mean endpoint
minus the smallest upper endpoint. Stable background cancels. Use
simultaneous Poisson limits across 288 synthetic on/off counts at
5% family risk. The blocked observations check coverage separately.

All generated means are covered. At 1e10, 1e12 and 1e14 unit counts
per gate, 0/6, 4/6 and 6/6 sweeps exclude the uniform hypothesis.
At 1e12 the 0.95 and 2.97 F0 drives remain unresolved. This test
requires stationary coherent leakage and oscillator, fixed calibrated
gain across gates, linear counting and no saturation. The input unit
count scale is separate from detected port counts.

采用上方双采样 A 臂或其他归一化探针。分析模取相对于入射模的复样值，
加权模方和为一，投影时取共轭。静止本振 L 相对入射探针振幅给定。
两端口以探针自身功率归一，可超过一。上方命令复算时保留全部功率谐波。
千分之一功率下只收集 A 臂的一阶横向奇模，基模相干泄漏振幅上限 0.001。
均匀光程假设下只有本振交叉项随时间变化，两门占比差上界见上式。
同一扫描内共同背景消去，增益范围 ±1%。288 个合成开关计数共用
5% 风险，全部真均值被覆盖。三档分别排除均匀模型 0、4、6 次，每档六例。
中档 0.95 和 2.97 倍基频仍未决。依赖跨门串扰、本振与增益稳定，
计数线性且无饱和。

### Thermo-optic coating return / 膜系热光回传

```python
from os_photonics.guided_coating import guided_coating
result = guided_coating(wavelength_nm=633., substrate_n=1.52,
    layers=[dict(n=1.9, thickness_nm=101., dn_dK=1.5e-4, expansion_per_K=2e-5)],
    reference_K=300., valid_K=[290.,310.], weights=[1.],
    temperature_K=[301.], temperature_peak_K=[.1-.02j],
    opd_m=[1e-11], opd_peak_m=[2e-12j])
print(result["carrier"], result["positive"], result["negative"])
```

Use normal +z incidence from vacuum, tangential electric amplitude,
exp(−iωt) optical convention and a fixed positive real substrate index.
Order lossless layers from the incident side. Each sample can share a
temperature across layers or supply a depth profile as described below. Use normalized incident-mode intensity
weights. Inputs are mean temperature and support OPD plus peak complex
oscillations under Re(A exp(+iΩt)). The entire local cycle must stay
inside valid_K. Assume a weak probe, optically semi-infinite substrate,
local parallel faces and negligible coating thermal and mechanical loading.

Let k=2π/λ, D the reflected support path, e the sum of layer thickness
derivatives and T the rise above reference. The rear of the coating
follows the support. Its front moves additionally by −eT. At the original
front reference plane the reflected field is

    F = exp(i k (D−2 e T)) r(T).

The carrier uses the mean state. Differentiate the Fresnel recurrence
including temperature-dependent index and optical thickness. The positive
envelope coefficient is (F_D D_peak + F_T T_peak)/2, summed over samples.
For the negative coefficient conjugate the two drive phasors only. Thus
`positive` multiplies exp(+iΩt) at optical frequency ω−Ω and `negative`
corresponds to ω+Ω. Each gives support, coating and total contributions
relative to incident amplitude. Do not add the coating extension twice.
Check small-signal accuracy and field cancellation independently.

[Plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225049984).
Run `python -I tests/guided_coating.py` and `python examples/guided_coating.py`
with Node available in the installed example environment. An expanding
vacuum spacer changes no thermal derivative. Two-layer derivatives agree
with differenced [film](film.md) reflections. For probe A at 0.001× loads
and the layer above, both first sidebands pass the 1% plus 1e−9 budget at
all six drives against a 128-time Airy calculation. Freezing the local
coating at each site's mean state passes 0/6 on each side. Spatial
refinement and 256-time controls pass their registered tolerances.
These synthetic layer parameters are illustrative.

真空沿 +z 正入射，取切向电场，光载波按 exp(−iωt)。透明层由入射侧起排列，
半无限基底折射率固定。每个横向采样点的各层同温，取入射模强度归一权重。
支承反射光程与温度均给出均值及复峰值，整个周期须在温度范围内。
假设弱探针、局部平行界面，忽略膜层对热与力的加载。

膜后面随支承移动，前面另减总膜厚增量。相对原前面按上式传播。
对界面递推求导，同时计及折射率与光学厚度。正包络系数对应光学下侧带，
负包络系数对应上侧带，只共轭两项驱动相量。输出为相对入射振幅的支承、
膜层与总贡献。切勿重复加入膜厚增量。

按上方命令复算。在千分之一功率的合成例中，与 128 点艾里时域计算相比，
按 1% 加 1e−9 的复振幅预算，两个侧带各 6/6 通过。将膜系冻结在各点均温
仅计支承位移时各为 0/6。空间加密、256 时刻与双层导数对照通过。

### Separate drive multipliers / 区分驱动系数

Use `os_photonics.guided_inverse.separate_sidebands(source=..., rows=...)`
for two unknown complex multipliers of prescribed support and thermal
AC profiles. Keep the DC fields and the relative optical phase calibration
fixed. Supply each row's `sign` ("positive" or "negative"), complex
`observed`, `support` and `coating` amplitudes and an absolute disk radius
for each with suffix `_error`. Use coefficients from the corresponding
sign in `guided_coating`. Pass the original optical amplitudes. The solver
conjugates all entries of a negative row to obtain a complex linear
system y=A x in the same unknowns. Power alone cannot supply these data.

With observation and matrix radii e and D, use the SVD left inverse B
and center c=B y. A feasible x must satisfy componentwise

    |x−c| ≤ |B(y−Ac)| + |B|(e + D|c|) + G |x−c|
    G = |I−BA| + |B|D

Invert I−G when the spectral radius is below 1−1e−12. Return `center`
and `radius` in support, coating order. A singular value ratio ≤1e−12
or a failed contraction leaves the result unresolved. A failed necessary
row residual check reports incompatible. Bounded disks are conditional
outer limits. They neither prove joint feasibility nor characterize
arbitrary fields. Roundoff is outside the uncertainty model.

[Plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225118646).
Run `python -I tests/guided_inverse.py` and `python examples/guided_inverse.py`.
Use the six preceding drives, independently sampled nonlinear Airy signals,
constant synthetic indices at 633 and 532 nm, absolute field error 1e−7
and coefficient radii 0.5% plus 2e−9. The injected multipliers are
0.87 exp(0.21i) and 1.08 exp(−0.17i). One positive sideband is rank
deficient. Both signs at 633 nm meet both radius targets of 0.05 in
6/6 cases, both positive signs across wavelengths in 0/6, and all four
in 6/6. Every bounded case contains the injected multipliers. These are
synthetic field amplitudes, with no experimental phase reference.

固定直流场、空间分布与相对光学相位标定，求支承和温度交流驱动的两个
复系数。每行给出包络符号、复观测量及对应的支承、膜层复系数，并分别
给出绝对误差圆盘半径。负侧带传原始光学复振幅，由程序将整行共轭。
功率数据不足以恢复这些量。按上式求条件外包，返回顺序为支承、膜层。
秩不足或误差映射不收缩时未决，必要残差条件不满足时不相容。
有界不保证存在联合可行解，未计舍入误差。

按上述命令复算同一组六频点。合成复振幅预算 1e−7，系数预算 0.5%
加 2e−9。单侧单波长秩不足。两项半径均不超过 0.05 的次数为 633 nm
双侧 6/6、双波长正侧 0/6、四项联合 6/6。所有有界结果均覆盖注入值。
未接入实测相位参考。

### Finite thermal coating / 有限厚度热覆盖层

The rectangular `guided_patch` API optionally accepts
`thermal_cap=dict(thickness_m=101e-9, conductivity_W_mK=1.5,
capacity_J_m3K=1.7e6, contact_m2K_W=1e-7)`.
Apply the prescribed pump flux to the outer face of a homogeneous layer
covering the full support. Lateral sides remain insulated. A contact
resistance relates the temperature jump to the inward interface flux.
The support receives only the transmitted thermal flux. Mechanical force
is unchanged and the extra layer contributes no stiffness or inertia.
Returned paths still refer to the support. Additional `coating_top_K`,
`coating_mean_K` and `support_front_K` are complex temperature **rises**
on the same samples or probe average. Use separate calls at DC and
modulation frequency. Bare-support path tail estimates are disabled.

For each lateral wavenumber κ set b²=d²(κ²+iΩC/K) using coating thickness
d, volumetric capacity C and conductivity K. Let Z be support impedance
H tanh(a)/(K_support a) plus the contact resistance, U=tanh(b)/b and
D=1+Z d (Kκ²+iΩC) U. Per unit pump flux,

    transmitted flux = sech(b)/D
    outer temperature = (Z+d U/K)/D
    depth mean = U [Z + d tanh(b/2)/(K b)] / D

The missing flux equals d (Kκ²+iΩC) times the depth mean. Use continuous
limits at zero. The implementation scales exponentials for strong decay.

[Plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225268344).
Run `python -I tests/guided_cap.py` and `python examples/guided_cap.py`.
Direct transfer matrices and independent depth integration agree at
DC and six frequencies for three lateral harmonics. Applying the maximum
flux everywhere at steady state bounds the peak rise by 9.79 K. With
the cap above and optical properties of the 633 nm example, using the
depth-mean temperature for the optical film, both sidebands pass 6/6
spatial refinements. Neglecting thermal loading passes 0/6 per sign
at 1% plus 1e−9. This checks the synthetic model difference. Depth
variation of optical index and mechanical coating loads are omitted.

矩形函数可选传入上方热覆盖层参数，热流施加于最外面，覆盖层铺满支承，
界面热阻乘以内传热流给出温度跳变。支承只接收传入热流，机械力不变，
不含膜层刚度和惯性。额外返回膜外面、厚度平均和支承前面的复温升，
使用与光程相同的采样点或探针区域。直流和交流分别调用。裸支承尾界停用。
上式中未传入支承的热流用于横向扩散和储热。

按上方命令复算，三种横向谐波的直流及六频点均通过独立传递矩阵与厚度
积分对照。全表面施加峰值热流的稳态温升上界为 9.79 K。取膜厚平均温度
计算反射，双侧带加密均为 6/6。忽略膜热加载时，在 1% 加 1e−9 预算下
两侧均为 0/6。合成对照尚未计入膜内折射率随深度变化及膜层力学加载。

### Through-film temperatures / 膜厚温度分布

Add `slices=N` to `thermal_cap` in `guided_patch` for N equal thickness
intervals. `coating_slices_K` contains complex rises from exposed face
to contact, one value per interval for a rectangular average or one
row per interval in point-sample mode. The thermal layer remains
homogeneous. With t measured from the contact in units of total
thickness, its normalized temperature per unit incident flux is

    [Z cosh(bt) + d sinh(bt)/(K b)] / [D cosh(b)].

Multiply the center value by sinh(b/2N)/(b/2N) for each exact slice
average. Use continuous limits at zero and scaled exponentials in
the solver. The mean over slices recovers the original cap mean.

Supply both `temperature_K` and `temperature_peak_K` to `guided_coating`
as [layer, sample] arrays in incident order, one row for each optical
layer. Add bath temperature to static rises. For a single optical
material divided into N intervals, use thickness_nm/N for each.
The front shift sums all individual thickness changes. Propagate two
directional derivatives with each layer's complex drive and conjugate
drive separately. The one-dimensional temperature inputs still apply
the same profile to every layer.

[Plan](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225332574).
Run `python -I tests/guided_slices.py` and `python examples/guided_slices.py`.
Direct quadrature in identical media and signed two-layer differences
with the installed film solver check the kernels. For the previous cap,
both 64 versus 32 slices and a lateral refinement at 32 slices pass 0.5%
plus 1e−9 in all six cases. At 1% plus 1e−9 relative to 32 slices, the
positive / negative envelope counts are as follows.

| slices | positive | negative |
|---|---:|---:|
| 1 | 0/6 | 0/6 |
| 2 | 0/6 | 0/6 |
| 4 | 6/6 | 4/6 |
| 8 | 6/6 | 6/6 |
| 16 | 6/6 | 6/6 |

These are synthetic refinement comparisons. Neither a convergence
proof nor an experimental validation follows from them.

热覆盖层参数增加 `slices=N` 后按等厚分层，返回从外露面至接触面的复温升。
矩形平均时每层一个值，点采样时每层一行。热学仍为均匀材料。按上式在每层
中点求值，乘双曲正弦修正得到精确层平均。零参数取极限，高阶采用缩放指数。

将每层直流温升加浴温，再把温度与复峰值均按 [膜层, 采样点] 排列传入光学函数。
均匀光学材料等分时，每层厚度也除以 N。前面位移计入全部层的厚度变化，
按各层复相量和共轭相量分别求导。一维温度输入仍按各层同温处理。
上方命令核对独立积分与双层光学差分。以 32 层为参考，64 层与横向加密均
通过 0.5% 加 1e−9 的预算。上表为各档在 1% 加 1e−9 预算下的通过次数。
仅为合成加密对照。

### Buried absorption sheet / 膜内面热源

Set `source_depth_m` in `thermal_cap` to the prescribed sheet depth
from the exposed face. Zero retains the original surface load. At
full thickness the source lies on the coating side of the contact.
The exposed face is insulated above an internal source. Thermal inputs
remain total absorbed watts over the pump rectangle. Pressure is
independent. Multiple sheets can be superposed at the temperature and
support-path level with mechanical force included only once.

With s=1−source_depth_m/d, define L(t)=Z cosh(bt)+d sinh(bt)/(Kb)
and R(t)=cosh(b(1−t)). For an inward unit heat flux jump the thermal
profile is L(min(t,s)) R(max(t,s))/(D cosh b) in the notation above.
The transmitted flux is R(s)/(D cosh b). Split a slice at s before
integrating and scale out the increasing exponentials on both sides.

[Trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225399364).
Run `python -I tests/guided_cap.py` and `python examples/guided_buried.py`.
A separate transfer matrix with a flux discontinuity and numerical
depth quadrature checks seven slices, including the crossing slice,
at three lateral orders and seven frequencies including DC. The
37%-depth synthetic sheet with 16 optical slices, 16² probe samples
and 256 lateral orders agrees with 32 slices, 24² samples and 384
orders in 6/6 cases per side at 1% plus 1e−9. Moving all heat to the
exposed face passes 0/6 per side. The prescribed sheet does not infer
absorption depth from an external measurement.

在热覆盖层参数中用 `source_depth_m` 指定距外露面的吸收深度。零为外表面，
等于膜厚时位于接触热阻的膜侧。内部面热源上方外表面绝热。仍按泵浦矩形
输入吸收总功率，机械力另给。多面热源在线性温度和支承光程层面相加，
机械力只计一次。上式以热源处的热流跃变连接两侧齐次解，跨热源的分层
须分段积分。

按上述命令运行，独立传递矩阵和深度积分核对三种横向谐波、含直流的七个
频率及七个厚度区间。热源位于膜厚 37% 的合成算例，双侧加密均为 6/6，
相同总功率改放外表面时各为 0/6。未从外部观测反推吸收深度。

### Distributed pump absorption / 膜内分布吸收

Use `thermal_cap["source_fractions"] = [.3, .7]` to place 30% of
`heat_W` uniformly in the exposed half and 70% in the deeper half.
Supply any nonnegative list summing to one on equal depth intervals.
Omit the sheet depth. All cells have the same modulation phase and pump
rectangle. The homogeneous thermal properties are unchanged. Slice
boundaries for optical readout can differ from heat boundaries.

The solver propagates the affine temperature relation T=Zq+U from the
support outward, with inward heat flux q, and recovers each interface
starting at zero exposed flux. For cell thickness h, argument x=h times
the diffusion wavenumber and generated flux p, its mean temperature is
the average of both end temperatures times tanhc(x/2), plus
(p h/K)(1−tanhc(x/2))/x². The last factor tends to 1/12 at DC.
This treatment keeps exponentially decaying orders bounded.

[Registered trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225461562).
Run `python -I tests/guided_cap.py` and `python examples/guided_volume.py`
with the OS Physics checkout on PYTHONPATH (tested at
3de26b4df32de5cc83061507dbe927d3f056a5c9), Node, NumPy and SciPy.
Synthetic 532 nm normal s illumination in vacuum, 40 mW DC and 32 mW
peak, gives A=0.15194469 and a uniform maximum intensity comparison
of 307.933 K or less. The 101 nm film has fixed pump index 2.1+0.08i,
transparent substrate index 1.52 and an independent mechanical load.
Split absorption agrees with direct field integration and unsplit total
to 1e−10. Sheet quadrature checks the thermal solution separately.

For the 633 nm first sidebands at .95, 1.75 and 3.03 times F0, the
32-bin, 32-slice, 128-order, 16² probe reference resolves five of six
against 64, 64, 192 and 24² at 0.5% plus 1e−9. At 3.03 F0 the negative
side changes by 2.40e−8 and remains unresolved. With 16 readout slices
and the original lateral grid, one absorption bin passes four of five
resolved cases at 1% plus 1e−9, missing the negative side at 1.75 F0.
Four, eight and sixteen bins pass all five. Equal total heat at the
exposed surface passes none. Both support and coating terms individually
pass six of six for every volume grid, despite partial cancellation
in the total. These refinement changes are empirical.

在热膜参数中以 `source_fractions` 指定由外向内等厚各层吸收占比，和为一，
省略面源深度。每层均匀体发热，相位及横向范围相同。按热源与读出两组
边界的并集分层，先向外递推温度与热流的仿射关系，再从绝热外表面逐层
回代。零频零横向阶次用上式极限。按上述命令可复算独立面源积分与光场
损耗。合成 532 nm 泵浦固定吸收，机械力独立，保守温度上界 307.933 K。
633 nm 两侧带中，3.03 F0 负侧加密后变化超过预算，保留未决。其余五项中，
单层均匀体热源在 1.75 F0 负侧失败，4、8、16 层全部通过，等总功率外表面
热源全部失败。体热源的支承与膜层分量各自六项均过，合量仍有相消风险。

### Projecting the lateral modes / 横向模态投影

`os_photonics.guided_projection.projected_return` takes the slab
`patch` (including a thermal cap and frequency), the optical `coating`,
`probe_m`, `bath_K`, DC and peak cosine pairs `heat_W`, `force_N` and
Gauss order `quadrature` per axis. The optical layers must coincide
with the thermal slices at the reference temperature. Supply an
independent temperature range check over the whole film. The bath and
the artificial oscillation used for the correction must also fit
`valid_K`. Returns the sampled `raw` carrier and sidebands and the
`corrected` sidebands. Only the latter receive a correction.

Write D for the local linear operator from temperature and support
motion phasors u to a sideband. D0 uses the uniform bath and zero
path. For quadrature Q and normalized rectangular integral I, compute
Q(Du)+D0(Iu−Qu). The finite cosine series gives Iu analytically. The
remaining quadrature error comes from (D−D0)u. Check both refinement
and individual field terms, especially near a cancellation.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225703406).
Run `python -I tests/guided_projection.py` and
`python examples/guided_projection.py` as above. On five synthetic
drives, the 48² raw reference at fixed 128 orders and 32 source and
readout bins resolves both sides against 64² at 0.05% plus 1e−9.
At 0.1% plus 1e−9 raw totals pass 7/10 at 8² and 5/10 at 16², coating
terms 5/10 and 1/10. Corrected totals and both components pass 10/10
on each grid. Separately raising the heat bins to 64, readout bins to
64 or cutoff to 192 moves the 16² corrected result within this budget
for each component and sum. This diagnoses sampling sensitivity, with
no change to the prior unresolved case or guarantee for omitted modes.

上述函数输入支承和热膜参数、读出膜系、矩形探针、浴温、直流与余弦峰值
热功率及力、单轴高斯阶数。光学层与热读出等厚分层对应。另行核对全局
温度，校正时浴温和虚拟差值振幅也要落在指定区间。以浴温平面载波处
的响应算子乘以余弦模态矩形积分与采样均值之差，加回原侧带。载波不校正。
五个合成频率两侧共十项，固定横向阶数和层数，8²、16² 原始合量各过七、
五项，膜项各过五、一项。校正后两档合量和分量均全过，单独增加吸收层数、
读出层数或横向截断的变化也都在预算内。保留上次未决结论，不作余项保证。

### What depth information survives? / 可辨识的吸收深度

Set `peak_fractions` in `projected_return` to change only the cosine
heat distribution, holding the DC field and optical derivatives fixed.
`os_photonics.guided_depth.depth_intervals` fits the complex observations
to H p + F g. Each column of H uses the total peak heat in one bin and
zero peak force. These are mathematical basis responses. For a physical
mixture require p ≥ 0, sum p = 1 and p ≤ `upper` from the available DC
heat in each bin. Each column of F uses a unit real drive multiplier at
zero peak heat. Bound g by `force_ranges` and each real and imaginary
residual by the row's `error`. Preserve optical sideband signs as given.

Linear programs minimize and maximize the exposed-half fraction and
the mean bin-center depth divided by thickness. Return candidate endpoint
profiles and drive coefficients. Dual bounds include the box minimum of
the stationarity residual. Numerical checks require a scaled primal
violation ≤1e−8 and primal-dual differences ≤1e−7. A separating dual margin gives `incompatible`. Other failed fits return
`unresolved`. These are floating-point ranges conditional on the supplied
response matrix. Changing the unknown DC distribution would also change
that matrix.

[Registered synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225754801).
Run `python -I tests/guided_depth.py` and `python examples/guided_depth.py`
in the same environment. Uniform DC and 80% peak modulation give eight
caps of 0.15625. Each frequency has its own ±5% force multiplier. Three
profiles share total power. The 64-order, 12² model covers all truths.
For one positive side, one pair and three pairs respectively, the counts
out of three at error 1e−9 are 1,2,2 for share width ≤0.10 and 3,3,3
for mean depth width ≤0.05. At 2e−8 they are 0,0,0 and 1,1,3.
All 72 endpoints replay in the fitted model within 1e−14 slack. On
independent 128-order, 16² replay, only 0/36 and 2/36 meet the original
boxes. Changes reach 2.44e−9. Even a small shift can lose a saturated
endpoint. Account for model errors before interpreting extracted depths.

只改变余弦热源分配，保持直流与读出导数固定。以上函数用各层单位峰值响应
和逐频机械力响应组成复场矩阵，按实虚部分别限差。等厚层占比非负、和为一，
各层峰值不能超过直流。线性规划求外半膜占比和平均相对深度范围，并返回
端点的热源与力系数。以原始可行性与对偶差检查数值结果，失败记为未决。
上述试验三个合成剖面总功率相同，三频双侧在 1e−9 时外半膜宽度过两例、
平均深度过三例，2e−8 时各过零、三例。同模型回放全部通过，加密后仅
0/36 和 2/36 保持原误差框。边界解对离散变化敏感，不外推为真实深度精度。

### Common model sensitivity / 共同模型偏差

`guided_depth.depth_models` accepts a leading model axis on H and F.
`models` lists every fit. `finite_hull` spans their extrema, possibly
including gaps. For the straight segment from the first to the last
matrix pair, `intersection` uses the same p and g at both ends. Convex
error boxes then hold throughout. This need not cover intermediate
numerical grids. `independent` and `shared` enclose the union over that
segment. In each quadrature compute the extrema of half the end-to-end
shift over the capped simplex (fill cheapest bins first) and drive box.
The independent relaxation adds the largest absolute shift to the
measurement error. The shared relaxation keeps the center shift times
one real parameter t in [−1,1] as the last drive and adds only the
residual radius. Relaxed witnesses may violate the original constraints.

[Trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225817392).
Run `python -I tests/guided_models.py` and `python examples/guided_models.py`.
Synthetic 96-order 14² data at the true loads differ by up to 4.58e−9
and 2.15e−9 from 64-order 12² and 128-order 16². Each matrix admits
a fit, yet at 1e−9 none of the three datasets admit a single solution
for both end matrices. At 2e−8 all three do. The finite hull and both
relaxations cover both true moments throughout. At 1e−9 the mean
outer-share width drops from 0.09478 to 0.09384 with the shared shift.
At either tolerance, 0/12 relaxed endpoints per approach satisfy the
original boxes when replayed at t=0 for independent and the returned
t for shared. Width gates remain 2/3 then 0/3 for share, 3/3 twice for
mean depth. The bounds describe the chosen matrices only.

矩阵首维对应模型。逐一求解后给出全部端点的包络，可能跨越不可达的空隙。
首末矩阵作共同线性插值时，同时满足两端即满足整段。求存在某一插值参数的
外包时，可将各行半差的区间中心乘同一未知实参数，仅对其余变化独立放宽。
合成中间网格数据对各矩阵分别可拟合，但紧误差下三例都无法共用一组热源
与力系数同时满足两端。两种放宽的端点按上述方式回放每档各 0/12 通过，
不能把外包端点解释为可行解。上述插值不约束未计算网格。

### Heterogeneous films / 异质多层膜

For `guided_patch` or `projected_return`, supply `thermal_cap` with just
`layers` and `source_fractions`. List cells from vacuum toward the
support. Each requires `thickness_m`, `conductivity_W_mK`,
`capacity_J_m3K` and `contact_m2K_W`. Contact resistance applies
immediately **below** this cell, including the last contact with the
support. Keep it only at the physical boundary when subdividing a
material. Every fraction gives the share of absorbed heat generated
uniformly within one cell. The optical layers in the probe calculation
must match the thermal cell thicknesses one for one. Use
`guided_cap.layered_response` for the lateral transfer alone.
The contact adds its resistance to the input thermal impedance at each
cut. Both faces have equal flux. Each cell integral uses the temperatures
on its own side of both jumps. The mean over all cells is thickness
weighted. Storage and lateral conduction are layer specific. Film
mechanical loading and thermal feedback on pump absorption are omitted.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225953578).
Run `python -I tests/guided_laminate.py` and
`python -I examples/guided_laminate.py` after installation with NumPy,
SciPy and Node. An independent matrix exponential advances temperature,
flux, constant generation and temperature integral. It checks nine
frequency and lateral combinations including DC, along with integrated
heat balance. The synthetic optical example uses 67 and 109 nm layers
and fixed total heat. All six sidebands resolve on 16 versus 32 cells per
layer at 0.5% plus 1e−9. At 1% plus 1e−9 two cells per layer give
2/6 totals, 6/6 support terms and 0/6 coating terms. Four, eight and
sixteen pass all components. Removing the internal contact or spreading
equal total heat at uniform density gives 0/6, 6/6 and 0/6 in each case.

在热膜参数中仅提供 `layers` 和 `source_fractions`。从真空向支承逐层指定
厚度、导热率、体积热容、该层下界面的接触热阻及均匀体热源功率占比。
最后一层的热阻属于与支承之间的界面。细分同一材料时仅在物理界面保留热阻。
探针膜层与热层厚度一一对应。跨界面热流连续，温度可跳变，各层取自身两端
温度积分，总平均按厚度加权。按上述命令复算独立矩阵指数及九种热平衡核对。
合成双层膜每层只分两份时，合量过 2/6，支承过 6/6，膜项过 0/6。分四、
八、十六份时全部通过。忽略内部热阻或改为同总功率均匀体发热时，支承
仍过 6/6，膜项与合量均过 0/6。

### Bonded mechanical film / 粘结膜机械加载

Alongside a homogeneous thermal cap with slices, supply
`mechanical_cap=dict(E_Pa=8e6, nu=.21, density_kg_m3=3300.,
mass_per_s=1.5e4, approximation="finite")` to `guided_patch`. Set
the probe layers' expansion_per_K to zero in `projected_return`.
The support can expand thermally. The film is perfectly bonded, has
zero thermal expansion, shares the transverse displacement constraint
and receives pressure at its exposed face. No stress-optic effect,
interfacial slip, mechanical losses beyond mass damping or feedback
into diffusion are included. Reject unresolved free-face film poles,
coupled poles and the bare-support tail estimate for this case.

For film thickness d, constrained modulus C, shear modulus μ, density
ρ, damping γ and lateral wavenumber κ, define
D=μκ²+ρ(−Ω²+iγΩ), x=d√(D/C). At the support interface the compressive
traction is sech(x) times exposed pressure minus d D tanhc(x) times
the inward displacement. Thus both forced and thermally generated
support motion feed back through the same compliance. The `sheet`
approximation sets sech and tanhc to one and suppresses compression.
The finite model propagates displacement to every slice boundary.

The usual reflected paths still track the support interface. Subtract
twice the sum of `extensions_m` to track the exposed face. These signed
thickness changes are ordered from vacuum inward, in metres without
the reflection factor. `guided_coating` accepts optional `extension_m`
and `extension_peak_m` arrays [layer, site] in addition to any free
expansion. Both propagation thickness and entrance phase change.
Keep the input path at the support interface to avoid double counting.

[Trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226027945).
Run `python -I tests/guided_bond.py` and `python -I examples/guided_bond.py`.
Independent matrix exponentials check nine modes. Extending a homogeneous
support reproduces the exposed displacement. A vacuum spacer cancels the
two phase changes. At four synthetic drives both sidebands resolve on
refinement at 0.5% plus 1e−9. The sheet passes all eight at 1% plus
1e−9. Omitting loading passes 0/8 totals, 0/8 support and 8/8 coating
terms. Thin-film accuracy depends on lateral order and frequency.

在有等厚热分层的均质膜上加入上述机械参数，探针的热膨胀系数设为零，
支承仍可热膨胀。膜与支承完全粘结，均限制横向位移，压力施加在外面。
不含应力光学、界面滑移和力学对热的反馈。上式给出传到支承的压力及
位移反力，面近似保留面质量和剪切，忽略压缩。原光程对应支承面，减去
各层有符号厚度变化总和的两倍才是外表面光程。光学计算仍输入支承面
光程，厚度变化另计传播相位及前面位移。独立矩阵、同材延长及真空间隔
对消检验通过。四频双侧面近似全过，忽略加载时合量与支承各过 0/8，
膜项过 8/8。薄面近似不能外推到任意横向阶次或频率。

### Separating surface transfer from the remaining path error / 表面映射与剩余光程误差

`os_photonics.guided_trace.trace_modes` takes a conforming, nonoverlapping
triangulation in metres on the support front, its two lateral dimensions,
inclusive orders, and nodal action columns (W, N along +z, dimensionless
probe). Use active nodes only. The caller checks mesh coverage and
nonoverlap. The consistent surface mass solve M f = b reconstructs
piecewise linear densities reproducing the same action on any linear
finite element trace. They can change sign even for positive b. This
is a diagnostic representation. With `lumped=True`, divide by the
corresponding mass row sum to preserve positivity and total integral
instead. The residual M f − b is reported in both cases.

For a nonzero planar wavevector q, integrate f exp(iq·r) twice by parts
on each triangle. The first edge term uses the linear trace and the
second the constant gradient. Combine shared edges with opposite signs.
Evaluate linear edge moments by sinc and the order-one spherical Bessel
function. Average the real parts for both signs of the y wavenumber.
Use the mass integral at zero. Returned `moments` contain no modal
multiplicity factor. Very thin faces and extreme aspect ratios may
amplify cancellation.

`trace_budget` uses these moments on the uncoated guided support.
Provide the original pump rectangle and totals, positive and negative
probe rectangles, and discrete heat and force paths in metres. For the
bilinear path P and replacement changes δp, δr in pump and readout,
report P(δp,r), P(p,δr), P(δp,δr) and the residual between the discrete
path and the fully replaced continuous path. Arrays give heat, force and
sum. The lumped residual includes mismatched nodal action. Avoid placing
point sources at point receivers in the continuum comparison.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226095943).
Run `python -I tests/guided_trace.py` and
`PYTHONPATH="$PHYSICS" python examples/guided_trace.py` with the
read-only Physics root 3de26b4df32de5cc83061507dbe927d3f056a5c9.
Independent triangle quadrature checks both reconstructions. All six
drives resolve from 96 to 144 orders on the three receiving grids at
0.1% plus 1e−22 m. At 5% plus 1e−22 m, 12²×16 consistent pump,
readout and mixed contributions each pass 6/6 in every channel. Both
total errors and residuals pass only 1/6 heat, 3/6 force and 3/6 joint.
The reconstructed minimum heat flux is −1.69e7 W/m² at that grid. The
nonnegative alternative changes the nodal power by 0.0210 W in L1 and
its pump term passes 4/6 per channel. Neither replaces the load supplied
to Physics.

在支承正面无重叠三角网上给出节点功率、轴向力、探针权重。解一致面质量
矩阵得到能复现所有节点作用的分片线性密度，可局部为负，仅用于误差诊断。
按行和相除则保留非负性和总量，但会改变节点作用。两次分部积分把余弦矩
化为边积分，零阶由面质量积分给出。调用方核对覆盖范围和三角形无重叠。
连续裸支承响应按单换泵浦、单换读出、两者交叉及剩余项分拆。行和方案的
剩余项包含节点作用偏差。按上述命令复算，12²×16 一致重建三项各通道均
过 6/6，但总误差与剩余项热、力及合量分别仅过 1、3、3 项。最低热流密度
为负。非负替代的节点功率绝对偏差和达 0.0210 W，泵浦项各过 4/6。
两种诊断均未改变实际传给 Physics 的载荷。

### Interior coupling error / 体内耦合误差

Request `field_power_W` in front observation order from
`guided_modulation`. Each row's `fields` gives the forward temperature
rise (K) and mechanical adjoint (m/N) in whole-mesh node order, as
pairs of real and imaginary lists. The latter already includes the
reflected path factor two. This option adds one thermal solve per drive.

For the homogeneous bare support, `guided_interior.interior_fields`
evaluates continuous temperature and axial adjoint at the same nodes
using power and probe columns of the cosine moments. Each through-depth
factor is sinh(a(1−z/h))/(a cosh a) with dimensionless argument a
for diffusion or guided elasticity, including its static limit.
`interior_budget` takes these interpolants T,V and the discrete fields
T+δT,V+δV. Its force input spans the whole mesh, with zeros away from
loaded nodes. Reference and mapped paths each contain [heat, force]
in metres. Use identical mass damping, fixed rear, insulated and
shear-free sides, continuous time and consistent capacity for the
comparison below.

The thermal work B(T,V) integrates Eα T ∂zV/(1−2ν) exactly for the
linear tetrahedral interpolants. The frequency-domain pairing uses no
conjugation. After the surface mapping term, report the interpolation
difference against the mapped continuous paths, B(δT,V), B(T,δV) and
B(δT,δV). The adjoint term also includes force work against δV.
Each array gives heat, force and joint values. These diagnostic
increments depend on the chosen interpolants.

[Trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226175823).
Run `python -I tests/guided_interior.py` and
`PYTHONPATH="$PHYSICS" python examples/guided_interior.py` with the same
pin as above. The signed consistent trace is retained. Four drives
resolve at all three grids on 96 to 144 lateral orders. Forward thermal
work agrees with the discrete adjoint. At 12²×16, the heat mapping,
interpolation, temperature, adjoint and mixed increments pass 4,2,4,2,4
of four at 5% plus 1e−22 m. The total heat error passes none, force and
joint errors one each. The force and joint adjoint terms pass one each.

向 `guided_modulation` 传入观测顺序的节点功率，即可取全网格温升及机械
伴随场的实虚部。用连续余弦模态计算同一组节点值，逐四面体精确积分线性
温度和虚位移的耦合项，复振幅不取共轭。分别报告表面映射、双场插值、
仅换温度、仅换虚位移及交叉作用。轴向力按全网格顺序输入，虚位移项包含
力的虚功。保留一致面质量的有符号诊断。三个网格和四个频率均通过截断
变化核对，前向温度的热虚功与离散伴随一致。12²×16 时上述五个热分项
分别过 4、2、4、2、4 次，但总热误差 0/4，力与合量各 1/4。

### Continuous mechanical band / 连续机械模态带

`guided_band.continuous_band` takes real unnormalized surface cosine
moments (power, axial force and signed readout) for each selected
(i,j,k). Use the same lateral moments for modes sharing (i,j).
The axial shape is cos(Bz/h) with B=(k+1/2)π. Readout excludes the
factor two. The API returns modal mass, natural frequency, complex
denominator, equivalent thermal force and both reflected paths.
For the diffusion argument a used above, the overlap of the axial
temperature shape with sin(Bz/h) on normalized depth is
(B tanhc(a) − (−1)^k sech(a))/(a²+B²). This follows by integrating
the difference of their second derivative equations. Multiply by
−B times the thermoelastic coefficient, support thermal resistance
per area and the power moment for the generalized thermal load.

`guided_band.replace_band` takes this result plus the four mesh inputs
of `refine_subspace`. Match the physical load, readout and complete
mode cluster, including all degeneracies. Supply a minimum principal
cosine to check landmark overlap. Subtract the discrete band from
each complete response before extrapolating the residual with
(16,−4,−4,1)/9 weights. Return analytical band alone, band plus fine
residual and band plus extrapolated residual. This is a homogeneous
support study. Neither band completeness nor residual convergence
follows from overlap alone.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226247278).
Run `python -I tests/guided_band.py` and
`PYTHONPATH="$PHYSICS" python examples/guided_band.py` with the same
Physics checkout. Independent quadrature checks axial heating and an
analytic pressure tail checks static mass normalization. On both sets
of seven drives the raw solution, analytical band alone and replacement
with the fine residual each pass 0/7 jointly against the 256-order
reference including its tail at 5% plus 1e−22 m. Replacement with the
extrapolated residual passes 7/7 on each. At 1.75 F0 its heat error
is (−1.764+2.184i)e−14 m. The earlier projected operator method
still misses that case and passes the seven additional drives.

按每个模态的横向余弦矩输入功率、轴向力和有符号探针，探针不含反射
倍数。上式给出温度与轴向正弦的重叠积分，返回广义热力和两项光程。
选择完整简并簇，核对相同载荷和读出，在四个网格上分别扣除对应离散
模态带，仅对余项分轴外推，再加回解析带。主角余弦用于核对选带，不能
证明外推可信。按上述命令可核对独立深度积分和静力尾项。原组与留出组
各七频，原始、仅解析带、加回最细离散余项均联合过 0/7，加回外推余项
两组各过 7/7。原算子投影的 1.75 F0 热失败保留。

### Positive action-preserving examples / 非负且保持节点作用的构造

Use `guided_positive.positive_trace` on one nonnegative nodal column at
a time. Keep the two probe weights separate until taking a difference.
A nonzero area density inside a triangle gives positive action at all
three vertices. Reject any positive node with no fully active incident
face. Split each node's action between eligible faces in proportion to
area. Normalize each local triple to barycentric weights b. On a face
with unit barycentric vertices eᵢ, use the three vertices b+s(eᵢ−1/3)
with s=3 min(b) times `fraction` in (0,1]. The resulting uniform patch
stays inside the face. Its centroid b and local total reproduce all
three actions. Very small patches can have extreme densities or fail
the area check. These are examples under the linear tests, with no
peak-density constraint or unique reconstruction implied.

`positive_moments` integrates each patch by using the largest projected
phase span for the first integration. At spans below 1e−4 rad the
centroid and phase variance give a second-order expansion. Combine
both signs of the y frequency to recover cosine products. Pass the
resulting columns to `trace_budget`.

[Trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226315544).
Run `python -I tests/guided_positive.py` and
`PYTHONPATH="$PHYSICS" python examples/guided_positive.py`. The same
loads are transferred to Physics throughout. At 12²×16 the full-size
construction resolves six of six at 96 to 144 orders. Its individual
pump, probe and interaction terms pass all six in each channel. The
half-size version resolves six heat and five force and joint cases.
Among mutually resolved cases the largest joint path spread is 3.20e−12 m
despite identical nodal actions. At 4²×16 only one joint spread resolves.
The original failed path comparisons stand.

对各非负节点作用分别调用。把每个节点的作用按全正相邻三角形面积分配，
以各面三项归一值为重心，按上式缩放相似三角形并施加均匀密度，可保持
节点作用、总量和一阶矩。孤立正节点不能用这种面密度表示。两探针先分别
重建再相减。没有密度峰值先验，所得仅是相容分布示例。按上述命令核对
独立积分与映射。12²×16 两种尺寸共同可分辨的五个合量中，最大差异
3.20e−12 m。4²×16 仅一个合量差异可分辨。保留过去的光程失败记录。

### Bounds from nodal actions alone / 仅凭节点作用的范围

`guided_envelope.load_bounds` accepts real rows of response coefficients
in m/W for specified lateral cosine pairs, a conforming mesh and known
nonnegative nodal powers. It bounds each linear response over arbitrary
nonnegative power measures, including atoms on edges or vertices.
This supports a fixed probe and a known pressure per watt. Bounding
each quadrature separately gives a box whose corners need not be
attainable. Pass a combined response row to preserve cancellations
between pressure and temperature channels.

Subdivide each face into a regular triangular lattice of order N.
Any power measure can be moved to these sites with barycentric weights
inside each small triangle, preserving all original linear tests. For
a real response row with coefficients c and wavevectors k, the Hessian
norm is bounded by Σ |c| |k|² via the cosine product identity. For
maximum original face diameter D, the barycentric mean squared distance
is at most D²/(3N²). Taylor's theorem therefore adds a per-watt margin
of Σ |c| |k|² D²/(6N²) to either grid extreme. Linear programming gives
the grid witnesses. The outer limits use dual values corrected by the
smallest reduced cost at unit total power, then rescaled to watts.
These are floating-point bounds with a spatial interpolation allowance,
excluding measurement, numerical arithmetic and omitted-mode errors.

[Trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226378610).
Run `python -I tests/guided_envelope.py` and
`PYTHONPATH="$PHYSICS" python examples/guided_envelope.py`. A concave
edge cosine checks both Jensen and chord bounds. The original rectangle
and both positive constructions lie inside the seven-mode boxes. For
N=16 the 5% plus 1e−22 m diagonal budget passes 0/4, 2/4 and 3/4 on
4², 8² and 12² transfer grids respectively in each channel. At 3.07 F0
the 12² joint diagonal is 7.02e−13 m against a budget of 5.18e−13 m.
Even the grid extrema span a box of diagonal 6.74e−13 m.

在保形接收三角网格上指定非负节点功率和横向余弦响应的实系数。允许任意
非负功率测度，包括边和节点上的集中载荷。每个小三角形内按重心分配到格点，
保持原线性作用。按上式用曲率与最大边长限制插值余项，线性规划给出离散
端点及对偶修正后的外包。复场盒角点未必可达。热力合量先相加再求界。
按上述命令复算，七模态内三种已知分布均被覆盖。单边十六等分时三组网格
各通道的盒对角预算分别过 0、2、3 次，共四频。12² 在 3.07 F0 仍失败。
范围未计带外贡献、测量误差及浮点舍入误差。

### Peak density prior and full spectrum / 峰值先验与全谱范围

`guided_density.density_range` uses the original nonnegative nodal
power actions, two known probe rectangles, a prescribed constant
`force_N_W` and an independent upper bound `peak_W_m2` on absorbed
power density. Require a conforming tiling of the front with no gaps
or overlaps. The uniform guided support has no covering layer. The
response includes all axial modes via the continuous transfer function.
Outputs are complex centers and real disk radii in m, in heat, force,
joint order. A bound is conditional on a feasible density. The function
checks a necessary energy inequality, which cannot prove existence.

For flux p of total P at most B per area, the squared L² norm is at
most PB. The consistent trace f is its orthogonal projection onto
continuous piecewise linear functions. For each finite cosine response
kernel w and its nodal interpolant Iw, the center is the work of f
against w. The difference is bounded by
√(PB−∫f²) times ‖w−Iw‖₂. Integrate all products by the surface mass
matrix, the triangular cosine integrals and cosine orthogonality.
Build the joint kernel before taking the norm.

Parseval bounds the remaining raw power moments squared with modal
multiplicity by area times PB minus P². For the normalized difference
of probe densities, subtract retained energy from area times its
squared L² norm, including rectangle overlap. Multiply the geometric
mean of these two bounds by the largest omitted transfer estimate.
For the first omitted dimensionless lateral wavenumber a and decay
ratio β from the rectangular tail calculation, the compliance factor
is at most 1/(βa tanh(βa)). The thermal overlap is at most
4/[(1+β)a²(1−exp(−2a))(1−exp(−2βa))] from integrating the two decaying
profiles. Nonpositive decay margin gives `unresolved`. The sum of
the mapping and omitted radii excludes roundoff and model mismatch.

[Trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226444371).
Run `python -I tests/guided_density.py` and
`PYTHONPATH="$PHYSICS" python examples/guided_density.py`. All
rectangular controls including their reference tails lie within the
bounds. Neither previous positive reconstruction meets either density
cap. At 96 orders and the true rectangular peak, the 5% plus 1e−22 m
diameter gate passes 0/4, 0/4 and 2/4 for heat and 0/4, 1/4 and 2/4
for force and joint at 4², 8² and 12². With twice the peak, even
12² gives only 0/4 heat and 1/4 force and joint. These cases use
new assumptions and leave the finite-band study unchanged.

已知节点功率、固定双矩形读出和力功率比，另行给出热流密度上限。要求接收面
无缝、无重叠。全谱裸支承计算以一致面质量重建为正交投影，用峰值和总功率
限制未投影热流的平方积分，用截断核减去线性插值的范数限制映射误差。再按
帕塞瓦尔关系限制遗漏模态，叠加两项半径。未证明给定峰值一定可行。原矩形
含参考尾界均被覆盖，前述两种正重建均超过两档峰值。96 阶、12² 时，真实
峰值下三个通道直径各过 2/4，放宽一倍后热过 0/4、力和合量过 1/4。

### Temperature-dependent pump absorption / 温度相关的泵浦吸收

For a fixed-thickness absorbing film on the full front, use
`guided_feedback.pump_jacobian` with one temperature per equal
thickness cell in order from vacuum toward the support. The normal s pump has one
incident wave, real substrate index and linear index slopes dn_dK,
dk_dK over valid_K. Forward propagation exp(iknd) uses positive
extinction. Differentiate every interface, propagation and normal flux
with respect to every cell temperature. The result is an absorption
vector A and its dense Jacobian J in K⁻¹. Cancellation in the flux
difference limits very weak absorption.

`thermal_matrix` applies unit absorbed watts in each cell of the full
area. The support rear is at the bath. Use its temperature matrix G,
top-face row and transmitted heat fractions. `operating_point` iterates
T=bath+G(0) P A(T) from the bath at incident DC watts P. It reports
the fixed-point residual and distinguishes an iterate outside the
allowed interval from an out-of-range steady top temperature. A
`local` result requires the spectral radius of P G(0)|J| below one.
Positive diffusion impulse responses bound every transfer magnitude
in the closed right half-plane by its DC value. The nonnegative
matrix condition suffices for local linear feedback stability. Failure
of this sufficient condition leaves stability unresolved. This does
not prove global uniqueness or nonlinear stability for finite drives.

At that operating point `harmonic` solves
(I−P J G(Ω)) q = A δP for the complex absorbed power vector. Use its
temperature and support OPD with `guided_coating`. Check all-depth
temperature coverage and peak size independently. No pressure,
moving pump interfaces, strain-dependent index or lateral modulation
is included here.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226534445).
Run `python -I tests/guided_feedback.py` and
`python -I examples/guided_feedback.py`. Independent filmports losses
and centered temperature differences check A and J. Small DC power
perturbations check the zero-frequency limit. For synthetic 40, 200
and 600 mW pumps with 1% modulation, 32-cell DC surface temperatures
are 300.710, 304.052 and 317.911 K. The loop bounds are 0.0383, 0.192
and 0.573. All eight sidebands resolve per power under 16 to 32 cell
refinement at 0.5% plus 1e−11. At 1% plus 1e−11 the eight-cell model
passes all, suppressing J after the DC solve passes 6/8, 0/8 and 0/8,
and freezing absorption at the bath passes none.

全表面均匀泵浦，固定膜厚的等厚分层各自按平均温度更新复折射率。逐界面
和传播因子求导得到各层吸收及所有交叉导数。直流从浴温迭代，检查温度
残差、表面温度和上述非负矩阵谱半径。扩散脉冲响应非负，直流传递可限制
右半平面的频率响应模。小于一是局部线性稳定的充分条件，未通过只记未决。
按上式联立求解调制热功率，再传给探针。独立核对温区和小信号条件，不含
压力、泵浦界面运动及横向变化。用上述命令核对独立分层损耗、温度导数
和零频斜率。三档功率各八个侧带均可分辨，仅保留直流反馈各过 6、0、0 次，
冻结在浴温的吸收全部失败。未证明非线性全局唯一性。

### Finite modulation / 有限幅度调制

`guided_periodic.periodic` iterates the full-face fixed-thickness model
in the preceding section on a periodic phase grid. At each phase a
transmitted-wave transfer calculation gives nonlinear absorption. This
requires moderate attenuation. Propagate the retained Fourier orders
through the linear thermal matrices, then repeat until the maximum
sampled cell temperature change meets tolerance. Returned power and
temperature rise arrays start at DC, with complex coefficients of
exp(+imΩt) for positive orders. Double each nonzero coefficient for the
real-signal peak phasor. Probe field arrays start at order one with
positive and negative signs reported independently, without doubling.

The peak checks use the DC plus or minus twice the sum of retained
harmonic magnitudes for each cell average and the outer surface.
They exclude unmodeled harmonics and variation within a cell.
`omitted_power_max_W` reports the largest discarded sampled coefficient.
Check phase and order refinement separately from the fixed-point
residual. This method does not establish nonlinear stability.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226612492).
Run `python -I tests/guided_periodic.py` and `python examples/guided_periodic.py`.
Independent filmports comparisons and a decoupled sinusoidal pump check
the calculation. At 200 mW all twelve first and twelve second sidebands
resolve between orders 6 and 12 with 32 and 64 phases. At 600 mW, 20%
modulation at 0.1 F0 and both 60% cases leave the allowed range during
iteration. Those cases remain unresolved. For all resolved points the
linear fundamental passes at 1% plus 1e−11. At 200 mW, 60%, 0.1 F0 the
positive second sideband magnitude is 6.38e−7.

在周期相位网格上迭代非线性泵浦吸收与逐频线性热矩阵。温升和功率从直流
开始，实信号的正阶系数乘二才是峰值相量。探针复场正负侧带分别从一阶
开始，不乘二。温限核对截断级数的各层均值和外表面，不含层内变化和
遗漏频率。200 mW 下基波与二次项各十二项均分辨。600 mW、20% 的
0.1 F0 及 60% 的两个频率迭代离开材料区间，均保留未决。分辨点的一阶
近似均通过基波预算。未证明非线性稳定性。

### Continuous film range / 膜内连续温区

Pass the periodic result's `power_W` to `guided_range.film_range` with
the same thermal model, bath and frequency. For a prescribed series this
covers all film depths and phases. The symmetric heat operator lets a
unit sheet at the observation depth replace the observer, integrated
over each uniform source cell. A positive impulse response bounds each
temperature coefficient by the top DC temperature rise due to absolute
cell powers. Apply the heat equation to bound depth curvature by
(C Σ |mΩ T_m| + Σ |q_m|)/k, with volumetric generation q and both
frequency signs. Use Σ m² |T_m| at depth nodes for phase curvature.
For each coordinate the linear interpolation error is at most the
curvature bound times step squared divided by eight. Add the two errors
since interpolation uses convex weights and subdivisions respect all
source boundaries. A sample beyond the valid range gives `outside`,
a contained envelope gives `inside`, otherwise `unresolved`. These
bounds exclude rounding, missing harmonics and model errors.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226842315).
After installation with NumPy and SciPy run `python -I tests/guided_range.py`
and `python examples/guided_range.py`. The DC parabola and independent
forced transfer matrices check the kernel. All nine computed synthetic
12th-order sources stay within 300–320 K. Maximum interpolation margins
are 0.004216 K and 0.000264 K at 1 and 4 subdivisions with 64 and
256 phases respectively. Three 600 mW cases remain unresolved.

将周期解的各层功率系数传入上述函数，沿用相同热模型、浴温和频率。
以热互易的薄片积分求节点温升，以各阶功率绝对值的直流表面响应约束
温升模，再按热方程约束每层内的深度二阶导数。节点相位二阶导数由
傅里叶系数直接约束。两个方向分别取二阶导数界乘步长平方除八再相加。
采样越限、包络全在温区内、其余未决分别报告。只覆盖给定谐波，不含
舍入、遗漏频率和模型误差。九组合成截断热源全在温区内，粗细两档
最大余量分别为 0.004216、0.000264 K。600 mW 三项仍未决。

### Prescribed heat replay / 同功率深度替换

`guided_replay.replay` takes the same Fourier powers as `film_range`
and the support and fixed-thickness probe settings of `periodic`.
It first checks nonnegative cell powers with phase interpolation
allowances and the continuous temperature range. It then evaluates
normal-incidence reflection from vacuum with cell mean temperatures.
Multiply `reflection` by `motion` (the phase factor from reflected
support OPD) to recover `field`. Arrays sample one period starting at
zero. Use a forward-normalized FFT for signed complex sidebands.
This is a prescribed source calculation without pump re-equilibration.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226898741).
Run `python -I tests/guided_replay.py` and `python examples/guided_replay.py`.
An independent filmports comparison checks both unequal-temperature
cells. In nine computed synthetic cases redistribute every harmonic
while preserving its complex sum. For uniform, reversed and fixed DC
shares respectively, all 18 first sidebands meet 1% plus 1e−11 and
16, 11, 14 of 18 second sidebands do. All resolve between 64 and 256
phases at 0.5% plus 1e−11. Three 600 mW cases remain unresolved.

保持各阶吸热复系数总和，检查连续相位各层功率非负及膜内温区，然后以
层均温求真空正入射反射，乘支承反射光程的相因子。不给泵浦重新配平。
九组合成解均匀、倒序、冻结直流份额三种替换，基波各过 18/18，二次项
分别过 16、11、14 项，门槛为 1% 加 1e−11，64、256 相位加密均满足
0.5% 加 1e−11。示例另报折射率、支承运动和交叉贡献。600 mW 三项未决。

### Periodic residual / 周期反馈余量

`guided_residual.feedback_bound` compares the given thermal response
T of a finite power series q with the continuous-phase pump law P(T)
in the same full-face cell model. Include all Fourier orders of the
new power implicitly. Over each phase interval of half-width h, bound
the defect by its center magnitude plus h times a bound on
|I′ A + I J T′ − q′|. I is incident power, A the vector of absorbed
shares and J its temperature Jacobian. Temperature and power derivative
ranges use Fourier second derivatives. Complex disks propagated through
the transfer matrices enclose A and J, including the trial temperature
radius r in each cell. The whole film envelope expanded by r must be
inside the pump's temperature range.

Positive thermal convolution maps componentwise power bounds to an
all-depth bound via the DC surface response. Apply it to the residual
and to suprema of the absolute row sums of I J to obtain b and g.
When g < 1 and b ≤ (1−g)r the periodic heat map contracts the closed
sup-norm ball into itself. The unique periodic solution in that ball
differs from T by at most b/(1−g) K. This excludes floating-point error,
transient stability, layer discretization and mechanical readout errors.
Failure to establish the inequalities leaves the result unresolved.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226946547).
Run `python -I tests/guided_residual.py` and `python examples/guided_residual.py`.
Independent scattering derivatives, phase refinement and a frozen DC
solution check the bounds. With r = 0.01 K, 128 intervals resolve seven
of nine computed synthetic cases. The 200 mW 60% low frequency and
600 mW 20% high frequency cases exceed the residual budget. At 1024
intervals all nine resolve, maximum g = 0.66550 and error bound 0.000905 K.
The three previously unresolved 600 mW cases remain so.

以给定功率截断级数产生的温度为中心，在半径 r 内用复圆盘包络传播矩阵和
吸收雅可比。各相位段以中心功率残差加半步长乘导数界，覆盖未截断的泵浦
反馈。正热核的直流表面响应把残差和雅可比行和分别转为温度残差界 b 与
增益界 g。全膜温区含半径余量合法、g 小于一且 b 不超过 (1−g)r 时，
球内周期解唯一，温差不超过 b/(1−g)。不含舍入、瞬态稳定性、深度离散
及机械读出误差。合成算例 r 为 0.01 K，128 和 1024 段分别通过 7/9 和
9/9，细分最大温差界为 0.000905 K，原 600 mW 三项仍未决。

### Complex sideband bounds / 复侧带误差界

`guided_sideband_bound.sideband_bound` combines the two preceding
calculations. Use positive mass damping and signed integer orders.
Let ε be the local temperature bound. A disk Jacobian over the real
cycle enlarged by ε bounds the reflection change by ε times its
absolute row sum. The periodic power change in each cell is bounded by
its defect plus ε times the pump derivative row sum. Parseval then
bounds RMS path error by the sum of those cell bounds times their
maximum absolute path responses. Multiply by the vacuum wavenumber
for a field coefficient bound since the probe is passive and
|exp(ix)−exp(iy)| ≤ |x−y| on real phases.

For harmonics above the supplied band, the film passes at most unit
flux magnitude to the support. Indeed |cosh((1+i)t)| increases for t ≥ 0,
and the contact plus support impedance has argument in [−π/2,0]
while the film input admittance has argument in [0,π/2]. Both sector
claims follow by multiplying diffusion by conjugate temperature and
integrating by parts. Thus |1+ZY| ≥ 1 in the sheet flux formula.
For support arguments a,b as above, integrate the thermal overlap
using |sinh(as)| ≤ cosh(Re(a)s) and |cosh(a)| ≥ sinh(Re(a)).
The result is bounded by coth(Re b)/(|a| Re a). Re b increases with
frequency since its square is proportional to the squared damping
divided by 1+sqrt(1+(damping/ω)²). Evaluate at the first omitted order.

For phase strip half-width u, the real temperature series continued
to complex phase stays within 2 Σ |T_m| cosh(mu) of DC, summing positive
orders. The imaginary path magnitude uses sinh instead. Enclose the
analytic reflection by disk transfer, requiring invertible denominators.
For resulting field bound M the N-sample alias error at order k is
at most 2M exp(−(N−|k|)u)/(1−exp(−Nu)) by contour shift and geometric
summation. This extension is a mathematical bound on sampling error.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227030850).
Run `python -I tests/guided_sideband_bound.py` and
`python examples/guided_sideband_bound.py`. At 256 and 512 samples
with u = 0.1, alias bounds meet 1% plus 1e−11 for both orders, 18/18
each. Index, motion and total bounds each meet it for 18/18 first and
0/18 second sidebands. This leaves second orders unresolved even where
two sampled solutions agree. Three 600 mW cases still lack a local
solution here. Excludes rounding, spatial errors and material uncertainty.

温度界乘探针反射导数行和给出热光误差，功率误差经 Parseval 与全频有阻尼
支承响应上界得到运动项。由复相位条带上的解析场模界及几何级数约束混叠。
合成算例在 256、512 点各阶混叠均通过 18/18，热光、运动、总界各自对
一阶通过 18/18、二阶 0/18。此处二阶未决，600 mW 原三项未决。不含
舍入、空间误差和材料不确定度。

### Spectral pump defect / 频谱泵浦残差

Set `pump_strip` in either bound function to a positive phase half-width
u to replace the local derivative **defect** estimate. Retain the
interval derivative test for feedback gain. Continue conjugated fields
as f*(z) = conjugate(f(conjugate(z))) and real flux as (EH* + E*H)/2.
Disks about DC have conjugate centers and equal radii for these two
terms, so taking the real center and keeping the whole radius encloses
the complex continuation. Failure to exclude a zero in the incident
flux denominator leaves the test unresolved.

With extended layer power bounded by M, add the absolute sum of the
N-sample defect DFT to 4M exp(−ceil(N/2)u)/(1−exp(−u)). This counts
the omitted positive and negative frequencies twice, once for the
true tail and once for aliasing. The prescribed source has degree
strictly below N/2. No extrapolated optical data are required.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227085130).
Run `python examples/guided_sideband_bound.py --pump-strip` with
the same installed tests. At u = 0.1, N = 512 and 1024 with 512 probe
samples, each bound meets the same gate on 18/18 first and 18/18 second
sidebands. The earlier 0/18 second-order result applies to the original
estimate. As before, these are model bounds excluding floating-point
and spatial errors. Three 600 mW drives remain unresolved.

以解析共轭反射延拓实通量，泵浦功率误差取残差离散傅里叶系数绝对和，
加两倍双侧遗漏尾界，分别覆盖遗漏本身和混叠。回路增益仍按相位区间
约束。半宽 0.1、泵浦 512 和 1024 点、探针 512 点，各项界一二阶均
通过 18/18。原方法二阶 0/18、600 mW 三项未决保留。仍不含浮点和空间误差。

### Nonlinear depth refinement / 非线性深度加密

`guided_split.split_power` divides each pump cell into equal children
at the parent temperature. Supply absolute temperature coefficients
including the bath in DC. Normalize the children’s optical dissipation
at each phase to the given parent watts and transform back to the
original band. Check the returned maximum parent defect in watts.
The largest discarded sampled coefficient does not bound aliasing.
Use `replay` to recheck the retained power and continuous temperature.
The split itself has no feedback update.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227131822).
Run `python -I tests/guided_split.py` and `python examples/guided_split.py`.
From 4 to 8 to 16 to 32 cells, first read the uniformly divided power
on the finer grid, then apply the optical split, finally re-solve
the nonlinear feedback. These ordered complex differences telescope.
The 200 mW 60% cases at 0.1 and 1.75 F0 and the 600 mW 20% case at
1.75 F0 give 12/12 signed first and second orders resolved at 16
versus 32 cells (0.5% plus 1e−11), and 12/12 within 1% plus 1e−11
at both 4 and 8 versus 32 cells. Peak parent imbalance is below
1.83e−18 W. This tests discrete depth refinement only.

输入含浴温的绝对温度级数，固定母层均温，用细分层光学耗散逐相分配
母层功率，再截回原频带。需另核非负与温区。示例依次替换细层读出、
吸热深度、非线性反馈，三项复差闭合。三个合成激励的双侧一二阶，
16 与 32 层对照 12/12 分辨，4、8 层分别对 32 层均过 12/12，最大
母层功率偏差低于 1.83e−18 W。加密结果不保证连续空间误差。

### Continuous source moments / 连续吸热深度矩

`guided_continuous.continuous_depth` takes synthetic or calibrated
complex cell-mean temperature rises (K, peak phasors), measured from
the exposed side inward. Use the same nonnegative density on normalized
depth [0,1] at every frequency, of unit integral and known upper bound.
This full-face uniform film has no force channel. The DC bias must
support the proposed modulation. Use NumPy and SciPy.

By reciprocity the sheet kernel for a given cell is the temperature
from a uniform source in that cell. Bound its curvature as for the
continuous film range and partition at every interface. For a segment
of capacity c integrate the density against the left and right linear
interpolation weights, obtaining L and R. For mass m=L+R the minimum
of either integral is m²/(2c) by filling next to its zero first.
The LP uses tangents λm−cλ²/2 at equal λ from 0 to 1. The left and
right half segments remain separate at their common face. Thus mass
and mean depth are exact linear functionals, while data allowances
include the maximum interpolation error. `outer` encloses the feasible
values without claiming existence. `incompatible` uses the dual
separation test, subject to numerical precision.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227183711).
Run `python -I tests/guided_continuous.py` and `python examples/guided_continuous.py`.
At 10 µK componentwise allowances the outer-half width meets 0.1 for
0, 2 and 4 of four profiles on 8, 16 and 32 segments. Mean depth meets
0.05 on all. At 1 mK neither width passes. All intervals cover the
known moments. The older finite-patch endpoint failures remain open.

全口径均质膜，沿深度的归一化非负密度各频共用，给定密度上限，以复温升
峰值作输入。热互易与曲率界控制薄片核插值误差。每段用左右线性基函数
的积分表达质量和深度矩，容量 c、质量 m 时两端积分均不低于 m²/(2c)，
用切线给出外包。外包不表明可行。10 µK 分量容差下，8、16、32 段
外半份额宽度通过 0、2、4 项，平均深度各过四项。1 mK 下两项均无通过。
与原有限光斑深度反演的端点失败分列。

### Inner depth witnesses / 可行深度见证

`guided_continuous.depth_witnesses` restricts the density to equal
piecewise constant cells. It builds columns by interchanging source
and observation via thermal reciprocity, reserves part of the error
budget for replay and recomputes each candidate in the forward direction.
Check the returned fractions and maximum component error. An inner pair
establishes an attainable separation, while a missing pair is unresolved.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227247756).
Use the same continuous test and example above. A 0.1% reserve yields
all 96 endpoints. At 1 mK, all twelve profile and grid combinations
admit pairs differing by more than 0.1 in outer-half share and other
pairs differing by more than 0.05 in mean depth. Minimum witnessed
widths are 0.1628 and 0.0736 respectively, rounded down. Averaging
or sampling the same two frequencies more finely in depth in the
inverse solver alone cannot distinguish these pairs.

在等宽分段常值子族上互换源与读出构建列，预算预留 0.1%，正向逐点复算
全部 96 个端点。1 mK 下十二组的外半份额与平均深度分别有可行反例，
间隔至少为 0.1628 和 0.0736。未找到见证仅记未决，不据此判空集。

### Frequency-independent obstruction / 全频不可区分例

`guided_ambiguity.pair_bound` tests two equal-power density profiles
under a fixed set of equal-width cell thermometers. Their steady
temperature difference U vanishes in the support and has zero jump
at the contact since the difference in total power is zero. Integrate
the piecewise quadratic film profile from the rear. For positive heat
capacity C, let A be diffusion with the insulated front, fixed rear
temperature and passive contact. The spatial energy form is symmetric
and nonnegative, including squared contact jump divided by resistance
(or continuity at zero resistance). The harmonic difference is
(A+iωC)⁻¹ A U. In the capacity norm each spectral component of
C⁻¹ᐟ² A C⁻¹ᐟ² is multiplied by λ/(λ+iω), of magnitude at most one.
Cauchy-Schwarz therefore bounds each cell mean difference by
sqrt(n ∫₀¹ |U|² dx) for n cells in a constant-capacity film.
If this is at most twice the component error, both profiles agree
with their midpoint data at every frequency. A larger bound leaves
the test unresolved. This is a worst-case ambiguity, independent of
the previous synthetic observations.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227297941).
Run `python -I tests/guided_ambiguity.py` and `python examples/guided_ambiguity.py`.
For eight cells and 1 mK errors, opposite redistributions around uniform
heating give an outer-half gap 0.105 with ≤1.129 mK difference and
a separate depth gap 0.0512 with ≤1.932 mK difference. Direct volume
checks at DC and 37 frequencies from 1 Hz to 1 GHz give sampled peaks
0.594 and 1.344 mK. The frequency span is a mathematical test of the
synthetic diffusion model. Physical material dispersion is excluded.

同功率两源的稳态温差在支承内为零，在膜内分段二次。热容范数下频率响应
相对直流的各谱分量模不超过一，故 n 层任一层均温差不超过归一化膜深度
上直流温差均方根乘 √n。八层、1 mK 分量容差下，外半份额差 0.105、
深度差 0.0512 的两对热源，其全频温差界分别为 1.129、1.932 mK，
均与各自中点观测相容。只说明此合成模型下的最坏情形，未假定实物材料
在全频段均无色散。

### Installed cycle comparison / 安装版周期回传

Install with NumPy, then run from any directory. Keep the input beside
the result for reproducibility.

```sh
python -I -m os_photonics.guided_cycle --example > cycle.json
python -I -m os_photonics.guided_cycle < cycle.json > comparison.json
```

Edit the synthetic source label and materials together. `incident_W` is
DC power, `peak_W` the cosine amplitude at `frequency_Hz`. Both beams
enter from vacuum at normal incidence. `solve` sets the retained order
and iteration phases. `bound` sets the pump phase partition, temperature
radius in K, depth subdivisions, probe sample count, analytic strip
half-widths in radians and signed orders. Keep the same fixed thickness
and temperature range in both optical models. Use positive mass damping.

The grid count doubles on the second solve. Each field pair is real and
imaginary reflected electric amplitude relative to incident amplitude.
For each signed order the absolute difference interval includes both
periodic error bounds. The threshold interval uses the fine magnitude
with its error, multiplied by `relative` then shifted by `absolute`.
Separated intervals give `within` or `different`, overlap is unresolved.
Any separated failure makes the comparison different. A missing local
bound stops the comparison with a diagnostic grid record. This excludes
roundoff, material uncertainties and continuum spatial error.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227338312).
Run `python -I tests/guided_cycle.py` from the checkout. The installed
subprocess runs elsewhere. All four signed orders meet 1% plus 1e−11
on 4 versus 8 cells and exceed 0.01% plus 1e−11 with identical fields.
The 600 mW, 60% case remains unresolved without a sideband comparison.

在仓外运行上述命令，保留输入与结果。真空正入射，输入直流与余弦峰值
功率，输出复反射场实虚部。两次求解膜层网格数加倍，差值区间含两端周期
误差，门槛含细网格幅值误差。区间重叠记未决。四个复阶在 4、8 层对照中
均满足 1% 加 1e−11，均未满足 0.01% 加 1e−11。600 mW、60% 保留未决，
不输出侧带比较。此项不含浮点、材料及连续空间误差。

### Periodic support exchange / 周期支承交换

`replay` returns `support_W` in the same DC and complex harmonic
convention as input power. Subtract film storage i m Ω C times
volume-integrated temperature from absorbed watts to recover this
interface flux integral. Transfer a positive unit shape in the bench
frame, then scale its linear support responses locally by these complex
coefficients. `motion_bands` accepts the resulting reflected OPD series
in metres. Its `change` uses expm1 to retain small motion increments
relative to zero path. Keep the optical temperature calculation fixed
when testing only the support replacement.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227386522).
Run `python -I tests/guided_replay.py` and
`PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PHYSICS" python examples/guided_periodic_bridge.py`
with read-only OS Physics 04d7ae0e2aff75b1bdc44a3e0a9fa0701ca58a95.
At 200 mW and 60% modulation, 0.5 and 1.75 F0, consistent mass
4×4 supports at 8, 16, 32 depths give the following synthetic counts.
OPD uses DC and orders 1,2 at 5% plus 1e−20 m. Fields use both signed
orders at 1% plus 1e−11. The 0.5 F0 drive puts the second order at
the undamped axial fundamental.

| Drive / 驱动 | OPD / 6 | Motion change / 8 | Total / 8 |
| --- | --- | --- | --- |
| Transmitted / 膜底通量 | 4,6,6 | 4,6,8 | 8,8,8 |
| Absorbed / 吸收总量 | 4,5,5 | 0,0,0 | 6,8,8 |

用正的单位热源形状交换，在光子端乘复热通量系数。吸收总量扣除膜内储热
即得膜底通量。固定膜温只替换支承反射光程，另报相对零光程的运动增量。
总场通过时仍可能漏掉运动误差。上述比较未回传有限元温度给泵浦。

### Thermal support feedback / 支承温度回传

`guided_feedback.port_matrix` accepts bare `support_K_W` for uniform
illumination, excluding the contact. For original film-to-support flux
fractions f and added area impedance ΔZ, the interface temperature
perturbation per input flux is ΔZ f/(1+ΔZ Y). Here Y is the insulated
film admittance in series with the original contact and support. By
reciprocity the temperature matrix correction is this row times the
column f divided by area, without conjugation. Apply the same update
to the surface using a surface sheet.

Pass `support_port` to `guided_periodic.periodic` with arrays
`frequency_Hz`, `impedance_K_W`, `opd_m_W` from DC through each
retained order. Use the same bare DC thermal resistance as the analytic
support. Supply a passive diffusive impedance with nonnegative real
part and nonpositive imaginary part, plus reflected support OPD per
transmitted watt. The port replaces the analytic path factors. The
sampled port supplies no continuous-frequency tail or stability test.
The separate analytic support bounds do not apply to this replacement.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227429495).
Run `python -I tests/guided_port.py` and, with the read-only Physics
revision and environment above, `python examples/guided_port.py`.
Changing support conductivity and capacity directly checks the update.
For the previous two drives and three meshes, DC and first two impedance
orders meet 5% plus 1e−10 K/W in 5,6,6 of six. Coupled motion increments
meet the earlier limits in 4,6,8 of eight. Coupled totals meet them in
2,6,8 of eight, versus 8,8,8 when replacing motion only. Comparing the
latter directly to the coupled result gives 8,8,8 for increments and
2,6,8 for totals. The surface is reduced to one mean thermal port.

将支承裸面复热阻和反射光程响应同时传回，按直流至各阶输入。
热阻不含接触项，直流热阻与初始模型一致。仅有频点数据时不套用
解析支承的全频界。前述两激励三网格，热阻过 5、6、6 项，回传后
运动增量过 4、6、8 项，总场过 2、6、8 项。只替换运动时总场均过
八项。此处支承面仅保留一个均温端口。

### Thermal port consistency / 跨频热端口一致性

Use `guided_spectrum.thermal_spectrum` with NumPy and SciPy for
collocated heating and temperature averaging with the same shape.
For symmetric passive diffusion the modal weights are nonnegative
squared overlaps divided by stiffness. Thus Z/Zdc is a probability
mixture of 1/(1+iωτ) with positive relaxation times τ. This does
not hold in general for distinct source and sensor shapes or for OPD.

Set x = ω₀τ/(1+ω₀τ), r = ω/ω₀ where ω₀ comes from `scale_Hz`.
The complex response becomes (1−x)/(1−x+irx). Its second derivative
has modulus 2r hypot(1,r)/|1−x+irx|³. The maximum on each segment
times squared width over eight bounds interpolation error. Weight
each node by the larger adjacent margin. Use the same simplex weights
across all frequencies. LP dual residuals minimized over the simplex
give outer rectangles and, when strictly separated, `incompatible`.
`outer` alone leaves existence open. `witnessed` also returns a finite
positive spectrum replaying each observation within its component
allowance. Target rectangles are marginal bounds, not a joint box of
simultaneously attainable responses. Rounding errors are excluded.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227490409).
Run `python -I tests/guided_spectrum.py` and `python examples/guided_spectrum.py`
with the same read-only Physics environment. Calibrate four harmonics
of 0.5 F0 to 0.05 K/W per component. For the analytic slab and three
meshes at 64 and 256 segments all eight fits have witnesses and all
24 held-out responses lie inside rectangles narrower than 5% of the
reference modulus in each component. Swapping observed orders one
and three preserves component signs but all eight tests separate.

同形加热与测温时，被动对称热扩散可表为非负松弛谱。将正时间常数映射
到单位区间，用二阶导数控制分段线性误差。各频共用同一组权重，给出
外包、分离或有限正谱见证。各目标频率的边界不一定能同时达到。解析片
及三网格两档分段均有可行谱，24 个留出响应全部覆盖且各分量宽度低于
参考模的 5%。调换第一、三阶后八项均不相容。异形传感或光程不适用。

### Independent periodic time network / 独立周期时域热网络

`guided_time.heat_cycle` builds a full-face finite-volume network with
centered thermal capacities. Add half-cell resistances and any contact
in series, with a half-cell path to the rear bath. Subdivide each
optical cell uniformly. In capacity-normalized coordinates diagonalize
the tridiagonal operator and share the inverse square root of each
decay rate between source and observer. For x = rate × phase step
in seconds and s = (1−exp(−x))/x, the modal update is

    y_next = exp(−x)y + (s−exp(−x))q + (1−s)q_next

This integrates a linear power ramp exactly in time for the discrete
network. Propagate the forced increments through one cycle and divide
by 1−exp(−N x) for the periodic initial condition. `time_cycle`
iterates this response with right-looking scattering recursions for
absorption, starting at the bath. The range test is on sampled cell
means only. The network does not certify the optical model between
samples, spatial convergence or transient stability.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227542493).
With NumPy and SciPy run `python -I tests/guided_time.py` and
`python examples/guided_time.py`. An augmented state exponential
checks ramp propagation. At 1,2,4 subdivisions per optical layer,
16,32,64 support cells and 64,128,256 phases, sampled temperature
differences from the 12th-order model meet 0.01 K in 1,3,3 of three
synthetic drives. First and second absorbed harmonics meet 1% plus
1e−10 W in 3,3,3 and 1,3,3 respectively. Both high-frequency coarse
cases miss the temperature and second-order tests. At 600 mW, 60%
and 0.1 F0 both methods leave the allowed range during iteration.

膜与支承采用守恒有限体积，热容归一化后逐模态精确推进相邻相位间
线性功率，并求周期闭合初值。泵浦吸收由散射递推单独计算。
三档同步加密，温度各过 1、3、3 项，吸热基波均过三项，二次项各过
1、3、3 项。600 mW、60% 低频两法均越温区，保留未决。只核采样
层均温，不保证采样间温区、连续空间误差或瞬态稳定性。

### Between time nodes / 相位节点之间

Call the `heat_cycle` solver with `enclose=True`. Between nodes the
difference of a mode from its endpoint chord is

    y(s)−(1−s)y₀−s y₁ = [1−exp(−xs)−s(1−exp(−x))] [q₀−y₀−(q₁−q₀)/x]

for fractional step s. The first factor is concave with a known
stationary point. For small x use x²/8. Sum absolute contributions
to obtain a margin for each optical cell mean. `network_bound`
enlarges this interval by a supplied temperature radius and bounds
the nonlinear power defect. Evaluate endpoint errors, then vary the
optical response along the chord. For a complex derivative disk of
radius R its deviation from the linear interpolant is at most
2s(1−s)R ≤ R/2 by integration on each side of s. Add the power
allowance from the thermal chord margin via the optical Jacobian.
As for the continuum thermal operator, nonnegative network impulse
responses permit a DC gain test of the periodic map.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227595087).
Use the time network test and example above. Subdivision by eight
checks chord coverage. All nine sampled solutions fit inside the
temperature range with a 0.01 K radius. The largest chord allowance
is 0.001393 K. The stronger local periodic test passes 0,1,3 of three
on successive grids. Fine-grid errors are bounded by 0.005865 K.
The 600 mW low-frequency 60% case remains unresolved. These statements
apply to cell means in the finite heat network and exclude rounding.

用热模态相对端点连线的解析偏差包围采样间均温。沿温度连线求光功率
导数圆盘，加入偏离连线引起的误差，再以热网直流响应检验局部周期解。
九项均满足含 0.01 K 半径的温区，最大连线余量 0.001393 K，但三档
局部检验仅过 0、1、3 项。细档温差界最大 0.005865 K。仍不含舍入及
空间误差，600 mW 低频 60% 仍未决。

### Lateral feedback / 横向热反馈

`guided_lateral.strip_response` maps watts per strip and layer to mean
temperature rises. Strips of equal x width span y. Project both the
uniform generation and the readout onto insulated cosine modes up to
the stated inclusive index, then solve through thickness separately
for each mode. `lateral_cycle` iterates the pump at each strip mean,
starting at the bath. Give DC and cosine amplitude in watts per strip.
Set `modes=0` to impose a common temperature, or `independent=True`
to remove inter-strip diffusion. Temperature checks cover sampled
iterations and the final retained series of cell means. The optical
model uses local normal incidence without lateral optical propagation.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227639199).
Run `python -I tests/guided_lateral.py` and `python examples/guided_lateral.py`.
Reciprocity, rectangular loads, the uniform limit and reflection symmetry
check the construction. At 200 mW, 20%, 0.1 F0 and 3:1 left/right
illumination, 4/8/16 strips with 32/64/128 modes each meet 0.5% plus
1e−10 W in four of four first and second order absorbed sums and
differences against 16 strips and 256 modes. Uniform illumination,
common temperature and independent columns each meet 1% plus 1e−10 W
in zero of four. The final mean temperature envelopes for coupled
and independent cases reach 305.748 K and 307.424 K rounded up.
The 600 mW cases leave the permitted range.

沿 x 等宽分条，每条沿 y 均匀。绝热侧壁余弦展开同时投影热源与均温读出，
以各层均温更新局部正入射吸热。200 mW、20%、0.1 F0、左右功率 3:1，
三组网格的一二阶吸热和与差各过 4/4，均匀照明、统一温度及独立列近似
各过 0/4。600 mW 均越温区未决。仅核层均温，未计横向光波传播。

### Lateral return / 横向场回传

Pass `lateral_cycle` Fourier powers to `guided_lateral.strip_bands`
with matching thermal geometry and order cutoff. `strip_opd` sends
each lateral harmonic of the film bottom flux through the constrained
support and averages its reflected OPD over individual strips. The
probe uses local mean temperatures and paths. `total` and `change`
are signed-order by strip arrays of reflected amplitude and motion
increment. The `common_` outputs replace each path with the full mean.
Apply complex aperture weights externally. For independently supplied
powers check positivity, pump validity and phase sampling separately.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227693794).
Run `python -I tests/guided_lateral.py` and `python examples/guided_lateral_field.py`.
At 0.1 and 0.5 F0 with 3:1 illumination, 16 versus 32 strips at
256 modes resolve all signed orders at 0.5% plus 1e−11. Against
32 strips, 4/8/16 strips at 32/64/128 modes give 8/8 full-aperture
passes each for total and change at 1% plus 1e−11. With opposite
signs on each half, totals pass 4,8,8 of eight and changes 6,8,8.
Replacing local OPD by the common mean on the 32-strip grid gives
8/8 for the full aperture but 0/8 for the difference on both tests.

按横向各阶膜底热通量计算支承反射光程，以分条均温和平均光程求探针复场。
两频率双侧一二阶，全口径总场和运动增量各档过 8/8。左右半口径反号时，
4、8、16 条带总场各过 4、8、8 项，运动增量过 6、8、8 项。32 条带
统一光程近似全口径两项均过 8/8，差分两项均 0/8。沿用局域光学模型。

### Lateral truncation / 横向截断

`guided_strip_tail.strip_tail` bounds omitted cosine orders for a fixed
finite heat series. Integrating each strip analytically leaves the
source jumps times sines at internal edges, scaled by n/(πm) for
n strips and order m. The strip test contributes another such factor.
Group sine factors modulo 2n. For the first omitted member M of each
class, sum m⁻ᵖ using M⁻ᵖ plus the decreasing integral divided by 2n.

For lateral wavenumber k the positive thermal kernel bounds each
harmonic by its static response to absolute loads. Drop film lateral
loss and bound the bare support by 1/(conductivity × k), then add
contact and film resistances. Alternatively bound by the largest
volumetric source divided by film conductivity times k², a constant
supersolution. Use the smaller sum. The transmitted flux magnitude
per positive sheet is at most one by the earlier admittance argument
(the diffusion argument has real part at least the imaginary part).
For mechanical decay Re b ≥ βkh with support thickness h, the overlap
integral is at most 4/((1+β)(kh)²(1−exp(−2kh))(1−exp(−2βkh))).
If any first omitted order lacks this decay, the path bound is absent.
Double nonzero temporal orders for cycle bounds.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227751247).
Run `python -I tests/guided_strip_tail.py` and `python examples/guided_strip_tail.py`.
At fixed 16-strip sources from 256 modes, both frequencies meet
1e−16 m from 32 modes onward. The 0.01 K gate fails at 32,64,128
and passes at 256 with maximum bound 0.001691 K. Comparisons against
1024 modes and rectangular loading against 4096 check the estimates.
These bounds exclude feedback changes and strip averaging errors.

用分条热源跳变和条带平均的正弦因子按 2n 周期分组，分别以静态热阻、
体源峰值和支承衰减控制空间尾项。固定十六条带热源，两个频率的光程
界从 32 阶起满足 1e−16 m，温度界在 32、64、128 阶均超过 0.01 K，
256 阶最大 0.001691 K。未含反馈改变与条带平均误差。

### Lateral periodic residual / 横向周期余量

`guided_strip_tail.lateral_bound` compares a truncated center with
the full periodic thermal map at fixed strip and layer counts. Sum
the spatial tail for the prescribed power and the pump defect about
the center propagated by the **full** thermal map. In each layer
extend the largest strip error density uniformly to the whole face.
The untruncated thermal impulse response is positive, so this uniform
DC calculation bounds every strip. Apply the same majorization to
the optical derivative row sums for a local contraction test. The
returned path tail still refers only to the original power.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227797526).
Run `python -I tests/guided_strip_tail.py` and
`python examples/guided_lateral_bound.py`. At 16 strips, 512 residual
phases and a 0.01 K radius both 128-mode trials remain unresolved
despite a pump-only contribution below 1e−8 K. The 256-mode centers
give bounds of 0.002565 and 0.002546 K. Refining to 512 modes and
16 temporal orders changes sampled means by 0.000614 and 0.000610 K
rounded up. The bounds cover all thermal cosine orders and temporal
harmonics in the local strip model. They exclude rounding and variation
within each optical cell.

固定条带和光学层数，对给定热源的空间尾界加全热算子传播的泵浦残差。
逐层用条带最大误差密度铺满口径，以正热核求增益和余量。两频率
128 阶均未决，256 阶温差界分别为 0.002565、0.002546 K。覆盖模型内
全部热余弦阶及时间谐波，不含舍入与条带层内变化。光程尾界仍只对固定源。

### Inside each strip / 条带内部

`guided_strip_tail.strip_variation` bounds each depth cell mean
continuously in x and time for fixed prescribed powers. Compare to the
strip means at `mean_modes`, evaluating both adjacent means at a shared
edge. Point evaluation removes the final strip averaging factor in the
tail, so the volume comparison now sums inverse cubes. At retained
orders the absolute sums weighted by squared spatial and temporal
frequencies bound curvature. Add the two interpolation allowances.
The sampled maximum difference minus the point tail is a lower bound.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227841395).
Run `python -I tests/guided_strip_tail.py` and `python examples/guided_variation.py`.
Independent rectangular point samples include both sides of each edge.
At both drive frequencies all layer means fit in 300–320 K. At 256
and 1024 modes the 0.01 K deviation limit fails. The finer maximum
deviation intervals from the original strip means are [0.458,0.489]
and [0.448,0.478] K rounded outward. These are variations at fixed
power, separate from the feedback test of strip means.

在各条带公共边界同时比较两侧均值。横向点读出少一个平均因子，体源
尾界改用三次倒数和。固定热源下两频率各层连续横向均温均在 300–320 K，
但相对原条带均值的 0.01 K 限值两档均失败。细档最大差区间外取整为
[0.458,0.489]、[0.448,0.478] K。此项不含连续横向反馈重解。

### Continuous lateral feedback / 连续横向反馈

In `lateral_bound` supply `continuous=dict(modes=1024, subdivisions=64,
phases=256)` to change the target to local absorption at every x.
The incident profile is still piecewise uniform. The center is the
original discontinuous strip-mean temperature. Use the upper bound
on the continuous fixed-source deviation in place of the strip tail.
The optical derivative bounds apply throughout the ball about this
center. Since lateral diffusion from bounded volume sources produces
continuous temperatures, at each edge at least one adjacent error
is at least half the jump. A sampled half jump above the radius gives
`excluded_radius` for that center, regardless of contraction.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227888801).
Run `python -I tests/guided_strip_tail.py` and
`python examples/guided_continuous_lateral.py`. The worst-case errors
must exceed 0.463 and 0.453 K for the two frequencies. A 0.01 K
uniform target is excluded. At radii 0.75, 1 and 1.5 K all six tubes
remain inside the material range, but none meet the local feedback
test. The gain bound exceeds one at 1.5 K. The narrower bounds for
the original strip-mean model still refer to that different target.

对连续横向局部吸收，用固定热源点温差界代替条带均温截断界。连续解在
公共边缘只有一个温度，因此与任一分段常值近似的最大差至少是相邻跳变
的一半。两频率下界分别超过 0.463、0.453 K，排除全域 0.01 K 目标。
三档较大半径温区均合法，但六项回路检验皆未决。原条带均温结论保留。

### Integrated layer loss / 层内耗散积分

Set `integral=True` in `lateral_bound` to evaluate the real temperature
derivative disks from electric loss. For forward and backward waves A,B
at layer center, index n+iκ and vacuum phase thickness u, the absorbed
flux in unit vacuum admittance is

    2 n sinh(uκ)(|A|²+|B|²) + 4 κ sin(un) Re(A conjugate(B)).

Divide by incident flux. This avoids subtracting two separately bounded
interface fluxes. The complex phase strip still uses the earlier method.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227928803).
Run `python -I tests/guided_residual.py` and
`python examples/guided_continuous_lateral.py --integral`.
Independent scattering derivatives check both enclosures. The 0.75 K
tests remain unresolved with gain bounds 0.4172 and 0.4169 rounded up.
At 1 K the gains are below 0.450 with errors bounded by 0.886 and
0.867 K. Both 1.5 K tests also pass with gains below 0.523. The
continuity obstruction to 0.01 K and original six misses remain.

以层中心正反行波的电场耗散积分计算实温度导数界，复相位条带仍按原法。
0.75 K 两项未决，1 K 与 1.5 K 各过两项，1 K 温差界为 0.886、0.867 K。
保留原法六项未决及 0.01 K 的边缘下界失败。

### Smooth lateral temperature center / 光滑横向温度中心

Pass strictly increasing normalized strip edges from 0 to 1 to
`guided_lateral.lateral_cycle(edges=...)`. Incident DC and peak watts
are **integrated per strip**. The pump still sees each strip's mean.
The finite heat response now returns `cosine_K[h,j,m]` for temporal
order h, optical layer j and lateral order m. Multiply by cos(mπx/L)
and sum all m once for the rise. Double the real contribution of
positive temporal orders as usual. The interval in this solver covers
strip means only. Independent columns require equal widths and have
no cosine series. Other equal-strip utilities require equal widths too.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228137920).
Run `python -I tests/guided_smooth.py` and `python examples/guided_smooth.py`.
Check unequal widths against a fine uniform grid and integrate the
series independently by Gauss quadrature. Sample 128 phases at 2049
uniform points and every grid edge, comparing 1024 modes to 2048 with
128 cubic strips. Maximum differences in mK rounded up follow. The
largest errors are within 0.001 of midspan in normalized coordinates.

|Frequency ratio|16 uniform|16 quadratic|16 cubic|64 uniform|64 quadratic|64 cubic|
|---|---:|---:|---:|---:|---:|---:|
|0.1|7.991|3.918|3.443|4.720|3.182|3.157|
|0.5|7.780|3.880|3.403|4.662|3.161|3.136|

条带边界归一化到 [0,1]，各段输入积分瓦数。吸收仍由条带均温计算。
温升余弦系数按时间阶、光层、横向阶排列，零阶只计一次。独立列与
其他等宽条带接口仍限等宽。按中线距离幂次加密，最大抽样差集中在
中线附近。上表单位 mK，仅比较两组有限离散，尚未界定连续反馈误差。

### Full lateral residual / 连续横向余量

`guided_smooth.smooth_bound` takes the same strip watts and normalized
edges, plus the retained absorbed Fourier powers. The center is the
finite smooth temperature response. The target uses **local** temperature
at every x, still averaged through each optical layer. All lateral
and temporal orders of diffusion enter the comparison. As before
this is a local periodic statement excluding floating point error.

For each temporal order, divide each segment wattage by its width
fraction. Let V be the largest sum of absolute internal jumps among
the layers in those equivalent watts. Mode m>0 has coefficient bounded
by 2V/(πm) by integration by parts. Divide by layer volume and
k(mπ/L)² to dominate the film temperature by the static volumetric
comparison. Sum inverse cubes above M by 1/(2M²). This yields the
point tail of the prescribed powers. At retained orders, bound each
segment's deviation from its own mean by node values plus the
second derivative interpolation allowance. Use absolute Fourier sums
for time. Enlarge the integrated-loss derivative boxes by that deviation
and the requested radius. The source defect is bounded by the sum of

* the analytic phase strip residual at the segment mean,
* the optical derivative row sum times the segment deviation.

Use the same derivative for the contraction test. Positivity lets
each absolute source majorant propagate by static diffusion. Compare
the earlier uniform maximum density with the actual segment-dependent
majorant using the same point tail and curvature rules. For either
test require residual ≤ radius times one minus gain, with gain below one.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228184260).
Run `python -I tests/guided_smooth.py` and `python examples/guided_smooth_bound.py`.
At radius 0.01 K with 8192 lateral intervals or finer, 512 pump phases
and a 0.1 rad analytic strip, the uniform bound resolves 0/6. The
spatial calculation resolves 2/6. Both 16/1024 and 64/2048 segment/mode
pairs are unresolved. At 128/4096, for frequency ratios 0.1 and 0.5,
respectively, the fixed tails are below 0.727 and 0.718 mK, the
propagated variations below 2.549 and 2.357 mK and the mean defects
below 5 nK. The gains are below 0.275. Errors are bounded by 4.515
and 4.238 mK about the smooth centers. Earlier discontinuous centers
retain their continuity obstruction.

采用各条带积分瓦数除以归一化宽度，再以各层内部跳变绝对值之和的
最大值控制横向模。按体源比较累加三次倒数尾。保留阶用曲率和时间
傅里叶绝对和控制段内温差，在此基础上扩张层内耗散导数范围。
均温处残差和段内吸收变化各按正静态热核传播，导数同法求增益。
0.01 K 目标下均匀铺满口径为 0/6，保留空间分布为 2/6。128 段
4096 阶两频率光滑中心误差界为 4.515 和 4.238 mK。仍用光层深度均温，
不含舍入，不改变原条带常值失败。

### Coherent lateral readout / 横向相干读出

`strip_opd` and `strip_bands` now accept normalized `edges` for unequal
source widths. With `cosine=True` the first returns reflected OPD modes
in metres. For the second, set `midpoints=N` to evaluate the cosine
series for both temperatures and paths at x/L=(j+½)/N. This uses a
phase-shifted inverse FFT, requiring degree below 2N. It checks probe
temperature at those points only. Omit midpoints to evaluate at segment
means. Common motion always uses the zero spatial mode. Average complex
fields with weights 1/N or, for the differential channel, +1/N on
the left and −1/N on the right (even N).

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228245991).
Run `python -I tests/guided_smooth.py` and `python examples/guided_smooth_field.py`.
For the 128 segment, 4096 mode center compare 4096/8192 points and
64/128 phases. The largest change from the fine reference is below
3.834e−12. Both frequencies, both apertures, total and motion increment,
and orders +1, −1, +2, −2 meet 0.5% + 1e−11. At 1% + 1e−11 the
original 32 strip 256 mode readout and the 16 and 64 segment smooth
readouts each pass 32/32. Common motion passes 8/8 for each full
aperture observable and 0/8 for each differential observable, even
at the finest sampling. These comparisons concern finite predictions.

两接口现支持非等宽源，光程可返回余弦系数，读出可在等距中点采样
温度和光程，统一运动始终用空间零阶。左正右负各按总点数归一化，
先求复场再相干加权。两频率、两口径、总场与运动增量、正负一二阶
交叉加密均满足分辨条件。原 32 条带及 16、64 段光滑中心各过 32/32。
统一光程两项全口径各 8/8，半差各 0/8。仅为有限离散比较。

### Continuous aperture errors / 连续口径误差

`guided_aperture_bound.aperture_bound` takes the smooth feedback
settings plus probe, mechanics, analytic phase half-width `strip`,
complex temperature radius `analytic_K` for a Cauchy estimate, even
midpoint count, time samples and signed orders. On success, `field`
has axes [total or motion increment, full or differential, order].
Absolute `error` has axes [observable, order] and applies separately
to either aperture. This concerns the local periodic solution above.

* `smooth_bound` adds per-layer RMS source errors in equivalent full
  area watts. Combine segment bounds in quadrature by width, after
  adding the temperature error times the derivative. By Parseval,
  for each layer the largest OPD transfer bounds the RMS gain.
  Film heat flux transfer has modulus at most one. Its denominator
  is cosh of the film argument times (1 + base impedance times
  film admittance). The argument has real part at least its imaginary
  part. The impedance and admittance lie in the fourth and first
  quadrants respectively, by the diffusion energy identity.
* For support arguments a,b as in `guided_patch`, the strain overlap
  is bounded by 1/(|a| Re(a) tanh(Re(b))). Integrate
  cosh(Re(a)z)/sinh(Re(a)) over unit depth and bound the mechanical
  profile by coth(Re(b)). At higher frequencies Re(b) increases at
  zero lateral order and adding lateral stiffness increases it further.
  At retained frequencies use the evanescent margin from the first
  omitted lateral mode. Apply that spatial gain separately to the
  prescribed source for `path_tail`. An unavailable evanescent estimate
  returns unresolved. Multiply both OPD bounds by the vacuum probe
  wavenumber. Unit reflection and unit RMS receiver weights bound each
  complex Fourier coefficient by the resulting RMS error.
* Bound index error by the disk derivative times temperature error.
  For the motion increment also multiply by the smaller of two and
  the maximum absolute nominal path phase bound. For spatial midpoint
  error take absolute derivative sums of the cosine expansion.
  Bound the directional second derivative of reflection by the first
  derivative on enlarged disks divided by `analytic_K`. Apply the
  product rule to both fields and divide the curvature by 24 N².
  The split is exactly on a cell boundary. Integrate in time using
  both analytic alias tails as for the full face, allowing exp(|Im
  phase|)+1 for the increment. Complex disks only bound analytic
  extensions of the formulas. Material validity is checked on real
  temperatures.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228297501).
Run `python -I tests/guided_aperture_bound.py` and
`python examples/guided_aperture_bound.py`. At 8192 midpoints, 128
phases, 0.35 rad and 20 K analytic radii, the bounds meet 1% of the
computed magnitude + 1e−11 in **0/32** cases. For frequency ratios
0.1 and 0.5 the total errors are bounded by 6.520e−7 and 5.953e−7,
the increment errors by 6.339e−8 and 4.228e−8. Index error dominates
the former and source-driven motion the latter. The prescribed path
tail contributes below 7.463e−13. No actual mismatch follows from a
wide bound. These estimates exclude floating point and physical model
errors.

由各段源残差与温差乘导数之和按段宽求均方根。以帕塞瓦尔等式和
各阶支承传递最大模控制运动，另计给定源舍弃空间阶。折射率项用
反射导数，运动增量另乘标称相位差因子。横向中点用二阶导数界，
时间别名用复条带界。返回复场依次为总场或运动增量、全口径或
左右半差、带符号阶。两口径共用同一误差界。原加密比较虽通过，
连续模型 1% 加 1e−11 目标仍为 0/32 可确认。总场主要受折射率界
限制，增量主要受运动界限制。均属未决，不含舍入和模型偏差。

### Through-layer temperature / 层内温差

Run `python -I tests/guided_layer_gap.py` and `python examples/guided_layer_gap.py`.
`guided_layer_gap.layer_gap` takes the smooth feedback settings. It
encloses the largest absolute difference between a point and the
local mean of its optical layer over all x, depths in that layer and
phases. Rows are lower and upper bounds. `fixed_K` holds the finite
power series fixed and includes all spatial orders. `feedback_K`
includes local lateral feedback. The optical model still uses the
layer mean and distributes the layer absorption uniformly in depth.

In unit cell depth s let D be temperature minus its cell mean.
Integrating the heat equation gives the jump J in dT/ds from the
source and cell mean. Accumulate from the insulated surface. Then
D″=u²D+J with u the complex diffusion wavenumber times cell thickness.
For left and right derivatives L,R, the two face deviations are
Rb−La and Ra−Lb with a=(coth u−1/u)/u and b=(csch u−1/u)/u.
Use series near zero. If F bounds both face magnitudes, the linear
interpolation remainder is at most (|u²|F+|J|)/(8−|u²|) for |u²|<8.
Use sampled faces for lower bounds. Add the lateral point tail for
both mean and point. For feedback propagate the segment-dependent
absolute source remainder through static diffusion and repeat the
depth calculation for this majorant. The `source_profile=True` option
of `smooth_bound` returns equivalent full-area watt bounds per segment
and layer. As before, rounding is excluded.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228377173).
At 128 segments and 4096 modes, the two temperature envelopes fit
302.79–305.79 K. At fixed source 3/16 layer tests meet 0.01 K and
10/16 exclude it. With feedback 0/16 meet it, 6/16 exclude it and
10/16 remain unresolved. In particular the deepest layer deviations
are in [18.21,38.60] and [18.51,37.78] mK. The uniform DC comparison
alone gave lower bounds of 12.91 and 13.10 mK for this layer. The
reconstruction test checks reciprocal sheet responses and a quadratic
DC solution.

逐层积分热方程取得两端温度导数，再由双曲函数恢复两端相对层均温
的偏差。层内用二阶插值界，边界采样提供下界，反馈残差按分段正
静态热核传播并同法求深度界。两频率均在材料温区。0.01 K 目标
固定源过 3/16、排除 10/16；连续横向反馈过 0/16、排除 6/16、
未决 10/16。最深层各至少偏离 18.21、18.51 mK。吸收材料仍由
层均温决定，层内均匀发热，尚未引入局部深度的光热反馈。

### Depth profile of electrical loss / 电场耗散深度分布

`guided_absorption_shape.absorption_shape` takes a normal vacuum
pump, layer mean temperatures, a common uncertainty radius and local
depth fractions in [0,1] measured inward. The output gives nominal
layer absorption fractions, density divided by its layer mean and
absolute errors on that ratio. The nominal moments are integrals of
the normalized density times (depth fraction − 1/2) to each power
from zero to `degree`. Multiply by layer watts and the corresponding
power of layer thickness for dimensional moments.

For a homogeneous absorbing layer the density shape is proportional
to |exp(zy)+ρ exp(−zy)|² with y centered local depth, z=i k₀ n d
using the complex index and ρ the backward to forward field ratio at
the center. Accumulate reflection from the substrate. Integrate the
four exponential series term by term. This implementation requires
both parts of z within ±8. Bound the uncertain integral by a uniform
intensity error from complex disks on ρ and z. This assumes real
temperature variation, fixed thickness and no lateral optical scattering.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228468355).
Run `python -I tests/guided_absorption_shape.py` and
`python examples/guided_absorption_shape.py`. Independent interface
fluxes on 1024 subdivisions check fractions and first moments.
`shape_witness` uses x=0 at phase zero with the continuous feedback
temperature enclosure from the uniform deposition model. At both
frequencies, all eight layers have a witness exceeding 1% of layer
mean loss. Across 16 tests the smallest lower bound exceeds 1.32%.
These are one-sided face values. A depth moment near zero can coexist
with a nonuniform profile. No thermal response to redistribution
is included in this check.

层内深度由入射面向内归一化，以层中心为矩原点。由基底回推层中心
反向与正向波之比，积分电场模方四个指数项，用复圆盘限制温差带来的
归一化密度变化。逐层 1024 子片的独立界面通量差核对积分和一阶矩。
在均匀发热回路温度界内，横向起点和相位零处 16 项全部排除 1%
层均密度误差限，最小下界超过 1.32%。此处只验耗散分布，未重求反馈。

### Thermal transfer of signed moments / 有符号沉积矩的热传递

`guided_moment_transfer.moment_response` accepts full-area equivalent
watts by cosine mode, optical layer and centered moment degree. Multiply
the harmonic power density by y to each degree **before** integration,
using local normalized depth y in [−1/2,1/2]. Degree zero alone locates
the source at the midpoint. A uniform layer also has nonzero even moments.
Signed complex harmonic inputs are allowed. Outputs are layer mean rises
and support heat flow in equivalent watts for each mode.

Reciprocity gives the depth weight W of a temperature readout by
heating the target layer uniformly. The support flux weight obeys the
homogeneous diffusion equation and has zero slope at the exposed face.
Both take the form W₀+B sinh(uy)/u+C(cosh(uy)−1)/u². Determine W₀
from the known mean. Recover B and C from the face value difference
and slope jump divided by sinhc(u/2). Use the zero-argument limits.
For |u|≤16 sum odd and even degrees separately. Supply `variation_W`
as an upper bound on integrated absolute deposition per mode and layer
to obtain truncation bounds. The first omitted term at |y|=1/2 times
a geometric sum dominates each parity. A complex coefficient's modulus
can understate total variation when deposition changes phase with
depth. The check against supplied moments is only necessary.

[Comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228515607)
and [tail test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228541676).
Run `python -I tests/guided_moment_transfer.py` and
`python examples/guided_moment_transfer.py`. At each frozen state above
use the absorption profile for 0.3 W equivalent incident power separately
at lateral modes 0, 16, 1024, 4096 and temporal orders 0, 1, 2. All
24 cases resolve between 128 and 256 optical subcells to half the
10 µK and 1 nW targets. The uniform control includes moments through
degree 12. Only the Taylor remainder for supplied moments is bounded.

|Depth model|Temperature /24|Support /24|Temperature tail /24|Support tail /24|
|---|---:|---:|---:|---:|
|Uniform|0|2|—|—|
|1|0|2|0|2|
|2|24|12|12|12|
|4|24|18|24|12|
|8|24|24|24|24|

输入按横向余弦阶、层和矩次数排列，单位为等效全口径瓦数。局部深度
以层厚为单位，层中心为零。只给零阶相当于层中点热源，均匀层仍有
非零偶数阶矩。按互易关系求层温度的深度权函数，分奇偶展开，给定
沉积绝对值积分上界时用几何级数界定余项。冻结两频率的温度中心，
比较各独立模式的热传递，阈值为 10 µK 和 1 nW。八阶两项均过
24/24。仅界定已知矩的截断误差，不含舍入、矩输入误差或反馈变化。

### Periodic depth redistribution / 周期层内再分配

`guided_moment_cycle.moment_cycle` accepts the coupled strip settings
with explicit normalized edges and a moment degree. Use `degree=None`
for uniform deposition. The discrete optical law uses each strip and
layer mean temperature. At every phase, compute layer loss by flux
differences and normalize its standing-wave depth profile. Transform
the resulting centered moments in time and project the strips onto
cosines. Iterate the thermal response to update optical indices. This
keeps the original finite time and space truncations. Neither uniqueness
nor a residual bound follows from a small last step.

`moments_W[h,strip,layer,p]` contains integrated strip watts times
normalized centered depth to power p. `support_W[h,m]` is the cosine
coefficient of heat flow through the film bottom times the full area.
The DC, zero cosine entry equals total mean absorption. For nonzero
orders use the complex coefficient including its phase. A support
motion model must use the heat flow spectrum of the chosen deposition.

[Original](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228581834)
and [refined](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228624520)
tests. Run `python -I tests/guided_moment_cycle.py`,
`python examples/guided_moment_cycle.py` and repeat with `--reciprocal`.
The two 16-segment trials use 1024 lateral modes, 64 phases and 12
temporal orders. The independent calculation uses optical interface
fluxes and analytical subcell diffusion. Compare the largest error
across sampled temperatures and the largest absolute error across
support coefficients. Require successive subcell results to differ
by at most 5 µK and 0.5 nW. The initial 4 versus 8 subdivision
comparison fails both at both frequencies. For finer grids use
reciprocity to excite each target layer, plus a heat sheet at the
contact divided by the base thermal impedance for support flux.

At eight subdivisions the two algorithms differ by less than 6e−14 K
and 9e−17 W. The 16 versus 32 comparison resolves both quantities
at both frequencies. Uniform deposition misses the 10 µK and 1 nW
targets twice each (at least 282 µK and 141 nW errors). Degrees 2,
4 and 8 each meet both targets twice with differences below 0.282 µK
and 0.139 nW from the fine calculation. This is a finite comparison.

各相位按条带层均温求吸热，取归一化深度矩后投影到时间和空间模，
更新光学折射率。支承接收的是底部通量余弦系数乘全口径面积，带相位。
每层 4 对 8 子片的对照未达分辨线。用互易算法细化，8 子片与原法
一致，16 对 32 子片两频率均达到分辨线。10 µK、1 nW 限值下均匀
分配均失败，二、四、八阶矩均过。仅为有限离散比较，未证明唯一性。

### Probe from thermal cosine modes / 热余弦模相干读出

`guided_lateral.modal_bands` takes the `cosine_K` and `support_W`
arrays from the moment cycle. Use the same thermal parameters, length
and frequency. The mechanical transfer acts on the supplied heat
entering the support. The temperature cosine modes independently
set local probe indices. As for `strip_bands`, read signed complex
orders at uniform midpoints and combine with amplitude weights.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228648365).
Run `python -I tests/guided_moment_cycle.py` and
`python examples/guided_moment_bands.py`. With 2048 midpoints and
128 readout phases the 16 and 32 subdivision fields agree at
0.5% + 1e−11 for all 32 observables. Compared with the latter at
1% + 1e−11 the uniform, degree 2, 4 and 8 models each pass 32/32.
Even the uniform control passes this detector test despite the
temperature and support discrepancies. Relative to degree 8, first
switching the temperature array changes total field by up to
7.823e−10, then switching motion by up to 7.126e−12. Replacing
local motion by a common path still fails all 16 differential
observables for every model. Finite-grid results only.

直接输入温升和传至支承的热流余弦系数，分别决定折射率和支承运动。
2048 中点、128 相位下，16 与 32 子片读出满足分辨线。按 1% 加
1e−11 比较，均匀、二、四、八阶各过 32/32，不能从此推断均匀
沉积的温度和热流准确。每种模型改用统一光程后差分均为 0/16。

### Joint depth truncation / 联合深度截断

`guided_moment_cycle.cycle_tail` accepts the retained strip moments
for degree ≥1, normalized edges, maximum lateral mode and thermal
settings. Assume a nonnegative depth profile at every input phase.
The absolute value of each normalized time Fourier coefficient of
this profile is bounded pointwise by its DC value. Multiply integrated
DC powers by the absolute cosine projection per segment and sum.
This bounds total variation for each mode even with complex phases.
The input consistency check is necessary only. Apply the Taylor
bounds to each thermal response. For a point sum all cosine errors,
doubling positive temporal orders. For a strip include its absolute
cosine means. These are fixed sample bounds on the depth kernel
alone. Temporal alias, lateral truncation, feedback, moment errors
and roundoff are outside them.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228719218).
Run `python -I tests/guided_cycle_tail.py` and
`python examples/guided_cycle_tail.py`. At both frequencies all
individual temperature mode bounds meet 10 µK. Degree 2 gives
synthesized strip and point bounds up to 2.263 and 4.047 mK,
and support coefficients up to 46.0 nW. Those tests remain
unresolved despite the finite comparison. At degree 4, strip and
point bounds fall below 1.698 and 3.361 µK and support errors below
0.093 nW. Degree 8 meets all targets too. Independent oscillating
sheets check the mode bounds.

假定各相位瞬时耗散密度非负，逐深度的时间系数模不超过直流项，
再乘横向投影绝对值并按段求和，得到联合模总变差界。逐模温差界
均过 10 µK。二阶合成条带、点温度及各模热流未决，四阶与八阶
两频率均过。界只覆盖固定相位样本下的深度截断，不含时间别名、
横向尾、反馈变化、输入矩误差及舍入。

### Fixed point with resolved depth / 深度分布反馈不动点

`guided_moment_feedback.moment_feedback` takes the moment cycle settings
with degree ≥1 and `radius_K`. The center is `input_K`, the last
temperature array supplied to the pump. Add the last iteration change
to the depth tail in strip temperatures. This bounds the residual for
**exact depth integration** on the same finite phase and lateral grids.
The optical index still uses the mean in each strip and layer.

The finite thermal impulse response need not be positive. For each
strip pair and pair of layers, synthesize each polynomial coefficient
of the depth kernel by cosine projection and real inverse DFT. Sum
its absolute values across phase lags, including the maximum power
of normalized depth 1/2. Add the absolute geometric remainder in
mode space. This bounds the response even if the profile changes at
every phase. Bound the derivative of dissipated power density by
differentiating the normalized forward and backward waves and using
the maximum propagation magnitudes across each cell. Multiply by
incident watts. Sum products with thermal gains over source strips
and layers. If the resulting gain g is below one and the residual is
at most (1−g) times the radius, the ball contains a unique local
solution. Project the source change from this temperature bound
through the cosine weights and unit flux modulus bound. Add the
prescribed moment tail to enclose each support coefficient.

[Temperature](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228759499)
and [flux](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228783680)
tests. Run `python -I tests/guided_moment_feedback.py` and
`python examples/guided_moment_feedback.py`. Independent buried sheet
and fine-layer derivative checks exercise both gains. At radius 10 µK
the gains are below 0.585 and 0.539. Degree 2 remains unresolved.
Degree 4 temperature errors are bounded by 4.083 and 3.679 µK but
the support coefficient bounds of 18.39 and 16.55 nW miss 1 nW.
Degree 8 passes both tests with errors below 0.156 nK and 0.699 pW.
No rounding, continuous x or unsampled time guarantee is included.

在末次泵浦输入温度周围，最后迭代步差加条带深度截断界作为残差。
有限网格热脉冲不保证非负，逐层、逐条带、逐相位延迟对深度多项式
系数求绝对和，另加几何余项。以正反行波导数控制耗散密度变化，
结合热增益求局部收缩。10 µK 半径下二阶未决，四阶温差界各
4.083、3.679 µK，但支承通量界各 18.39、16.55 nW，未能确认
1 nW。八阶两项均过。只覆盖同一有限时空网格的精确层内沉积分布，
光学仍用条带层均温，不含舍入和采样误差。

### Finite-grid detector bounds / 有限网格读出误差

Use `guided_moment_bands.feedback_bands` with the feedback inputs,
probe, mechanics, even midpoint count exceeding the lateral cutoff,
phase samples and signed orders. `local` retains all support modes,
`common` keeps only spatially uniform motion. Each `field` has axes
[total, motion increment] × [full, half difference] × signed order.
Each error pair bounds the two observables separately.

Use `modal_errors=True` in `moment_feedback` for intermediate bounds.
For each spatial cosine, dominate error in film temperatures by the
static support impedance at that wavenumber, contact resistance and
full film resistance. Add the fixed-source Taylor bounds. Check the
probe range using absolute sums at the readout points. Exact discrete
orthogonality on both grids converts modal errors to RMS errors.
Multiply layer errors by reflection derivative bounds and use the
support transfer on each heat-flow error. The receiver weights have
unit normalized RMS. This does not estimate aperture quadrature error.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228816739).
Run `python -I tests/guided_moment_bands.py` and
`python examples/guided_feedback_bands.py`. At 2048 midpoints and 128
phases, degree 2 remains unresolved. Degrees 4 and 8 bound 20/32
and 32/32 observables to 1% of computed magnitude + 1e−11. Even after
allowing both field errors the common motion approximation is excluded
in 12/16 and 16/16 differential tests. These bounds concern deposition
depth in the fixed discrete model only, excluding rounding.

逐横向模以静态热阻控制温差，读出网格用离散正交性换成均方根误差，
分别传播到反射与支承运动。2048 中点与 128 相位下二阶仍未决，
四、八阶确认 20/32、32/32。计入两种读出的误差后，统一运动在
差分通道仍分别排除 12/16、16/16。仅限深度截断与反馈，不含
口径求积、驱动时空离散和舍入误差。

### Continuous probe integral / 连续探测积分

In `feedback_bands` set `strips=(time, space)` to integrate the
probe over a full period and aperture. The inputs are analytic
half-widths in temporal phase and θ=πx/L respectively. The feedback
grid stays fixed. For the real temperature range, interpolate between
neighboring midpoints (even extension at both ends), adding the
curvature remainder.

Integrate the cosine interpolant at each real phase sample. Its
constant term gives the aperture average. The signed half integral
of mode m>0 has weight 2 sin(mπ/2)/(mπ). For complex θ within width b,
each cosine changes by at most sinh(mb). Propagate this spread into
a complex reflection disk and a phase magnitude allowance. If M
bounds the field, cosine coefficients have modulus at most 2M exp(−mb).
Beyond degree N−1, each omitted mode and its midpoint alias have
integral weights at most one. Their sum is bounded by
4M exp(−Nb)/(1−exp(−b)). Add the temporal Fourier alias bound for
the spatially integrated field using real x. The feedback perturbation
still uses RMS orthogonality, now over continuous coordinates.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228861009).
Run `python -I tests/guided_moment_bands.py` and
`python examples/guided_continuous_bands.py`. With analytic widths
0.35 and 4/1024 radians, 128 phases and N=2048 both degree 4 and 8
resolve 0/32 because of the spatial tail. At N=8192 they resolve
20/32 and 32/32 and exclude common motion in 12/16 and 16/16
differential tests, at the same 1% + 1e−11 thresholds. The direct
2048 midpoint results differ by up to 1.830e−11. This adds continuous
detector integration only. The finite thermal feedback grid, optical
layer means, and exclusion of rounding still apply.

用余弦插值解析积分左右半口径，按横向复条带界定舍弃模及别名，
另按时间复条带界定积分场的时间别名。2048 点四阶与八阶均
0/32，8192 点分别 20/32 和 32/32；差分读出排除统一运动
12/16、16/16。仅探测积分连续，热反馈仍限固定网格，不含舍入。

### Untruncated periodic diffusion / 全阶周期扩散

`guided_moment_continuous.continuous_feedback` takes the moment-cycle
settings plus a temperature radius, analytic time half-width `strip`
and lateral residual cutoff `expansion`. The center is the returned
finite temperature series. The target has exact depth deposition and
all thermal orders in time and x. **Each segment and optical layer
still uses its mean temperature to set a single index.**

1. Evaluate the pump again at the center. Compare the resulting
   thermal response to the center, including Taylor remainder. For
   real perturbations within the ball, use a uniform bound on the
   loss-density derivative in each layer and the positive static
   full-face response. This gives a local gain g.
2. Extend the pump to complex time phase by pairing each analytic
   field with the conjugate at conjugated phase. Bound traveling waves
   over the depth and use the DC temperature plus a cosh-weighted
   harmonic spread. Count both omitted harmonics and their aliases.
   Propagate that absolute source error by the full positive heat map.
3. Bound internal source jumps per normalized strip width using the
   illumination contrast and optical derivative along the segment
   joining neighboring temperatures. Bound each sampled time coefficient
   by the lesser of the real envelope and the sum over its analytic
   aliases. Use the pointwise volume bound on the spatial cosine tail.
   Strip averaging can supply an additional factor 2/(πm width).
4. The largest sampled residual minus the tails gives a lower bound.
   If it exceeds (1+g) times the radius, the ball excludes a fixed
   point. The upper bound uses absolute temporal sums and the usual
   (1−g) test. These statements exclude rounding.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228919183)
and [exclusion](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228954268).
Run `python -I tests/guided_moment_continuous.py` and
`python examples/guided_moment_continuous.py`.

At 1024 residual modes all eight cases remain unresolved. Increasing
the residual calculation to 4096 at the same center, all four 10 mK
balls contain a local periodic solution. All four 10 µK balls, initially
unresolved by the upper bound, are excluded by lower residuals above
1.145 mK. For analytic widths 1.5 and 2 rad the largest upper errors
are respectively 4.941 and 4.882 mK. A tiny last iteration step on the
finite grid misses this discrepancy.

在同一有限温度中心重算泵浦，按复时间条带控制时间截断与别名，
按相邻条带的光强和温差控制体热源跳变与空间尾。用正热核传播
光学导数与时间残差。目标覆盖全部扩散阶及层内真实行波耗散，
但折射率仍由各段各层均温决定。1024 阶残差求积 8 项未决，
4096 阶下 10 mK 球 4 项均过，10 µK 球原先未决的 4 项由残差
下界全部排除。有限迭代步差小不能代替全阶误差界。

### Short lateral periods / 短横向周期

At large |u| the first omitted even or odd term may grow. Both
`moment_response` and the cyclic gain calculation now accumulate those
terms until the next ratio is below 0.8. Then use the geometric
bound. The present implementation supports |u|≤16. It uses the
same moment convention at every resolution.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228994318).
Run `python -I tests/guided_moment_transfer.py` and
`python examples/guided_high_modes.py`. For equivalent 10 mW in
the last layer, compare a sheet at 0.999 of that layer and a uniform
source. At spatial orders 10240, 16384, 24576 and 32768, DC and
474.342 kHz rounded, all degrees 8, 16, 24 enclose the direct
responses within additional floating comparison tolerances of
1e−12 K and 1e−15 W. Temperature bounds meet 10 µK in 16/16 at
each degree. Support bounds meet 1 nW in 0, 8 and 16 of 16.

短周期下首个舍弃项可能仍在增大。按奇偶各自累加至下一项比值
低于 0.8 再用几何上界，现覆盖 |u|≤16。末层片源与均匀源、四个
横向阶、两个时间频率下温差界各过 16/16，热流界随 8、16、
24 阶分别过 0、8、16 项。

### Frozen correction / 固定高低阶温差修正

In `continuous_feedback`, `corrections` counts outer corrections
(default zero). At the current temperature evaluate the fine and
coarse maps on the same phase nodes. Hold the fine-minus-coarse
temperature series fixed while iterating the coarse map from that
state. Recompute the fine residual at the resulting center. Only
this last residual enters the full heat test. `depth_degree`
selects the fine degree, defaulting to the coarse one. The spatial
cutoffs are `expansion` and `modes` respectively. `defects_K`
lists sampled differences before tail allowances. Set
`return_center=True` to get the final temperature rise series with
axes [temporal order, segment, layer]. The correction affects the
center only. It supplies no separate bound on convergence.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229021988).
Run `python -I tests/guided_moment_continuous.py` and
`python examples/guided_defect.py`. At 1024 coarse modes, degree 8,
one correction with degree 24, 64 phases and an analytic half-width
of 2 rad reduces the sampled differences from over 1.36 mK to below
0.27 µK. At 16384 fine modes the first drive remains unresolved at
10 µK and the second has an upper error of 8.038 µK.
At 24576 fine modes both tests pass with error bounds 3.612 and
2.910 µK. The original 1024-mode centers retain their exclusions.

固定细粗热映射之差，在粗网格上重迭代后重新计算细网格残差，
不由修正量推断收敛。一次 24 阶深度矩修正，采样差从超过
1.36 mK 降至小于 0.27 µK。16384 模下第一项仍未决，第二项
温差界 8.038 µK。24576 模两项温差界 3.612、2.910 µK。
原 1024 模中心的排除结果保留，仍按段和层均温确定折射率。

### Detector with untruncated heat feedback / 全阶热反馈的读出

`guided_full_bands.full_bands` accepts the continuous feedback settings,
probe coating, mechanics, time samples, signed orders and a list of
probe resolutions. Each resolution supplies the detector's retained
lateral `modes`, `midpoints` and analytic `strips`. Check the status
of each result separately. The pump index uses strip and layer
means. The local probe index uses the layer mean **at each x**.

Propagate the optical derivative times the feedback error, plus
the omitted and aliased temporal density, by the positive heat map.
Their layerwise point bounds also control RMS in space and time.
Apply the all-order support gain at each deposition depth and sum
these errors. For nominal sampled source modes above the detector
cutoff M the temperature cosine amplitudes are bounded by C/m³ from
the internal source jumps and volumetric heat comparison. The support
transfer has inverse-square decay in the same evanescent region,
again yielding inverse cubes after the source jump factor. Thus a
normalized RMS tail bound is C/√(10 M⁵). For temperature range checks
use the larger C/(2 M²). Include the Taylor errors at retained modes
and the same continuous detector integration bounds as before.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229078098).
Run `python -I tests/guided_full_bands.py` and
`python examples/guided_full_bands.py`.
With the 24576-mode corrected thermal centers, the 1024 and 4096
mode detector calculations confirm 14/32 and 16/32 to 1% + 1e−11
respectively, excluding common motion in 8/16 and 12/16 differential
tests. At 4096 modes the remaining temperature RMS tail still
reaches 17.71 µK. The spatial analytic allowance for motion
increments increases with cutoff at fixed midpoint-to-mode ratio.
This explains why increasing resolution need not improve every bound.

泵浦反馈仍用条带层均温，探测用每个横向位置处的层均温。将时间尾、
温度反馈引起的体源变化、横向三次倒数尾、层内截断和连续探测积分
分别控制。24576 模修正中心下，探测保留 1024 与 4096 模分别确认
14/32、16/32，差分排除统一运动 8/16、12/16。固定采样数与模数
之比时运动增量的求积界可能变宽。未计浮点、模型误差。

### Signed spatial weights / 带符号空间权重

`full_bands` keeps its original errors and returns
`local_alternatives` and `common_alternatives` with three more
absolute error pairs. All use the same fields and thresholds.

* `weighted`: for an even N, mode N vanishes at the nodes and has
  zero integral. For N<m<2N the midpoint alias is minus mode 2N−m.
  Both full-aperture weights vanish. In the differential channel
  the even terms vanish and the odd terms have weight error
  (2/π)(1/(2N−m)−1/m). Sum this against the analytic coefficient
  bounds, retaining the original geometric bound from 2N onward.
* `signed`: split the reflection derivative into its constant disk
  center and the remaining disk radius. The bare linear temperature
  contribution above cutoff M vanishes in the full aperture and is
  bounded by 2C/(3πM³) times the absolute derivative center sum in
  the differential aperture. This follows from summing inverse
  fourth powers. Use the original RMS tail for the disk radius and
  the phase increment. Retain the better bound for the total.
* `joint` applies both changes. Either aperture may use the shared
  conservative error. These estimates still exclude roundoff.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229139427).
Run `python -I tests/guided_full_bands.py` and
`python examples/guided_full_bands.py`. Full plus differential
passes out of 32 for 1024 / 4096 modes are 14 / 16 originally,
16 / 20 weighted, 18 / 20 signed, 20 / 25 jointly. Both joint
comparisons exclude common motion in 12/16 differential tests.

保留原误差。按余弦高阶与其折叠阶的真实半差权重求积；另将反射
导数盘中心分离，利用高阶对全口径的线性贡献为零，半差权重随
阶数衰减。相位增量与导数盘余量仍按均方根控制。1024 和 4096
模联合界各确认 20/32、25/32，均排除统一运动差分 12/16。

### Projecting support motion / 按接收阶投影支承运动

On a bounded row, `local_projection.error` and `common_projection.error`
match the complex field layout (total or increment, full or signed half
difference, requested temporal order). They keep the joint temperature
and quadrature allowances above. To isolate the effect of motion, first
change the reflection at the nominal path. Then multiply the true
reflection by the change of phase factor.

Let D bound the space-time RMS phase error, B bound the magnitude of
the nominal phase factor minus one, and c,R denote the reflection disk.
Project the linear term i c times phase error. The remaining field error
is at most (R + |c| B) D + D²/2 by passivity and the real phase Taylor
remainder. The output includes this `remainder`, projected phase bound
`linear_phase` and the better of the refined and original `motion` bounds.

For source error, each nonzero temporal order uses at most half the
squared norm because deposition is real. The full aperture selects the
constant spatial mode. For the half difference, multiply each odd
support transfer magnitude by 2√2/(πm) and take the Euclidean norm
in the orthonormal cosine basis. The interface flux gain per deposited
watt is at most one by positivity of diffusion at each lateral mode
and its static flux balance. Beyond M use the global gain with
Σ m⁻² ≤ 1/M. For uncomputed temporal orders retain the global gain.
Keep spatial and depth remainders at their original RMS bounds.
Common motion has zero signed linear projection, though its product
with the varying reflection need not vanish.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229395390).
Run the same full-band example and test above. At 1024 and 4096 modes
the projected estimates confirm 24 and 30 of 32. The higher drive
frequency still leaves both second-order signed-aperture totals
unresolved at 4096 modes. Common motion is excluded for 12 of 16
differential comparisons at each resolution.

用反射盘中心乘相位误差作为线性项，按时间阶和口径分别投影，
余量计入反射盘半径、名义相位变化与二阶误差。实源的非零时间
阶与反向阶能量相同，全口径只取横向零阶，半差只取奇数阶。
原联合界保留，投影界在两档各确认 24、30/32。高频半差总场的
正负二阶仍未决。两档都在 12/16 半差比较中排除统一运动。
仅针对合成 200 mW 条带、光层均温反馈，不含连续深度折射率、
舍入或真实材料误差，600 mW 越温结果不变。

### Continuous depth index at steady state / 稳态连续深度折射率

Install NumPy and SciPy. Run `python -I examples/guided_depth_index.py`
and `python -I tests/guided_depth_index.py`. The callable
`os_photonics.guided_depth_index.depth_index` takes the same pump,
thermal data, bath and incident watts as `operating_point`. Thermal
count and capacities are unused. Supply initial `nodes`, `max_nodes`
and `tolerance` for the normalized ODE residual in SciPy solve_bvp.
The returned residual is the largest interval RMS relative residual,
not a bound on the error in K or W.

With x from 0 to 1 across physical thickness d, b = 2πd/λ and complex
index N(T), the electric and vacuum-impedance-scaled magnetic fields
satisfy E′ = i b H, H′ = i b N² E for exp(−iωt). The vacuum wave has
unit incident amplitude, E + H = 2 at the front. The rear has only
the outgoing wave, H = n_sub E. The conducted fraction f satisfies
f′ = b Im(N²)|E|² and f(0) = 0. For incident P watts, area A and
film conductivity k, T′ = −Pd f/(Ak). Contact and support resistances
in series set the rear temperature above the bath using P f(1).
All absorbed power becomes local heat. Search iterates use clipped
temperatures for N. If the final temperature spline leaves the material
range at any endpoint or interior extremum, `unresolved_range` returns
no physical solution. Mesh or solver failure gives `unresolved`.

[Registered study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229465501).
The 17/33 initial meshes use tolerances 1e−6/1e−9 with 2049 nodes
maximum. At 40 and 200 mW they agree to 1 µK and 1 nW. The 600 mW
DC power difference is 1.646 nW, so the comparison is unresolved.
Against the finer mesh at 40 and 200 mW the single-cell model misses
both 10 µK and 100 nW. Eight cells at 200 mW give +7.470 µK but
+245.3 nW. The other eight-cell case and all 16/32/128-cell cases
at those two drives meet both thresholds. The cell comparison changes
both index and heat deposition. The test separately integrates a cold
fixed-index Airy field with a static heat kernel. No uniqueness,
stability, modulated or laterally varying response follows.

真空正入射，膜内复折射率随当地温度变化，联立一维 Maxwell 方程和
稳态热传导，前端绝热，后端经接触和支承导热至恒温浴。温度样条含
内部极值越界即不返回物理解。合成 40、200 mW 两档网格差达到
1 µK 和 1 nW 要求，600 mW 稳态功率差 1.646 nW，未作模型比较。
200 mW 八格均温和均匀热源近似顶温差 +7.470 µK 过 10 µK，吸收
差 +245.3 nW 超过 100 nW。两种近似同时改变。未验证唯一性、
稳定性和横向变化，原三项 600 mW 调制越温仍未决。

### Separating steady depth errors / 拆分稳态深度误差

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229527569).
Run `python -I examples/guided_depth_split.py` and
`python -I tests/guided_depth_split.py`. Compare three solutions.

* A uses `operating_point` with layer-mean indices and uniform loss.
* B uses `guided_depth_index.layer_index` with the same arguments and
  indices evaluated at each layer's own updated mean temperature.
  A watt deposited at fractional depth s contributes (1−s) times the
  layer resistance to its temperature drop, and (1−s²)/2 times that
  resistance to its mean above the rear. Two depth moments of the
  standing-wave profile suffice. The residual tests iteration only.
* C uses the continuous depth index above. The signed differences
  A−B and B−C include the changed operating point at each substitution.
  Cancellation is 1−|A−C|/(|A−B|+|B−C|) for nonzero denominator.

At 200 mW with eight layers, A−B and B−C contribute −6.085 and
+13.555 µK at the front, cancelling 62%. Only A meets 10 µK.
For absorption, +108.9 and +136.5 nW reinforce. Both miss 100 nW.
Across ten cases at 40 and 200 mW, A meets the temperature and
absorption targets in 8 and 7, B in 7 and 7. The periodic test at zero
modulation uses another heat kernel with shared optical
moments. DC 600 mW and the modulation failures remain unresolved.

A 使用层均折射率和均匀沉积，B 保留层均折射率，按驻波耗散的
一、二阶矩计算温度，C 连续深度反馈。200 mW 八格顶温误差
−6.085 与 +13.555 µK 抵消约 62%，仅 A 达到 10 µK。吸收误差
+108.9 与 +136.5 nW 同向叠加，两法都超过 100 nW。对照零调制
周期热核时共用光学矩，未验证动态稳定性。600 mW 未决项保留。

### Rear shooting and temperature range / 反向射击与材料温区

Run `python -I examples/guided_shoot.py` and `python -I tests/guided_shoot.py`
with NumPy and SciPy. `guided_shoot.shoot` uses the steady pump,
thermal, bath and incident power above. Supply a fixed number of RK4
`steps` and a `residual_limit` on both incident-power normalization
and front heat flux, in fractions of incident power. The returned
reflection refers to the front vacuum interface.

For a real transmitted amplitude u and trial absorbed fraction a,
start at x = 1 with E = u, E′ = i b n_sub u. Integrate E″ = −b²N² E
toward vacuum. Recover conducted power from the optical flux difference
P [a + n_sub u² − Im(E* E′)/b], with E* denoting the complex conjugate.
The rear rise equals aP times the contact and support resistance.
Solve for u and a using unit incident power fraction and zero front
conducted flux. Trial index evaluations clip temperature, and a final
trajectory with any RK stage or endpoint outside the material interval
returns no physical values. This only checks sampled stages.

[Initial comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229587906).
At 40 and 200 mW both the original meshes and 128/256 shooting steps
agree to 1 µK and 1 nW. At 600, 620 and 640 mW both methods separately
miss 1 nW, even though their finer solutions agree. At 600 mW the
differences are 1.646, 1.317 and 0.086 nW respectively. The complex
reflection differences in shooting and cross-checks stay below 1e−8.

[Additional comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229606109).
Adding 512 steps and a collocation run starting at 65 nodes, tolerance
1e−10 and 4097 maximum nodes, each method agrees with its preceding
fine run and the two agree with each other on those five powers.
At 660, 680 and 800 mW all grids return unresolved_range. These
observations do not establish a limiting power, error enclosure,
unique branch or dynamic stability. Both methods share the same
constitutive assumptions and input validation.

从背面以实透射振幅和吸收份额为未知量，反向积分标量波动方程，
由光学通量差计算热流。真空面检验入射归一和绝热条件，最终各步
与中间阶段温度越界不输出物理量。600、620、640 mW 原两档配点与
128/256 步各自功率差均超 1 nW，细档彼此却过。追加配点与 512 步
后，40、200、600、620、640 mW 的新两档及交叉检查均过。660、
680、800 mW 均超域未决。不能据此推算功率上限或外推至调制越温项。

### Small-signal depth feedback / 连续深度小信号反馈

Run `python -I examples/guided_depth_harmonic.py` and
`python -I tests/guided_depth_harmonic.py` with SciPy and NumPy.
`guided_depth_harmonic.depth_harmonic` takes the steady `depth_index`
settings plus `frequency_Hz` and a real incident `peak_W`. The complex
peak phasors multiply exp(+iΩt) before taking the real part. Read
`top_K` for the front temperature change, `absorbed_W` for integrated
deposition and `support_W` for heat through the rear contact.

For the steady optical carrier, set Z = N² and L = b Im(Z)|E|².
Linearize the carrier's real and imaginary quadratures separately,
so each has its own complex phasor. The incident carrier stays
normalized. The heat source variation is L δP + P δL, where

    δL = b [ Im(2 N N_T) |E|² θ
             + 2 Im(Z) (Re(E) δE_real + Im(E) δE_imag) ].

Here θ is temperature modulation. Subtract iΩ times film heat capacity
times θ from the source to obtain the heat-flow gradient in fractional
depth. The rear load combines the contact and the finite support
diffusion impedance. `frozen=True` sets N_T to zero in this perturbation
only. The temperature guard uses extrema of cubic Bernstein controls
for the steady temperature and the largest magnitude of the harmonic
controls. It encloses the interpolants only, without numerical errors,
higher harmonics or a stability guarantee.

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229724401).
Two synthetic powers (40 and 200 mW), each at 1% peak and frequencies
0, 0.1, 0.5 and 1.75 times √1000/(4e−4) Hz, give 24/24 grid comparisons
within 1e−7 K or 1e−9 W. The zero-frequency rear-shooting derivative
passes 6/6. The cold constant-index Airy and matrix-exponential heat
control passes 24/24. Freezing index perturbations at the hot state
meets 1% plus the absolute thresholds only at 40 mW for the two
highest frequencies, 6/24. No 600 mW modulation was extrapolated.

以稳态光场实部和虚部分别线性化，热频复幅采用正时间指数，输出
顶温扰动、总吸收和进入支承热流的峰值复幅。插值多项式温区检查
不包含离散误差和高次项。40、200 mW 各四频，网格与冷态独立核
各过 24/24，零频反向射击导数过 6/6。冻结热稳态上的折射率变化，
加 1% 相对余量仅过 6/24，均为 40 mW 最高两频。不推断有限幅
调制或稳定性，600 mW 越温项保持未决。

### Independent harmonic flux check / 小信号动态通量复核

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229856983).
Run `python -I examples/guided_flux_shoot.py` and
`python -I tests/guided_flux_shoot.py` after installation.
`guided_flux_shoot.flux_shoot` uses the same drive and thermal settings
as `depth_harmonic`. Supply `steady_steps` and `steady_limit` to the
rear shooting calculation. Supply `steps` for forward RK4 and
`condition_limit`, `residual_limit` for its boundary solve.

Start with the steady reflection and temperature found by rear shooting.
Propagate the scalar Helmholtz field and its real optical quadrature
variations toward the substrate. With normalized flux S = Im(E* E′)/b,
the absorbed modulation up to x equals

    δP [S(0) − S(x)] + P [δS(0) − δS(x)].

Subtract iΩ times the accumulated thermal energy variation to get
conducted watts. Use columns for the two front reflection variations,
front temperature and imposed drive. Determine the first three amplitudes
from the outgoing optical and thermal contact conditions at the rear.
The equations use fractional-depth electric derivatives and kelvin.
The condition number depends on this scaling. The residual is the
largest absolute component in these units. Separate DC power and field
defects check the return to the rear. Examine them under refinement.

For the two drives and three nonzero frequencies above, 128 versus 256
steps and 256 steps versus direct dissipation collocation each meet
18/18 amplitude limits. Zero frequency and frozen controls also agree.
Across all 32 shooting runs, condition numbers are 3.41–5.35,
boundary residuals ≤7e−18, DC power defects ≤2.03e−10 W and field
defects ≤2.54e−9. Only RK stages and endpoints are range checked.
A well-conditioned forced solution at sampled real frequencies can
coexist with growing free modes. No pole search, decay estimate or
finite-amplitude stability test was made.

反向射击取得稳态，再正向积分标量波动方程及扰动。用光通量差
减去累计储热变化率求导热功率，联立背面出射与接触热阻条件。
两功率三非零频，射击步数加倍及与直接耗散配点的比较各过 18/18。
另核零频与冻结对照。条件数与单位有关，有限频点受迫解不能
排除自由增长模态。温区仅核对积分阶段和端点，未外推 600 mW。

### Free thermal modes / 自由热模态

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230053631).
Run `python -I examples/guided_free_heat.py` and
`python -I tests/guided_free_heat.py`. The `guided_free_heat.free_heat`
arguments match `operating_point` plus `support_cells`. Film cells
use thermal count. Each optical cell uses its center temperature and
deposits its watts at that node. Heat capacities are lumped. Connect
centers by half-cell resistances in series, add contact resistance,
insulate the front and terminate the last half cell in the bath.
The steady solve sums thermal drops from rear to front.

With C diagonal heat capacities, K conductance matrix and J the
absorbed power derivative padded by zeros in the support, linearize
at that discrete steady state. For y = √C δT use

    y′ = M y,    M = C^(−1/2) (J − K) C^(−1/2).

The largest real part of the eigenvalues of M sets the asymptotic
exponential rate. `mode_K` has unit capacity norm, arbitrary phase
and no prescribed physical amplitude. `energy_rate_per_s` is the
largest eigenvalue of (M + Mᵀ)/2. It bounds the logarithmic growth
rate of the capacity norm, or half that of its square. These are
floating-point estimates. `difference_K` switches to centered
derivatives. The optional multiplier changes J only. Values 0 and 40
are frozen and artificial growth controls on the same branch.

Use 8/64, 16/128, 32/256 film/support cells. At 40 and 200 mW
the finest leading rates are −24041 and −21843 per second, compared
with −24589 frozen. All three grids give negative symmetric-part
maxima for both nominal powers. The artificial controls give +7920
and +1609684 per second on the fine grid. All six final refinement
comparisons agree within 1%, and all 18 derivative checks at ±0.001 K
agree within 0.1%. The first four modes of a matched homogeneous
insulated-to-bath rod agree with the discrete cosine formula.

This continuous-time calculation covers all modes on each finite grid.
All sampled eigenvalues were real. The fastest decay reaches about
3.53e11 per second on the fine grid. Modes below cell scale and
optical delays are absent. No finite frequency band of the continuum
is certified. Backward Euler steps of 1 and 0.1 µs are checked only
on the leading mode against exp(Re λ Δt). Both miss 1% magnitude
accuracy on all three artificial 200 mW cases, despite indicating
growth. The coarse step also reverses sign there. These tests give
no nonlinear, continuum or laterally varying stability guarantee.

对膜和支承分别作中心有限体积离散，从同一离散稳态求无外加
扰动时的全部线性模态。容量范数下对称部最大特征值为负，支持
给定离散模型的衰减。40、200 mW 最细主速率约 −24041、−21843
每秒。光热导数人为放大 40 倍后两项均增长，仅作辨错对照。
200 mW 人为增长项的隐式欧拉两档单步放大幅值均超 1% 误差，
粗档还变号。未覆盖连续空间高阶、光学延迟、非线性稳定性，
不外推 600 mW 调制越温案例。

### Projecting temperature errors / 按接收阶投影温度误差

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230469994).
Run `python examples/guided_full_bands.py` and
`python -I tests/guided_full_bands.py` after installation.
The `local_temperature` and `common_temperature` entries keep the
previous motion estimate. In the total field only, separate the term
with constant complex reflection gradient and unit motion phase.
For a real source error with temperature bounded by B, each nonzero
signed Fourier component is bounded by B/√2 from conjugate pairing.
For depth quadrature error at order j take only the corresponding
coefficient. The full aperture takes spatial degree zero, and the
half difference takes odd degrees m with absolute weight 2/(πm).
If the harmonic temperature tail is bounded by Cⱼ/m³ above M, this
adds at most 2Cⱼ/(3πM³) to the latter. Cⱼ uses the sampled source
jump envelope including aliases. The derivative disk radius and
nominal phase variation still multiply the entire RMS error. The
reported error takes the tighter of the two bounds, excluding
roundoff. An independent split Gauss rule and real-tone DFT check
the weights including DC and both signs.

For the 200 mW study at frequency ratios 0.1 and 0.5 the original
motion projection still passes 24 and 30 of 32 at M = 1024 and 4096.
Temperature projection gives 26 and 32. The coarse half differences
at ±2 remain unresolved at both frequencies, as do the coarse full
aperture totals at ±2 for 0.5. At 4096 and 0.5 the half-difference
total errors at ±2 drop from 2.68e−10 to 1.80e−10 against limits of
about 2.22e−10 and 2.15e−10. Common motion is excluded in 12/16
coarse and 14/16 fine half differences by the same 1% plus 1e−11
rule.
The held ratio 0.3 at M = 4096 passes 16/16 with either projection,
excluding common motion in 6/8 half differences. No inference to
continuous local pump indices or hotter drives follows.

按时间阶和横向余弦阶投影反射导数中心项，保留导数盘变化、
名义相位与全均方根误差。原两频细档从 30/32 到 32/32，
粗档仅 26/32。半差总场 ±2 在粗档两频仍未决。留出频率比
0.3 的细档两法均过 16/16，半差排除统一运动 6/8。未计舍入，
仍以分段分层均温驱动泵浦，不能外推连续深度反馈或 600 mW。

### Continuous-depth characteristic function / 连续深度特征函数

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230511357).
With NumPy and SciPy, run `python -I examples/guided_depth_modes.py`
and `python -I tests/guided_depth_modes.py`. The callable
`guided_depth_modes.depth_modes` takes the steady `depth_index` inputs,
a positive RK4 step count `steps` and a differential index `multiplier`.
On success call `result["determinant"](rates_per_s)` on real or complex
rates s for exp(s t). The determinant is a numerical residual in a
fixed basis. Its magnitude alone cannot establish proximity to a mode.

Use the steady collocation solution and the same instantaneous optical
linearization as in `depth_harmonic`, with zero input modulation. At the
insulated front use independent columns for reflected electric
quadratures and temperature. Propagate through the film with storage
rate s times heat capacity and direct differential dissipation. Match
both outgoing optical quadratures at the rear. The third condition
is zero temperature perturbation at the bath. For rear film temperature
θ, conducted watts F, contact resistance R in K/W, support height H,
conductivity k, volumetric capacity C and area A the residual is

    cosh(u)(θ − R F) − sinh(u)/u · H F/(A k),   u² = s C H²/k.

Both factors are entire in s. Using a tanh impedance would introduce
poles into the argument count. The real-root scan brackets sign changes
in [−10⁵, 2×10⁶] per second every 10⁴ per second. The two counterclockwise
circles have center and radius (0, 10⁵) and (10⁶, 10⁶) per second.
Double film steps and contour samples together from (64,128) to
(128,256). Accept repeated counts only if neither contour hits zero,
the largest principal phase step stays within π/2 and the turns agree
with an integer to 1e−8. These are sampling diagnostics. They cannot
exclude missed turns, tangencies or unstable rates outside the circles.

| Input | Nominal real rate /s | Frozen /s | Artificial ×40 /s |
|---|---:|---:|---:|
| 40 mW | −24041.048 | −24589.455 | 7919.542 |
| 200 mW | −21842.774 | −24589.455 | 1608534.432 |

All six bracketed rates meet 1e−4 relative refinement and agree to
1% with the independent 32/256 finite volumes (worst 0.0715%).
A homogeneous frozen rod with zero contact resistance independently
checks the normalized determinant against cosh for complex arguments
and the first four real roots. The origin disk gives one turn except
for 200 mW ×40, which gives zero. The right disk gives one turn under
both artificial drives and zero for the resolved nominal and frozen
cases. Only 11/12 comparisons pass. At nominal 200 mW the coarse right
disk phase step reaches 1.5972 rad, leaving its count unresolved.
[Additional samples](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230593938)
at 512 and 1024 on that disk with 128 film steps give zero turns,
maximum steps 0.6281 and 0.3325 rad. No claim of global linear or
nonlinear stability, finite-amplitude response or device validation.

连续膜稳态配点后，联立光场实虚扰动、温度和热流，穿过接触与
支承到恒温端，以三列边界行列式检验自由模态。两功率三种微分
倍率的实根均与有限体积相差不足 1%。原两档圆周绕数仅过 11/12，
200 mW 标称右圆粗档相位步超限。另加密至 512、1024 点时均为
零圈，仍不能排除漏采、圆外模态或有限振幅不稳定。倍率 40 仅为
人为增长对照，不对应实测，不外推 600 mW 调制越温工况。

### Finite modulation through the film / 有限幅度周期解

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230641164).
After installation run `python examples/guided_depth_cycle.py` and
`python -I tests/guided_depth_cycle.py` with NumPy and SciPy.
Use `guided_depth_cycle.depth_cycle` on a uniform film, taking pump
and thermal data from `guided_cycle.example()`. The input watts are
`incident_W + peak_W cos(2π frequency_Hz t)`. The front temperature
in K, absorption and support heat in W are arrays from zero to
`order`. Element zero is the mean. The others are **peak** phasors
multiplying exp(+i j Ω t) before taking the real part.

At each of `phases` equidistant times solve E″ + b² n² E = 0 on
Chebyshev–Lobatto nodes in normalized depth using differentiation
matrices of degree `degree`. Impose E′ + i b E = 2 i b at the
front, E′ = i b n_sub E at the rear. This assumes unit incident
electric amplitude referenced to the vacuum surface, optical
exp(−i ω t), b = 2π thickness / vacuum wavelength. Multiply
b Im(n²)|E|² by instantaneous input watts. For each retained Fourier
coefficient solve θ′ = −R F, F′ = loss − i j Ω C θ for film resistance
R and heat capacity C, with insulated front and contact plus support
diffusion impedance at the rear. Compare integrated absorption with
incident minus outgoing powers, and with rear heat plus storage.

Start at bath and stop within `steps` when the absolute coefficient
sum of the temperature update is within `tolerance_K`. The same norm
around the real constant term screens the full polynomial for material
range. A range failure can reflect a loose bound or an intermediate
iterate. Neither convergence nor this range test controls omitted modes,
aliasing, rounding, branch stability or lateral nonuniformity.

For 40 and 200 mW at ratios .1, .5, 1.75 and modulation fractions
.01, .2 and held .6, the first harmonics pass all 54 refinement checks
from 12/32/8 to 20/64/16 (degree/phases/order) at 0.1 µK and 1 nW.
All 54 agree with the small-signal calculation within those limits
plus 1% of the respective linear amplitude. The held fixed-index Airy
and thermal matrix exponential checks pass 18/18 at the absolute limits.
At 200 mW, .1 and .6 the surface mean shifts up 52.8 mK from the
steady shot and the second harmonic reaches 22.9 mK. The first harmonic
test does not cover either. At 600 mW, 1.75 and .6 both grids return
`unresolved_range` with an upper estimate of 320.188 K.

在深度 Chebyshev 节点上逐相求瞬时全波场，再按热谐波求温度和
热流。返回均值和各正阶峰值相量。两功率、三频、三振幅的一阶
网格及小信号比较各过 54/54，但 200 mW 低频 60% 调制使均温
上移约 52.8 mK，二阶达 22.9 mK。600 mW 的两档温区检查均未过。
判据只覆盖截断多项式，不证明实际越温、稳定性或设备性能。

### Two shooting directions for a periodic film / 周期膜双向射击

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230680819).
Run `python examples/guided_cycle_shoot.py` and
`python -I tests/guided_cycle_shoot.py` after installation.
`guided_cycle_shoot.cycle_shoot` uses the same physical inputs,
Fourier convention and units as `depth_cycle`. Here `steps` controls
the number of depth intervals and `iterations` limits feedback updates.

Start with unit outgoing electric amplitude at the substrate and
integrate the wave equation backwards by RK4 for every pump phase.
Normalize the flux Im(E* E′)/b by the squared incident amplitude.
The difference from the front flux gives cumulative absorption A(x)
in watts after multiplying by instantaneous incident power. For each
harmonic integrate temperature rise θ and cumulative storage rate S
forward from zero with

    θ′ = −R (A − S),   S′ = i j Ω C θ.

Add the homogeneous solution (cosh(μx), μ sinh(μx)/R), μ² = i j Ω C R,
times the front temperature rise that enforces the rear impedance.
Cubic Hermite midpoint values couple the two integrations. Check the
temporal amplitude sum on all Bernstein controls of every updated
temperature cubic for the material range. The update stopping test
uses only endpoints and midpoints. The comparison with spectral
collocation changes the optical normalization, heat source evaluation,
depth method and Fourier grid. Both assume the same instantaneous
optics, linear support impedance and periodic fixed point.

For 60% modulation at the original six power-frequency pairs, plus
120 mW at .3 and 40% held separately, compare the mean and first
two peak phasors in K and W against 0.1 µK and 1 nW. The 48-phase,
12-order shot at 128 steps agrees with all 63 spectral values.
The change from 64 steps passes only 44/63. All three held means
miss refinement, as do all 200 mW means.
[Additional refinement](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230746443)
to 256 steps passes 63/63 against 128 and 63/63 against collocation.
At 128 steps ignore the shift relative to steady collocation or
ignore the second harmonic separately. With an extra 1% of each
fundamental magnitude the respective scores are only 13/21 and 16/21.
Even the held temperature shift of 4.85 mK exceeds this budget.
These comparisons do not establish stability or accuracy between
tested inputs, and the 600 mW temperature limitation remains.

从背面反向积分光场并归一化，以通量差求累计吸收，再从正面
积分温度与累计储热率，独立检查平均值、一阶和二阶。64 到 128 步
仅过 44/63，128 到 256 步及两细档对谱配点均过 63/63。允许一次项
幅值的 1% 加原绝对限，忽略均值漂移和忽略二阶分别仅过 13/21、
16/21。留出 120 mW 表温均值漂移 4.85 mK 也超限。没有实际测量
或稳定性结论，600 mW 越温项仍保留。

### Driven thermal stability / 周期光热稳定性

[Study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230851386).
Run `python -I examples/guided_floquet.py` and
`python -I tests/guided_floquet.py` with NumPy and SciPy installed.
The function `guided_floquet.floquet` uses the cell centers, capacities
and resistances of [free heat](#free-thermal-modes--自由热模态).
For incident watts P + p cos(2π f t), solve the periodic state first.
At each iteration calculate absorbed cell watts over `phases` times
and solve (K + i j 2π f C) θⱼ = qⱼ from DC through `order`.
The stopping test is the largest cell sum of absolute coefficient
changes including negative orders. Check film temperatures by the
same sum around each mean. `rise_fourier_K` stores one copy of each
nonnegative Fourier coefficient of temperature rise. Double nonzero
terms before taking the real part.

For a perturbation y = √C δT, propagate the same free-heat generator
with the local absorbed-power derivative evaluated on this periodic
trajectory. Multiply `steps` matrix exponentials evaluated at successive
time midpoints, newest on the left. The `monodromy` matrix maps y from
one drive maximum to the next. Its largest-modulus eigenvalue λ gives
`rate_per_s` = f log |λ|. Negative values indicate asymptotic decay
of the sampled linearization. The source iteration itself cannot
establish that decay. `mode_K` has arbitrary phase and unit capacity
norm. The multiplier changes only the perturbation derivative.
A non-unit multiplier is an artificial numerical control.

The seven drives of the preceding study give negative rates on
4/32 and 8/64 film/support grids. At 8/64 and 64 time steps, the
40 and 200 mW rates are about −24039 and −21831 per second.
The held 120 mW drive gives −22938 per second. On its coarse grid,
start direct nonlinear Radau integrations from equal and opposite
leading perturbations with peak cell change 1 and 0.5 mK. Both centered
one-period differences match the propagated vector to 1.05e−6 relative
in capacity norm. This checks one direction and one operating point.
With the two ×40 controls included, 32 to 64 time steps agree to
0.1% in 18/18, and zero modulation agrees with the steady spectrum
within 1e−5 relative in 9/9. Grid differences meet 1% in only 8/9.
At 200 mW ×40 the difference is 5.54%, and still 1.41% on further
refinement to 16/128. Both artificial controls indicate growth.

[Additional control](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230883735).
Run `python -I examples/guided_floquet_gain.py`. At 200 mW the 8/64
steady neutral derivative multiplier is about 6.77441611 by bisection.
Freeze 98%, 99% and 99.5% of it. At frequency ratio .5 and modulation
fraction .6 the driven rates on 16/128 with 128 time steps are
+775, +1150 and +1338 per second. Their steady counterparts are
−668, −337 and −171. All three sign reversals persist at 8/64 and
64 time steps. All three grid and six step changes meet the same
1% and 0.1% criteria.
[Independent integration](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230905303)
keeps the 8/64 base series, evaluates centered cell derivatives at
±1 mK and propagates the variational equation by Radau. The propagated
mode vectors differ by at most 8.52e−6 relative and the projected
rates by at most 0.032%. This synthetic change in the linear equation
illustrates how a steady calculation at mean power can miss growth.
The nominal material has no such observed reversal. No continuous
depth, nonlinear stability, omitted-frequency or rounding bound follows.

沿有限体积周期基态逐相重算吸收导数，再以容量归一的单周期矩阵求
主 Floquet 率。七组标称均衰减，留出点非线性积分复核两档扰动。
原空间加密仅过 8/9，200 mW 人为微分 ×40 加密后仍差 1.41%。
另取稳态临界倍率的 98%、99%、99.5%，平均功率稳态均衰减而
周期扰动均增长，独立差分导数与 Radau 传播也支持反号。只改变
线性化导数，不能据此断言真实材料失稳，亦未证明连续深度或
非线性稳定性。原 600 mW 调制越温限制保留。

### Continuous film under periodic drive / 周期驱动下的连续膜

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8231711268).
With NumPy and SciPy, run `python -I examples/guided_depth_floquet.py`
and `python -I tests/guided_depth_floquet.py` after installation. Use one
BLAS thread. `guided_depth_floquet.depth_floquet` takes the same settings
as `depth_cycle`, a positive perturbation order `sidebands` and optional
derivative multiplier. The returned base includes `rise_fourier_K`,
temperature rise coefficients from DC through order across all Chebyshev
nodes, front to rear. Reconstruct the real rise by doubling positive
frequencies and taking the real part. A failed base has no mode estimate.

For the same 532 nm pump at normal incidence from vacuum, differentiate
the optical boundary problem A E = b at each sampled phase by solving
A δE = −δA E. Both the index change and the field change contribute
to the absorbed watts per unit fractional depth. Fourier transform
the temperature Jacobian J of this source and use the perturbation
exp(s t) Σ θⱼ exp(i j Ω t). At each interior node solve

    θⱼ″ / R − (s + i j Ω) C θⱼ + Σ Jⱼ₋ₖ θₖ = 0

with film thermal resistance R, capacity C, insulated front and fixed
bath after contact and support. Continue through the support using
cosh and sinh(u)/u as in the steady mode problem. The returned
`matrix(s)` maps temperatures ordered by j from negative to positive,
then by depth, to boundary and interior residuals. Its determinant
is real for real s by conjugation and order reversal. `real_mode`
bisects a sign change after dividing each row by its largest magnitude.
Check the smallest singular value relative to the largest and to the
next smallest. A small residual alone cannot establish accuracy in s.

With ±4 and ±8 perturbation orders and the registered base refinements,
11/12 real candidates agree to 0.1%. At 1% relative to the finer
spectral rate, 8/64 and 16/128 cell maps pass 10/12 and 11/12.
All seven nominal roots are negative, including −22938.65/s for the
held case. The three artificial near-neutral roots are +773.52, +1147.61
and +1335.87/s. The first differs by 1.017% on 8/64. For a frozen
derivative, the pure thermal layer solution gives −24589.45478/s
within 1e−5 relative. At 200 mW ×40, the two spectral roots differ
by 5.004% and the cell differences are 4.484% and 3.035%.

[Further harmonic checks](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8231752867)
on that last case at depth degree 12 with 128 phases give 3.432, no
bracket sign change, 4.185 and 3.983 million/s for orders 8, 12, 16
and 20. All three singular ratios are below 2e−12 yet the last
change is 5.062%. The bracket can include multiple roots. Mode
identity and the growth rate here remain unresolved. The historical
cell change of 1.41% remains outside tolerance. No search of the
whole complex plane, nonlinear stability claim, temperature extension
or measurement is implied.

对周期稳态沿深度求光场对温度的导数，吸收导数作傅里叶卷积，基底
解析传递到恒温背面。实根加密过 11/12，两档有限体积对照各过
10/12、11/12。七组标称实根均负，三个近临界人工倍率均正。200 mW
人工倍率 ×40 的细粗差 5.004%，另加到 12 阶无变号，16 到 20 阶差
5.062%。小奇异残差不能保证找到了同一模态。保留原加密 1.41% 失败，
不据此推断全谱、非线性稳定、越温状态或真实材料表现。

### Counting periodic modes / 周期复根计数

[Registered contour comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8231794508).
After installation run `python -I tests/guided_mode_count.py` and
`python -I examples/guided_mode_count.py` with NumPy and SciPy on one
thread. Use `--fine` on the example for the
[additional meshes](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8231815409).
The Python function `guided_mode_count.count_modes` takes an analytic
matrix function of the exponent in inverse seconds, and real and
imaginary bounds in the same units. The determinant must have no
poles. Sum principal phase increments counterclockwise around the
rectangle, then compare with half the edge divisions. An exact zero
at a sampled point returns `unresolved_boundary`. A change in winding,
negative count or step above the requested radian limit returns
`unresolved_sampling`. The two meshes can miss the same turn, so
`sampled` remains numerical evidence only.

Use the previous twelve drives. For a nonzero period multiplier λ,
rates f log(λ) repeat at shifts i j Ω. Compare the 8/64 cell counts
in strips of imaginary half-width Ω/2 and 3Ω/2 with windings of the
depth matrix at ±3 and ±5 perturbation orders. Real limits are ±50000/s,
except for the high-power ×40 control with center 3585813/s and
30% half-width. Each cell result here predicts one and three rates
respectively. A finite Fourier cutoff need not preserve the shifts.
With 16 and 32 divisions per edge and a π/2 step limit, 24/48 agree,
22 remain unresolved and two disagree. The held 120 mW drive gives
two agreements and two unresolved counts. For the frozen derivative,
both counts match the thermal layer root and its shifted copies.

With 128 and 256 divisions, 46/48 agree including all four held
counts. Both wide strips at 200 mW ×40 still give one instead of
three. This discrepancy concerns the truncated spectral problem.
Counting inside a finite window does not prove global stability.

在复指数平面上数行列式绕数，以有限体积单周期特征值及其整数频移
作对照。每边 16 与 32 段通过 24/48，22 项采样未决，2 项不符。
另以 128 与 256 段通过 46/48，含留出 4/4。200 mW 人工 ×40
宽框两次均只数到一个，预期三个。有限谐波会破坏频移关系，
相同的漏采也能给出相同绕数。未证明全谱稳定。

### Film and support trial spaces / 膜与支承分域传播

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8231848730).
Run `python -I examples/guided_galerkin.py` and
`python -I tests/guided_galerkin.py` after installing with NumPy and SciPy.
`guided_galerkin.galerkin` uses the periodic temperature series and
the same phase-dependent optical derivative as the continuous film
matrix above. Perturbations propagate in time. In the film use Legendre
polynomials on fractional depth mapped to [−1,1]. In the support use
differences of consecutive polynomials so that the bath temperature
perturbation is zero. The two trial spaces have independent traces.
The contact contributes area times the squared jump divided by
the positive areal contact resistance to the conduction form.

Use Gauss quadrature on each layer for heat capacity and conduction.
Project the optical derivative with Clenshaw–Curtis weights on the
base grid. The depth degree must be at least twice the film trial
degree. Transform the symmetric capacity matrix to identity by
Cholesky factorization. `monodromy` is the one-period map in these
coordinates using midpoint matrix exponentials, beginning at
`start_cycles` periods after a power maximum. As before the derivative
multiplier changes only the linearized equation.

Across twelve drives and one frozen control, 64 to 128 steps meet
0.1% in 26/26. Changing film/support degrees 4/12 to 8/24 together
with base depth degrees 12 to 20 meets 1% in 13/13. Comparison with
the 16/128 cell period map at 64 steps meets 1% in 13/13. The held
rate is −22938.65/s. At 200 mW ×40 the fine result is +3520191/s,
0.449% from the cell rate. Starting half a cycle later meets 0.1%
in all four ×40 comparisons. The frozen control agrees with the
layered thermal rate to 6.4e−10 relative. This supports the growth
estimate for the artificial high derivative. The old 1.41% cell
change, harmonic truncation failures and missing replicas stand.
Both propagation methods share the midpoint approximation. No
uniform error, global stability or measured result follows.

膜与支承分别选勒让德基，支承背面温度扰动为零，接触用温度跳跃
耦合。沿周期基态重算光热导数，在容量归一坐标中推进一个周期。
时间步复核 26/26，空间和细网格对照各 13/13。200 mW 人工 ×40
主率约 +3520191/s，与细网格差 0.449%。两法均用指数中点时间步，
仍保留原空间加密差 1.41%、谐波截断失败和频移缺失。不能据此
推断真实材料增长、越温状态或全局稳定。

### Growth during part of a period / 周期内的瞬态放大

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8231898883).
Run `python -I examples/guided_transient.py` and
`python -I tests/guided_transient.py` on the same installation.
`guided_transient.transient` takes the Galerkin settings with
`divisions` in place of start phase. Divide the time steps equally
into that many blocks. Each row of `gains` starts at the beginning
of a block. Its columns give the largest singular value after one
through all blocks, wrapping to the next period when needed.
The norm is the square root of the capacity integral of squared
temperature perturbation. `witness` gives a unit vector and its
image at the largest sampled gain, in the transformed coordinates.
For the generator A at each midpoint, `log_norm_per_s` is the
maximum eigenvalue of (A+Aᵀ)/2, bounding the instantaneous derivative
of log norm there. `radius` is the full-period spectral radius
starting at the power maximum.

On the quarter-cycle grid all seven nominal cases contract at
every tested interval. At 200 mW with artificial multipliers
6.77441611 times .8, .9 and .95 the radii are .87135, .94810
and .99169. Starting three quarters of a period after maximum power,
half-cycle gains reach 1.04743, 1.11929 and 1.16001. For both gain
and radius together the changes meet 0.1% in 60/60 time comparisons
and 1% in 30/30 spatial comparisons. Radau on the same continuous
phase generator checks the selected final vector to 4.90e−7 relative
for the held 120 mW point and 1.18e−4 for the .95 control. These
are linear numerical perturbations on a fixed orbit. The sampled
maximum need not be the maximum over all phases or all durations.

四分之一周期网格上，七组标称工况在所查区间都衰减。三组人工增益
整周期谱半径小于一，却可在跨越功率峰的半周期内放大，最大约
16%。容量加权范数的时间复核 60/60、空间复核 30/30，另以
Radau 核对留出与 .95 倍对照的末态向量。只适用于给定周期解
的线性化和采样区间，未求连续相位最大值或实际器件响应。

### Continuous phase variation / 全相位收缩

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8231943192).
Run `python -I examples/guided_contraction.py` and
`python -I tests/guided_contraction.py` with the preceding dependencies.
`guided_contraction.contraction` replaces the transient step counts
with `segments` equal phase intervals. For the retained base and
trial spaces, `upper_per_s` bounds the instantaneous logarithmic
norm on each interval in exact arithmetic. A negative mean bounds
the one-period induced gain by exp(mean/frequency_Hz), including
intervals starting at a different phase. A positive upper bound
leaves contraction undecided. A positive midpoint value shows that
some direction initially expands at that time.

For half-width h radians, the temperature radius sums twice the
positive Fourier coefficient magnitudes times min(2,j h).
Bound the cosine drive change by its local slope times h plus
h²/2, scaled by peak watts. Let A be the midpoint Helmholtz
matrix, E the midpoint field and B an entrywise bound for
|A⁻¹ δA|. Boundary rows are fixed. Require every row sum of B
below one. Then (I−B)⁻¹ B |E| bounds field change. Apply the
same inverse estimate to the temperature derivative equation
including its source change. Product bounds in dissipated power
give an entrywise bound D on the change of its temperature Jacobian
after quadrature weighting and artificial gain. For a nodal vector v,
bound the quadratic form change by summing Dᵢⱼ(vᵢ²+vⱼ²)/2.
Project that diagonal penalty to the trial basis before taking the
largest eigenvalue of the penalized symmetric generator.

Across 32, 128 and 512 segments, all 45 runs cover the four
additional evaluations per segment within 1e−4/s. All seven nominal
cases have negative instantaneous upper bounds throughout. With
512 segments the least negative maximum is −20096.79/s, and the
held maximum is −22262.46/s. The .8 and .9 artificial cases allow
instantaneous expansion but have negative average bounds, −5114
and −1668/s. At .9 the 32-segment average is inconclusive. At .95
even 512 segments give +173/s despite a decaying period multiplier.
No floating-point, base solution, temperature extrapolation or
continuum error allowance is included.

分段控制保留温度谐波、光场和吸收导数的变化，把节点二次型的
误差界投影到容量归一基。三档共 45 项，段内抽查均覆盖。七标称
全相位瞬时上界为负，512 段留出最大 −22262.46/s。.8 和 .9
人工增益虽有瞬时放大，整周期平均上界为负。.9 粗档和 .95
最细档平均界仍未决。只针对固定截断模型，未计浮点、基态误差
或连续厚度误差，不扩大温区。

### One-period operator error / 单周期算子误差

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8231990339).
On the same installation run `python -I tests/guided_period_bound.py`
and `python -I examples/guided_period_bound.py`. Use one BLAS thread.
`guided_period_bound.period_bound` takes the contraction settings
and a positive `margin_per_s`. It bounds the error of the midpoint
matrix product from power maximum to the next maximum for the fixed
Galerkin system with a continuous phase argument. The norm is the
induced capacity norm. The bounds exclude floating-point errors.

Write A for the continuously varying generator and B for its
piecewise midpoint approximation. With P the projected penalty from
the preceding section, Cauchy–Schwarz on the weighted nodal pairs
bounds |yᵀ(A−B)x| by 2√[(yᵀPy)(xᵀPx)]. On each segment set α equal
to its logarithmic norm bound plus the requested margin. Then
L = αI−sym(B)−P is positive definite and lies below both dissipation
matrices αI−sym(A) and αI−sym(B). Compute the largest generalized
eigenvalue of (P,L) across all segments, η.

Shift both generators by −αI. For a forward solution x of the shifted
B equation with unit initial vector, integrating the derivative of
its squared norm gives ∫ xᵀLx dt ≤ 1/2. The shifted A adjoint propagated
backward from a unit final vector has the same estimate for y.
Integrating yᵀ(A−B)x and applying Cauchy–Schwarz in time thus bounds
the shifted map error by η. Restoring the shift gives
`error` = η exp(∫ α dt). Add and subtract this from the midpoint
map norm to estimate the gain interval, clipping the lower end at
zero. A large upper bound is inconclusive.

At a margin of 40000/s, all 15 doubled-mesh differences fit the
sum of both error estimates plus 1e−7. With 128, 512 and 2048
segments, 2, 3 and 4 of the five controls have upper gain below
0.9999. In the .95 artificial case the upper bounds are 1.06149,
1.00869 and 0.99592. This last estimate resolves full-cycle
contraction in the discrete model despite the positive average
bound above and the observed half-cycle amplification. The held
upper bound is 0.38028 or less on the finest mesh. At .98 the
finest lower bound exceeds 1.015. This shows one-period amplification
of some input, insufficient alone for asymptotic growth.

对精确相位生成元与分段中点生成元作相同平移，以正向和伴随
耗散积分限制单周期算子误差。15 项加密差均在两误差和加 1e−7
内。人工 .95 的 128、512 段上界未决，2048 段降至 0.99592，
说明固定离散模型可以半周期放大却整周期收缩。.98 的细档下界
超过 1.015，单次放大不能独立证明渐近增长。不含浮点或截断误差。

### Growth with map error / 算子误差下的增长

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232038623).
Run `python -I tests/guided_growth.py` and
`python -I examples/guided_growth.py`. For a real one-period matrix M,
pass M and its absolute induced 2-norm error to `guided_growth.growth`.
Use the same capacity coordinates for both. If the smallest singular
value of λI−M exceeds the error, every real matrix inside the error
ball has the same determinant sign at that λ. Along the line to any
such matrix, a sign change would require singularity. With negative
sign at 1+margin, eventual positivity for large positive λ implies
a real multiplier exceeding 1+margin. Contraction requires a map norm
upper bound below 1−margin. Other cases are unresolved. A separate
bracket can witness a real root between the supplied shifts without
establishing its uniqueness or dominance.

A complex conjugate pair of modulus 1.2 can evade this sign test.
For the upper triangular matrix with diagonal (.5,1.2) and upper
entry 1000, a lower entry of −.00012 changes both eigenvalues
to below one. The nominal growing eigenvalue alone is unreliable.

For 128, 512 and 2048 segments with margin .0001 the classifications
resolve 2, 5 and 6 of seven cases. At 2048, the held point and .95
control contract. The three higher near-critical gains and 40 mW ×40
have a growing real multiplier. At 200 mW ×40 the error 1.19e39
exceeds even the numerical leading multiplier 4.78e38. The ±1%
bracket around each largest positive real midpoint eigenvalue
contains the doubled-mesh counterpart 21/21 times. Only 1, 1 and
6 of seven brackets respectively retain opposite signs under the
error allowance. This remains a fixed-model test excluding rounding,
which is especially important for the large multiplier.

用最小奇异值与误差半径比较，检验实轴移位行列式是否保号。三档
分类已决 2、5、6 /7。最细档留出与 .95 收缩，三个更高近临界
倍率与 40 mW ×40 有增长实乘子。200 mW ×40 算子误差界大于
数值主乘子，仍未决。±1% 框虽均包含加密实乘子，计入误差后
两端能保反号的各仅 1、1、6 /7。此法会漏掉复共轭增长对。

### Subperiod products / 分段算子误差

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232082742).
Run `python -I examples/guided_subperiod.py` and
`python -I tests/guided_subperiod.py`. The optional `blocks` argument
of `period_bound` divides the midpoint steps evenly. Each block has
its own dissipation estimate with the supplied margin. For nominal
block matrices B₁ to Bₘ and error bounds e₁ to eₘ, let U₀=1.
To enclose the product through block j, add up

    ||Bⱼ … Bₖ₊₁|| eₖ Uₖ₋₁

for k from 1 to j. The last suffix is the identity. This bounds
the error by telescoping from the exact prefix to the nominal
suffix. Add the result to the norm of the nominal product through
j to get Uⱼ. The algorithm needs quadratically many suffix norms
in the number of blocks. More blocks can increase the bound.

Use 2048 steps and 1, 4, 16 and 64 blocks with margins of 40000/s
times the block count. Among 32 brackets (±1% and ±40%) all contain
their refined estimates but only 20 keep opposite signs. At .95
only the first two block counts retain a contracting upper bound.
At 40 mW ×40 only those two narrow brackets establish growth. The
wider bracket includes one. At 200 mW ×40 the error decreases from
1.19e39 to 5.55e38, still above the nominal multiplier.

[Additional refinement](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232108806)
keeps 16 blocks at 200 mW ×40. At 4096 steps neither bracket
retains opposite signs. At 8192 steps the ±40% bracket does.
Its logarithms times the frequency place at least one real growth
rate between 3500302 and 3533795 per second. The ±1% multiplier
bracket remains unresolved. The rate interval requires the fixed
discrete model and omits rounding. It neither identifies the
dominant rate nor resolves the original spatial comparison.

分块估算耗散界，保留名义后段乘积再递推前段误差。2048 步
32 个实乘子框只有 20 个保反号，增加块数会使 .95 的收缩界
失效。200 mW 人工 ×40 另取 16 块，4096 步仍未决，8192 步
在 ±40% 框保反号，至少一个实增长率在每秒 3500302 至
3533795 之间。±1% 框仍未决。只针对固定系统，未计舍入，
没有锁定最大增长率或消除原空间偏差。

### Installed stability report / 安装后稳定性复算

Use Python with NumPy and SciPy, preferably one BLAS thread. From
outside the checkout, generate a synthetic held input or edit a
saved copy and pipe it to the same module without the flag.

```sh
python -I -m os_photonics.guided_stability --example | python -I -m os_photonics.guided_stability
```

In Python use `assess(**example())` from `os_photonics.guided_stability`.
The report echoes source and input separately. Set incident watts
and the positive cosine amplitude in watts, with peak_W ≤ incident_W.
Use a shared film thickness in optical nm and thermal m. Set
`multiplier` to 1 for the specified material derivative. Any other
value marks an artificial differential control. The base uses
`degree`, `order`, `phases`, `steps` and `tolerance_K` from depth_cycle.
Choose trial degrees, segment count, equal blocks and dissipative
margin as above. Set `decision_margin` for separation from unity
and `relative_bracket` for a search around the largest positive
real midpoint eigenvalue. Both are fractions between zero and one.

The 128-step held example gives gain 0.38015 with error 0.00195.
A sign-changing bracket gives at least one real rate in the reported
interval. A null interval can accompany growth detected at the
threshold alone. A contraction refers to the map from one power
maximum to the next. An unresolved report can indicate a temperature
limit, insufficient resolution or an inconclusive sufficient test.
Keep the input and installation commit. Run
`python -I tests/guided_stability.py` in the checkout to check both
entry points, the artificial control and temperature rejection.

安装 NumPy 和 SciPy 后可在仓外直接生成并复算 120 mW 合成留出。
输入明示初始功率均值、余弦幅值、膜厚和材料温区。倍率非一时只
改变扰动方程。结果分别回传来源与输入、单周期范数及误差、实根
判别证据。实增长率区间为空时仍可能在阈值处判定增长。收缩限于
功率峰到下一峰的给定离散模型，不包含舍入、基态误差和实测校准。

### Inspecting rejected temperature updates / 检查拒绝的温度更新

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232179781).
Run `python -I examples/guided_temperature_range.py` and
`python -I tests/guided_temperature_range.py` with NumPy and SciPy.
An update that fails the original material screen in `depth_cycle`
now also returns `rejected_rise_fourier_K`. This array is diagnostic
only. The optical iteration stops at exactly the same point.

Pass either this array or the converged `rise_fourier_K`, bath
temperature and subdivision count to `guided_temperature_range.extrema`.
It uses phase in [0,2π] and depth angle in [0,π], with fractional
depth (1−cos(angle))/2. For each angular variable the error of
linear interpolation is at most the squared step times the second
derivative bound divided by eight. Add the two errors since linear
interpolation is nonexpansive. Bound curvature by summing absolute
coefficients times squared order in that variable. Sample extrema
and this error give two intervals for the retained polynomial.
No rounding, truncation or orbit error is enclosed.

Across 38 polynomials, the 1 mK width test passes 24 at 64 divisions
and all 38 at 256. All 76 bounds cover independent staggered
513-division barycentric samples. Of eight rejected updates,
six have an actual sampled range violation. The other two are the
fourth update at 600 mW, ratio 1.75 and 60% modulation. The original
upper estimate is 320.188 K, yet the retained maximum on both
grids lies between 319.97531 and 319.97552 K. This explains the
first rejection only. It does not resolve that operating point.

以时间相位和深度角的二阶导数约束双线性插值误差。1 mK 极值宽度
粗档过 24/38、细档过 38/38，交错网格抽查均覆盖。八次拒绝中
六次有越温采样点。600 mW、频率比 1.75、60% 调制的两档第四次
更新原上界 320.188 K，同一多项式最大值实在 319.97531 至
319.97552 K 内。仅解释首次拒绝，未继续光学迭代，原结果仍未决。

### Screening every update / 逐次温区检查

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232224924).
Run `python -I examples/guided_screened_cycle.py` and
`python -I tests/guided_screened_cycle.py`. The separate entry point
`guided_temperature_range.screened_cycle` starts with optical evaluation
at bath temperature and requires the preceding curvature intervals
strictly inside the valid range by a positive `guard_K` before accepting
each temperature update. Use `segments` divisions per angle. Inspect
`extrema` for this decision. The original absolute coefficient envelope
is still reported in `temperature_interval_K` for comparison. On
rejection, `sampled_violation` distinguishes a point outside by more
than the guard from an inconclusive enclosure. No rejected temperature
is used for the next optical evaluation.

At 256 divisions and a 1e−7 K guard, the 600 mW ratio 1.75 case
with 60% modulation stops on the **fifth** update. Its sample
reaches 320.33968 K. At 50% it stops on update seven at 320.03875 K.
At 20%, 30%, 40% and held 45% it converges in 29 iterations.
The held retained maximum is 319.83019–319.83035 K. With the 200 mW
control included, grid differences in the first three coefficients
of surface temperature, absorption and support heat meet 0.1 µK
or 1 nW in 45/45 comparisons. At ratios .1 and .5, 600 mW with
60% modulation stops on updates two and three. All eight rejected
updates show sampled violations. A rejected iterate does not
exclude an in-range periodic solution by another method. The old
screen and its failures are unchanged.

独立入口按曲率界逐次检查，要求每次更新距材料温限超过 1e−7 K。
600 mW、频率比 1.75、60% 调制在第五次更新确有 320.33968 K
采样点，50% 在第七次达 320.03875 K，均停止。45% 留出收敛，
峰值约 319.830 K。含 200 mW 对照共 45 项网格差达标，其余
八次拒绝都有越界点。不能由中途拒绝排除另一解法存在温区内解。
原筛查及其失败不变。

### Necessary ranges for a discrete periodic solution / 离散周期解必要条件

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232264770).
Run `python -I examples/guided_orbit_box.py` and
`python -I tests/guided_orbit_box.py`. The function
`guided_orbit_box.orbit_box` begins with every sampled temperature
independently in the full material range. Let H denote the dense
map from sampled dissipation to sampled rise, using the inverse
Fourier transform of the retained thermal transfer. At box center c
evaluate the optical source q and derivative J. Bound derivative
variation D on the box as in the phase calculation, with fixed
incident power at each phase. For componentwise radius r, the
image has center bath + H q(c) and radius bounded by

    (|H J| + |H| D) r.

Products precede the first absolute value. Intersect with the current
box since a fixed point must belong to both. No optical calculation
uses a rejected update. Storage for H grows quadratically with
the number of phase and depth pairs. A gap above `guard_K` returns
`excluded` with a node and two intervals. This calculation assumes
exact arithmetic. A small gap, failed inverse bound or surviving
intersection is unresolved.

All eight previous rejections separate within seven rounds at a
1e−6 K guard. At 600 mW and 60% modulation the fine-grid gaps
are 2.25825, 0.67583 and 0.19130 K in increasing frequency order.
At ratio 1.75 and 50% modulation the fine gap is 0.01506 K. These
are incompatibilities of the discrete equations. All ten converged
comparison arrays remain inside the retained boxes within 1e−7 K.
The final intersections there develop gaps near 6e−14 K and remain
unresolved. No floating-point enclosure, continuous-depth exclusion
or claim about temperatures of a physical film follows.

从每个节点完整温区出发，光热雅可比变化界给出映射包络，逐次求交。
原八项拒绝的离散固定点必要区间均在七轮内分离，最小间隙约
0.01506 K。十项收敛对照均在 1e−7 K 内覆盖，末轮约 6e−14 K
间隙不能据以排除。未计浮点误差，不能推到连续方程或实物超温。

### Discrete fixed-point inclusion / 离散固定点自映射

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232312332).
Run `python -I tests/guided_fixed_point.py` and
`python -I examples/guided_fixed_point.py`. After the preceding
necessary intersections, `guided_orbit_box.fixed_point` expands
each surviving interval by `expansion_K` at both ends. This larger
box must remain in the material domain. Check that its image lies
inside with slack above `inclusion_K` and that the maximum row sum
of the absolute derivative bound is below `max_ratio` < 1. In exact
arithmetic this gives a unique fixed point in the enlarged box.
Every in-range sampled solution must have survived the intersections
and hence lies in it. This is a property of the iteration map,
independent of the growth or decay of free thermal perturbations.

The image gives a center and radii for the fixed-point samples.
Bound each Fourier coefficient error at each depth by the temporal
mean radius, then apply the absolute Chebyshev transform. Sum across
depth modes and both signs of all retained frequencies. Add this
error to the curvature enclosure of the image center when checking
the interpolated temperature against `range_guard_K`. All reported
conditions exclude floating-point and model truncation errors.

After 20 rounds, with 10 µK expansion, 0.01 µK minimum slack and
ratio limit .99, eight of the ten converged controls satisfy inclusion
and the interpolated range test. For held 45% at 600 mW, the finer
ratio is .42616 or less and the upper temperature is below 319.834 K.
Eight exclusions stand. The two 200 mW controls reach a 5.7e−14 K
gap at round 19, unresolved. An
[earlier check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232334878)
after 12 rounds satisfies both criteria for these two cases.

在必要条件盒外各扩 10 µK，核对图像严格内含和绝对导数行和。
十项收敛对照中八项满足离散固定点唯一和插值温区检查，八项
排除不变。600 mW 的 45% 留出细档上界低于 319.834 K。
200 mW 两档第 19 轮出现微小间隙，仍记未决，另取第 12 轮
均满足条件。未计舍入和截断误差。迭代收缩不能替代动态稳定检查。

### From an enclosed orbit to free perturbations / 从基态包络到自由扰动

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232357978).
Run `python -I examples/guided_orbit_margin.py` and
`python -I tests/guided_orbit_margin.py`. In
`guided_orbit_margin.orbit_margin`, pass the common light, heat
and grid settings separately from the fixed-point inclusion limits.
No dynamic report is produced without both the discrete uniqueness
check and the interpolated temperature range check. For each
phase subdivision count, center the optical Jacobian estimate at
the Fourier series of the image center. Add the uniform polynomial
uncertainty to the phase variation radius before bounding the
generator. The nominal derivative is used throughout.

With base degrees 12 and 20 use film/support perturbation degrees
4/12 and 8/24. For the 200 mW control use the earlier 12 rounds,
otherwise 20. Of 18 inputs eight stop at the excluded base. Across
the other ten and 32, 128 and 512 phase segments, all 30 estimated
instantaneous and average upper bounds are negative. Independent
iteration with the guarded screen and evaluations at the ends
and quarter points fit all 30 bounds. At held 600 mW and 45%
modulation the finer 512-segment maximum and average are −12889
and −16734 per second. This checks a projected continuous-phase
linear generator about a discrete base. It does not bound the
difference to an untruncated orbit, the continuous spatial
generator or floating-point effects.

把离散周期解的不确定量加到温度相位变化半径上，再约束吸收
导数和自由扰动。八项在基态排除处停止。其余十项三档共
30 项瞬时与平均上界为负，独立迭代的抽查均覆盖。600 mW
调制 45% 留出细档 512 段最大及平均约为每秒 −12889、
−16734。仅检查离散基态上的投影生成元，未计截断与舍入。

### Continuous thermal test functions / 连续热扰动函数

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232407960).
Run `python -I tests/guided_resistance.py` and
`python -I examples/guided_resistance.py`. In
`guided_resistance.resistance` retain the sampled optical source
derivative and deposit each quadrature contribution at its node.
Use the same discrete orbit as above. Now allow any finite-energy
thermal perturbation through film and support with a fixed bath
and the stated contact. This is a one-dimensional point-source
model for the perturbation alone.

For perturbation v let D be its conduction dissipation including
the contact jump term. Write r(z) for the thermal resistance from
z to the bath. The smallest D at fixed film nodal values x occurs
for linear interpolation in resistance distance, constant beyond
the frontmost node. It equals xᵀ G⁻¹ x with Gᵢⱼ=min(rᵢ,rⱼ).
Equivalently, taking differences of consecutive nodal values
gives the series conductance quadratic form. Factor G=L Lᵀ.
For the weighted symmetric optical derivative plus the phase
uncertainty penalty S, the positive part of the largest eigenvalue
of Lᵀ S L bounds xᵀ S x relative to D. Denote this bound by β.

By Cauchy–Schwarz along the path to the bath, v(z)² ≤ r(z) D.
The capacity integral of v² is thus at most D times the integral
of r against thermal capacity. This last integral τ is returned
as `time_bound_s`. The energy identity gives a log norm rate upper
bound (β−1)/τ when β < 1. The method withholds rates if any segment
cannot show dissipation.

All ten available bases at 512 segments give β below .555 and
negative bounds. At held 45% modulation, 600 mW, the finer
upper rate is −8876/s. The bounds cover all projected comparisons.
Eight excluded bases give no dynamic result. This relaxes the trial
space restriction for heat. It retains the optical node and point
deposition approximation. No floating-point enclosure is provided.

以到恒温背面的热阻为坐标，固定光学节点扰动值后分段线性温度
使耗散最小。利用温度平方与到浴热阻的关系，无需规定热扰动
多项式次数。十项可用基态相对耗散系数均低于 .555，均覆盖投影
比较。600 mW、45% 留出细档上界约 −8876/s。八项基态排除仍
不求动态结果。保留离散光学与节点集中热源，未计舍入。

### Distributed perturbation source / 分布式扰动热源

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232452994).
Run `python -I examples/guided_distributed.py` and
`python -I tests/guided_distributed.py`. The function
`guided_distributed.distributed` accepts the preceding settings.
Retain nodal optical derivatives but interpolate their output
over the film by the cardinal polynomials ℓᵢ. The heat source
form is now pᵀJx with nodal temperatures x, source Jacobian J
and moments pᵢ = ∫ ℓᵢ v in fractional depth. For the derivative
uncertainty apply 2|pᵢ xⱼ| ≤ pᵢ²/wᵢ + wᵢ xⱼ² using positive
quadrature weights wᵢ.

Apply the resistance calculation to the joint functionals [x,p].
Inside the film the Green matrix entries are film resistance
times the integrals of products of cumulative loads. A point has
a unit step cumulative. A moment uses the integral of its cardinal
polynomial from the front. Add the shared resistance behind the
film times the product of total loads. The implementation uses
Legendre primitives and polynomial Gauss quadrature. Independently
check all monomial pairs through each tested degree by closed
integration, including point-to-moment terms.

The ten available cases pass the dissipation condition and cover
the separately projected generator with distributed heating.
At 600 mW and 45% modulation the finer β is .55447 or less and
the rate bound is −8876.2/s. Eight exclusions remain. This model
still samples the optical response on the original grid. It does
not estimate interpolation or rounding error.

按基函数沿膜厚分布扰动热源，节点值与基函数加权矩共同构成
热阻矩阵，用单项式解析积分复核。十个可用算例均满足耗散
条件并覆盖分布源投影结果。八个基态排除项仍无动态结论。
保留原离散光学，未界定插值和舍入误差。

### Continuous optical derivative / 连续光场微分

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232496361).
Run `python -I tests/guided_green_bound.py` and
`python -I examples/guided_green_bound.py`. The function
`guided_green_bound.green_bound` assumes the entire continuous film
profile stays within `interval_K`. It requires no prescribed orbit.
It uses the same normal-incidence optical model, fixed film thickness,
linear complex index and insulated-to-bath thermal problem.

Take uniform midpoint index n and write b = 2πd/λ. The left and
right outgoing solutions are cos(b n z) − i a sin(b n z)/n with z
the fractional distance from the respective face and a equal to
1 or the rear substrate index. Their Wronskian W gives the driven
field as 2 i b times the right solution divided by W. The Green
kernel is the left solution at the smaller coordinate times the
right solution at the larger, divided by W. Bound each absolute
solution on equal segments by the larger endpoint magnitude of
its midpoint linearization plus a second-derivative allowance.
This also covers the two orderings within a diagonal segment.

Let K bound the absolute kernel times b² and source segment
length. If ε differs from n² by at most δ and the largest row sum
of δK is below one, apply (I−δK)⁻¹ to the driven field envelope.
For unit thermal dissipation, bound temperature variation by the
square root of resistance to the bath at the front of each segment.
Apply the same inverse to K acting on the product of this trace
bound, the field envelope and the index-law bound on |dε/dT|.
This bounds the field derivative. In the thermal form integrate
the direct variation of Im(ε) and the variation of intensity with
the temperature trace. The resulting `relative_source_per_W`
times incident watts bounds the source relative to conduction.

For 300–320 K the finer 64 segments give 1.47067/W, sufficient
at the 320 mW peak of the 200 mW case. A constant 600 mW load
also satisfies this conditional test. None of its tested peaks
does on this full temperature interval. Including two narrower
assumed temperature intervals, both segment counts and all drives,
19/42 peak tests and 42/42 constant mean-load tests meet .9999.
The latter do not establish cycle contraction when a peak test fails.
All 18 uniform-index checks cover sampled Fresnel fields and
the centered derivative of absorption for a uniform film change
with linear return to the fixed bath in resistance distance.
There is no proof of staying in range, existence of a solution,
roundoff enclosure or measurement.

以温区中值的均匀介质为参考，用连续 Helmholtz 格林函数与逆算子
扰动界限制全场及其温度导数。假定所有深度温度均在 300–320 K，
细档相对源上界约 1.47067/W。200 mW 调制峰值和 600 mW 恒载
满足条件，后者的调制峰值均未决。含两子温区共 19/42 峰值通过，
恒定均值载荷 42/42 不能代替周期判定。未证明温区不变或解存在，
不包含舍入及实测保证。

### Conditional cycle contraction / 条件周期收缩

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232546591).
Run `python -I tests/guided_green_cycle.py` and
`python -I examples/guided_green_cycle.py`. Use
`guided_green_cycle.green_cycle` with the Green bound settings, mean
and cosine power in watts and a number of equal phase divisions.
This model still assumes instantaneous optics and that every depth
and time remains inside the supplied material interval.

Let β be the relative source bound at the maximum power on a phase
segment. For β ≤ 1 use (β−1)/τ as before. Otherwise add s times
the support capacity norm squared to conduction dissipation. At
fixed support front temperature, the minimum shifted energy is
obtained by solving the homogeneous support diffusion equation
at rate s with a fixed rear. In place of the support resistance
R use R tanh(u)/u, u²=sRC with support capacity C. The contact and
film resistance are unchanged. The ratio of shifted to unshifted
path resistance is largest at the front of the film. Thus both
thermal factors in the optical quadratic form scale by at most
the square root of that largest ratio. Bisect for a positive s
that reduces β times the ratio to at most one. The source can
then exceed dissipation by at most s times the squared support
norm, hence also by at most s times the full squared capacity
norm. If no such finite shift is found, report unresolved.

The cycle log gain is bounded by the average upper rate times
period. With 32 and 128 phase intervals 35/42 and 36/42 averages
are below −1/s. A 64-element support calculation checks all four
shifted resistances within 0.1%. At 600 mW and 60% modulation
over 300–320 K the 64-depth, 128-phase estimate is +201.32/s,
inconclusive. [Additional meshes](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232564596)
give 7/9 below −1/s including −359.89/s on 256 by 2048.
This conditional result cannot establish that an in-range
trajectory exists. The material violations above stand.

功率峰使原耗散系数大于一时，将支承热容量乘移位率加入耗散，
求瞬时增长率上界后按相位积分。两档平均上界满足判据的各
35/42、36/42。600 mW 60% 在全温区原细档 +201.32/s 未决，
追加网格 7/9 过，最细约 −359.89/s。必须预先保证全时全深度
温度均不出界，未证明存在这样的轨迹，旧越温项不变。

### A sufficient temperature envelope / 温区保持的充分条件

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232591526).
Run `python -I tests/guided_invariance.py` and
`python -I examples/guided_invariance.py`. In
`guided_invariance.invariant` choose a constant bath, material
ceiling and an upper limit for nonnegative incident watts.
Over that temperature interval, multiply the larger real and
imaginary index components separately to bound loss. Combine
this with the segment field bounds and peak load to get a
piecewise constant upper source. Integrate the steady heat flux
and temperature for this source. The front is hottest. The film
profile is quadratic within each segment, and the support
temperature falls linearly from `support_front_K` to the bath.

While the temperature lies in range, the actual heat source lies
between zero and this fixed upper source. Heat comparison with
the same interface resistance therefore preserves initial ordering
between the bath and the stationary upper profile, including the
support. A positive guard below the chosen ceiling rules out a
first crossing for continuous solutions starting in this order
interval. The bath initial state is one such case. A uniform
initial temperature at the chosen ceiling generally is not.
An unsuccessful test leaves the operating point unresolved.

For ceilings 305, 310, 315 and 320 K above a 300 K bath, each
depth grid accepts 3/28 modulated and 12/28 constant-power cases.
All 112 comparisons cover the sampled uniform-index Fresnel
calculations. At 200 mW and 60% modulation, a 310 K ceiling and
64 segments give 308.732 K or less and relative source below .401.
The 200 mW steady shot and previously screened periodic maximum
fall below this envelope. No 600 mW load passes, and the earlier
temperature rejections stand. This continuous-model comparison
assumes instantaneous optics and constant thermal properties.
No rounding allowance or experimental calibration is included.

由区间光场上界和入射功率峰值得到分段恒定的吸热上界，积分
稳态温度剖面。初态须在浴温和该剖面之间，含支承。200 mW、
60% 调制从 300 K 浴温开始，取 310 K 限值时细档给出最高
308.732 K。两档各通过调制 3/28、恒载 12/28，所有 600 mW
仍未决。未计舍入、材料偏差或真实仪器效应。

### Necessary continuous temperature bounds / 连续温区必要条件

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232637530).
Run `python -I examples/guided_thermal_trap.py` and
`python -I tests/guided_thermal_trap.py`. The function
`guided_thermal_trap.thermal_trap` tests a hypothetical in-range
steady or periodic solution. Start with the full material interval.
A lower bound on the uniform reference field magnitude follows
from its midpoint value minus the linear and remainder allowances.
Subtract the Green perturbation bound using the upper field,
then clip at zero. With the corresponding bounds on index and
loss this gives two fixed source profiles per incident watt.

Multiply both profiles by the actual nonnegative sinusoidal power.
Thermal comparison bounds a periodic solution between the two
linear periodic responses. This follows by propagating the ordered
source terms from the remote past, since the homogeneous thermal
system with fixed bath decays. For each profile integrate the
hyperbolic transfer functions over each source segment to obtain
front DC and harmonic temperature. The peak of the lower response
must fit the assumed temperature range. For the next round narrow
the global interval using constant minimum and maximum incident
watts, the lower profile at the film rear and upper at the front.
An independent augmented matrix exponential checks the harmonic
transfer for an asymmetric four-segment profile.

Over 24 rounds, 64 segments exclude the 680 and 800 mW steady
cases. 660 mW remains unresolved there. At 256 segments all three
separate, with final lower front estimates of 320.041, 320.282
and 323.194 K respectively in increasing power order. The 600 mW
steady and all modulated tests remain unresolved. All 18 available
shot or periodic numerical controls fit the corresponding front
peak intervals. These are necessary conditions in the continuous
model, evaluated without a rounding enclosure. They give no
temperature prediction outside the material range and do not
change earlier solver statuses.

假定存在全程处于材料温区的稳态或周期解，用格林函数夹住吸热
剖面，再用热比较原理求前表面峰值范围。64 段仅排除 680、800 mW
稳态，256 段另排除 660 mW。18 项可用对照均被覆盖。600 mW
稳态和调制均未决。仅属不计浮点误差的必要条件，不预测温区外
实际温度，原求解状态不变。

### Separate depth intervals / 逐深度温区

[Protocol A](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232828769).
Run `python -I tests/guided_depth_trap.py` and
`python -I examples/guided_depth_trap.py` with NumPy and SciPy.
The Python function `guided_depth_trap.depth_trap` uses the same fixed
bath, passive normal-incidence pump from vacuum and constant thermal
properties as above. Use zero peak and frequency for steady states.
For periodic solutions power is mean plus peak times cosine.

Intersect a separate temperature interval on each equal depth segment.
The reference index is constant per segment at its temperature midpoint.
Propagate both outgoing fundamental solutions and bound each modulus by
the extrema of its complex tangent line with a quadratic remainder.
Their product divided by the Wronskian gives the absolute Green kernel
bound, taking the left solution at the earlier depth and the right one
at the later depth. Apply the positive Neumann majorant to the field
and its temperature derivative as above. The resulting lower, upper
and derivative absorption profiles are constant within each segment.
Multiply each by the same nonnegative instantaneous drive. For the
derivative this bounds the absolute source difference per kelvin of
uniform temperature error, even if the difference changes sign.

Integrate the DC and sinusoidal responses at every segment edge.
Interpolate with error at most segment length squared times the
temperature curvature bound divided by eight. In fractional depth,
curvature is film resistance times storage rate minus source, with
both terms inside the product. Bound harmonic temperature magnitude
by the front DC rise by thermal positivity. The lower front peak also
tests the upper limit at depth zero. Each history entry bounds a
hypothetical in-range solution. A strict separation beyond guard_K
excludes it. After the requested rounds, expand the intersected box
by expansion_K (here 0.01 K), clipping to valid_K. If the image fits
with more than guard_K to spare and the derivative response is below
one, the continuous temperature map contracts this closed set of
steady or periodic film profiles in the uniform norm. This establishes
a unique solution in that box in exact arithmetic. The support response
is fixed by the film drive. No free stability conclusion follows.

At both resolutions 4/7 steady cases and the 120 mW modulated control
meet both tests. All three higher steady powers are excluded, including
660 mW at 64 segments. At 256 segments the 600 mW steady front interval
after 24 rounds is 317.7968–318.0268 K (outward display), with expanded
box margin above 0.00337 K and ratio below 0.668. All 18 numerical
controls are covered. The eight modulated 600 mW inputs remain unresolved
on both grids. These floating-point evaluations lack rounding bounds.
Large optical attenuation and large thermal propagation exponents can
make transfer propagation ill-conditioned. No experimental data enter.

逐格以区间中点建立非均匀折射率参照，计算连续光场包络。对三个吸收
剖面逐段传播直流和正弦热响应，含格内温度曲率余项。必要区间逐轮求交，
末轮扩 0.01 K 并裁至材料温区，映回盒内有余量且收缩才判盒内唯一。
两档恒载各 4/7 通过、3/7 排除。600 mW 恒载细档前表面夹在
317.7968–318.0268 K，八组同平均功率调制仍未决。120 mW 调制对照
通过。未计舍入，不说明自由稳定性。大衰减或高频传递可能病态。

### Continuous phase residual / 连续相位残差

[Protocol B](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232902626).
Run `python -I tests/guided_phase_trap.py` and
`python -I examples/guided_phase_trap.py`. Call
`guided_phase_trap.phase_trap` with the preceding depth settings and
positive frequency. Set cells to a multiple of segments, samples for
the proposal, phases for verification and order for its Fourier cutoff.

Project each film temperature into the expanded depth box before
computing the index. This gives an auxiliary map on all continuous
periodic film temperatures. Projection can introduce jumps in the
optical input at cell boundaries, which the bounded-profile Green
estimate permits. Thermal integration restores continuity. Projection
is nonexpansive, so the same derivative ratio bounds this map. Every
in-range physical orbit must already lie in the box by the necessary
intersections. For ratio below one, a trial profile with uniform
residual R is within R/(1−ratio) of the unique projected fixed point.
Only if the enclosure fits in the box is projection known to be
inactive. Conversely, a sampled point necessarily outside the box
excludes an in-range physical orbit. Both tests use guard_K.
For excluded cases front_peak_K bounds the auxiliary solution only.

A degree-12 Chebyshev iteration proposes a Fourier series of absorbed
fraction per incident watt, constant on each verification cell.
Multiply by mean plus cosine analytically including order+1. Propagate
the resulting signed sources by splitting each coefficient into
positive and negative real and imaginary parts. This defines the
trial temperature continuously using the linear heat equation.
Use edge temperatures and curvature error to bound depth variation,
and π/phases times the sum of absolute derivative coefficients for
the distance to the nearest phase node. At each node average the two
edge values then project. Bound the exact optical absorption for
this piecewise constant temperature. Add the depth-box sensitivity
times the uniform temperature discrepancy within cells and phases,
and include the variation of the proposed absorption series. These
bounds enclose source error per watt, which propagates through the
same sinusoidal thermal comparison to give R. Accuracy does not
require convergence of the proposal or neglect of omitted harmonics.

At 512 cells and 256 phases, 4/9 satisfy inclusion, 2/9 are excluded.
At 2048 and 1024, the counts become 5 and 3. For 600 mW at 1.75 F0,
20–45% among the tested fractions satisfy inclusion, 50% and 60%
are excluded. At 45% the front peak lies in 319.7786–319.8874 K.
At 50% the projected solution exceeds the limit by at least 0.00333 K.
The 60% case at 0.5 F0 is also excluded. At 0.1 F0 the ratio 1.01812
leaves both checks unresolved. All ten available numerical comparisons
are covered. This concerns drive-periodic solutions under the stated
model, without rounding enclosure or free stability assessment.

先把光学输入投影到上节逐深度盒中，对该辅助映射用收缩比和
全深度全相位残差限制误差。投影后定点严格在盒内才能据此
确认物理解。若有一点必在盒外，则排除全程在材料范围内的
同周期解。越界数值仅针对辅助定点。九组细档中五组满足包含、
三组排除。600 mW、1.75 F0 下 45% 的前表面峰值为
319.7786–319.8874 K，50% 和 60% 排除。0.1 F0、60% 仍未决。
原离散判据失败保留。未包浮点误差，未检验自由稳定性。

### Positive phase weights / 正相位权

[Protocol C](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232974155).
Run `python -I tests/guided_phase_weight.py` and
`python -I examples/guided_phase_weight.py`.
The optional refinement `guided_phase_weight.weighted_trap` accepts
the phase inputs plus iterations. Start with a unit weight. Each
iteration takes the front harmonics of the thermal response to the
sensitivity source times drive times previous weight, then normalizes
by its mean. The example takes six iterations. Only the last weight
is used. Bound this polynomial above and below on every phase cell
and require a strictly positive lower bound.

Use the uniform norm of temperature divided by the weight. With a
unit input in this norm, the absolute source difference is bounded
by the same weighted derivative source. Bound the temperature response
over every depth and phase using signed harmonic propagation, depth
curvature and phase derivative allowances. Divide each cell upper
limit by its weight lower bound. The largest quotient bounds the
contraction ratio. Divide the response to the original absolute
residual source by the same lower bounds. Multiply the resulting
weighted error radius by the weight at each sample for exclusion
or by its local upper bound for inclusion. All projected-map
restrictions above remain in force.

At 600 mW with 60% modulation both meshes exclude an in-range
drive-periodic solution at 0.1, 0.5, 1.75 and held 0.2 F0. At
0.1 F0 the unweighted 1.01812 falls to an upper bound of 0.83231
on the fine mesh. The auxiliary fixed point necessarily crosses the
material ceiling there. Held 0.05 F0 remains unresolved on both
meshes despite contraction. Its fine weighted error radius exceeds
5.23 K. No prediction of an out-of-range temperature, stability
claim or rounding enclosure is implied.

对温差除以正周期权再取上确界。导数源乘相位权，残差源保持原样，
热响应按各相位权下界归一。600 mW、60% 下两档均排除频率比
0.1、0.5、1.75 和留出 0.2 的温区内同周期解。0.1 细档比值
降到 0.83231 以下。留出 0.05 两档虽收缩，仍不能判断是否
在温区内。无自由稳定、舍入包络或温区外实际温度结论。

### Free thermal recovery / 自由热扰动恢复

[Protocol D](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233033839).
Run `python -I tests/guided_recovery.py` and
`python -I examples/guided_recovery.py`.
Use `guided_recovery.recovery` with the unweighted phase settings,
initial_K bounding the initial temperature error throughout both
film and support, and a list rates_per_s of positive trial rates.
Start at any phase relative to a verified drive-periodic orbit,
keep the prescribed drive and bath fixed and use compatible initial
conditions. Only checks marked decay give the envelope
`envelope_K * exp(-rate_per_s * elapsed_seconds)`.
Unavailable indicates no verified orbit from that phase test.

Let z be the signed temperature difference times exp(rate t).
The heat equation for z gains a source rate times heat capacity
times z. Up to any time before leaving the depth box, let M be
the maximum absolute z over the whole stack and elapsed time.
Thermal comparison bounds the homogeneous contribution by initial_K.
For the extra source use the steady solution to unit heating in K/s
throughout both layers. Its front rise in seconds is memory_s,
the integral of heat capacity times resistance to the bath.
The extra term therefore contributes at most rate × memory_s × M.

The exponentially scaled optical difference is bounded by M times
the same derivative profile times instantaneous power as in the
unweighted phase test. The response from zero initial data is
dominated by the positive periodic comparison solution driven from
the remote past. Its maximum in the film is at most ratio times M.
The support has no optical heating and cannot exceed that maximum
by comparison with the constant film bound and the fixed bath.
Thus M ≤ initial_K + shifted_ratio × M. Require shifted_ratio below
one and the resulting envelope strictly inside the spare box margin
after guard_K. Continuity then rules out a first exit. This controls
finite free thermal errors, including those with no drive periodicity,
in the instantaneous one-dimensional model. It does not address
mechanical modes, active drive feedback or lateral variations.

With initial error at most 1 mK, coarse and fine grids respectively
allow 11/16 and 13/20 tested rates on verified orbits. Both give two
successes at 5000/s and one at 10000/s. At 600 mW, 1.75 F0 and
45% modulation, the fine test bounds temperature error by
0.006259 K times exp(−1000 t) for t in seconds. 5000/s and
10000/s are unresolved there. The control slab has no optical
feedback and exact slowest decay π²/4 per second. The sufficient
criterion stops below 2/s. There is no rounding enclosure.

只在无权相位法确认周期解后，对薄膜与支承全域的任意相容初温
误差乘指数，利用热比较原理控制新增的容量源及光反馈项。固定
浴温及驱动，允许任意起始相位。初误差至多 1 mK 时，粗细档
衰减判据各过 11/16、13/20。600 mW、1.75 F0、45% 的细档
给出误差不超过 0.006259 exp(−1000 t) K，t 以秒计，更快
两档未决。仅含一维瞬时光热模型，未计横向、力学及舍入效应。

### Error allowance at each phase / 分相位误差预算

[Protocol E](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233084222).
Run `python -I examples/guided_phase_residual.py` and
`python -I tests/guided_phase_weight.py`. The option
`phase_residual=True` on weighted_trap proposes a weight by
repeating the following update at the front. Drive the derivative
profile by power times the previous weight and add the response
to the residual source. Keep the first order harmonics plus DC,
where order is the input cutoff. The example uses 60 iterations
and order 12. The final weight is normalized to mean one.
The proposal can be approximate. The check includes order+1.

For each phase interval let W be its lower weight, R the upper
thermal response to absolute residual and S the upper response
to the weighted derivative. Both responses cover all depths.
Require W positive and S/W strictly below one. A ball of radius r
in the weighted norm maps into itself if R + r S ≤ r W on every
interval. Take the maximum R/(W−S) over intervals. This pairs
the same phase for residual and sensitivity even if their maxima
occur far apart. The old independent maxima remain the default.
Inclusion and exclusion retain the same temperature guards.

At 600 mW with 60% modulation the two meshes exclude 6/7 and
7/7 drive-periodic in-range solutions, respectively. At 0.05 F0
the fine weighted radius falls from 5.2334 to below 1.2573 K.
Held 0.04 F0 remains unresolved on the coarse mesh. The 20%
control satisfies inclusion on both meshes and 45% only on the
fine one. All 16 comparable projected peak intervals overlap.
These are two bounds on the same auxiliary problem. Agreement
does not establish accuracy against measurements.

在每个相位区间同时比较残差和灵敏度。按区间计算所需半径
再取最大值。600 mW、60% 调制粗细档各排除 6/7、7/7，
0.05 F0 两档排除，留出 0.04 F0 粗档未决。20% 对照均满足
包含，45% 仅细档满足。16 项可比辅助峰值区间均相交。
未计舍入，不预测温区外实际峰值。

### Uncertain incident modulation / 调制功率误差

[Protocol G](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233194752).
Run `python -I examples/guided_drive_box.py` and
`python -I tests/guided_drive_box.py`. For example, use the
installed weighted report with three nonnegative absolute errors
in W on the mean, cosine and sine coefficients.

```python
from os_photonics.guided_thermal_report import assess, example
data = example("weighted")
data.update(peak_W=.27, drive_errors_W=[.0001]*3, cells=2048, phases=1024)
print(assess(**data)["physical_front_peak_K"])
```

The nominal drive is mean plus peak times cosine, with zero sine
coefficient. For errors [a,b,c], the instantaneous power error is
at most D = a + hypot(b,c). Require mean minus D at least peak.
This constant allowance covers every phase and every simultaneous
choice in the box. The periodic test uses phase_residual=True.
Compute the necessary depth intersections with the lower and upper
drives shifted down and up by D. At the projected trial profile, the
extra absolute heat source is bounded by D times the depth-dependent
upper absorption profile. Add its steady front rise to the residual
response and use the upper drive for the sensitivity. Inclusion gives
one solution per drive in the box. Exclusion rules out an in-range
solution for every such drive. Overlap alone does not show whether
different drives lead to different classifications.

At 600 mW, 1.75 F0, each error is 0.1 or 1 mW. Of eight combinations
per mesh the coarse check includes two and excludes one, the fine
check includes three and excludes two. The fine 45% case with
0.1 mW errors gives 319.7545–319.9115 K. At 1 mW it remains
unresolved. All 50% combinations remain unresolved despite the
earlier nominal exclusion. All eight available nominal control
peaks are covered. An independent 20% control also checks the
positive corner after shifting its phase origin. There are no
rounding, stability or measured error claims.

分别指定均值、余弦与正弦的绝对误差，单位瓦。以均值误差加
两个正交误差的二范数约束任意相位功率偏差，将稳态附加热响应
计入残差。各误差取 0.1 或 1 mW，八项中细档包含三项、排除
两项。45% 调制小误差细档峰值 319.7545–319.9115 K，大误差
未决。原标称 50% 排除不能推广，四种含误差检验均未决。
未计舍入，无自由稳定或真实仪器误差结论。

### Peak alignment under quadrature uncertainty / 正交误差下的峰值对齐

[Protocol H](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233250768).
Run `python -I examples/guided_drive_alignment.py` and
`python -I tests/guided_drive_box.py`. Add `align_peak=True` to
the weighted drive-error request above when studying period extrema
or existence at a fixed frequency. The thermal and optical laws
are invariant under a common time shift. Rotate each sinusoid to
its own power peak. For nominal peak A, cosine error b and sine
error c the new amplitude lies between max(0,A−b) and hypot(A+b,c).
Use the larger deviation for the error budget. A pure quadrature
error therefore has a quadratic effect for small c at nonzero A.
The power_error_W field now applies after alignment. These bounds
cannot be used for a measurement at a specified trigger phase.

Let q be the proposed absorption per watt, f its exact counterpart
at the projected trial temperature, P the nominal drive and P′ an
aligned alternative. Split the source error as P′(f−q)+(P′−P)q.
Use the upper drive in the absolute comparison for the first term.
For the second, propagate the signed Fourier series q and q times
cosine separately. Bound their magnitudes after thermal propagation
and weight by the two coefficient errors. The same upper drive
bounds the derivative contribution. Verification covers the extra
harmonic and interpolation between phase samples and depth edges.

All eight earlier determinate results agree. Additionally, 60% at
1 mW per coefficient is excluded on the coarse mesh, and 50% at
0.1 mW is excluded on the fine mesh by just over 0.00126 K in
the projected test. At 1 mW both 45% and 50% remain unresolved.
In held cases with only ±5 mW sine error, the fine mesh includes
45% and excludes 50%. The coarse mesh resolves neither. No floating
point enclosure or fixed-phase accuracy is supplied.

仅考察同周期解是否存在和周期峰值时，可分别平移各正弦驱动，
再按幅度极值限制误差。保留均值与余弦响应各自的符号直至热传播
后再取绝对值。先前八项确定结论均相符。50% 调制、各 0.1 mW
误差细档另可排除，辅助判据仅超出约 0.00127 K。1 mW 误差时
45% 和 50% 均未决。仅正弦误差 ±5 mW 留出，细档 45% 包含、
50% 排除，粗档均未决。不适用于固定触发相位读数，未计舍入。

### Mixed drive outcomes / 同一误差盒内的不同结论

[Protocol I](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233310624).
Run `python -I examples/guided_drive_region.py` and
`python -I tests/guided_drive_region.py`. A smaller 20% control
is available offline.

```sh
python -I -m os_photonics.guided_thermal_report --example region |
  python -I -m os_photonics.guided_thermal_report
```

For independent coefficient intervals the reachable amplitudes fill
the range between the two extrema above by continuity. Every amplitude
can pair with every allowed mean. The region method checks the
lower and upper opposite corners of this rectangle. Each witness
contains a reachable [mean, cosine, sine] triple in W. Opposite
classifications establish mixed_witnesses. Identical classifications
alone leave the interior unresolved. No monotonicity is assumed.

Use partitions=[0,0] for the two witnesses alone. With positive
counts the method also divides each axis into equal intervals
and tests the resulting closed rectangles, including their interiors.
A constant coordinate contributes one piece. A complete set of
inclusions gives unique_per_drive and an outer interval containing
each peak. All exclusions rule out an in-range drive-periodic
solution throughout. Otherwise inspect the witnesses and blocks.
Any inconsistent result needs a numerical investigation.

For 600 mW, 1.75 F0 and 45%, errors of ±1 mW on each coefficient
give four inclusions on a 2 by 2 split. The resulting peak range is
319.6827–319.9841 K. For 50% the low corner remains unresolved and
the high one is excluded. At ±5 mW both nominal fractions admit
opposite classifications. For instance [595, 295, 0] mW at 50%
admits a peak within 319.7324–319.8287 K. For [605, 305, 5] mW
there is no in-range drive-periodic solution in this model.
All comparisons have the same phase and rounding limitations as above.

取平均功率与可达幅度矩形的两个对角点，保留可达的三元系数。
不同结论可证明误差盒内有两类情形，同类端点不能担保内部。
各 ±1 mW、45% 调制按两轴各二分，四块全包含，峰值区间
319.6827–319.9841 K。50% 低端仍未决。各 ±5 mW 时两种
调制比例都有相反见证。不推断单调性、固定触发相位或实测性能。

### Chords between projected temperatures / 投影温度之间的插值

[Protocol J](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233376271).
Run `python -I examples/guided_drive_chords.py` and
`python -I tests/guided_drive_chords.py`. For the weighted report
set interpolate=True to use this alternative residual estimate.
It also works with the region method. The original pointwise
allowance remains the default.

Between adjacent phases compare the trial temperature with the
chord of the two cell averages of edge values. Bound the error by
the depth curvature allowance, half the sampled edge difference and
the phase second derivative bound times squared spacing divided by
eight. Projection is nonexpansive but does not commute with linear
interpolation. Check both clipping thresholds to bound the difference
between a projected chord and the chord of projected values.

Apply the first absorption sensitivity to this temperature allowance.
For the remaining nonlinearity, let D be the largest projected
temperature difference between adjacent phases. Bound the absorption
curvature along any unit temperature direction throughout the box.
Use the same optical inverse with forcing bounded by the sum of
the second permittivity derivative times field magnitude and twice
the first derivative times the field derivative bound. Differentiate
the loss times squared field magnitude twice. Multiply the resulting
bound by D²/8. Finally include the chord error for the proposed
absorption series. This replaces only the source residual estimate.
Other thermal and weight interpolation margins remain unchanged.

At 600 mW and 1.75 F0 the 45% coarse case now satisfies inclusion.
The fine peak interval is 319.8116–319.8544 K. All eight paired
peak intervals overlap the previous method and all four independent
controls fit. The 599 mW mean and 299 mW amplitude corner remains
unresolved. The unpartitioned 45% ±1 mW drive box covers both earlier
corner intervals but remains unresolved even on the fine mesh.
The four-piece result above still applies. No rounding is enclosed.

逐相位投影与线性插值的次序会影响结果。分别检查两个截断折点，
并对光场方程二次求导估计吸收插值余项。600 mW、45% 粗档新增
包含，细档峰值 319.8116–319.8544 K。八项旧区间均相交。599 mW
均值、299 mW 振幅仍未决。45% 各 ±1 mW 不分块时也未决，保留
此前四分块的覆盖结果。未计舍入。

### Signed depth moments / 带符号的深度一次矩

[Protocol K](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233439575).
Run `python -I examples/guided_drive_moment.py` and
`python -I tests/guided_drive_moment.py`. For a fixed drive, enable
both interpolate and moment on the weighted report. The temperature
proposal still uses constant heating in each cell. Approximate
absorption additionally by a slope per fractional depth from the
Chebyshev derivative. At phase nodes compare the exact piecewise
index field and slope at the midpoint, with a quadratic remainder
from the field equation. Include the chord error for the slope.
The previous temperature and nonlinear interpolation budgets apply
to the full spatial optical response.

For n cells write the resulting signed harmonic source on a cell
as n B (x−midpoint) in W per fractional depth. Its integrated power
is zero. The steady heat flux therefore vanishes at all edges and
the steady rise H vanishes throughout the support. Integrating the
parabolic flux gives |H| at most film resistance times the sum of
|B| divided by 12 n². For angular frequency ω the harmonic solution
equals H plus the response to −iω times heat capacity times H.
By positivity the correction is bounded by |ω| times the maximum
of |H| times the DC rise per unit film-only heating rate. Sum over
harmonics, including the conjugate side, and add this uniform
temperature allowance to the residual. An independent augmented
matrix exponential checks signed DC and harmonic examples.

All ten paired peak intervals overlap the preceding method and all
four independent numerical peaks are covered. At 600 mW and 45%
the fine front interval is 319.8285–319.8375 K. Both meshes now
exclude the nominal 50% case. At 599 mW with amplitude 299 mW the
coarse case remains unresolved. The fine mesh excludes that corner,
including a held order-24 proposal. This single witness does not
classify the entire drive box. No rounding or recovery test is
included in this estimate.

逐格保留吸收率一次项，其积分为零。静态热流在格边均为零，
频域余项按薄膜热容量源限制。十项旧区间均相交，四项独立
数值峰值均被覆盖。45% 细档峰值 319.8285–319.8375 K。50%
标称两档均排除。599 mW 均值、299 mW 振幅粗档仍未决，细档
及 24 阶留出都排除。单角点不能推广到整个误差盒。未计舍入。

### Adaptive drive cover / 驱动误差域自适应划分

[Protocol L](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233497378).
Run `python -I tests/guided_drive_refine.py` and
`python -I examples/guided_drive_refine.py`. Combining moment=True
and interpolate=True with uncertain coefficients requires peak
alignment. For the signed depth moment, add the separate absolute
harmonic budgets from the mean and amplitude perturbations. Their
coefficients multiply the same slope and its cosine product. The
amplitude bound applies after alignment only.

In region requests set bisections to a nonnegative count of extra
splits after the initial partition. Every split replaces one
unresolved rectangle by its closed halves, at two additional solves.
Choose the largest half-width among all unresolved coordinates,
multiplying amplitude widths by amplitude_scale (default one)
for the choice only. Completed parts remain in blocks. The parent
records stay in subdivided. The unresolved_fraction field measures
undecided area in the mean-amplitude rectangle. With one varying
coordinate it measures length fraction. It is null for witness-only
requests. A geometric fraction has no probability interpretation
and is not a volume fraction in the three coefficient coordinates.

For ±1 mW errors on all three coefficients, the weighted depth
moment test includes 45% without a split, at 319.6765–319.9895 K.
At 50%, after 12 splits, 12 of 13 final rectangles exclude and
1/32 of the area remains unresolved. Run the
[separately specified follow-up](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233548550)
with `python -I examples/guided_drive_remaining.py`. In mW,
this takes [599, 599.125] in mean and the lower half of
[299, hypot(301, 1)] in amplitude. Two further splits exclude all
three parts. Together these cover the 50% box. The reconstructed
edges agree within 1e−15 W. Neither floating-point rounding nor
actual drive error distributions are enclosed.

各分量 ±1 mW，45% 加一次矩后不分块即包含。50% 在原预算
12 次二分后 13 块中 12 排除、面积 1/32 未决。补充算例单取
该低端区域再二分两次，三块均排除。合起来覆盖 50% 全域。
重建边界差小于 1e−15 W，不含舍入保证。分块面积不能解释
为概率或原三维系数体积比例。

### Shifted thermal response / 移位热响应

[Protocol M](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233582595)
and [joint check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233617641).
Run `python -I tests/guided_depth_trap.py`,
`python -I tests/guided_recovery.py` and
`python -I examples/guided_weighted_recovery.py`.
The function guided_recovery.weighted_recovery checks finite
initial errors around a verified orbit for every allowed fixed
drive. Initial conditions and boundaries are as in the unweighted
test. Perturbed and reference histories share the drive. Use
iterations for the orbit weight and weight_steps for a separate
positive derivative weight w. Zero weight steps gives unit weight.

For trial decay r, scale temperature error by exp(r t).
Write τ for memory_s, d for initial_K and h = 1−rτ.
Require h positive. The unforced shifted heat equation contributes
at most d/h to the scaled error. This follows from the positive
unshifted thermal response to the added capacity term r times the
scaled error. The same argument with zero initial data bounds the
response to any bounded source on every finite horizon. In particular
a positive constant source has an increasing bounded response,
so the shifted impulse kernel is integrable. Equivalently the
unforced estimate holds for a slightly larger r by strictness.

Evaluate the thermal transfer functions at −r + i j Ω. Bound each
harmonic magnitude by the shifted zero-frequency response to its
absolute source, which has a maximum at the insulated front.
The derivative source times the upper drive times w yields the
shifted weighted ratio k by the same phase and depth interpolation
as before. For k below one the uniform scaled film error is at most

    F = d max(w) / (h min(w) (1−k)).

The support has no optical source. Its unshifted response is bounded
by the larger of d and the film bound, plus at most rτ times the
support maximum for the shift. Thus F/h suffices there. Each
independent test needs F strictly below the available film margin.
Once one rate proves non-exit, every finite-horizon estimate with
h positive and k below one holds at all times for that same case.
The joint_rates_per_s list then identifies usable bounds. Take
the minimum of their respective envelopes times exp(−r t).
Independent statuses remain unchanged.

At initial error 1 mK the independent tests accept 15/20 rates
on five verified inputs. At 600 mW, 45%, ±1 mW per coefficient,
1000/s gives a film prefactor below 0.005663 K, inside the
0.01049 K available margin. The 5000/s test alone misses that
margin with 0.01623 K. Its shifted ratio below 0.899 makes it
usable jointly, giving 16/20 total. The 10000/s shifted ratio
exceeds one there. Nominal 50% is excluded and the 45% box with
±5 mW has no uniform inclusion. Neither receives a recovery claim.
The 120 mW holdout accepts all four rates. Matrix exponentials
check the shifted harmonic kernel and a homogeneous slab checks
the memory condition. No rounding or mechanical response included.

扰动与参照使用同一固定驱动。以指数移位的热核和正相位权
限制初温误差，膜与支承分别输出前因子。五组已确认物理解、
初误差 1 mK，独立判据过 15/20。600 mW、45%、三系数各
±1 mW 时，1000/s 可独立保证留在盒内，5000/s 单项因余量不足
仍未决；前者已保证不越界后，可同时取后者的衰减界。联合共
16/20。未计舍入，也不包含力学响应。

### Time-varying incident errors / 时变入射偏差

[Protocol N](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233654646).
Run `python -I examples/guided_disturbance.py` and
`python -I tests/guided_disturbance.py`. Installed examples for
the previous shifted test and this disturbance test are available.

```sh
for mode in shifted disturbance
do
  python -I -m os_photonics.guided_thermal_report --example "$mode" |
    python -I -m os_photonics.guided_thermal_report
done
```

The top status and physical peak refer to the reference orbit.
Check each row in disturbance.checks separately. Each errors entry
is [maximum absolute power error in W, total duration in seconds].
Null duration permits persistent error. A finite duration can be
spread across disjoint intervals at arbitrary phases. Keep the
nominal minimum power at least as large as the absolute error.
No phase shift or periodicity of the error is assumed.

Write P for the reference drive and f for absorption per watt.
For actual and reference temperatures T and U, split the heating
difference into P(f(T)−f(U)) and the power error times f(T).
The first term retains the unshifted weighted derivative ratio k.
Bound the second with the upper absorption profile on the box.
Its temperature effect per watt is bounded by both the steady front
rise and total duration times maximum heating rate. The latter
follows by comparing with a spatially constant rise while heating,
then a constant ceiling between pulses. Add the smaller allowance
times the power error to initial_K. Multiply by max(w)/min(w)/(1−k)
to get conditional_bound_K. The unheated support cannot exceed that
bound. Require strict inclusion inside the spare margin before using
this estimate globally. For in_box cases, if the error ends, start
the shifted recovery test from this uniform bound. The established
non-exit proof still applies. Measure elapsed time from the last
error. No decay is asserted during a persistent disturbance.

At 600 mW, 1.75 F0 and initial uncertainty 1 mK, the 20% case
accepts all nine inputs and the 45% case six. At 45%, a 1 mW
persistent error is unresolved (0.16446 K versus 0.16258 K).
A 100 ns total at that level meets the criterion. All 15 accepted
cases permit 1000/s and 5000/s decay after error cessation.
Nominal 50% has no in-range reference orbit. The analytic slab
check uses cosine eigenfunctions and step heating in the front
40%. All conclusions assume instantaneous absorption and constant
thermal properties, without rounding or equipment calibration.

顶层温度和状态仅指参照周期解。每项指定偏差绝对值与累计持续
秒数，允许任意相位与间隔，null 表示不限时。分解热源误差，
将稳态上界与绝热升温界取小值。先确认不越界，偏差最终停止后
再使用恢复率。600 mW、初温误差 1 mK 下，20% 过 9/9，45%
过 6/9。45% 的持续 1 mW 偏差未决，累计 100 ns 可接受。
50% 无温区内参照解。不含舍入及仪器标定。

### Sliding duration limits / 滑动时长限制

[Protocol O](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233727066).
Run `python -I examples/guided_rolling.py` and
`python -I tests/guided_disturbance.py`. An error triple
[absolute W, on-time s, window s] limits the total time with
nonzero power error in **every** interval of the specified length.
A schedule checked only on disjoint clock bins may violate this
condition across bin boundaries. For example add the following
settings to the installed disturbance request.

```python
from os_photonics.guided_thermal_report import assess, example
case = dict(example("disturbance"), paired=True,
            errors=[[.005, 1e-8, 2e-4], [.001, None]])
print(assess(**case)["disturbance"]["checks"])
```

Let S(t) denote the positive homogeneous thermal evolution.
The response S(t)1 decreases by comparison and the semigroup law.
Its integral is the steady profile under unit heating rate, bounded
by τ = memory_s. Thus the uniform norm of S(t) is at most τ/t.
For windows of length W group m = ceil(2τ/W) windows together.
The error source during each group contributes at most m times
the on-time times the heating rate limit. Earlier groups are
attenuated by successive powers of τ/(mW). Sum this series and
take the smaller of this bound and the persistent DC estimate.
The history is never restarted at a window boundary.

With paired=True, iterate a weight driven by a unit constant
thermal allowance and the front feedback response. For the
uniform sum of initial and forcing bounds use max(weight) divided
by the minimum interval gap between the weight lower bound and
the derivative response upper bound. This retains their relative
phase. Free recovery after cessation uses its own derivative weight.

At 600 mW, 45%, 1.75 F0 the paired criterion accepts 7/9 prior
cases, including persistent 1 mW with a 0.14108 K allowance.
The original 6/9 stands. Of 12 rolling cases, eight satisfy
the bound. For 5 mW errors lasting up to 10 ns per window, 50 µs
is unresolved and 200 and 1000 µs pass. At 20% all 21 pass.
No 50% reference orbit is available.

For a unit homogeneous slab with heat on the first 40%, a 0.01 s
pulse at the start of each period gives end-of-pulse rises
0.0216221, 0.0106773 and 0.00999234 K at periods 0.2, 1 and 10 s.
All are within the upper estimate. The initial expectation that
each exceeds the single adiabatic pulse of 0.01 K fails at 10 s.
Conduction during heating outweighs residual heat at that spacing.
The analytic series gives 0.00999234 K for an isolated pulse.

滑动窗口约束适用于每一个起点。按热演化算子衰减上界累加历史
各组贡献，不能在窗口边界清零。45% 的原扰动判据为 6/9，配对
后 7/9，持续 1 mW 可接受。滑动窗口过 8/12。独立单位板三项
解析上界均满足，但三项均超过单脉冲绝热温升的假设只过 2/3，
10 秒间隔时加热过程的热损失更大。未计舍入与实测误差。

### Front response to a bounded pulse / 有界脉冲前表面响应

[Protocol P](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233817397)
and [two shifts](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233846784).
After installation run the following commands.

```sh
python -I examples/guided_front_kernel.py
python -I examples/guided_front_kernel.py --double
python -I tests/guided_front_kernel.py
```

Bound the absolute source by the maximum film heating rate times
the film indicator. Let h(t) be the front response to that indicator
as initial temperature above the bath. It remains the spatial maximum.
Indeed flux F = −k Tₓ diffuses within each material with F = 0 at
the front and Fₓ = 0 at the rear. At the contact F is continuous and
R Fₜ = (Fₓ/C)right − (Fₓ/C)left for areal resistance R and
volumetric capacity C. The maximum principle preserves F ≥ 0
(including the transmission condition at R = 0). Approximate the
initial step by decreasing profiles flat near the contact with
matching values there. The temperature remains decreasing in depth,
including the jump R F. Supremum contraction then makes h nonincreasing.

Write H(s) for its Laplace transform, evaluated by the layered
transfer function with a uniform film source equal in total to the
film heat capacity. By rearrangement the most recent duration d costs
at most U = ∫₀ᵈ h(t) dt. A rolling budget adds at most
d Σⱼ≥₁ h(jW) ≤ (d/W) H(0) for earlier windows of length W.
For each positive z in pulse_shifts set s = z/d and a = 1−exp(−z).
The mean product of h and exp(−st) on [0,d] bounds the product of
their means from above, giving U ≤ z H(s)/a.

With double_shift enabled, also use U ≤ H(s)+2zB[H(s)−H(2s)]
where B = (1−a/z)/a². To see this, put x = exp(−zy).
The curve (1−x)/z + B(1−x)² dominates min(y,1) on y ≥ 0.
It agrees at 0 and 1, and its positive derivative x[1+2zB(1−x)]
starts at 1 and has a single maximum. Integrate the inequality
against −d h(t) with y = t/d and integrate by parts. The selected
rate is the base s of the best recent pulse estimate before DC and
previous bounds. Skip the second estimate below z = 1e−6 to avoid
cancellation. Both options leave the original default intact.

At 600 mW and 1.75 F0 the 20% case retains all 21 checks.
For 45%, one shift accepts 7/9 original and 9/12 rolling cases.
Adding the second shift gives 8/9 and 12/12. For 5 mW over 100 ns
in every 50 µs the deviation bound falls from 0.167960 K to
0.152780 K (rounded upward). Persistent 5 mW remains unresolved.
There is no 50% reference orbit within the material range.
The checks use a homogeneous slab eigenfunction series and an
independent contact finite-volume matrix exponential at 8 and 16
cells per material. They test the thermal response only.

限定在一维瞬时模型。以薄膜初温为一、基底初温为零的前表面响应
控制整个深度。热流非负保证前表面最热，扩散使峰值不增。将最近
窗口非零时长集中到最近时刻，以两个正实移位的拉普拉斯响应约束
该段积分，更早各窗口用直流积分求和。600 mW、1.75 F0、45%
调制下，单移位原项 7/9、滑动项 9/12，双移位 8/9 和 12/12。
持续 5 mW 仍未决，50% 无温区内参考轨道。单位板解析级数和接触
双层有限体积矩阵指数仅复核热响应。未包数值舍入或实测误差。

### Constant and oscillating errors / 恒定和振荡偏差

[Protocol A](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234100623).
Use a fresh JSONL file with the installed package.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I examples/guided_sustained.py > sustained.jsonl
python -I benchmarks/guided_sustained.py < sustained.jsonl
```

Superpose b + x cos θ + y sin θ watts on 0.6 + A cos θ.
For a periodic response only, a time translation gives the same
temperature extrema at mean 0.6+b and amplitude hypot(A+x,y).
The tests retain the signed coefficients, including two held phases.
All perturbations have magnitude at most 5 mW at every instant.
A constant error and a harmonic error are tested separately.

At A = 0.27 W, 1.75 F0, the 512-cell calculation leaves +3 mW
undecided. At 2048 cells it gives a front peak from 319.9821 to
319.9912 K. Both resolutions exclude an in-range periodic solution
at +4 and +5 mW. This counterexample rules out universal periodic
existence under the 5 mW bound. It gives neither the first invalid
bias nor a time of exit. The original disturbance check remains
inconclusive for persistent 5 mW. The auxiliary temperature beyond
the validity interval has no physical interpretation here.

恒偏与同频误差各自满足逐时 5 mW 限制。45% 调制下，+3 mW 恒偏
粗档未决，细档周期峰值 319.9821–319.9912 K。+4 和 +5 mW
两档都排除温区内周期解。未定位首个失效点，不能据此推算启动
过程或温区外实温。保留原持续扰动界未决。仅一维合成，忽略舍入。

In contrast, both grids admit each of six equal-frequency errors
at 45%, including phases π/4 and 3π/4 held separately. The finest
in-phase case peaks within 319.8687–319.8778 K. At 50%, a constant
−5 mW admits an orbit where the unperturbed drive does not.
45% 的六个同频误差均有温区内周期解，含两个留出相位。50% 则
可由恒偏 −5 mW 恢复温区内周期解。这些有限相位不能覆盖任意波形。

### Finite confinement time / 有限保持时间

[Protocol B](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234115994).
Run `python -I examples/guided_confinement.py` and
`python -I tests/guided_confinement.py` after installation.
The Python function `os_photonics.guided_confinement.confinement`
takes the weighted example settings without source and method,
plus a positive `tail_K` and a list `rates_per_s`.
The film and support start anywhere in the declared material interval
at any drive phase. Assume the one-dimensional heat equation remains
applicable while the film stays in range. The fixed bath and contact
maximum principle then keep the support in range too.

Suppose a solution remains in range through the reported time.
Compare it at every depth with the periodic responses to frozen
lower and upper absorption bounds multiplied by the actual drive.
At each restart the positive part of either adverse initial gap
is at most the interval width plus the maximum DC rise from the
full-interval upper source at maximum power. The support has no
source. This same bound applies to the distance to a projected
periodic solution because its source uses temperatures clipped
to a subinterval. The homogeneous heat operator has sup norm
at most 1/2 after twice the DC memory. Wait enough such steps
to bring the gap below tail_K, then intersect the current depth
ranges with the periodic comparison ranges padded by that tail.
Repeat on the shortened horizon. A contradiction at a selected
phase needs at most one additional period.

After these rounds, consider the unique projected periodic solution
when the weighted contraction check succeeds. If it lies outside
the final expanded box by more than the guard, the surviving physical
trajectory would have to stay separated from it at the offending
phase. Apply the shifted heat comparison to their difference.
At rate r with rτ < 1, the shifted homogeneous contribution is at
most the initial gap divided by 1−rτ. With weight extrema m and M
and shifted feedback ratio q < 1, the film distance is at most
the initial gap times M exp(−rt)/[m(1−rτ)(1−q)] from the last
restart. Wait until this falls to the excess less the guard,
then allow another period to reach the offending phase. This
contradicts confinement. An unresolved rate gives no time limit.

假设初始膜和支撑温度都在材料区间，驱动初相任意。以两倍热记忆
为一步压低比较解的初态残差，每轮用加余量的上下界缩小深度区间。
若投影周期解越出最终盒，移位热响应将有限时域内仍留在盒中的
轨道拉近该辅助解，再留一个周期到达矛盾相位。exit 表示不能
一直留在有效温区，limit_s 只给上限。未求实际越界时刻、温区外
温度或失效模式。未计浮点舍入、横向热流和实测误差。

At 45% the 2048-cell limits for +4 and +5 mW are 57.491 and
57.295 ms rounded up. The nominal and +3 mW controls have no
such exclusion. At 50% the limits are 57.350 ms at zero bias
and 57.613 ms at −1 mW. The 5000/s rate improves on 1000/s
in all four exclusions. At 10000/s the shifted ratios exceed one.
The depth comparisons alone consume about 55.415 ms of the bound.

45% 调制加 4、5 mW 的细档上限分别为 57.491、57.295 ms。
50% 调制零偏和留出 −1 mW 分别为 57.350、57.613 ms。
四项在 10000/s 均未决。仅深度区间迭代已占约 55.415 ms。

### Sustained power floor / 持续功率下限

[Protocol C](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234225722)
and [floor settings](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234237217).

```sh
python -I examples/guided_low_confinement.py
python -I examples/guided_plateau.py
python -I tests/guided_plateau.py
```

For a nonnegative power history, consider an uninterrupted interval
above floor_W. At its start require both layers at or above bath,
and film within range. This follows by comparison throughout an
in-range run from the bath. The function
`os_photonics.guided_plateau.plateau` bounds how long the film can
remain in range in that interval. The inputs include the time step
step_s and a finite list rates_per_s of positive shifts r with rτ < 1.
If no contradiction is found, the duration remains unresolved.

Start from the bath as a lower bound. At each step enclose absorption
throughout the interval from the running lower bound up to the
material ceiling in each cell. Retain the largest **lower** source
so far per cell. Every increment is guaranteed for all remaining
times under the confinement hypothesis. No monotonicity of optical
absorption with temperature is assumed.

For one such increment q, write u for its steady rise and S(t) for
homogeneous evolution. After duration d the rise is u−S(d)u.
With thermal operator A in heat-capacity units and shifted solution
w=(A−rI)⁻¹q, positivity gives w ≥ u and S(d)u ≤ exp(−rd)w.
Indeed exp(−rt)w is a supersolution with extra source exp(−rt)q.
The shifted solution is nonnegative by rτ < 1 and a geometric
series. Its flux increases from zero since the effective source
is q+rw, so its maximum is at the front. Use the smaller DC edge
value per cell, subtract the smallest available front tail estimate
and clamp the lower bound at zero. Sum over increments. The response
to each positive step is nondecreasing, validating the next restart.
An independent homogeneous slab series checks six durations.

For 600 mW mean, 60% modulation, 1.75 F0 replaced by the ratios
below, the finite time checks give these results. A dash means
unresolved. Times are upper limits in ms rounded up.

| frequency / F0 | 512 cells | 2048 cells | floor comparison, 256 segments |
|---|---:|---:|---|
| .08 | 61.778 | 61.526 | — |
| .05 | 63.308 | 62.457 | — |
| .04 | — | 63.343 | — |
| .03 | — | 66.691 | — |
| .02 | — | — | — |
| .01, .005, .001 | — | — | exit during a full plateau |

The depth moment check at .04 F0 now excludes a periodic solution
even on the coarse mesh where the earlier check was unresolved,
although its shifted rate test remains unresolved. The 800 mW floor
gives a 0.327 ms upper limit from the **start of the plateau**.
Compare to arccos((floor_W−0.6)/0.36)/(πf) seconds of continuous
coverage. An arbitrary initial phase may require up to one period
of waiting before such a plateau. The result does not give an
actual temperature outside the model or include rounding.

从浴温或以上出发，利用各段吸收下界随时间可保留的正增量，逐次
叠加阶跃响应下界。以实移位热方程的正解限制尚未达到的稳态温升。
600 mW、60% 调制，0.04 F0 的粗档周期解已排除，有限保持时限
仍未决。低至 0.01、0.005、0.001 F0 时，完整的 800 mW 平台
可独立排除持续保持。细档从平台开始计上限 0.327 ms，任意初相
还须考虑等待下一完整平台。0.02 F0 未决。仅一维合成，忽略舍入。

### Nondecreasing floors and a layered tail / 阶梯功率和分层余热

[Protocol D](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234290772).
Run `python -I examples/guided_ramp.py` and
`python -I tests/guided_ramp.py`. The same plateau function accepts
a list of positive nondecreasing floors in W, one per time step.
For an arbitrary history take the minimum over each remaining
suffix, including the interior of each interval. The example starts
at the trough and ends at the crest or up to a quarter period later.
The lower power for each suffix is the smaller endpoint value.

For each candidate λ in mode_rates_per_s start the homogeneous
profile φ at the insulated front with value one. In each material
φ solves kφ″=−λCφ. Match heat flux and the contact jump before
continuing into the support. Require the phase in each layer below
π/2 and positive values at the support entrance and rear. The
profile decreases and stays positive. Let b denote its value at
the support entrance. Then u ≤ u(0)φ/b throughout the film and
also the support, where u is linear to zero and φ is concave.
The positive rear value and comparison principle give
S(t)u ≤ exp(−λt)u(0)φ/b. No root solve or spectral completeness
is required. The homogeneous slab test brackets the first zero
and a separate matrix exponential checks contact propagation.

At 800 mW both resolutions now give a ceiling of 0.126 ms rounded
up from plateau start. The constant floor excludes .02 F0 as well.
The rising floor at .04 F0 excludes confinement by the crest,
158.114 µs from the trough rounded up. At .05 F0 the test ending
at the crest stays unresolved but extending through 1/16 cycle
past crest suffices. The .08 F0 floor tests remain unresolved.
The prior phase calculation there still gives a finite limit.

正余弦上解从绝热前端开始，接触处保持热流连续并扣去温跳，逐层
核对相位和正性。以余热衰减包络压缩等待时间。800 mW 平台的
两档上限均为 0.126 ms，覆盖 0.02 F0。另按剩余时段的功率最小值
逐步提高下限。0.04 F0 从谷至峰已经足够，0.05 F0 延长到
峰后 1/16 周期也足够。0.08 F0 阶梯法未决，保留原相位法的排除。
均未覆盖浮点舍入或实测。

### Rounded input arithmetic / 舍入覆盖

[Protocol E](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234334290).
Install python-flint (tested with 0.9.0) and run
`python -I examples/guided_ramp_arb.py`. For separate optical
controls run `python -I tests/guided_ramp_arb.py` with NumPy too.
This comparison uses decimal strings or integers in Arb and Acb
for the synthetic 532 nm case only. It uses the single mode
λτ = 1.2 and a **uniform** lower rise across the film. The earlier
binary floating point results retain their original limitations.

For a lower rise L in kelvin, center the refractive index N at
rise (L+20)/2 and let δ be the maximum index deviation. Write
b = 2π·101/532 and w = bN. For exterior index p, the fundamental
solution into the film from the respective face is
v(z) = cos(wz) − i(p/N)sin(wz) in fractional depth z.
Its exponential expansion bounds both |v| and |v′/w| by
B(p) = (|1−p/N| + |1+p/N|)exp(Im w)/2.
With v from the rear, set W = |ibv(1)−v′(1)|.
The Green kernel of the homogeneous reference gives an operator
norm bound κ = b²B(1)B(1.52)δ(2|N|+δ)/W.
Require κ < 1. At each cell center subtract
B(1.52)[κ/(1−κ)+|w|/(2n)] from |v| for index and depth
uncertainty. Clamp at zero and scale by 2b/W for the field
lower bound. Use Re N_actual ≥ 2.04 and Im N_actual ≥ .08+.004L.
The internal cell order here starts at the substrate.

For each guaranteed source increment, the minimum DC film rise per
watt is at least 110 K/W. Its front rise is at most 110 K/W plus
the full film resistance per watt. Apply the positive mode comparison
above to this latter bound. Keep lower endpoints after summing
increment responses. Require a comparison rise above 20.00001 K.
Such a value contradicts staying in range. It is **not** a physical
temperature prediction. Times are from the trough or plateau start.

Both 96 and 160 bits give 9/16 frequencies excluded at 64 cells
and 11/16 at 256 cells, with 30/80 and 38/80 individual ramps.
At 256 cells the held .0125, .0225, .0325 F0 admit exclusions,
.0425 F0 remains unresolved alongside .04, .045, .05 and .08 F0.
The 800 mW plateau takes 17 and 15 steps respectively, giving
upper limits of 213.328 and 188.230 µs rounded up. No uncertainty
in the physical parameters is included.

按合成十进数输入，以 Arb 和 Acb 单独包住计算舍入。均匀温升
下界和单个正余弦上解更保守。96 和 160 位的退出步数相同，
64 段排除 9/16 频率，256 段排除 11/16。细档四项新增留出中
0.0425 F0 未决，0.04 F0 也仍未决。800 mW 平台的细档上限
188.230 µs。没有给原浮点算法补上舍入保证，未计材料或测量误差。

### Local Green kernel in ball arithmetic / 球算术分片核

[Protocol F](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234408668).
Run `python -I examples/guided_kernel_arb.py` and
`python -I tests/guided_kernel_arb.py`. With refine=True the same
check function improves both the optical error and the front tail.

For each cell with normalized half width h, bound the modulus of the
linear tangent by expanding its square. Use ±2h|Re(conj(v)v′)|
around |v|² and include h²|v′|² on the upper side. The amplitude
remainder is at most B|wh|²/2. Denote the resulting upper envelopes
for the left and right outgoing solutions by L and R, both indexed
from the rear. The Green modulus on cells i,j is bounded by
R[min(i,j)]L[max(i,j)]/W, including the diagonal. Multiply by
b²δ(2|N|+δ)/n to get the positive perturbation matrix K after
removing the common incident field scale. Given an existing error
bound e, intersect it with K(R+e). Four iterations are performed
without assuming convergence. A prefix and a suffix sum suffice.

For each uniform cell source increment use its exact DC front
resistance 110 + Rfilm(j+1/2)/n K/W, with zero-based rear index j.
This tightens the single-mode tail. The new 256-cell check excludes
seven of nine frequencies, including both held .0375 and .0475 F0.
The 64-cell check misses the latter. At .05 and .08 F0 neither
resolution gives exclusion. The 800 mW plateau limit is 11 steps,
138.036 µs rounded up on the fine mesh.

按膜深以切线和二阶余量限制光场，再以正核收紧扰动上界。前缀和
与后缀和分别处理两侧，含同格项。每格新增热功率采用本格稳态
前表面热阻。256 段排除 7/9 频率，两个留出均可。64 段漏
0.0475 F0。两档均未排除 0.05 和 0.08 F0。只对固定合成参数
包住算术舍入，不支持温区外温度推断。

### Two thermal decays / 两项余热界

[Protocol G](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234439872).
Run `python -I examples/guided_tail_arb.py` and
`python -I tests/guided_tail_arb.py`.
With refine=True and paired=True, try two profiles at rates
1.2/τ and 11.2/τ, both normalized to one at the front.
The second changes sign inside the support. Each matches the
contact and has positive rear value. Their weighted sum at
time zero must exceed one throughout the film and 1−x throughout
the support, with x the normalized support depth. Check the
film minima and all 256 closed support intervals. Nonnegative
weights preserve the rear inequality at every time. Parabolic
comparison then controls the homogeneous evolution of the DC
rise normalized by its front value. Only the combined profile
has this guarantee.

The slow and fast weights (.95,.06) and (1,.01) qualify.
The candidates with slow weights .8, .85 and .9 do not.
Among accepted pairs summing to 1.01, the smallest slow weight
minimizes the front estimate at every positive lag. Keep the
single decay when tighter. With 256 cells the 96 and 160 bit
comparisons agree on exclusion at .04, .045, .0475 and .05 F0.
At .05 F0 the ramp through 1/8 cycle past the crest suffices.
All five held .055 through .075 F0 and .08 F0 remain unresolved.

快项在支撑层内变号，单独不能控制余热。两项相加后必须覆盖初值，
接触匹配且后端保持非负。慢项权重 .95 和 1 可用，.8、.85、.9
未过。256 段在 0.05 F0 延至峰后 1/8 周期时可排除温区内持续
保持。五个留出和 0.08 F0 未决。未计实测或材料误差。

### Verified thermal mode weights / 多项余热比较

[Protocol H](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234494042).

```sh
python -I examples/guided_mode_weights.py
python -I tests/guided_ten_modes.py
python -I examples/guided_ten_modes.py
```

Only the proposal script needs a linear program. It minimizes
the front value at τ/8 using SciPy and a 1024-interval support
mesh. The stored integers specify weights in units of 10⁻⁸.
The installed check independently verifies them with Arb.
For j = 0 to 9 use support angle (2j+1)π/2 multiplied by
0.997 for even j. Check the rear sign of every term and sum
the film minima. For a steady nonnegative film source the
support starts at 100 K/W times the total source power. The front
rise is at least 110 K/W times this power. Thus the normalized
initial target on the support is (100/110)(1−x). Verify the
weighted sum over all 4096 closed support intervals against the
largest target value in each one. No eigenvalue fit is required.

Pass multiple=True with refine=True. For a sinusoidal drive only,
preheat=True includes one preceding period under the guaranteed
240 mW floor. Keep the initial source increment and evolve it
through that period **and** through every later ramp step. Only
the remaining increments start within the ramp. Output elapsed_s
starts at the trough. With preheating total_s includes the prior
period too. From an arbitrary starting phase allow up to one more
period to reach the chosen start. These time limits apply only
when an exit is established.

十项系数以线性规划提议，安装包使用固定整数，另以 Arb 在全膜和
支撑 4096 个闭区间核查覆盖。支撑初温上界按接触热阻与支撑热阻
之和归一。预热允许先经历一个完整周期，保留 240 mW 功率下限
所保证的热响应直到阶梯结束。elapsed_s 从谷计，total_s 连同
前一周期。起始相位未知还须另计对齐时间。

At 256 cells the 800 mW plateau comparison needs nine steps,
112.938 µs rounded up. A trough start excludes confinement
for 23/65 ramps. Adding the prior period raises this to 26/65,
with the same 9/13 frequencies represented. At .065 F0 one
ramp suffices without preheating and two suffice with it.
The four frequencies .07, .0725, .075 and .08 F0 remain
unresolved here.

800 mW 平台的比较时限缩至 112.938 µs。预热前后阶梯分别排除
23/65、26/65，频率都是 9/13。0.07、0.0725、0.075、0.08 F0
仍未决。仅固定十进数输入，未计实测和材料参数偏差。

### Temporal refinement / 阶梯加密

[Protocol I](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234548729).
Run `python -I tests/guided_timegrid_arb.py` and
`python -I examples/guided_timegrid_arb.py`.
The optional coupled flag bounds the product of real index and
extinction coefficient at the **same** temperature. This product
is concave in rise, so the smaller endpoint value suffices.
For the sinusoid, steps divides the trough-to-stop interval.
For the constant floor the step size remains τ/4.

At 256 cells the coupled preheated ramp ending 1/8 cycle past
crest excludes one of six frequencies at 24 steps and three at
48 and 96 steps. At 64 cells only two are excluded at 48 steps.
The finer 96-step comparison gives exits at steps 91, 93 and 95
for .07, .0725 and .075 F0. The .08 case and both held .085 and
.09 F0 remain unresolved. The time check compares elapsed_s to
the reported fraction of the period independently.

折射率实部与消光系数取同一温度，利用乘积对温升的凹性求下界。
256 段预热后截至峰后 1/8 周期，24 步排除 1/6，48 和 96 步
各排除 3/6。0.08 F0 以及两项留出 0.085、0.09 F0 仍未决。
不推算越界后的实温，未计实测或材料参数误差。

### Installed finite-time reports / 安装后检查保持时间

[Protocol J](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234605812).
The installed module can generate and consume these three inputs
without any checkout or network. Keep the input and installed commit.

```sh
for name in confinement plateau ramp_arb
do
    python -I -m os_photonics.guided_thermal_report --example "$name" |
        python -I -m os_photonics.guided_thermal_report
done
```

* confinement uses NumPy. The example tests 45% modulation with
  persistent +5 mW bias from an arbitrary in-range start.
* plateau uses NumPy. The 800 mW example accepts a floor in W
  covering every instant. A list must be nondecreasing, one floor
  per step. Point samples or gate means alone do not supply these
  lower bounds.
* ramp_arb requires python-flint. Keep the fixed synthetic source.
  Provide a positive decimal frequency ratio string and stop in
  sixteenths of a cycle past crest. The .08 F0 example is unresolved.
  To test the constant 800 mW floor use ratio=null and preheat=false.
  Only the fixed synthetic comparison includes rounding control.

Use assess(**example(name)) in Python. For an exit the first two
methods give comparison.limit_s. For the third use comparison.total_s
with preheating and comparison.elapsed_s otherwise. An unresolved
comparison has no valid exit bound, even if it records elapsed time.
None of these returns a physical peak temperature. A missing package
gives missing_dependency.

安装后，前两项用 NumPy 检验偏置启动与持续下限，第三项需
python-flint，固定合成输入，频率比使用十进数字符串。只有
exit 才有保持时限意义。未决时的已算时长不代表能保持这么久。
不能直接把门平均功率当成全时段下限。三项均不输出实际峰温。

### Integrated power readings / 有限曝光功率读数

[Protocol K](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234668308).
After installing with NumPy, run

```sh
python -I -m os_photonics.guided_thermal_report --example gate_floor |
    python -I -m os_photonics.guided_thermal_report
python -I examples/guided_gate_floor.py
python -I tests/guided_gate_floor.py
```

Set source to your provenance. Use a nonnegative incident power
history and a hard slope bound slew_W_s in W/s covering the
analysis and every possible gate, including any outside the
analysis. Each row of readings gives center time in seconds from
analysis start, positive width in seconds, absolute center jitter
in seconds, reading in W and absolute reading error in W.
A common gain and offset_W lie within their respective two-endpoint
intervals. A reading y equals gain times the uniform gate mean plus
offset and error. Overlap is allowed. Durations and the thermal
timeline share an exact time scale.

For each gate take (y−error−maximum offset)/maximum gain,
clipped below by zero, as a lower mean. At distance d from the
gate center subtract the slope bound times the mean absolute
distance to the gate. For width w this distance is d outside the
gate and w/4+d²/w inside. Use the farther step endpoint plus
jitter, maximize over gates and zero, then take suffix minima.
Skip an initial zero suffix floor but retain its elapsed time.
Floor arithmetic uses rational values of the parsed numbers and
rounds downward when converting to floats. Thermal propagation
still ignores rounding.

A negative upper mean or an impossible difference after canceling
the common offset returns inconsistent with zero-based conflict
indices. Couple equal quantiles to bound the difference of two
means by the slope times center separation plus both jitters and
a quarter of the width difference in absolute value. Passing these
necessary checks does not establish existence of a compatible
history. Every exit limit is conditional on compatibility and the
thermal assumptions. There is no reconstruction of a measured
temperature.

On 18 synthetic ramps all 432 individual lower bounds respect the
analytic minima. Treating gate averages as floors overestimates
15, 18 and 24 of 24 steps at 6, 12 and 24 gates on each frequency.
The corrected check excludes confinement on 17 ramps. The .03 F0
six-gate case remains unresolved. In the separate skipped-start
test the expected exclusion with a 1.4 W reading fails. Only two
positive steps remain and the comparison stays in range. Scaling
both the reading and slope by two yields an exit limit of 2 s,
including the skipped first second.

读数每行依次为相对中心时刻、门宽、中心误差界（秒）、读数与
绝对误差界（瓦）。共用增益和零偏，功率非负，斜率界须覆盖
所有可能的曝光时段。按门内平均绝对距离扣除功率变化，再取剩余
时间的最小下界。零下限跳过的初段仍计时。必要条件失败返回冲突
行号，通过未证明存在共同波形。18 个合成算例的 432 项下界均
未超过真实最小值，其中 17 项算例得到条件排除，0.03 F0 六门
未决。另一个 1.4 W 读数对照未按预期排除。未计热传播舍入，
没有实测结论。

### Compatible gate histories / 共同波形见证

[Protocol L](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234730909).
With NumPy and SciPy installed run
`python -I examples/guided_gate_fit.py` and
`python -I tests/guided_gate_fit.py`.
Call `os_photonics.guided_gate_fit.gate_fit` with readings, gain,
offset_W, slew_W_s, rounds and step_s from a gate_floor request
and a positive integer split.

If one nominal gate is the union of two adjacent nominal gates,
the width-weighted readings must agree within the combined reading
errors and timing allowances. Each timing allowance is the product
of maximum gain, slew and absolute jitter. Common offset cancels.
Failure returns inconsistent, even if the pairwise checks passed.
For example, two adjacent 1 s gates each reading 0.6 W conflict
with a 2 s gate reading 0.9 W, at zero jitter and 0.01 W errors.

For a constructive check set jitter to zero and use all gate and
analysis endpoints, subdividing each intervening interval equally.
Linear programming proposes gain times nodal power, common gain
and common offset with nonnegative slack. Check the proposed
nonnegative power, every slope and every integrated reading again
using rational arithmetic. The witness fields are rational strings
readable with fractions.Fraction. Interpolate power linearly and
extend constantly beyond the outer knots. If no witness or direct
contradiction is established, return unresolved. Failure of this
restricted search does not disprove general compatibility.

All 18 earlier synthetic inputs and six held cases at .035 and
.04 F0 admit witnesses at both split=1 and 4. This does not
reconstruct the generating wave or establish its uniqueness.
The earlier six-gate .03 F0 thermal check stays unresolved.

若一门恰由两个相邻门拼成，则共同零偏消去，按门宽加权的读数
之差须受读数误差和时间偏移限制。另以零时移、分片线性光功率
搜索可行解，再用有理数逐门核对。18 条原合成输入和 6 条留出
在两档都找到共同波形。不能据此判断唯一性或把旧温区未决改成
通过。无分片见证且未直接反证时仍未决。

### Local contradiction at the front / 前表面局部反证

[Protocol M](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234766950).
Run `python -I examples/guided_front_arb.py` and
`python -I tests/guided_front_arb.py`.
With front=True and refine=True, compute the full DC front rise
of each guaranteed step, including that of any prior period.
Subtract the same upper bound on the remaining tail. A front
contradiction alone suffices for exclusion. Keep using only the
uniform lower rise for absorption. Both comparisons use positive
increments, and their running maxima apply at all later times
of the tested interval under the confinement hypothesis.

At .08 F0 the 256-cell comparison exits at step 94, with a
uniform lower comparison of 19.2816 K and a front comparison
above 20.0670 K. The total duration from the preceding trough
is bounded by 254.877 µs. The previous uniform check remains
unresolved. Of ten frequencies, five are excluded at 64 cells
and six at 256 cells. The latter include held .0775 and .0825 F0.
Both meshes remain undecided at .085, .0875, .09 and .0925 F0.

只用全膜温升下界迭代光吸收，单独核对前表面是否已经产生矛盾。
0.08 F0 细档第 94 步即可排除，从前一个谷开始不超过 254.877 µs。
比较值超出材料范围只用于反证。粗细档分别排除 5/10、6/10 个
频率。0.085、0.0875、0.09、0.0925 F0 仍未决。未计实测或
参数偏差。

### Continuous phase-speed band / 连续相位速度区间

[Protocol N](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234805880).
Run `python -I examples/guided_slow_band.py` and
`python -I tests/guided_slow_band.py`. In Python call
`os_photonics.guided_ramp_arb.slow_band(".08", 5)` within
`flint.ctx.workprec(96)`. Start at the trough and include a
full cycle before the comparison ramp. Take an absolutely
continuous nondecreasing phase, with instantaneous frequency
at most max_ratio times F0. The drive in watts is M+A cos θ.
Allow arbitrary drift of M around 0.6 and A around 0.36,
each by at most d = drift_mW/1000. This covers integer budgets
0 through 119 mW and assumes no additional quadrature term.

For each remaining phase interval take the smaller endpoint
cosine c. The function 0.6+0.36c−d(1+|c|) increases with c,
giving a lower floor. Use 0.24−2d in the prior period.
At a slower phase speed every guaranteed nonnegative source
increment has persisted for at least the time used at the
reference frequency. A positive step response is nondecreasing
pointwise. By induction the very same increments remain valid
for all such slower histories, regardless of optical monotonicity.

An exit means the model cannot remain in range through the stated
phase advance in cycles. Pauses can take arbitrarily long.
The seconds inside fastest_reference apply only to the constant
maximum frequency. No wall-time limit follows for the full band.

At 256 segments and 96 steps the frequency ceilings tested give
5/8 exclusions at zero drift, 4/8 at 1 mW and 2/8 at 5 mW.
The .08 F0 ceiling with 5 mW drift excludes confinement through
13/8 cycles. The held .081 F0 does not settle at 5 mW, .083 only
settles at zero drift, and .084 stays unresolved at all three.

相位绝对连续、单调不减且瞬时频率不超过上限时，各段耗时只会
延长。利用保证的非负热源增量和单调阶跃响应，同一比较适用于
所有慢速历程。均值与余弦系数可各自随时间漂移。0.08 F0 上限、
两项各 ±5 mW 时不能在温区内推进 13/8 周期。停顿可任意延长，
因此相位上限不能直接换算为总秒数。零、1、5 mW 三档分别排除
5/8、4/8、2/8 个上限。未覆盖材料或实测偏差。

### Combining gate bounds / 分段合用曝光门

[Protocol O](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234850423).
Run `python -I tests/guided_subgate.py` and
`python -I examples/guided_subgate.py`.
Set subdivisions in gate_floor to split each thermal step into
equal intervals. First maximize over gates within each interval,
then take the minimum across intervals. The gate supplying the
best lower bound can change. The thermal step length stays fixed.
For 1 s between two endpoint gates reading .8 W, each .01 s wide,
with exact calibration, no jitter and 1 W/s slew, one unsplit
step guarantees only zero. Both halves guarantee .3 W.

The sine comparison covers 18 frequency and gate-count pairs.
Keep all gates or discard the trough-side first sixth or third
by center time. In all three cases and at 1, 4 and 16 subdivisions,
only three pairs yield exit limits. The .03 F0 six-gate final
comparison gap improves from −.21987 to about −.20284 K but
remains negative. All 3888 individual bounds respect the
synthetic minima. This does not validate any measured trace.

先在每个子段取各门给出的最大下界，再在整步取最小值。热时间步
不变。保留全部读数或舍去谷侧最初六分之一、三分之一，在 1、
4、16 等分各档均仅排除 3/18 组。0.03 F0 六门仍未决。
3888 个逐步下界均未超过合成最小值。未包热学舍入与实测误差。

### Rounded shutter comparison / 有限曝光的舍入覆盖

[Protocol P](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234890422).
Run `python -I examples/guided_shutter.py` and
`python -I tests/guided_shutter.py` with python-flint.
The Python entry `os_photonics.guided_ramp_arb.shutter` takes
segments, bits, readings, gain, offset_W, slew_W_s, rounds,
step_s and subdivisions. The film, incident direction, wavelength
and bath are fixed to the synthetic 532 nm comparison. The inputs
are assumed exact **after** numeric parsing. The generation of
the synthetic readings with ordinary trigonometric functions has
no rounding guarantee. An actual instrument would need its own
uncertainty budget for acquisition and conversion.

Use the downward-rounded rational gate bounds, then the ten-mode
Arb comparison from the original time origin, including any
zero-floor prefix. The output limit_s is an interval string in
seconds on exit, otherwise null. The result is conditional on a
compatible history. Use gate_fit separately to seek a witness.
The earlier floating point check supports other material inputs.

At 256 cells and 96 bits the 24 frequency and gate combinations
yield 16 exits for both 1 and 16 subdivisions. The six-gate
.03 F0 case now gives a time limit of 193.251 µs rounded up
without subdivisions. Both held frequencies .0375 and .0425 F0
give exclusions with 12 or 24 gates. Six gates at .0425 F0 and
all three counts at .055 F0 remain unresolved. The 160-bit
comparison on six-gate inputs agrees on all steps.

先以读入数值对应的有理数向下取功率下界，再以 Arb 对固定合成
膜核算。输入正弦读数的生成不在舍入保证内。1 和 16 等分均排除
16/24 组。0.03 F0 六门单段上限为 193.251 µs，原浮点方法仍
未决。0.055 F0 全部未决。结论以存在相容波形为条件，不能直接
当成实测或其他材料的结论。

### Combined gate report / 有限曝光联合报告

[Protocol Q](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234949487).
For the fixed synthetic 532 nm film, install NumPy, SciPy and
python-flint. Both commands below work outside the source checkout.

```sh
python -I -m os_photonics.guided_trace_report --example |
    python -I -m os_photonics.guided_trace_report
```

```python
from os_photonics.guided_trace_report import example, assess
request = example()
answer = assess(**request)
print(answer["status"], answer["limit_s"])
```

Record the provenance in source. Use the shutter settings above
and split for the independent compatible-history search. Require
both a verified history and a thermal contradiction for exit.
An exact incompatibility gives inconsistent. If compatibility is
undecided, status is unresolved_compatibility and the top-level
limit_s stays null even if the conditional comparison would exit.
A failed thermal comparison with a compatible history remains
unresolved. No case returns a physical temperature. A missing
numerical dependency is reported separately.

From the matching checkout, pipe the output of
`python -I examples/guided_shutter.py` into
`python -I examples/guided_trace_replay.py` to compare the
conditional results and retain one witness per compatible case.
Use `python -I tests/guided_trace_report.py` to check CLI replay
and the distinction between unresolved inputs and thermal bounds.

联合报告先检验读数是否有共同波形，再判温区。只有找到共同波形
且得到热学反证时才在外层给出保持时限。读数冲突、无法确认读数
兼容、温区未决或缺依赖分别报告。内层条件结果不能替代外层判定。
仅适用于给定合成膜，不自动验证任何真实膜系或仪器。

### Drifting quadrature / 正交漂移

[Protocol R](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8234989239).
Run `python -I examples/guided_phaseoffset.py` and
`python -I tests/guided_phaseoffset.py`. In slow_band set
drift_shape to "box" for independent ±d errors on the mean,
cosine and sine coefficients, or "ball" for joint Euclidean
radius d. The default "mean_cosine" retains the prior two terms.

At cosine x the ball penalty is d√2 by the norm of (1,cos θ,sin θ).
The box penalty is d(1+|x|+√(1−x²)). The latter gives a power
minimum at x = −(.36+d)/√((.36+d)²+d²) in the negative half
and an increasing lower bound on the positive half. Clip the
minimizer to the remaining cosine range before computing a floor.
In particular, with d = 5 mW, even the prior-cycle minimum is
slightly below .23 W. Require positive power throughout.

With 5 mW, the box excludes three of eight frequency ceilings
and the ball six of eight. At .08 F0 the earlier two-term drift
and the ball both exclude 13/8 cycles, but the three-term box
remains unresolved. This difference is a limit of the comparison.
No waveform staying in range is established by a failed test.

误差扩展到均值、余弦和正弦三个系数。逐项独立的盒约束在谷附近
可能由区间内部取得最低功率，不能只取相位端点。5 mW 盒排除
3/8 个频率上限，二范数球排除 6/8。0.08 F0 的三项盒仍未决，
原两项和三维球均排除推进 13/8 周期。未决不保证存在温区内轨道。

### Depth-dependent loss floors / 随深度变化的损耗下界

[Protocol S](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235015221).
Run `python -I examples/guided_local_rise.py` and
`python -I tests/guided_local_rise.py`. With local=True in
slow_band the homogeneous optical reference and Green perturbation
still use the uniform temperature range. Only the local absorption
factor uses the narrower cellwise interval.

For accumulated guaranteed power density q(y) in rear-based
fractional coordinates, the steady rise at x is the integral
of (110+Rfilm min(x,y))q(y). It increases toward the front,
so use each cell's rearward edge. Compute all these values with
a running first moment and remaining watts. Subtract the sum
of the uniform transient tails, including preheat. Each lower
estimate persists for later times by positivity of the step
responses. Intersect with earlier and uniform lower estimates.
The front contradiction remains separate.

At 64 and 256 cells, respectively, four and seven of nine
frequency ceilings exclude confinement for the three independent
5 mW coefficient errors. At .08 F0 the fine result now gives
1243/768 cycles. The .0815 held case yields 13/8 cycles, while
.0825 and held .083 remain unresolved. These bounds require
the fixed synthetic thermal and optical parameters.

逐格取靠支撑侧的稳态温升，扣除全膜共同的瞬态余量，再与先前
下界取交。只将逐格结果用于局部吸收因子，光场扰动仍用全膜
区间。三项各 ±5 mW 的粗细档排除 4/9 和 7/9 个频率上限。
0.08 F0 细档排除推进 1243/768 周期，0.0825 和留出 0.083 F0
仍未决。未计材料或实测偏差。

### Thermal material scales / 热参数比例

[Protocol T](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235058621).
Run `python -I examples/guided_scale_band.py` and
`python -I tests/guided_scale_band.py`. In Python use
`os_photonics.guided_scale_band.scaled_band(".08", radius_ppm=5000, tied=False)`
in a 96-bit Arb context. Keep the maximum phase speed convention
and the three independent optical errors of 5 mW each.

Scale both conductivities by χ, contact resistance by 1/χ and
both volumetric heat capacities by η. These positive factors
are constant in time and space. At radius e = radius_ppm/10⁶
each lies in [1−e,1+e]. With tied=True they are identical.
For a thermal step of fixed profile, the rise equals the
reference rise at time tχ/η divided by χ. This follows by
substitution in the heat equation, including the flux and
temperature jump. A positive step response increases with age,
so one can use minimum gain 1/(1+e) and minimum effective clock
speed (1−e)/(1+e), or unity speed for identical factors.
Apply the same floors to every incremental source via induction.
This allows the comparison to cover the whole set without
asserting that the complete nonlinear solution is monotone.

For a .08 F0 ceiling at 5000 ppm, equal scaling excludes
confinement through 13/8 cycles. Independent scaling remains
unresolved, with a front comparison of about 19.9518 K.
The latter bound combines different values of χ. Neither result
applies to independent changes in each physical layer.

导热率同乘 χ，接触热阻除以 χ，两热容密度同乘 η。正阶跃
响应的增益比例为 1/χ，有效热时间比例为 χ/η。以两个最小值
共同覆盖整个区间。0.08 F0、5000 ppm 时，相同缩放可排除
13/8 周期，独立变化仍未决。此处不允许不同层各自选择不同比例，
也未包含材料实测误差。

### Correlated scale bounds / 保留比例相依

[Protocol U](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235095404).
Run `python -I tests/guided_scale_blocks.py` and
`python -I examples/guided_scale_blocks.py`.
The partition function in guided_scale_band uses equally spaced
closed χ intervals. Keep every admissible η in each interval.
A single phase limit is reported only if all subintervals give
an exclusion, taking the latest limit among them. The output
chi_edges gives exact rational endpoints.

At .08 F0 and 5000 ppm the earlier independent comparison stays
unresolved. Four blocks give four exclusions with a joint limit
of 13/8 cycles. At .0805 F0 the first three blocks give exclusions
and the last remains unresolved. At .081 F0 two blocks remain
unresolved. The held .0785 F0 case at 10000 ppm gives four
exclusions. This controls only fixed material scale factors.

沿导热率比例 χ 分四个闭区间，保留热容比例 η 的全部独立取值。
0.08 F0、5000 ppm 在四块均排除，联合上限为 13/8 周期。
0.0805 F0、0.081 F0 各有一块和两块未决，不能给整盒上限。
0.0785 F0、10000 ppm 四块均排除。未计实测或逐层独立误差。

### Heat tail at two endpoints / 两端余热

[Protocol V](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235139002).
Run `python -I tests/guided_scale_chord.py` and
`python -I examples/guided_scale_chord.py`. Given common nonnegative source
increments, multiply the temperature rise comparison by χ. At every depth
the result has the form D − Σ a exp(−bχ/η), where a and b are positive
for each nonzero contribution. Put η at its maximum. The result is concave
in χ, so if the two endpoint values are at least mχ, the same is true on
the whole interval. Use the smaller endpoint quotient for m at each
depth before every optical update, starting with the preheat profile.
Two separate optical runs could lose this common source guarantee.
The older algorithm uses uniform initial preheat and also clips individual
step contributions. Exact agreement of the two bounds failed even at
zero radius. Both comparisons remain in the test.

At 5000 ppm, .079 and .08 F0 exclude staying in range through 1243/768
and 13/8 cycles respectively. The .0805 and .081 F0 cases remain unresolved.
The held 7500 ppm case at .0795 F0 excludes 13/8 cycles, while .08 and
.0805 F0 remain unresolved. Precision repeats at 96 and 160 bits agree
on outcomes. No time bound follows when phase can stall.

固定共同的非负热源增量，温升下界乘 χ 后为常数减正指数和。
η 取上端点后对 χ 为凹函数，两端下界若均不小于 mχ，则整段成立。
每格预热后立即用两端商的较小值更新共同吸收下界。旧算法初始
预热按均匀下界处理，还会逐增量截零，零半径下的数值相等测试
失败，两个结果分别保留。5000 ppm 的 .08 F0 与留出 7500 ppm
的 .0795 F0 均可排除在温区内推进 13/8 周期，.0805 F0 两者
均未决。允许相位停顿，不能给出秒数上限。

### Independent thermal coefficients / 逐层热误差

[Protocol 13A](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235401388).
Run `python -I examples/guided_layer_tail.py` and
`python -I tests/guided_layer_tail.py` after installation with python-flint.
The two conductivities, two heat capacity densities and contact conductance
now have five independent constant factors in 1±e. Keep each support phase
v fixed and set the mode rate to v²/(Rs Cs). Evaluate the film phase and
flux, contact jump and support profile for this actual mode using Arb boxes.
Each exact profile obeys both diffusion equations and interface conditions
and has a positive bath endpoint. Before time evolution the normalized DC
rise is at most one in the film and (1−x)Rs/(Rs+Rc) at support depth x.
Add enough of the positive slowest mode to cover the largest deficit
divided by its lower amplitude over the film and 4096 closed support cells.
Only after this comparison use lower rates to bound decay on the film,
where all mode amplitudes are positive. Unverified conditions raise
ArithmeticError. They give no temperature conclusion.

At 5000 ppm the first weight increases from .76029460 to about .760637.
At 100 µs the dimensionless residual bound rises from .065437 to .067084.
The 7500 ppm holdout gives about .067946. The 96 and 160 bit *bounds*
can differ as interval overestimation varies. The tail alone does not
decide confinement or stability.

膜和支撑的导热率、热容密度及接触热导各自乘以 1±e 内独立常数。
固定支撑相位，用实际参数构造满足两层热方程和接触条件的模态。
初始归一化温升在膜内至多为一，在支撑深度 x 至多为
(1−x)Rs/(Rs+Rc)。逐格验证，缺口由严格为正的首模补足。仅在膜内
取最慢衰减上界。5000 ppm 时 100 µs 余热上界约 .067084，留出
7500 ppm 约 .067946。不同位数的区间余量可不同。仅限合成模型，
单独的余热界不能判断温区保持或稳定性。

### Independent layer phase limit / 独立层相位上限

[Protocol 13B](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235432361).
Run `python -I tests/guided_layer_band.py` and
`python -I examples/guided_layer_band.py`.
Use `os_photonics.guided_layer_band.layer_band(".08", radius_ppm=5000)`
in a 96-bit Arb context. Retain the V waveform, temperature range,
nondecreasing phase and drift box, now with all five independent factors.
A phase advance starts at a trough and includes one full preheat cycle.

Let x be the support conductivity factor and T(x) the residual ceiling
from 13A using maximum support capacity. For each source increment, let
s be its nominal support DC rise and b its minimum combined contact and
film front DC rise. Verify T ≤ 1 even at the youngest step and slowest
speed. The front comparison multiplied by x then has lower bound
(s+xb)(1−T(x)). T is convex decreasing. At fraction p along the interval
replace T by its endpoint chord. The product can fall below the chord of
the endpoint products by at most 2e b p(1−p) times the drop in T.
Subtract e b times half that drop at both endpoints, sum over increments,
then divide each endpoint by its own x and keep the lesser value.
For local absorption subtract the maximum front-to-cell steady drop from
the common bound, using the same transient ceiling everywhere on the film.

At 5000 ppm the .08 F0 front comparison reaches 20.0454 K,
excluding confinement through 13/8 cycles. The .0805 and .081 F0
comparisons remain unresolved. At 10000 ppm and .0785 F0 the margin
above 20 K is only about .00103 K. The held 7500 ppm case excludes
.0795 F0 but leaves .08 and .0805 unresolved. No physical peak
temperature beyond the material interval can be inferred.

继承 V 波形和温区，五个独立常数覆盖全盒。先核实最短步在最慢
支撑时钟下的余热比例不超过一，再把各增量的前表面温升下界乘
支撑导热倍率 x。指数和用弦线上界，乘积相对端点连线的最大亏损
按区间半径乘膜及接触的最小稳态温升再乘余热比例降幅的一半扣除。
逐格另扣最大稳态温差。5000 ppm 的 .08 F0 排除从谷底推进 13/8
周期仍全程在温区，.0805 和 .081 未决。10000 ppm 的 .0785 F0
仅超 20 K 约 .00103 K。留出 7500 ppm，.0795 排除，.08 与 .0805
未决。不能给出温区外实温、稳定性或允许停顿时的秒数上限。

### Repeated preheat updates / 预热吸收递推

[Protocol 13C](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235480707).
Run `python -I tests/guided_layer_preheat.py` and
`python -I examples/guided_layer_preheat.py`. Set `preheat=16` in
layer_band to divide the preceding cycle into sixteen equal phase
intervals. Keep the same global power floor throughout preheat.
At each boundary, update the minimum absorption using the local
temperature comparisons. Age each preceding increment by at least
its own remaining phase advance divided by the speed ceiling.
Pauses only increase these ages.

The four unresolved 13B cases now exclude confinement through 13/8
cycles with either four or sixteen preheat intervals. With sixteen,
the comparison reaches 20.1461 and 20.0836 K at 5000 ppm for .0805
and .081 F0, and 20.1072 and 20.0446 K at 7500 ppm for .08 and
.0805 F0. The single-step results remain unresolved. These lower
comparisons yield no estimate of the actual out-of-range peak.

将前一周期按相位等分，保持同一全程功率下界。每步递推局部
温升与吸收下界，各增量依自身剩余相位和最高速度计龄。允许停顿。
13B 单步预热的四项未决结果保留。四段、十六段均排除保持温区
推进 13/8 周期，包括 5000 ppm 的 .0805、.081 F0 和留出
7500 ppm 的 .08、.0805 F0。不能推算温区外实温。

### Installed thermal comparison / 安装后热参数复算

[Protocol 13D](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235510767).
Install the package with python-flint, then run

```sh
python -I tests/guided_layer_report.py
for ratio in .08 .0805; do
  python -I -m os_photonics.guided_layer_report --example |
    sed "s/\"\\.08\"/\"$ratio\"/" |
    python -I -m os_photonics.guided_layer_report
done > layer.jsonl
python -I examples/guided_layer_report.py < layer.jsonl
```

Call `os_photonics.guided_layer_report.assess(**case)` with a dictionary
from `example()`. The frequency ceiling is a decimal string in units of
F0. The integer drift budget in mW applies separately to the mean and
both quadratures. The integer radius in ppm applies to each constant
factor. Missing python-flint gives missing_dependency. A reported
comparison contains individual outcomes, including unresolved entries.
At 5000 ppm and .08 F0 the separate gain and speed bounds remain
unresolved, while the other four methods exclude confinement.
At .0805 F0 just three of four common scale blocks exclude confinement.
Only the independent comparison with repeated preheat excludes the
entire specified set. A stronger comparison can thus cover more cases
despite a broader uncertainty set. Never infer that independent errors
reduce temperature.

安装 python-flint 后可用同一份 JSON 重算五种方法。频率上限用
十进制字符串，单位 F0。漂移按均值与两正交项各自计 mW，各常数
倍率误差按 ppm 计。reported 只说明已生成各项报告。5000 ppm
的 .08 F0 仍保留增益和时标分开取界的未决。换成 .0805 F0，
共同倍率四块仅三块排除，只有独立层四段预热排除整盒。差异来自
预热比较精度，不能推断独立误差会降温。无 python-flint 时返回
missing_dependency。

### Calibrated gates with thermal errors / 带热误差的有限门

[Protocol 13E](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235550235).
Run `python -I tests/guided_layer_shutter.py` and
`python -I examples/guided_shutter.py --layers`.
Add top-level `"radius_ppm": 5000` to a guided_trace_report input to
use five independent constant factors and the local absorption comparison.
Omitting the key retains the earlier thermal method. A zero radius selects
the new method with fixed coefficients. Here the time steps are physical
seconds, with no periodic assumption or preceding cycle. Each step uses
the minimum incident power floor through the remaining steps.
Only report a top-level exit time after verifying a common optical
history. The conditional calculation alone does not establish one.

At 96 bits, 17/24 synthetic cases exclude confinement, including 12
and 24 gates at held .0425 F0. All .055 F0 cases remain unresolved.
The six-gate .03 F0 comparison excludes 193.251 µs. All 32 inputs
including eight 160-bit repeats have rational witnesses. The earlier
16/24 result used a different absorption bound and remains unchanged.
The parsed values are the assumed inputs. No allowance is made here
for generation or instrument errors beyond the stated budgets.

在 guided_trace_report 输入顶层加入 radius_ppm 选择独立五参数
及局部吸收比较。省略键保留旧方法，零半径则固定新方法的热参数。
时间步为实际秒数，无预热假定。只有核实共同光功率历程才在顶层
报告时间上限。96 位排除 17/24，.055 F0 仍全未决，含 160 位复核
共 32 条均有有理见证。旧 16/24 使用不同吸收界，继续保留。
只覆盖解析后的输入与给定预算，不含未声明的舍入或仪器误差。

### Rounding the shutter inputs / 有限门舍入误差

[Protocol 13F](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235588630).
Run `python -I tests/guided_gate_rounding.py` and
`python -I examples/guided_shutter.py --layers | python -I examples/guided_gate_rounding.py`.
Pass an optional top-level `rounding` object to guided_trace_report,
e.g. `{"center_ns":100,"width_ns":100,"reading_uW":100}`. Each integer
is a separate absolute half-width around each parsed value. Require all
possible widths to be positive. Keep the time grid and other budgets fixed.

In SI units let C, W and Y be the three radii. For a uniform quantile
u in [−1/2,1/2], its time shift at fixed jitter is bounded by C+|u|W.
Add Y plus the maximum gain times the slew bound times (C+W/4)
to each gate error using rational arithmetic and round outwards.
A verified nominal history still works at zero additional shifts.
A witness for the enlarged errors alone is insufficient. A nominal
contradiction can therefore become unresolved.

可在 guided_trace_report 顶层加入 rounding 对象，各项为相对已解析
门中心、门宽及读数的独立整数半宽，单位纳秒、纳秒、微瓦。所有
可能门宽须为正，其余预算和分析时间轴固定。均匀分位的平均移动
距离至多为中心半宽加门宽半宽的四分之一，以最大增益和功率斜率
换算并向外舍入。零附加误差下的见证有效，仅放宽后的见证不足。

Setting all three integers to 0, 1, 100 and 500 gives 17, 17, 16
and 16 exclusions among 24 cases. The six-gate .04 F0 comparison
becomes unresolved at 100 and remains so at the held 500. These
allowances are hypothetical. All zero-radius comparisons agree with 13E.

三个整数同时取 0、1、100 和留出 500，24 项分别排除 17、17、
16、16 项。.04 F0 六门在 100 与 500 时未决。均为假定半宽，
不代表仪器实测。零半径逐项还原 13E。

### Signed gate differences / 有符号门差

[Protocol 13G](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235628471).
Run `python -I tests/guided_gate_signed.py`.
For two nonoverlapping uniform gates P and N, call
`os_photonics.guided_gate_signed.signed_cost(P, N, (left, right), a)`,
using (center, width) pairs in seconds and a ≥ 0.
The result times a slew bound L in W/s bounds
(1+a)mean(P) − a mean(N) − power(t) for every t in the interval.
Jitter and calibration still need separate allowances.

Reflect time to put N first. If F is the cumulative signed mass of the
pair, integration by parts gives the optimal unit-slew cost
∫|F(x)−1[x≥t]| dx. The extremizer has slope opposite the integrand's
signed argument and can be shifted upward to stay nonnegative.
The cost derivative in t is |F(t)|−|F(t)−1|. It is −1 before P,
then increases up to +1 on P and stays there. The maximum therefore
occurs at an endpoint. Compared with the positive gate alone the
cost adds a times the center separation, less twice the width of P
times the integral of min(u,a(1−u)) from 0 to the clipped fraction
of P before t. This expression also covers unequal widths.

Unit-width adjacent gates, both orientations, five weights and 25
targets give 250 exact piecewise linear witnesses. At the far end
of P all ten positive-weight examples improve the single-gate floor.
The first test accidentally evaluated an integer trapezoid in float.
Using rational ordinates throughout restores exact equality.

对不相交的均匀门 P、N 取权重 1+a、−a。以有符号累积质量减去
目标时刻的单位阶跃，绝对值积分乘功率斜率上限，得到组合均值相对
目标功率的最大差。反向取斜率可达到该界。时间区间最大代价在端点。
单位宽相邻门、正反两向、五种权重、25 个目标均有精确折线见证，
远端十项均优于单门。首次测试混入浮点梯形积分，改用有理数通过。
抖动和标定须另包。

### Neighbor constraints / 邻门约束

[Protocol 13H](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235651930).
Set `signed=true` inside the settings of guided_trace_report.
Run `python -I tests/guided_gate_pairs.py` and
`python -I examples/guided_shutter.py --layers | python -I examples/guided_gate_pairs.py`.
Try disjoint adjacent gates in both directions at weights 1/4, 1/2,
1, 2 and 4. Subtract the weighted reading errors and one upper
offset, divide by maximum gain and subtract the slew times the cost,
including absolute-weighted jitters. Only a positive resulting floor
matters, so use of maximum gain is conservative. Retain every
single-gate lower bound. The maximum possible saving w a/(1+a)
allows skipping pairs which cannot improve it.

For two touching gates on a synthetic tent profile the lower bound
on its last quarter improves from 2.75 to the exact 3 W. With .1 s
jitter the initial test expected 2.7 W using weight one. Weight 1/2
gives a stronger 2.75833 W, now checked directly. In 13E the method
raises 16 of 576 step floors by up to 8.515 mW. All 24 confinement
decisions and time limits stay unchanged, with 17 exclusions.

在 settings 内设 signed 为 true，按时间顺序对相邻不重叠门
双向组合。抖动按权重绝对值扣减，偏置只扣一次，保留所有单门界。
折线例末四分之一由 2.75 W 提到精确 3 W。.1 秒抖动下初测按
权重一预计 2.7 W，权重一半可达更强的 2.75833 W，已按公式修正
测试。13E 共 576 步有 16 步下界提高，最多约 8.515 mW，
17 项排除及各时间上限不变。

### Continuous neighbor weights / 连续邻门权重

[Protocol 13I](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235686271).
Use `"signed":"continuous"` in settings. Run the 13G and 13H tests.
Pipe the 13H example output into
`python -I examples/guided_gate_pairs.py --continuous`.

Use coordinates with the negative gate first. Let q be the clipped
fraction of the positive gate before the target, w its width, L the
positive slew limit and D the center separation plus both jitter radii.
Write r for (D−Δ/(gL))/w clipped below at zero, where Δ is the lower
positive-gate reading minus the upper negative-gate reading and g is
the maximum gain. In units of Lw the improvement over the nominal single
floor with additive jitter penalty is the supremum of the 13G saving
minus ar. For a/(1+a) ≤ q this is a/(1+a)−a((1−q)²+r), otherwise
q²−ar. The optimum is max(0,1−sqrt((1−q)²+r))², including the limit
at infinite weight. Round the root upward to a multiple of 2⁻⁶⁴.

The exact optimized floor is concave in target time. In the active
part inside the positive gate, the quadratic in q cancels against
the nominal gate distance, leaving an affine function minus a norm.
The derivative joins the inactive part continuously and cannot increase
at either gate edge. Evaluate both interval endpoints before rounding
the result down. Always retain the earlier bounds. These are pairwise
limits, with no claim of optimality for all shutters jointly.

将 13G 节省项减去权重乘归一化代价 r，优化所有非负权重。最优增量
为 Lw 乘 max(0,1−sqrt((1−q)²+r))²，根号向上舍入。与原单门
距离合用时二次项抵消，时间下界为凹函数，故只需核对区间端点。
保留旧界。此处仅对相邻门逐对优化，不声称所有门共同最优。

The first replay used the wrong JSON path for precision and failed
before producing results. With the corrected path 24/576 steps
improve by up to .375 mW over 13H. All time limits stay unchanged.
The 350 tent tests include held weights 3/5 and 7/3.

首次复算读取位数的 JSON 路径有误，修复后比 13H 再提高
24/576 步，最多约 .375 mW，时间上限均不变。350 个折线
对照含留出权重 3/5 和 7/3。

### Worst shutter shifts / 门抖动角点

[Protocol 13J](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235724681).
Use `"signed":"corners"` in settings. Run
`python -I tests/guided_gate_corners.py` and pipe the 13I example
output to `python -I examples/guided_gate_pairs.py --corners`.
Retain all existing floors. Add a calculation for the five 13H weights
where shifts are included directly in the signed cost. Over a rectangle
of nonoverlapping gate positions the cost depends on the negative center
only via the center separation multiplied by the weight. Move this
center as far away as possible. For the other center the cost is a
convex function of the relative target time plus an affine term. Thus
both shift and target time can be taken at endpoints for a worst cost.
If shifts could cause overlap, assign as much of the nominal gap as
possible to the positive jitter and the remainder to the negative one.
Charge excess shifts separately at the maximum slew. A ramp with either
sign gives a lower bound on cost for skipping uncompetitive candidates.

在 settings 选择 corners，保留已有界，另以五个固定权重直接计算
抖动角点。两门位置始终不交时，负权门取最远端，正权门影响为相对
目标时间的凸函数加仿射项，最坏代价可取门位置与目标时间的端点。
可能相交时先从名义间隙分配正权门、再分配负权门，其余抖动按斜率
上限另计。正负斜坡给出代价下界，便于跳过无改善的候选。

All 8910 shift checks fit the corner bounds. Relative to 13I,
80/576 floors improve by up to 16.934 mW, with the same time limits.
8910 个抖动离散检查均在角点界内。相比 13I，提高 80/576 步，
最大约 16.934 mW，时间上限不变。

### Weights conditional on actual shifts / 依实际门位置选权重

[Protocol 13K](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235761034).
Use `"signed":"joint"`. Run `python -I tests/guided_joint_shifts.py`
and pipe the 13J output to `python -I examples/guided_joint_shifts.py`.
For each possible pair of shifts, first optimize the nonnegative weight
as in 13I. Keep the 13J treatment of excess shifts. The most distant
negative center maximizes the penalty r. At fixed target t vary the
positive center x. Before clipping, q = 1/2+(t−x)/w and r = (x−origin)/w
in reflected coordinates. Their sum c is constant.

Check both center endpoints and the breakpoints q=0, q=1 and r=0.
On the active part with 0<q<1 and r>0, the derivative in q of the
normalized floor is −2+(3−2q)/sqrt((1−q)²+r), of constant sign given by
5/4−c. The inactive distance is concave and joins with equal derivative.
For q>1 the active derivative is −2+1/sqrt(r), so also check r=1/4.
Clipping r to zero gives linear pieces. Each fixed shift still yields
a concave floor in t, so minimize at target interval endpoints.
The tests include an interior minimum strictly below both center corners
and 12210 shift comparisons.

With six gates, 48/192 nominal steps improve over 13J by up to 5.302 mW.
At .04 F0, the 100 ns, 100 µW case unresolved in 13F now excludes
confinement. The held 500 case reaches only 19.98845 K in comparison
and stays unresolved. This bound does not optimize a full waveform.

每组实际门位置分别优化权重，再对未知位置取下界。反向坐标下未
截断的 q 与 r 之和恒定。除两端与 q=0、q=1、r=0 分界点，还需
检查 r=1/4 的内部最小值。测试含角点严格漏掉内部最小值的例子和
12210 项位移对照。六门 48/192 步优于 13J。原 13F 的 .04 F0
在 100 纳秒及 100 微瓦时现可排除，留出 500 仍未决。未证明全波形
最优。

### Narrower equivalent shutters / 窄门等效外包

[Protocol 13L](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235803792).
In the rounding object set `"shift":true`. Run
`python -I tests/guided_round_shift.py` and pipe the 13K output to
`python -I examples/guided_round_shift.py`. Add the center radius C to
jitter and reduce the proxy width by 2C, requiring a positive result.
For nominal width w, stored proxy width v and width radius W, use
(|w−v|+W)/4 as the mean displacement allowance at the same actual center.
The witness still uses the original gates. The proxy is only an outer
constraint. Its smaller added reading allowance does not necessarily
improve the final result. At .04 F0 and 500 ns, 500 µW, the comparison
drops from 19.98845 to 19.89974 K. Both are unresolved. The 600 and
1000 holdouts are also unresolved. Keep the additive default.

在 rounding 中设置 shift 为真，将中心半宽 C 计入抖动，等效门宽缩短
2C 并保持正值。按存储后宽度差及宽度半宽之和的四分之一计平均
位移。见证仍针对原门。附加读数误差减小未能改善温升下界，500
时由 19.98845 降至 19.89974 K，均未决。留出 600 与 1000 也未决，
默认仍为加性外包。

### Partially overlapping shutters / 部分重叠门

[Protocol 13M](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235834113).
Run `python -I tests/guided_ordered_shifts.py`.
The function ordered_shifts in guided_gate_signed checks both edge
orders for every shift and disjointness when the negative gate is
farthest away. Under those hypotheses the far negative center remains
worst even if some other shifts allow overlap.

Reflect time to put N first, and hold P fixed. Then the signed CDF
F=(1+a)P−aN is at most one. The cost to target t equals signed mean
time minus t plus twice the integral of the positive part of F before t.
Move N rightward by d from its far position. The mean term loses ad.
The positive part can increase only on the overlap of length h, by at
most a(1−N). The corresponding extra cost is at most ah²/v for negative
width v. Since h≤v and h≤d this cannot exceed ad. Thus the earlier
disjoint formulas at the far center suffice.

All 5400 direct rational integrations passed. Dropping the ordering
condition did not reverse the worst center in the first trial (unit
widths, P at 1, N at ±2, t=4, a=1). At P center 1/8 it did reverse.

正负门两端始终保持次序，且负门最远位置保证不交时，其余位置
允许部分重叠。负门由最远处向内移 d，带符号均值项减少 ad。
重叠长 h、负门宽 v 时正部积分项至多增加 ah²/v，不超过 ad。
5400 个有理直接积分对照通过。破坏次序后，初试正门中心 1 未反转，
改为 1/8 得到严格反例，两个对照均保留。

### Explicit center rounding / 中心舍入直接计时

[Protocol 13N](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235858952).
Use `"signed":"ordered"` in settings and `"shift":"center"` in rounding.
Run `python -I tests/guided_ordered_trace.py` and pipe the 13K output
to `python -I examples/guided_round_shift.py --ordered`. Keep nominal
widths and add center radii to jitter. Only the width radii divided by
four need transfer into the reading error via maximum gain and slew.
Apply 13M to eligible pairs before the continuous weight optimization
in 13K. Keep earlier pairwise bounds on these same proxy inputs.

For unit-width gates the shifted tent witness attains the last-quarter
power floor at both tested ordered shifts. At .04 F0 with six shutters,
500 ns and 500 µW, the comparison improves to 20.04327 K, excluding
confinement where the additive and narrow proxies stayed unresolved.
The held 600 and 1000 remain unresolved. No measured instrument budget
or physical temperature above the validity interval is inferred.

在 settings 中设 signed 为 ordered，在 rounding 中设 shift 为
center。门宽保持标称，中心舍入全入抖动，仅将宽度半宽的四分之一
按最大增益及斜率折算。符合 13M 的门对使用完整抖动与连续权重。
平移折线达到两个有序工况的末段下界。.04 F0 六门，500 ns 与
500 µW 的温升比较提高至 20.04327 K，可排除温区保持。此前
加性和窄门结果仍未决，留出 600、1000 在新方法下也未决。

### Complex field correction / 复场一阶修正

[Protocol 13O](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235896274).
Run `python -I tests/guided_optical_phase.py` and
`python -I examples/guided_optical_phase.py`. In the rear-first
coordinate of the local Green calculation, keep the complex Wronskian
D = ibR(1)−R′(1). Divide the field by 2ib/D. Its equation is
E = R + A E with kernel −b²R(min)L(max)Δε/D, where Δε is actual
squared index minus the reference squared index. Use complex boxes
over the entire depth cell and its local temperature range for AR.
Earlier source cells contribute L at the target times the prefix
integral of R²Δε. Later cells contribute R at the target times the
suffix integral of LRΔε. Include both orderings in the diagonal box.

Let e bound |E−R| from the earlier four iterations. Then
|E|² ≥ |R|² + 2 Re(conj(R) AR) − 2 |R| K e, using the old positive
kernel K. Keep the larger of this and the old lower bound. Restore
the incident normalization and loss. No assumption of small or
zero higher orders is needed beyond the earlier inverse check.

At 256 cells and zero minimum rise, the integrated lower estimate
increases by .002679 for the uniform envelope and .005100 for the
held spatial envelope. All 23040 sampled depth comparisons against
independent transfer matrices in 48 runs at 96/160 bits stayed
above the bounds, with minimum gap .00030085 in fractional absorption
per normalized depth. The independent samples use floating point.

保留复数格林核，用每格深度和温升区间计算一次场修正。更高阶项
由原正核作用于旧场误差界包住，逐格保留较强的吸收下界。256 格、
最低温升为零时，均匀包络积分下界提高约 .002679，非均匀留出
提高约 .005100。96 和 160 位共 48 组，逐格左中右 23040 次
独立浮点传输矩阵对照，最小差约 .00030085。仅限合成光学计算。

### Complex optical feedback in gate tests / 门检验中的复场反馈

[Protocol 13P](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235931137).
Set top-level `"phase":true` with an explicit thermal radius in
guided_trace_report, or pass `phase=True` to layer_band.
This selects the first complex correction in 13O at every optical
update. It does not change the assumed incident timing.
Run `python -I tests/guided_phase_trace.py` and pipe the 13K output
into `python -I examples/guided_phase_trace.py`.

At .04 F0 all six synthetic rounding levels now exclude confinement
through 158.114 µs (rounded up), including the 600 and 1000 cases
unresolved in 13N. At .0425 F0 without added rounding the comparison
reaches 20.02352 K. At .045 F0 it reaches only 19.47770 K, unresolved.
All eight outcomes agree at 96 and 160 bits. The comparison assumes
the fixed index law and says nothing about temperatures after exit.

在顶层指定热参数半径并设 phase 为真，或给 layer_band 传入
phase=True，每次光热更新使用 13O 复场界，不改变入射时序。
.04 F0 六档假定舍入均排除全程保持 158.114 微秒，包括 13N 未决的
600、1000。无新增舍入时 .0425 F0 达 20.02352 K，.045 F0 仅
19.47770 K 仍未决。96、160 位八项一致。尚未包折射率定律误差。

### Index law uncertainty / 折射率定律偏差

[Protocol 13Q](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235963688).
Run `python -I tests/guided_index_box.py` and
`python -I examples/guided_index_box.py`. Two integer radii in millionths
of absolute index apply independently to the real and imaginary components.
Allow any pointwise deviations within the rectangle. Both components must
remain positive over the full temperature range.

Increase the index deviation in the operator norm by the maximum modulus
of the extra rectangle. In the first complex correction use
Δε = Δε_nominal + (2N(T)+u)u with index offset u. Keeping the temperature
factor separate avoids losing its common real scalar. At 256 cells, zero
minimum rise and radii [100,100], combining the deviations before squaring
gave a weaker .127669 integrated absorption floor. The separated form
gives .130312, versus .130569 at zero radii. For the loss factor take
both component offsets at their lower limits and minimize the resulting
concave quadratic at the two temperature endpoints. Across 48 runs
(including held 160-bit repeats) all 207360 transfer sample comparisons
stayed above the floor. These checks use floating-point samples.

实部、消光系数分别允许逐点绝对误差，整数单位为百万分之一。
算子界加入矩形最大模，复场一阶项单独展开额外偏差，损耗由两分量
下端点和温度端点取界。256 格、最低温升零、两半宽 100 时，
先合并再平方的积分下界仅 .127669，分开后 .130312，零误差为
.130569。48 组共 207360 次独立浮点采样对照均未穿过下界。
这些半宽为假定，不代表材料测试。

### Joint thermal and optical errors / 联合热光误差

[Protocol 13R](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8235996574).
Use top-level `"phase":true`, `"radius_ppm":5000` and
`"index_micro":[1000,100]` in guided_trace_report. The first index
radius is for the real part, the second for extinction. Both are
absolute millionths, distinct from the five relative thermal factors.
The same keywords work in layer_band. Failure to establish the optical
inverse leaves the comparison unresolved. Run
`python -I tests/guided_index_trace.py` and pipe 13P output into
`python -I examples/guided_index_trace.py`.

Without additional shutter rounding the .04 F0 six-gate test excludes
confinement at all six optical radii. Adding 1000 ns and 1000 µW leaves
only [0,0] and [100,100] excluded. In particular [1000,100] remains
unresolved at a comparison of 19.91700 K. The four held repeats agree
in status at 160 bits. No inferred material or acquisition tolerances.

在门报告顶层指定 phase 为真、radius_ppm 为 5000，并以 index_micro
给出实部和消光系数的绝对百万分数半宽。光学逆界未建立时保持
未决。.04 F0 六门未增加舍入时六种光学半宽均排除温区保持，增加
1000 ns 与 1000 µW 后仅 [0,0]、[100,100] 排除。[1000,100] 比较
19.91700 K，仍未决。160 位留出复核四项一致。均为合成假设。

### Thermal regrouping / 相同功率分段的热推进

[Protocol 13S](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236050671).
Run `python -I tests/guided_trace_refine.py`, and pipe the 13R output into
`python -I examples/guided_trace_refine.py`. For a standalone example use
`python -I -m os_photonics.guided_trace_refine --example | python -I -m os_photonics.guided_trace_refine`.
The Python function refine takes a guided_trace_report case and an
integer factor. The shorter step must be exactly representable and the
factor must divide the original number of power subdivisions. Recompute
both reports and check identical compatibility results and exact recovery
of each old step minimum by grouping finer minima. Incompatible data and
missing numerical dependencies cannot yield a refined exit claim.

For 13R with 1000 ns and 1000 µW, keep all 384 power subintervals
and change the grouping from 24×16 to 48×8. The four unresolved cases
now exclude confinement through 158.114 µs. For [0,0], [100,100] and
[1000,100] the refined time is at most 154.820 µs. Both held 160-bit
repeats agree. Time limits rounded up. The 24-step results are retained.

保持 384 个功率小段与原始门不变，从 24×16 改为 48×8。
逐项确认共用历程核对结果相同且原步下界等于对应细步最小值。
13R 的 1000 ns 与 1000 µW 四个未决项现均排除保持 158.114 微秒。
[0,0]、[100,100]、[1000,100] 的细档时间上限为 154.820 微秒。
上限均向上取整，两个 160 位留出复核一致。旧 24 步结果保留。

### Integer shutter CSV / 整数快门 CSV

[Protocol 13T](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236083183).
Run `python -I tests/guided_trace_csv.py` and
`python -I -m os_photonics.guided_trace_csv --example | python -I -m os_photonics.guided_trace_csv`.
Call `os_photonics.guided_trace_csv.evaluate(**case)` with a trace
case that replaces settings.readings with a top-level gates_csv string.
Use the exact header below. One example row is shown.

```csv
center_ns,width_ns,jitter_ns,reading_uW,error_uW
18000,28800,3600,800000,1000
```

Center times are signed relative to the thermal start. Widths must
be positive. Supply all allowed timing jitter and reading errors
in the CSV. Other settings are fixed as parsed. The outer comparison
increases reading tolerances for binary conversion of mean, center
and width and rounds jitter upward. To verify a witness, integrate
the rational linear interpolant over the exact CSV intervals at zero
jitter with constant end extensions. If necessary also seek a witness
with smaller reading tolerances. Only verified nonnegative margins
in watts allow a top-level exclusion.

The four synthetic shutters exclude confinement through 125.487 µs.
A single 1 ns gate at zero with 800000 µW and zero error left the
interpolation search unresolved. A contradictory partition is rejected.
No claim about actual instrument calibration.

以 gates_csv 字符串替换 settings 内的 readings，门中心相对热分析
起点可带符号，宽度须为正。抖动和读数误差在 CSV 内给定。其他
设置按解析值固定。外包计入二进制转换误差，见证按原整数门精确
积分，端部常值延长，余量单位瓦。四门合成例排除保持 125.487
微秒。中心为零、宽 1 纳秒、800000 微瓦且误差零的单门插值搜索
未决，分割矛盾例被拒绝。无实测标定。

### Constant shutter witnesses / 恒值门见证

[Protocol 13U](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236121697).
Run `python -I tests/guided_constant_gate.py`.
For a constant optical history the predicted reading is the same
at every gate. Intersect all reading intervals with the half-line
starting at minimum offset. If nonempty, choose the lowest feasible
reading, minimum offset and maximum gain. This gives a nonnegative
power, checked by exact integration. The CSV path uses this check
on original rational inputs when the first interpolation is insufficient.
With python-flint alone, the CSV path can still test compatible constant
traces. Ordinary guided_trace_report requires explicit
`"constant_fallback":true` for this dependency fallback.
A failed constant test does not rule out variable power.

The 1 ns, 800000 µW zero-error case unresolved by interpolation now
has zero exact margin and excludes confinement through 138.036 µs.
The initial two-gate test assumed zero margin for any witness.
A varying history can fit with positive slack, so only the constant
witness in that case is checked for exact contact.

各门读数区间与最低偏置以上的半直线求交。若非空，取最低可行
读数、最低偏置和最高增益，构造恒功率并按原门精确积分。仅安装
python-flint 的 CSV 路径也能核对恒值相容情况。恒值失败不能排除
变化波形。原 1 纳秒、800000 微瓦零误差例的恒值见证余量为零，
排除保持 138.036 微秒。初测误认为双门任意见证余量必为零，
变功率见证可有正余量，已分别核验。

### Affine shutter witnesses / 仿射门见证

[Protocol 13V](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236171840).
Run `python -I tests/guided_affine_gate.py`. With zero jitter,
assume power affine between the earliest gate edge and the latest,
constant outside. Each exact mean is the value at the center.
Use minimum offset and maximum gain. For predicted readings A+Bt,
bound B by maximum gain times slew. A is bounded below by each
lower reading minus B times center and by minimum offset minus B
times either support endpoint. Each upper reading minus B times
center bounds A above. Intersect the linear slope constraints
obtained by comparing every lower bound with every upper bound.

The CSV path tries the exact affine witness when earlier attempts
do not fit. Set `"affine_fallback":true` for guided_trace_report
to try the same family when numerical optimization is unavailable.
The two signed 1000 W/s traces have zero exact margin on three
unequal gates. Neither fits this family at 999.999 W/s. A tent
example has no affine witness, but the piecewise search succeeds.

门支撑总区间上用仿射功率，外侧常值。零抖动均值等于中心值。
消去截距后，逐对上下界相交得到有理读数斜率区间，并检查两端
非负。正负 1000 W/s 三门例均精确接触，999.999 W/s 无仿射见证。
折线例无仿射见证但分段搜索通过。仅装 python-flint 的 CSV 路径
亦可核对仿射相容，不把找不到仿射见证当成无解。

### Independent shutter offsets / 独立门位移见证

[Protocol 13W](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236202499).
Run `python -I tests/guided_shifted_fit.py`. For an increasing affine
reading with slope B, the intercept must be at least the lower reading
minus B times the latest center and at most the upper reading minus
B times the earliest center. Swap center choices for decreasing readings.
Enforce nonnegative power over the entire possible gate hull.
After eliminating the intercept, project each exact center for its
nominal reading onto that gate's allowed interval. Check all resulting
means and shifts at the original CSV precision. A shifted_affine witness
uses a list of signed rational jitter_s values in input row order.
The CSV path and the affine dependency fallback can use this family.

At ±1000 W/s, both three-gate examples require shifts [−10,−5,10] µs
for an exact affine fit. Reducing the 10 µs allowances by 1 ns removes
both affine fits. The earlier zero-jitter search cannot establish these
witnesses. No conclusion follows for other waveforms from affine failure.

斜率为正时下界取最晚中心、上界取最早中心，负斜率交换。全体
可能门位置的支撑凸包上要求非负。消去截距后逐门投影并按原 CSV
精确核验。shifted_affine 的 jitter_s 依输入顺序给出有理秒数。
正负 1000 W/s 例均需要 [−10,−5,10] 微秒，10 微秒许可再减
1 纳秒即无仿射见证，不由此排除其他波形。

### All-waveform shutter conflicts / 任意波形的门矛盾

[Protocol 13X](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236237974).
Run `python -I tests/guided_gate_distance.py`.
For independent shifts let d be the largest possible center separation
and v the absolute difference in widths. The distance between equal
quantiles has mean absolute value d if 2d≥v, and v/4+d²/v otherwise,
at that separation. This is nondecreasing in d. The common offset
cancels. Reject a reading gap only if strictly larger than both
errors plus this distance times maximum gain and slew.

At 9999 ns for the two signed 13W examples, the outermost pair
exceeds the upper limit by 2 µW even allowing arbitrary Lipschitz
histories. The earlier bound d+v/4 missed the conflict for this pair.
At 10000 ns exact witnesses remain. For nested intervals [−1,1]
and [−.25,.75], |t−.5| attains a .3125 W gap at unit slew.
Increasing the larger mean by one floating-point step is rejected.

取最大中心间距 d 和宽度绝对差 v，等分位平均绝对距离在 2d≥v
时为 d，否则为 v/4+d²/v。共用偏置抵消，严格超出才判矛盾。
13W 正反两例的 9999 纳秒预算下，首尾门超 2 微瓦，任意满足
斜率的波形都无法解释。旧 d+v/4 未排除该对。10000 纳秒仍有
精确见证。嵌套门达界保留，较大均值提高一个浮点步即排除。

### Multi-gate necessary contrasts / 多门必要条件

[Protocol 13Y](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236268248).
Run `python -I tests/guided_gate_contrast.py`. In Python call
`os_photonics.guided_gate_contrast.contrast` with readings, gain,
offset_W and slew_W_s from the gate settings and an integer weight
per gate. Use a nonzero vector with zero sum to cancel common offset.
The absolute weighted reading must be bounded by the weighted absolute
errors plus maximum gain times slew times the sum of two time costs.
One is the integral of the absolute weighted cumulative gate mass,
obtained by sweeping all exposure edges and splitting at sign changes.
The other is the sum of absolute weights times jitter allowances.
A positive excess_W proves incompatibility. Otherwise this condition
alone is unresolved.

At unit slew take equal .25 s outer exposures centered at ±1 s and a
2 s central exposure. Power 2−|t| on their hull yields 1, 1.5, 1 W.
Weights [1,−2,1] give exact contact. Increasing the central reading by
1 µW yields 2 µW excess although all pair tests stay unresolved.

非零整数权重和为零时共同偏置抵消。将加权累计门质量的绝对值
在端点和变号处逐段积分，另计各抖动的绝对权重和。仅严格超量
判矛盾。单位斜率、±1 秒处 .25 秒宽外门与 2 秒宽中央门的
[1,−2,1] 对照，中央读数由 1.5 瓦增加 1 微瓦即超界 2 微瓦，
所有逐对检查仍未决。

### Contrast search / 自动门权重搜索

[Protocol 13Z](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236294495).
Run `python -I tests/guided_contrast_search.py` and
`python -I examples/guided_contrast_search.py`.
Use `os_photonics.guided_gate_contrast.search_csv` on small integer
shutter records with gain, offset_W, slew_W_s and pieces. Split every
interval between exposure edges into this many equal parts. A dense
linear program uses trapezoidal upper estimates of the integrated
absolute weighted cumulative mass and a unit absolute weight budget.
Round candidate weights to billionths, restore exact zero sum and
recheck the integral and excess as rational numbers. An unsuccessful
search says nothing about feasibility.

For the 1 µW perturbation in 13Y, pieces 2, 4 and 8 find [−1,2,−1].
One and thirteen remain unresolved. With right width .5 s and readings
1.5, 1.375001, .5 W, only thirteen finds [−1,4,−3] and a 4 µW excess.
For the latter unperturbed data 2−|t+.5| is a compatible profile.
A denser nonnested grid can miss a sign change.

小规模稠密线性规划以梯形上界找候选，整数化后按原 CSV 精确核验。
对称例 2、4、8 段找到矛盾，1、13 段未决。非对称例仅 13 段找到
[−1,4,−3] 和 4 微瓦矛盾。非嵌套细网格仍会漏掉变号点，未找到
不等于相容。

### Supporting cuts at exact crossings / 精确变号切平面

[Protocol 13AA](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236332241).
Run `python -I tests/guided_contrast_cuts.py` and
`python -I examples/guided_contrast_cuts.py`.
Call `os_photonics.guided_contrast_cuts.separate_csv` as for 13Z,
replacing pieces by a round limit (default 32). For current integer
weights multiply each gate CDF by the sign of the weighted CDF
and integrate, splitting at exact sign changes. This gives a linear
lower bound on absolute integral for every weight vector, tight at
the current one. Add it to the proposal program. Only independent
exact verification of a positive excess proves incompatibility.

All eight central +1 µW examples are rejected in at most eight
iterations, including right widths .375 and .625 s and time reversal.
All eight unperturbed examples remain unresolved by this exclusion
test. The earlier fixed-grid misses remain. Weight scales can differ
between runs, so compare excess only after common normalization.

按当前整数权重的累计质量符号逐门积分，精确分割变号点。所得
线性下界在当前权重取等，加入候选规划。仅有理复核超量为正时
排除。中央增加 1 微瓦八例均在八轮内排除，含时反与两种留出
门宽。原八例此检验均未决。权重尺度可能不同，超量须归一后比较。

### Physical deposition thickness / 沉积实厚

[Protocol 13AB](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236383985).
Run `python -I tests/guided_thickness_box.py` and
`python -I examples/guided_index_box.py --thickness`. Scale the actual
101 nm thickness by a constant factor in 1±thickness_ppm/10⁶.
Depth cells remain fractions of the actual thickness. Change b in
the vacuum phase, Green perturbation and absorption per normalized
depth together. Keep the index offsets separate at [100,100].

At 256 cells and zero minimum rise, the integrated lower comparison
changes from .130312 to .128313 and .120538 for 0, 1000 and 5000 ppm.
The held 2500 ppm bound is .125371. All 829440 direct field samples
across 48 comparisons stay above the floors. The zero-radius 13Q
output replays byte for byte. These optical comparisons alone do not
include thermal thickness dependence.

101 纳米名义沉积厚度乘固定倍率，深度格仍按实际厚度归一化。
真空相位、格林扰动和单位归一深度吸收同时改变，独立折射率偏差
保持 [100,100]。256 格、最低温升零时，0、1000、5000 ppm 积分
下界约 .130312、.128313、.120538。留出 2500 ppm 约 .125371。
48 组共 829440 次浮点传输采样均在下界以上。尚未据此推温升。

### Thickness and thermal feedback / 实厚与热反馈

[Protocol 13AC](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236407285).
Run `python -I tests/guided_thickness_trace.py` and pipe the 13R output
to `python -I examples/guided_thickness_trace.py`.
Pass `thickness_ppm` alongside an explicit thermal radius to
guided_trace_report or layer_band. This is a constant geometric
thickness uncertainty. Scale film resistance and capacity by the same
factor and recheck the continuous mode comparison. Use the minimum
thickness for the front steady gain, maximum for the depth drop, and
the full interval for optical updates. This interval calculation can
lose correlations, so its margins do not measure physical sensitivity.

At .04 F0 with six gates, [100,100] index radii and 5000 ppm thermal
factors, the 24-step comparison without additional shutter rounding
excludes confinement at 0 and 1000 ppm thickness uncertainty.
The held 2500 and 5000 ppm cases are unresolved. With 1000 ns and
1000 µW only the nominal thickness gives an exclusion. All eight
outcomes agree at 96 and 160 bits.

在门报告或 layer_band 里同时给出热参数半径和 thickness_ppm。
实际厚度同比改变膜热阻、膜热容和光学计算，重新验证连续模态。
前表面稳态增益按最小厚度，深度温差扣最大厚度，区间保守度不能
当成物理灵敏度。.04 F0 六门、折射率 [100,100]、热参数 5000 ppm，
24 步无附加舍入时 0、1000 ppm 排除，留出 2500 和 5000 未决。
加 1000 ns 与 1000 µW 后仅标称厚度排除。两档位数八项一致。

### One thickness throughout the trace / 全时段实厚一致

[Protocol 14A](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236600837)
and [follow-up](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236648969).
After installation with NumPy, SciPy and python-flint run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tests/guided_linked_thickness.py
python -I examples/guided_linked_thickness.py > linked.jsonl
python -I examples/guided_linked_thickness.py --refine > refined.jsonl
```

For a positive thickness radius in guided_trace_report, set
`thickness_parts` to a positive integer (default 1). Each closed slab spans
signed offsets in ppm, displayed as rational strings in
`conditional.slabs`. The optical kernel, film thermal resistance and
capacity and continuous mode bounds use that same slab throughout
the trace. The thermophysical and optical calculations can still lose
correlation **within** a slab. The gate bounds apply to all thicknesses.
An exit claim requires a verified compatible gate history and every
slab to exclude confinement. Use the latest step across slabs. Each
comparison rise is evaluated at its own stopping step.

The 13AC synthetic inputs give the following exclusions by 158.114 µs
at 96 bits, keeping 384 power subintervals and 256 depth cells.
Nominal thickness contributes once in each column.

| Thermal steps × subdivisions / 热步数 × 细分 | One interval / 整段 | Four slabs / 四片 |
| --- | --- | --- |
| 24 × 16 | 3/8 | 4/8 |
| 48 × 8 | 4/8 | 7/8 |

At 48 steps the remaining four-slab case has ±5000 ppm thickness
and extra ±1000 ns center and width and ±1000 µW reading allowances.
In increasing thickness order the first two slabs remain unresolved.
The post hoc eight-slab check excludes confinement in all slabs,
with the smallest comparison rise about 20.00926 K. The strict cutoff
remains 20.00001 K. This does not predict the physical peak, stability,
or the response under free recovery.

在 guided_trace_report 中给正厚度半径和整数 thickness_parts（默认 1）。
分片端点以有符号 ppm 分数字符串写入 conditional.slabs。每个闭片
从头到尾约束光吸收、膜热阻、膜热容及连续热模，片内仍有保守性。
门相容见证成立且所有片都排除才给出最迟越界步，各温升下界对应
各自的停止步。表中为原 13AC 八种合成工况，固定 384 个功率小段、
256 深度格，标称厚度每列仅计一次。48 步四片仅剩 ±5000 ppm 且
中心与宽度各附加 ±1000 ns、读数附加 ±1000 µW 的工况未决，其中
较薄两片未决。事后加验八片均排除，最低比较温升约 20.00926 K，
原严格门槛 20.00001 K 不变。温区排除不能判断实际峰值、稳定性
或自由恢复。

### Recovery after switch-off / 关泵后的自由冷却

[Protocol 14B](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236726941)
and [delayed bound](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236740012).
Run `python -I examples/guided_dark.py` and `python -I tests/guided_dark.py`
after installation. Use `guided_dark.dark_bound` with integer inputs.
The continuous 101 nm model has a fixed bath, insulated front, contact
and constant layer properties as in 13AC. All heating stops at time
zero. Supply a separate uniform initial deviation d in mK, optionally
adding the response to prior prescribed film heating. Do not infer d
from a confinement exclusion. This check assumes the thermal properties
remain valid throughout and says nothing about feedback under light.

For rate r, use unit-depth coordinates in each material. Set
u² = r Rf Cf, v² = r Rs Cs, q = u sin(u)/Rf, A = cos(u) − Rc q.
The profile cos(ux) in the film and A cos(vy) − Rs q sin(vy)/v
in the support matches flux and contact drop. With both phases below
π/2 and a positive bath-end value b it decreases from 1 to b. Times
exp(−rt) it bounds the passive evolution starting from this profile,
since the bath enforces zero deviation. Thus d/b is a valid prefactor
in kelvin after converting d to kelvin.

For the positive heat semigroup T, T(t)1 decreases from 1. Its time
integral is the steady response to unit heating in K/s throughout.
In the film that response peaks at Cf(Rf/2+Rc+Rs)+Cs Rs/2. In the
support it is Rs[Cf(1−y)+Cs(1−y²)/2]. The profile there is concave
and at least A(1−y). Therefore D in the code bounds the integral
divided by the profile. At time 1/r the remaining fraction is at most
r times the integral. Comparing from then on gives the alternative
prefactor d e max(1,rD), covering earlier times by contraction.

For past heating let P be the maximum absolute film heating rate in
K/s, bounded pointwise by P times a temporal envelope in [0,1].
The envelope integrates to at most h seconds per sliding W seconds.
Each unit impulse confined to the film costs at most exp(−rt)/cos(u).
For this decreasing majorant each window contributes most with h
seconds at its latest end. Repeating this placement respects every
sliding window. Sum the geometric series to add
P(1−exp(−rh))/(r cos(u)(1−exp(−rW))) to the prefactor. This extremizes
the exponential bound only. Output ball strings enclose bounds, with
`sufficient_ns` rounded up for the target in microkelvin.

With all five thermal factors and thickness independently ±5000 ppm,
24000/s gives the shortest sufficient waits among six certified trial
rates. 25000/s stays unresolved. At 96 and 160 bits the 1 mK waits
are 491303 ns for 20 K initial deviation alone, 206771 ns for prior
heating alone (10⁶ K/s, 100 ns per 50 µs), and 491348 ns combined.
Independent finite volumes at 8 and 16 cells per layer test all
64 parameter corners, repeated bursts and a constant input of equal
mean. These samples check implementation, without certifying the grid.

采用 13AC 热层和接触模型，前端绝热，浴温固定，关泵后无热源。
初始偏差须独立给出，可另叠加历史规定膜内热源的响应。要求常热参
全程适用。各热参及实厚独立 ±5000 ppm，正分层热模配合单位初态的
稳态积分界，六档试率有界，25000/s 未决。按指数上界，每个滑窗
将热源集中到最后一段最坏，这只对上界成立。24000/s 下 20 K 初差、
滑窗源单项（10⁶ K/s，每 50 µs 等效 100 ns）及两项叠加分别在
491303、206771、491348 ns 后保证偏差不超过 1 mK。96 与 160 位
结果一致。另用每层 8 和 16 格有限体积核对 64 个参数角点。不能
从温区排除得到初差，也不能据此推断有光反馈时的稳定性。

### Common illumination during recovery / 恢复阶段共用照明

[Protocol 14C](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237043651).
With python-flint installed run `python -I tests/guided_illuminated.py`
and `python -I examples/guided_illuminated.py`. The function
`guided_illuminated.recovery` compares two temperature histories
at the **same** arbitrary nonnegative drive bounded by peak_mW.
Use integer inputs. Assume compatible initial rises between zero
and initial_mK in both layers. The bath stays at 300 K. Assume
solutions exist in the one-dimensional instantaneous 13AC model,
with five thermal scales and thickness independently within ±5000 ppm.
Both histories share these parameters and the same fixed index offsets
at each normalized depth (real and imaginary parts each within ±0.0001).
The 532 nm vacuum pump is normally incident on the nominal 101 nm
film on index 1.52. The reference index is 2.07+0.12i at 310 K,
slope −0.003+0.004i per K.

As in the continuous optical derivative test, bound the driven field
and its derivative throughout 300–320 K, here using the temperature
supremum norm. The index radius is 10 times the absolute slope plus
√2/10000. Enclose the Helmholtz perturbation operator by a nonnegative
cell kernel times the permittivity change. When its maximum row sum
is below one, start each inverse comparison at the largest input
divided by one minus that row sum. Six updates preserve domination,
without assuming iteration convergence to numerical tolerance.
Multiply the absorption and absolute derivative envelopes by each
cell's maximum resistance to the bath and integrate over normalized
depth. This gives front DC gains H (K/W) and G (1/W), also bounding
the entire stack by heat comparison.

For incident bound P in watts and initial rise bound d in kelvin,
`in_box` requires d+PH strictly below 20 K. Nonnegative absorption
preserves the lower limit. The upper estimate up to a first exit
then prevents that exit. On any horizon inside the box multiply
the history difference by exp(rt) for trial rate r. Its space-time
maximum M in absolute value satisfies

    M ≤ initial difference + (PG + r memory_s) M.

The memory term comes from the added capacity source of the scaled
heat equation. The optical term uses the derivative envelope along
the segment between the two profiles. Require the parenthesis below
one for `conditional_decay`. Only with both checks does `multiplier`
bound the initial difference amplification before exp(−rt). This is
mutual convergence under common forcing, with no assumption that the
drive ceases or repeats. It gives no decay to the bath under light.

Both 64 and 256 cells at 96 and 160 bits give conditional decay in
18/35 power/rate cases per initial range. For initial rises up to
1 K or 5 K respectively, 25/35 or 20/35 stay in range by this test,
and 16/35 or 14/35 meet both conditions. The rest remain unresolved.
At 300 mW and 10000/s the 256-cell multiplier is below 41.128.
Independent transfer matrices check sampled nonuniform profiles
and finite differences. No measurements or mechanical model enter.

两条历史使用同一任意非负时变泵光、相同材料、恒温浴和逐深度
固定的折射率偏差。13AC 的五热参和实厚各 ±5000 ppm，折射率
实虚部各 ±0.0001。先以最大吸收和稳态热阻约束两条历史均不出
300–320 K，再以温度无穷范数下吸收导数和热记忆检验移位增益
严格小于一。两项均成立才输出初始温差乘数，乘以 exp(−rt)
约束之后的温差。此为相互收敛，不能推出有光时回到浴温。
64、256 格及 96、160 位分类一致。每档初温各有 18/35 满足条件
收敛。初升温 0–1 K 与留出 0–5 K 各有 25/35、20/35 可保证温区，
联合各 16/35、14/35，其余未决。只对给定瞬时一维模型中存在的
相容解成立，未证明解存在，未涉及实测或力学稳定性。

### Existence with illumination / 有光解存在性

[Protocol 15A](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237752599).
Use `guided_illuminated.existence` with the same inputs as recovery.
Run `python -I tests/guided_existence.py` and
`python -I examples/guided_existence.py` after installation with python-flint.
Require a bounded nonnegative piecewise continuous drive in time, fixed
piecewise continuous index errors in depth and compatible continuous
initial rises on each layer (a jump across the contact is allowed).
All bounds above apply with fixed time-independent thermal parameters.

Use normalized front-to-back coordinates on each layer. In the sum of
the two L² spaces weighted by layer capacities, the heat operator comes
from the closed nonnegative form

    ∑ ∫ |u′|²/R + |u_f(1) − u_s(0)|²/R_contact

on pairs in H¹ with u_s(1)=0. Here each R is the full layer resistance.
The form decreases under clipping to [0,1], so its heat semigroup S
preserves positivity and contracts the supremum norm. This includes the
insulated front and resistive jump without requiring a continuous
temperature through the contact.

First clip only the optical input to rises in [0,20] K. As above the
uniform inverse bound gives a unique optical field there. In cell j
let f and q bound its magnitude and temperature derivative, respectively.
For b equal to vacuum wavenumber times film thickness and a the imaginary
permittivity, use the largest of

    b (|a′| f² + 2 |a| f q) / film_capacity

over cells as `local_per_W_s`. With peak power P in watts the clipped
heating rate F is globally Lipschitz with constant L = P times this
bound, in 1/s. On bounded measurable space-time rises the map

    u ↦ S(t)u₀ + ∫₀ᵗ S(t−s) F(s,u(s)) ds

has Lipschitz constant at most hL on a slab of h seconds. The integral
is taken in weighted L², with bounded source, so the mild solution has
an L²-continuous representative and bounded endpoint for restarting.
The positive integer `half_step_ns` rounds 1/(2L) down in nanoseconds.
Null means unrestricted for zero power or below nanosecond resolution
for positive power. Any h with hL < 1 suffices. Restart indefinitely.
The clipped source is nonnegative and dominated by the same static
depth envelope used for H, so comparison gives 0 ≤ u ≤ d+PH for all
time. When this is strictly below 20 K the constructed solution solves
the original equation uniquely within range. No classical differentiability
at switching times or extension of the material law is inferred.

At 256 cells and 300 mW the half-step is 149 ns. At both resolutions
and precisions initial bounds of 1 and 5 K respectively yield 25 and
20 unique mild solutions per 35 cases (the trial rate repeats each
power five times). Of those, 9 and 6 lack the requested decay bound.
Unresolved cases do not establish instability or nonexistence.

初温分层连续且相容，接触面允许温跳。时间泵光分段连续且有界非负，
深度折射率误差固定且分段连续。仅裁剪光学输入温升至 [0,20] K，
利用吸热率导数界与热半群的最大范数收缩性逐段构造唯一积分解。
再由静态热源上界保证裁剪始终不改变温度输入。256 格、300 mW
时半收缩步长取整为 149 ns，非时间离散误差保证。两精度两格数
下初升温上限 1 和 5 K 分别有 25/35、20/35 可保证存在唯一，
其中 9 和 6 组未能保证指定指数率。其余未决，不能推断无解。

### Shifted heat kernel / 带移位热核

[15B](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237796076)
and [additional check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237824120).
Run `python -I examples/guided_shift.py` with python-flint and
`python -I tests/guided_shift.py` with NumPy and SciPy as well.
Call `guided_shift.recovery` with the 15A inputs and assumptions. See
`original` for the earlier estimates. The new test changes the decay
estimate alone.

For rate r let u² = r Rf Cf, v² = r Rs Cs, with f film, s support
and Rc contact resistance. Require u,v in (0,π/2). The front unit
temperature, zero flux mode w of the shifted heat operator has
rear film flux J = u sin(u)/Rf. Its bath value is

    D = (cos(u) − Rc J) cos(v) − Rs J sinc(v),

where sinc(z) = sin(z)/z. Require D > 0. Then w decreases from 1
to D. Comparison with w/D bounds the shifted initial contribution
by 1/D times the initial supremum. For zero bath and positive steady
sources the Green kernel is w at the point closer to the front times
the rear solution at the other point divided by D. Indeed the rear
solution has zero bath temperature and unit outgoing bath flux, so
the conserved two-solution determinant is D, also across the contact.
This positive steady response dominates the shifted transient from
zero under any smaller nonnegative source by parabolic comparison.

At normalized distance y from film rear toward front the rear solution is

    (Rs sinc(v) + Rc cos(v)) cos(uy) + Rf cos(v) y sinc(uy).

In the support it is bounded by Rs sinc(v). Thus for a film source
at y the kernel to any point is bounded by
(Rs sinc(v) + Rc cos(v) + Rf cos(v) y)/D. Use the frontmost y of
each source cell and multiply by its integrated derivative envelope.
Sum and multiply by peak watts to get the shifted ratio q. For q < 1
and a certified temperature range the multiplier is 1/(D(1−q)).

Both precisions and grids give 23/35 conditional contractions. The
joint counts increase from 16 to 20 and 14 to 17 for 1 and 5 K.
At 300 mW, 10000/s, 256 segments the multiplier drops from 41.128
to below 6.507. Independent matrix exponentials at 64 parameter
corners and five rates check the front factor and 16 point sources.
Finite-volume impulse columns also stay within the bounds. However,
unit-bath steady profiles exceed the continuous initial factor in
68, 60, 16 and 0 of 320 comparisons at 8, 16, 32 and 64 cells per
layer respectively. The largest excess at 8 is 1.225% rounded up.
This test probes the comparison profile, not actual transient growth.

同一时变照明、固定热参和实厚，分别从前端和浴端传播两个热模，
以正分母 D 和逐深导数积分限制乘指数后的热响应。条件收缩
23/35，初升温上限 1、5 K 联合各 20、17/35，其余未决。
300 mW、10000/s、256 格时乘数降至 6.507 以下。独立矩阵指数
核对通过；有限体积点源栏通过，但单位浴温稳态比较函数在每层
8、16、32、64 格分别有 68、60、16、0 项超过连续界（各 320 项），
8 格最坏约 1.2243%。不将连续界直接套用到离散解或据此判定发散。

### Sliding illumination limit / 滑窗照明约束

[15C](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237858201).
Call `guided_burst.recovery` as in 15B with two extra integer arguments.
Run `python -I examples/guided_burst.py` and
`python -I tests/guided_burst.py` in the 15B environment. The common
drive is bounded by peak power P and integrates to at most P h over
**every** window of W seconds (on_ns and window_ns in ns). Use the
same hypotheses as 15A. Zero-extend the drive before initialization.

For either absorption or absolute derivative envelopes let L be the
maximum rate per unit drive and B the integrated source per unit drive.
For desired shift r < 22000/s, including r=0 for the temperature check,
bound contributions at age t in seconds by either of

    L exp(−(24000−r)t)/cos(u₂₄)
    B G exp(−(22000−r)t)/(e t).

The first follows from the 24000/s mode of 15B, which is at least
cos(u₂₄) in the film. For the second let A be the positive heat operator
in capacity-weighted L² and Q = A − 22000 I. Positivity follows from
the faster comparison mode (the heat semigroup decays at least as fast
on bounded data, including the first eigenfunction). The 15B Green
formula gives G = base + slope at 22000/s bounding every diagonal of
the inverse of Q. In the support the rear mode is at most Rs sinc(v).
Consequently point evaluation has norm at most √G in the Q form norm.
Between two such evaluations the heat kernel is bounded in magnitude
by G times the L² operator norm of Q exp(−tQ), at most G/(e t)
by maximizing λ exp(−tλ) on positive λ. This yields the second bound
for every positive age, including nonuniform deposition.

Integrate the first decreasing majorant over ages 0 to h for the newest
window. For each older window j ≥ 1 use h times the second at age jW.
Summing over j gives the tail

    −B G h log(1−exp(−(22000−r)W))/(e W).

The latest pulse maximizes the recent majorant. Older terms charge all
energy at a window endpoint, overestimating even that pulse train.
No claim is made about the waveform maximizing actual temperature.
Take the smaller of this calculation and the peak-only gain separately
for temperature and contraction. Apply 15A's clipped solution argument
and 15B's initial factor as before.

At W = 50 µs, h = 10, 50, 100, 500 or 50000 ns, peak 0.6, 1 or
2 W, and r = 10000 or 20000/s, peak-only yields 0/30 joint bounds
for each initial range. The sliding condition gives 12/30 for 1 K
and 10/30 for 5 K. In the latter set two conditional contractions
lack a temperature guarantee. All 64/256 segment and 96/160 bit
classifications agree. A separate 16-cell-per-layer finite-volume
check covers 64 corners and 29 ages from 0.1 ns to 1 ms. Neither
impulse bound was exceeded at these samples.

规定任意 50 µs 滑窗内等效全功率时间，前一窗按膜内最大热源率，
更早各窗按移位热核的能量界累加。只极大化近期指数上界，
未求真实最坏波形。初升温上限 1、5 K 时，单用峰值均为 0/30，
加滑窗后分别 12/30、10/30 同时满足温区、存在唯一及共同照明
下收缩；后者另两组仅满足条件收缩。每层 16 格有限体积核对
64 个参数角点和 29 个脉冲龄期，未超界。限合成一维模型。

### Rectangular pulse trains / 周期脉冲列

[15D](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237904742).
Run `python -I examples/guided_pulse_cycle.py` and
`python -I tests/guided_pulse_cycle.py` in the 15B environment.
Use `guided_pulse_cycle.cycle` with the same material and bath as 15A.
The power is peak_mW over the first on_ns of each period_ns and
zero otherwise. Compare periodic temperatures shifted by lag_ns
(integer, either sign) and separately compare bath startup to the
unshifted periodic state. Use positive integer target_uK and rate_per_s
for startup. The trial rate must be below 22000/s for the exponential
test. A null cycle count leaves startup unresolved.

On bounded periodic profiles clip the optical input as in 15A. Map
each profile to the heat response integrated from the infinite past.
The exponentially decaying heat kernel gives convergence, periodicity
and the 15C rise bound with zero initial term. Its derivative estimate
at shift zero gives a contraction ratio q. For q < 1 and rise below
20 K the fixed point is a unique periodic mild solution in range.
Every such solution has the infinite-past representation because
the contribution of bounded initial data vanishes. The zero initial
rise in this argument does not constrain the periodic temperature
at a pulse edge. Bath startup also stays in range. Compare it with
the periodic solution using the shifted test of 15C, starting with
at most the rise bound. Round sufficient_cycles up to guarantee the
startup target at **all** times from that cycle boundary onward.

For phases separated by lag d modulo period T, each pulse of length
h has an unmatched portion of length min(d,T−d,h,T−h). Split the
source difference into thermal feedback with the first drive and
the drive difference at the second temperature. Positive and negative
drive mismatches each obey the sliding limit with this unmatched
length. By positivity their responses subtract and cost at most
one such rise bound in absolute value. Divide by 1−q and cap by the
full rise bound to get phase_K, a uniform bound including pulse edges.

For the 15C powers, widths and 50 µs period, 6/15 combinations have
certified periodic solutions. The 20000/s test gives 10–13 periods
to 1 mK. The 10000/s test gives 17–24 at 64 segments and 17–23
at 256. At lags 0, 1, 5, 25 and 250 ns the bounds certify ≤1 K
for 6, 6, 1, 0 and 0 combinations. At 5 ns only 600 mW and 10 ns
succeed. The other bounds leave actual differences unknown. Both
precisions agree. An independent 16-cell-per-layer modal calculation
checks pulse edges and selected interior times for constant bath-index
absorption, omitting thermo-optical feedback.

单矩形脉冲列，按无穷过去起算的热响应检验周期不动点。泵光相移
引起的正负差分开取滑窗界，再用热响应正性合并。周期 50 µs，
15 个功率与脉宽组合中 6 个可证存在唯一温区内周期解。自浴温
启动用 20000/s 试率需 10–13 周期即可保证以后温差不超过 1 mK。
相移 0、1、5、25、250 ns 下分别 6、6、1、0、0 项可保证周期解
全程温差不超过 1 K。仅 600 mW 和 10 ns 组合通过 5 ns 限值。
其他项未决。独立分层热模对照只用常温吸收，不含光热反馈。

### Independent pulse errors / 逐周期独立误差

[15E](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237974308).
After installation use `python -I examples/guided_jitter.py` and
`python -I tests/guided_jitter.py` in the 15B environment.
`guided_jitter.compare` compares the 15D periodic state with a bounded
response on the entire real time axis. Each pulse of width h may
shift by up to J = jitter_ns in either direction and change peak
power by up to a relative δ = amplitude_ppm/10⁶. Each choice is
independent, with no probability model. Require h+2J ≤ period_ns,
so pulses cannot overlap. The fixed material and bath are identical.

All shifted pulses lie in a periodic envelope of width h+2J. The
nominal pulse has a guaranteed common interior of length max(h−2J,0).
In any sliding period the lost nominal duration is therefore at most
min(h,2J) and the added duration at most 2J. For h=0 all durations
vanish. Use the full envelope and peak factor 1+δ in the 15C bounds.
As in 15D the infinite-past heat map contracts on bounded profiles
when the zero-shift gain is below one. Periodicity is unnecessary.
Require the temperature and contraction checks for both histories.

Split the source difference into nominal feedback times the profile
change, timing mismatch at the perturbed temperature with nominal
power, and amplitude error over the perturbed pulses. Bound timing
by the larger of the lost and added responses by positivity. Add
δ times the envelope response at nominal power, divide by one minus
the nominal feedback ratio and cap by the full rise bound. This
estimates a uniform temperature difference. A larger bound under
jitter than under fixed lag need not indicate larger actual errors.

On the six 15D certified trains use J = 0, 1, 2 or 5 ns and δ = 0,
0.01 or 0.1. Of 72 combinations, 71 certify unique bounded responses
and 25 certify ≤1 K difference, including six exact repetitions.
600 mW, 100 ns, J = 5 ns, δ = 0.1 is unresolved on temperature.
With 1 ns jitter alone 3/6 certify ≤1 K versus 6/6 for fixed lag.
Small integer windows are enumerated independently. An alternating
two-pulse modal check uses constant absorption at sampled edges.

每个脉冲整体独立平移且幅度独立变化，不假定概率分布或累计钟漂。
以周期外包络求任意滑窗占空时间上界，分开计算错位增减及幅度差。
相同固定材料下检验全实轴有界响应，71/72 组可证存在唯一，25 项
可保温差不超过 1 K（含 6 个完全相同对照）。600 mW、100 ns、
抖动 5 ns、幅度误差 10% 的温区未决。仅 1 ns 抖动时 3/6，
固定相移时 6/6，上界差异不能证明实际温差增大。

### Preserve each pulse width / 保留整脉冲宽度

[15F](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238018479).
Set `packed=True` in 15E to account for the gap between consecutive
pulse envelopes. Run `python -I examples/guided_packing.py` and
`python -I tests/guided_jitter.py`. The default keeps the 15E calculation.

For a component confined in each period T to a fixed envelope of
width W and lasting at most a per period, let b be its 15E sliding
limit. A window of length u ≤ T can meet at most two envelopes for
positive duration. If it meets both it contains a gap of at least
T−W. Hence all age prefixes have cumulative duration at most

    min(a,u) + min(a,b−a,max(0,u−(T−W+a))).

For occupied, lost and added components use (W,a) respectively
(h+2J,h), (h,min(h,J)) and (h+2J,min(h,J)). Lost or added time
per pulse cannot exceed one shift. A zero width gives zero response.

A decreasing positive kernel integrates to no more under this constraint
than under the two blocks that saturate the displayed prefix bound.
Apply it to the minimum of both 15C impulse envelopes. Bound its integral
on the first block by the local exponential integral. On the second use
the smaller of that block's local integral and its duration times the
energy bound at its starting age. Use the sum of the two durations in
the old tail estimate. This rearrangement need not be realizable.

Both resolutions and precisions now certify 72/72 bounded responses
and 38/72 within 1 K (previously 71 and 25). At 256 segments the
previously unresolved rise is below 18.924 K, but the temperature
difference bound is still about 7.81 K. One nanosecond of jitter alone
gives 6/6 within 1 K. Integer enumeration checks every prefix for
periods 1–9. The alternating fixed-absorption test covers both methods.

相邻两脉冲包络之间有最小空隙，每一脉冲错失和新增时间各不超过
抖动幅度。按每个龄期前缀的可占用时间限制两个积分段，极端排布
未必可实现。保留旧结果。新界下 72/72 可证唯一有界响应，
38/72 可保温差不超过 1 K。旧温区未决项在 256 格下升温低于
18.924 K，温差界仍约 7.81 K。单独 1 ns 抖动 6/6 达标。

### Nonlinear pulse comparison / 非线性脉冲对照

[15G](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238055927)
and [follow-up](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238073873).
Run `python -I benchmarks/guided_pulse_nonlinear.py` in the 15B
environment. Keep the matching tests directory for independent thermal
network and optical flux helpers. On the six certified 15D inputs take
nominal thermal factors and zero index error. Start at bath temperature.
At each illuminated step propagate half a step with the initial absorbed
power, recompute the rear-to-front transfer matrix at that temperature
and use its flux losses for the whole step. Switch to source-free
propagation for the rest of the period.

The strict 0–20 K rise check leaves all 24 modal runs unresolved in this
environment. Reconstructing temperatures in the support gives tiny
negative rises at the first midpoint (e.g. −1.76e−19 K). Preserve this
check and compare a direct block exponential of the heat generator with
a constant source. No temperature clipping enters either calculation.

All 24 block runs meet the sampled rise and phase bounds. The largest
edge differences at 1 and 5 ns were below 0.183 and 0.860 K. After
the sufficient cycle count at 20000/s the largest sampled startup
difference from the start of cycle 33 was below 3.53 nK. The last two
cycle boundaries differed by less than 1e−8 K. Neither finite time
nor the sampled edges establish a continuous guarantee.

At pulse end the change in front cell temperature from 8 to 16
steps was below 0.000239 K. From 16 to 32 cells per layer only the
600 mW, 10 ns case met 0.01 K. The largest change was 0.121 K
rounded up at 1000 mW, 50 ns. Front cell centers move with resolution.
These comparisons leave the spatial accuracy unresolved.

6 项标称工况按温度更新膜内吸收，亮段用指数中点，暗段无源。
特征模重构使背层首个中点温升微负，24 项按原阈值未决，无裁剪。
分块矩阵指数 24 项均在采样界内。时间 8 至 16 步差小于
0.000239 K，每层 16 至 32 格的前端格心温差只有 600 mW、
10 ns 一项达到 0.01 K，最坏约 0.121 K。格心位置随加密变化，
尚未证明空间精度。离散结果不能代替周期解或连续相移保证。

### Separate support refinement / 分开加密支撑层

[15H](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238101494).
Run `python -I benchmarks/guided_pulse_substrate.py` as for 15G.
Keep the block exponential and 16 illuminated steps. In each grid
triple the entries are film cells, support cells and exponent p.
The support edges are (j/m)^p measured from the contact as fractions
of the full depth, with m support cells. Scale cell resistance and
capacity by each width. Connect cell centers through adjacent half
resistances plus the specified contact resistance at the interface.
Compare the front cell and the average over the front 1/16 of the
film at the end of pulse 32. Report second grid minus first in K.

With 16 or 32 uniform support cells, doubling film cells from 16 to 32
changes either observable by less than 0.000463 K. With either film
grid, doubling uniform support cells from 16 to 32 meets 0.01 K for
only 1/6 cases on both observables. The discrepancy persists at fixed
averaging depth. For 32 film cells the following maxima cover both
observables. Counts agree for the two observables.

| Support change | Within 0.01 K | Maximum change rounded up (K) |
|---|---:|---:|
| Uniform 32 → 64 | 2/6 | 0.043120 |
| Uniform 64 → 128 | 5/6 | 0.011629 |
| Quadratic 32 → 64 | 6/6 | 0.001815 |
| Quadratic 64 → 128 | 6/6 | 0.000457 |
| Uniform → quadratic at 128 | 6/6 | 0.003751 |

All 54 discrete runs pass the 15G sampled rise, edge and startup
checks. The table compares discretizations only. No continuum error
estimate or transfer to other materials follows.

单独加密膜层 16 至 32 格两种读数差均小于 0.000463 K。固定膜层，
仅加密均匀支撑层 16 至 32 格，前格心和固定前 1/16 膜厚均值
仍均只有 1/6 通过 0.01 K。改用接触面附近较密的二次节点，
32 至 64、64 至 128 格均有 6/6 通过。128 格均匀与二次分布的
最大差小于 0.003751 K。54 个离散算例通过采样核对，加密差
不等于连续误差界。

### Prescribed support heating / 支撑层规定热流

[15I](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238144626).
Run `python -I tests/guided_pulse_admittance.py` with python-flint and
`python -I benchmarks/guided_pulse_admittance.py` with NumPy and SciPy.
Call `guided_pulse_admittance.surface` with positive integer resistance_K_W,
capacity_nJ_K, period_ns and modes. Give nonnegative integer peak_mW,
on_ns and after_ns, with on_ns + after_ns ≤ period_ns. The homogeneous
support receives prescribed **thermal** power at the front for the
first h seconds of each period T. Its rear stays at bath temperature.
Report periodic surface rise at age t after switch-off, including
the two edges of the dark interval.

For thermal resistance R, capacity C, peak P and normalized depth x,
the homogeneous decay modes cos(αx) have α = (j+1/2)π, j ≥ 0.
Their squared norm is 1/2 and the front value is one. The surface
response per mode is

    2RP/α² exp(−λt) (1−exp(−λh))/(1−exp(−λT)),   λ = α²/(RC).

The DC modal weights sum to RP by the steady linear solution. At t=0
subtract the complementary sum from RP, using
exp(−λh)(1−exp(−λ(T−h)))/(1−exp(−λT)). Both ratios after extracting
the exponential are at most one. Bound the omitted sum by RP times
the first omitted exponential with age t or, at switch-off, h.
The reported ball adds that tail symmetrically to the Arb sum.

Use R=100 K/W, C=1 µJ/K, P=1 W, T=50 µs, h=10,50,100 ns and ages
0,1,5 ns and T−h. At 512 modes all 12 ball widths are below 1.11 nK
at 96 and 160 bits. An independent floating image series uses 33
pulses and 40 rear reflections, with differences below 1 nK. Apply
the prescribed flux through half a cell at switch-off from the left,
then zero in the dark. With 32, 64 and 128 support cells, uniform
grids give 3/12 within 0.01 K at each resolution. Quadratic grids
give 9, 12 and 12. At 128 cells maximum errors are about 0.139 and
0.001525 K. These are floating network comparisons with a continuous
support reference. The film, contact and feedback of 15H are absent.

单独支撑层前端规定矩形热流，后端恒温。半整数余弦模求周期响应，
关光瞬间从稳态总量扣去互补级数以控制尾项。512 模两精度
12 项区间宽均小于 1.11 nK，独立镜像法差小于 1 nK。
关光取左极限，按半格热阻外推。32、64、128 格均匀分布各
3/12 达到 0.01 K；二次分布分别 9、12、12 项。此处无膜层、
接触和光热反馈，不能替代非线性材料问题。

### Attainable surface extrema / 可实现的表面温度极值

[15J](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238210487)
and [cooling check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238215046).
Run `python -I tests/guided_pulse_worst.py` and
`python -I examples/guided_pulse_worst.py` with python-flint.
Call `guided_pulse_admittance.worst` on the isolated support of 15I.
Replace period_ns and after_ns with window_ns and lag_ns.
Allow any nonnegative front thermal power history bounded by P and
integrating to at most Ph in every T seconds. Use the bounded response
from the entire past, without a free initial temperature. Compare now
to d seconds earlier, 0 ≤ d ≤ T.

The surface impulse kernel is a sum of positive decreasing exponentials
with the 15I decay rates. Its integrable singularity at zero causes no
difficulty for bounded power. The following histories attain the bounds.

* Peak rise. Split past ages into windows of length T. Place h seconds
  of full power at the youngest end of every window. This maximizes
  every mode and also satisfies every sliding window by periodicity.
* Warming. Older input than d contributes nonpositively to the increase.
  Leave it dark and illuminate only the latest min(h,d) seconds.
* Cooling. Leave the latest d seconds dark. At earlier ages the kernel
  difference K(t)−K(t+d) is positive decreasing for d > 0. End the
  periodic peak train at the earlier observation.

For mode rate λ write f(u) = 1−exp(−λu). Relative to the modal DC
weight, warming is f(min(h,d)), cooling is f(h) f(d)/f(T). Thus the
absolute maximum equals warming. Evaluate by subtracting the defect
from DC as in 15I. The cooling defect is at most exp(−λh)+exp(−λd),
so twice the warming tail suffices. Zero lag or zero drive gives
zero difference. The maxima need not occur on the same history.

With the 15I inputs and lags 0, 1, 5, 25, 250 and 50000 ns, 9/18
warming and 10/18 cooling maxima are within 1 K. At h = 10 ns,
d = 25 ns they are about 1.12838 and 0.80150 K. Both precisions
give widths below 2.23 nK. Finite binary histories over three
windows of 2–4 ticks and an independent reflection series check
the witnesses. These extrema use an imposed front heat current.

孤立支撑层前表面热流允许任意滑窗限能波形，全实轴有界响应。
温升峰值取每窗最后 h 秒满功率。比较相隔 d 秒的温度，最大升温
只需最后 min(h,d) 秒满功率，最大降温则在较早观测结束周期
脉冲列并关光。均有可实现输入。18 项升温、降温分别 9、10 项
不超过 1 K，绝对差最大值等于最大升温。结论限线性规定热流，
不能移用到带膜层光热反馈的情形。

### Signed contact heat / 带符号接触热流

[15K](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238256422).
Run `python -I tests/guided_pulse_contact.py` with python-flint and
`python -I benchmarks/guided_pulse_contact.py` in the 15H environment.
Call `guided_pulse_contact.compare` with the 15D period, width and peak.
This refines the temperature bound for a certified periodic solution,
without changing the initial test or inferring existence on its own.

Let D bound rise everywhere. Write q for heat current from film to
support and L for peak optical power times the integral of the static
absorption envelope. In every interval of length u ≤ period T,

    q ≤ Q = D / minimum_contact_resistance,
    ∫ q dt ≤ L h + maximum_film_capacity D = E.

The second inequality follows by integrating the film heat equation,
including the possible drop in stored heat. The front is insulated.
No positivity of q is required. Within each backward age window
of length T every prefix integral is at most min(Qu,E). Thus for
any decreasing positive exponential weight it is dominated by Q
over the first min(T,E/Q) seconds of the window. Integrate by parts
on each window and then sum positive modal weights. Bounded signed
input gives absolute convergence by comparison with the DC response.
Round Q up to whole mW, then round duration up to whole ns using that
rounded power. A zero bound needs no pulse.

Use 15I at switch-off. Its modal factors increase with resistance R
and decrease with capacity C. Indeed R(1−exp(−a/R)) increases with R
for positive a and the denominator decreases. The ratio
(1−exp(−λh))/(1−exp(−λT)) increases with λ for h ≤ T since
x/(exp(x)−1) decreases. Use 101 K/W and 994 nJ/K to include all
15A support tolerances. The maximum principle bounds the entire
support by its front bound S. In the film compare against constant
rear support rise S and the static optical envelope. The steady
solution is at most S + L(maximum_film_resistance + maximum_contact_resistance).
This comparison holds from the infinite past by passive decay with
the support temperature prescribed. Take the smaller bound and repeat.
The rectangular comparison need not be an attainable contact history.

At 256 optical segments and 600 mW, 100 ns, the initial 17.193 K bound
drops below 7.076 K after one step and 5.078 K after eight. The support
stays below 1.450 K. Three of six stack bounds improve. The three 10 ns
cases keep their original bounds. Both precisions and resolutions pass
the sampled 32/64 quadratic support checks with 32 film cells. Sampling
uses the last illuminated nodes and following period boundary, including
a half-cell extrapolation to the support face.

返回 D 的周期解，保留固定材料误差。接触热流可反向，按膜能量
平衡把可能释放的储热计入每个窗口前缀。以矩形比较热流限制支撑层
表面，再以支撑温升和膜内静态热源包络限制全域，不主张比较波形
可实现。256 格、600 mW、100 ns 的温升上界从 17.193 K 经一次、
八次更新降至 7.076、5.078 K 以内，支撑层低于 1.450 K。
三项 10 ns 组合的全域上界未收紧。仅细化已有周期解上界。

### Contact bounds before solving / 周期映射的接触界

[15L](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238308429).
Use `guided_pulse_contact.invariant` with the 15K arguments. Run
`python -I tests/guided_pulse_invariant.py` and
`python -I examples/guided_pulse_invariant.py`. The returned
`original` keeps the 15D decision. The new test concerns existence
and uniqueness only.

Apply 15K to two **linear** periodic heat responses. One source is
the depth-resolved absorption envelope multiplied by the rectangular
drive. The other uses the absolute derivative envelope for a unit
kelvin input difference. These are prescribed nonnegative source
profiles, independent of the unknown solution. Both responses exist
by passive decay. The original zero-shift bounds apply directly to
these comparison sources even when their computed rises exceed
20 K. Optical properties are evaluated only inside the prescribed
temperature range. Each signed contact current obeys the 15K prefix
estimate using its own load and storage.

By heat positivity the first response bounds the clipped optical
heat map. The second dominates the absolute difference of two map
outputs divided by their input distance in kelvin. The actual
difference source may have either sign. Require a final stack rise
strictly below 20 K and the unit-input response strictly below 1 K.
Then the 15D contraction argument applies and clipping is inactive.

For the original 15 cases, 6 certify initially, 10 after one
contact update and 11 after eight. At eight, two additional cases
contract but lack range (600 mW continuous and 2 W, 500 ns).
Continuous 1 W and 2 W lack both checks. Both precisions and segment
counts agree. The 16-cell test compares periodic pulse-end peaks
over all cells using independent absorption at 320 K and absolute
319–320 K secants. These samples do not certify the continuum.

先对规定的吸收包络和单位温差绝对导数包络分别解被动周期热响应，
各自以带符号接触能量约束更新。真实差分源允许正负，使用热响应
正性限制其绝对值。原 6/15，一次更新 10/15，八次 11/15 可证
存在唯一温区内周期解。另有两项仅收缩、两项两判据均未决。
不从零移位判据推断启动时间或指定指数率。

### Startup with layer-specific memory / 分层热记忆与启动

[15M](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238347391).
Use `guided_pulse_shifted.startup` with the 15L inputs and positive
integers rate_per_s and target_uK. Run `python -I tests/guided_pulse_shifted.py`
and `python -I examples/guided_pulse_shifted.py`. The result separates
periodic existence from a sufficient cycle count. Null leaves the
startup criterion unresolved.

From bath startup the clipped temperature is bounded by the positive
periodic comparison source in 15L, because the past before startup
can only increase that comparison response. Hence clipping stays
inactive. The initial difference from the periodic solution is at
most the same rise bound.

Let Y be the 15L linear response to the derivative envelope for 1 K,
and Yᵣ the response to that source with the heat generator shifted by
r. Both are periodic. Their difference solves the shifted heat equation
driven by r times the local capacity times Y. If X bounds Y throughout
and S in the support, split the majorant into S everywhere and
max(X−S,0) in the film. The steady shifted response to r times the
capacity everywhere is w/D − 1 in the notation of 15B. Indeed adding
one changes the bath to unit temperature and cancels the source.
Use the 15B kernel maximum for the film-only part. This gives

    Yᵣ ≤ X + (1/D−1) S + r Cf (base+slope) max(X−S,0).

Use the smallest certified D and largest film capacity Cf. Where 15D
also supplies a shifted comparison, keep the smaller bound. Below
1 K this supplies a shifted contraction and the 15D startup argument.

For the 11 certified periodic cases the trial rates 5000, 10000,
15000 and 20000/s yield 11, 11, 10 and 7 startup guarantees.
Using X throughout would give 11, 9, 8 and 2 before combining with
15D. Both resolutions and precisions agree on counts. At 10000/s
the 1 mK waits are 17–25 periods. The independent 16-cell network
checks the shifted pulse-end peaks from fixed absorption secants.

自浴温启动时，规定正热源的周期响应限制实际温升。对单位温差
导数源，移位与零移位响应之差由后者乘以试率和局部热容驱动。
分别约束支撑和膜层，四档试率各有 11、11、10、7 项可保证启动，
10000/s 下 11 项均可在 17–25 周期后保证温差不超过 1 mK。
其余速率未决不表示发散。独立有限体积只核对定源脉冲末端。

### Restricted temperature ceilings / 温升子区间

[15N](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238394542).
Run `python -I tests/guided_pulse_box.py` and
`python -I examples/guided_pulse_box.py` with python-flint.
Use `guided_pulse_box.test_box` with an integer ceiling_K from 1 to
20. The box contains rises from zero through that ceiling C, in kelvin.
Recenter the optical kernel of 14C on the index at 300 + C/2 K.
Use index radius 0.005 C/2 + √2/10000 and maximum extinction
0.0801 + 0.004 C. The material law, pump, fixed offsets and geometry
are unchanged. Recompute the two 15L envelopes in that box and require
rise strictly below C and the map ratio strictly below one.

`unique_in_box` alone cannot exclude periodic solutions leaving the
smaller box. When uniqueness is separately certified in the 20 K box,
the restricted result confines that same periodic solution. If the
restricted check fails, its returned rise and ratio concern a clipped
map and do not bound an orbit outside that range. No monotonicity of
the numerical classifications is assumed.

For all 15D cases test every integer C from 1 to 20. The original
11/15 full-box certifications remain. No new case is certified even
in a smaller box. At 256 segments the smallest successful ceilings
for 10, 50, 100, 500 ns are 1, 3, 3, 4 K at 600 mW and 2, 5, 5, 8 K
at 1 W. At 2 W the first three yield 3, 13 and 14 K. At 64 segments
the last becomes 15 K. Both precisions agree. These are sufficient
ceilings on the same solutions, not estimates of their maxima.

以每个温升子区间中点重新计算折射率和光学场包络，检验区间内
自映射和收缩。原 11/15 全域可证项保持。其余在 1 至 20 K
整数上限中均未新增保证。2 W、100 ns 在 64 格与 256 格的
最小通过上限分别为 15 和 14 K。仅子区唯一不能排除其他解，
需结合原全域唯一性才可收紧同一周期解的温区。

### Constant illumination on the whole time axis / 全时域恒定照明

[15O](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238434623).
Run `python -I tests/guided_pulse_steady.py` and
`python -I examples/guided_pulse_steady.py` with python-flint.
Call `guided_pulse_steady.envelope` with constant peak_mW under the
same fixed offsets and independent material uncertainties as 15D.
Here the drive has been on for the entire past. There is no prescribed
initial state.

Start with a zero film rise floor. For any hypothetical bounded
whole-line solution in range use the phase-corrected 13AC absorption
lower bound from that floor to 20 K. Its static heat response bounds
the solution from below by heat positivity and passive decay from
the infinite past. For integrated cell lower powers pⱼ numbered
from the rear starting at zero, lower-bound the film rear by

    (Rs + Rc) ∑ pⱼ

and the front by adding Rf ∑ j pⱼ / segments. Use minimum resistances.
If the front exceeds 20 K there is no such whole-line solution.
Otherwise round the rear down to mK and repeat when it improves.

Each new film floor is also preserved by the heat map on profiles
satisfying it, since those profiles satisfy the preceding floor.
The support keeps its zero lower bound. Center the optical derivative
calculation on the remaining film interval and test the upper bound
and contraction. If both pass the unique bounded in-range solution
is steady by time translation. An exclusion gives neither an exit
time from bath startup nor an out-of-range temperature.

At both precisions, constant 1 and 2 W from 15D are excluded in
two and one steps, respectively. Constant 600 mW is unresolved.
The 400 and 500 mW holdouts have a unique steady solution, 800 and
900 mW are excluded. For 700 mW, 64 segments remain unresolved
and 256 exclude at step 9 with front lower bound above 20.001 K.
Additional 160-bit calculations at 128 and 512 segments respectively
remain unresolved and exclude with a lower bound above 20.046 K.
These are comparisons conditional on staying within the material law.

恒定照明持续整个过去，膜内温升下限逐次抬高。由最小热阻与逐深
吸收下界推得前端必超 20 K 时排除此类全时域解。否则在剩余
温区检验上界和收缩。原 1、2 W 分别两步和一步排除，600 mW
未决。留出 400、500 mW 唯一稳态，800、900 mW 排除。
700 mW 用 64、128 格未决，256、512 格排除。不能据此预测
从浴温启动的越界时间、温区外温度或发散。

### Upper bound with optical phase / 保留相位的稳态上界

[15P](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238494648).
Run `python -I tests/guided_steady_phase.py` and
`python -I examples/guided_steady_phase.py` with python-flint.
Call `guided_steady_phase.compare` with the 15O inputs plus the
positive integer pieces. Use the 15O floor and contraction ratio
on the original full uncertainty range. Partition only the fixed
thickness into equal closed intervals for the upper heat estimate.

With the 13AC normalized optical field v, first correction u, total
change magnitude at most e and remaining corrections bounded by z,
bound the squared field above by

    |v|² + 2 Re(conj(v) u) + 2 |v| z + e².

Reuse the phase-sensitive first-order integral with the upper
endpoint for a nonnegative coefficient of |v|². Also cap by
(|v|+e)². For each cell multiply by the absorption factor with
upper real and imaginary index offsets. Their product increases
through 320 K, where the two upper indices are 2.0401 and 0.1601.
Combine with the largest resistance to bath in that cell. Require
all thickness intervals to pass, or retain the previous global bound.

At constant 600 mW and 256 segments, one, four and sixteen pieces
give rise bounds below 21.073, 20.112 and 19.885 K respectively.
Only the last certifies a unique steady in-range solution. At 64
segments all three are unresolved, with 20.078 K as the last upper
bound. The 500 mW control remains certified. The 650 mW holdout
stays unresolved. Both precisions agree. Independent transfer
matrices check individual cell powers. No startup claim follows.

全厚度共用原温升下限和收缩比，固定实厚的子区间内单独限制光学
吸收上界，保留一阶复相位并计入剩余场和总场变化平方项。
600 mW、256 格、16 片可证温区内唯一稳态，温升低于 19.885 K。
64 格三档均未决，500 mW 保持可证，650 mW 未决。
未据此判断启动过程。
