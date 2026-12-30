# Coherent line pupil above a substrate / 基底上方相干线聚焦

```json
{"task":"subfocus","source":"synthetic line pupil","device":{"wavelength_nm":532,"pitch_nm":20,"indices":[[1.3,[1.45,0.02],1.3]],"substrate_n":1.5,"gap_nm":30,"polarization":"TM"},"power_W":0.001,"length_y_m":0.00001,"pupil":[{"amplitude":[1,0],"range_deg":[-45,45]}],"focus_nm":[0,-40]}
```

Run `python -m os_photonics < request.json`. Use the same geometry,
indices, polarization and limits as [substrate2d](substrate2d.md).
Omit angle_deg and numerical controls in device. The gap is measured
from the last cell face. The dielectric interface lies at z=0 with
substrate at positive z. focus_nm gives x,z of the reference focus
in the absence of reflection and the device. The strip is invariant
along y. power_W illuminates length_y_m. Both values are required.

Specify ordered nonoverlapping forward angular bins in degrees from +z
toward +x. The complex amplitude is per radian, including any incident
apodization. Normalize A by ∫|A|² dθ = 1. Each plane wave carries
phase exp(−ik[x_f sin θ + z_f cos θ]) in the input, with k the host
wave number. For TM its electric vector is (cos θ,0,−sin θ).
Add all direct and reflected drives before solving the integral equation.
The incident angular field has integrated normal width 2π/k by Parseval,
so multiply all cross sections from this drive by k/(2π).

upper and lower each report fractions of incident power. Add the
specular background and radiated amplitudes **before** squaring.
For scattered angular amplitude iF/(4π), integrate the cross term
−Im(B* F)/(2π) in the outgoing angle with B the background amplitude.
On transmission B includes the angular Jacobian v/w in the notation of
[substrate2d](substrate2d.md). The supercritical fraction is already
in lower.scattered. It has no direct counterpart. Total interference
should cancel extinction. cells is absorbed fraction per [z][x].
generation_W_m3 assumes uniform deposition in each extruded cell.

panels (1–24, default 4) controls angular and Sommerfeld quadrature.
Double it and check changes in hemisphere totals, supercritical fraction,
cell absorption L1, flux balance and extinction closure against absolute
atol (default 1e−6). panel_phase above 2π also flags unresolved focus
translation. The check excludes spatial grid refinement, background
model errors and unobserved narrow angular features.

例中入射 1 mW，上半空间背景 29.089 μW，器件辐射 0.117 μW，
相干交叉项 −2.930 μW，合计 26.276 μW。吸收 0.330 μW。
[测试](../tests/subfocus.cjs) 包含窄瞳平面波极限、折射率匹配时
单格的解析 TE/TM 投影、奇对称 TE 瞳的中心暗点，以及瓦数与体热源换算。
每个格内的密度近似均匀，未计算三维有限长度端部效应。

## Direct thermal contact / 直接热接触

For zero gap and a fully filled device region, use
`os_photonics.support.support(calculation, substrate_cells=4, film_W_mK=1.,
substrate_W_mK=1.5, contact_m2K_W=2e-8, bath_K=300., refinement=2)`
on the complete subfocus response. Pass the returned problem to
`os_physics.solve` as in [support_heat.py](../examples/support_heat.py).
The [exchange workflow](../.github/workflows/exchange.yml) pins Physics.

The bench origin used for the optical phase is at the interface center.
The thermal grid starts at the minimum corner. x runs fastest and z
increases into the substrate. substrate_cells counts original pitch
lengths. refinement subdivides x and z only. The optical source is
constant within each original cell. The transparent substrate is optically
semi-infinite but thermally terminated at a finite z+ face. All other
faces are insulated. Assign homogeneous thermal properties to each side
separately. The caller must establish these assumptions independently.
A void encoded as an optical index is not a thermal interface here.

At area A, total power P gives a mean interface jump P R/A, with
area-specific contact resistance R in m² K/W. The predicted mean front
rise adds the backing drop P d/(A k_sub) and Σ P_i h_i/(A k_film) for
each optical row's center distance h_i from contact. The returned
contact_index is the first substrate cell in the flattened grid.

`python examples/support_heat.py` 独立改变光学格距、热网格和接触热阻。
光学覆盖区为 60 × 40 nm，沿 y 延伸 10 μm，基底热厚 80 nm。
吸收区宽 20 nm。接触两侧格心温差还包括半格导热温降，不能直接当成
接触温跃。前表面均温的独立解析对照不保证最高格心温升已经收敛。

## Glass-side coherent pupil / 基底侧相干照明

Set device.incidence_side to "substrate" and specify the pupil in glass,
angles from −z toward +x. Interpret focus_nm as the reference focus in
uninterrupted glass. The incident phase is
exp(−i m k [x_f sin θ − z_f cos θ]), m the substrate/host index ratio.
Split bins at both critical angles and use a sine-squared change of
variable on each interval to resolve the square-root endpoints.
Each mode has the [equal irradiance convention](open2d.md) and the
incident normal width is 2π/(m k). Convert scattered widths to fractions
using m k/(2π). The transmitted specular power includes the angular
Jacobian. An evanescent component drives the device but contributes
no direct upper power. lower includes specular interference, while
supercritical still counts only scattered lower power above the cutoff.

Run `python benchmarks/open_plate.py`. With the 60 nm strip 30 nm from
the surface, choose two uniform bins [−58°,−44°] and [44°,58°], with
relative sign −1 or +1, 1 mW over 10 µm along y. At 20 nm pitch
the **single lossy center cell** lies on the TE antisymmetry node for
the negative sign. The discrete absorbed power vanishes there and rises
to 0.44615 µW for the positive sign. TM gives 0.19634 and 0.08167 µW
respectively because its two components have different parity.

负号时中心单点的 TE 吸收为零只对本离散模型成立。有限宽度吸收区会采到
节点两侧的光场。两种相对相位的吸收均值等于单侧照明结果。另用 55° 窄瞳
对照平面波、30° 至 58° 跨临界角光瞳检查背景与散射干涉。无真实样品数据。

Keeping the lossy stripe at 20 nm width and refining the pitch to
10, 6.67 and 5 nm resolves 1.960, 2.320 and 2.446 nW respectively
for the odd TE pupil. Converged angular quadrature at the starting
mesh did not resolve this spatial bias. The last change is not an
error bound.

### Glass detector partition / 玻璃侧分角接收

For glass incidence, add `glass_edges_deg=[-90,-58,-44,0,44,58,90]`
at the top level. Supply strictly increasing edges spanning the full
hemisphere, at most 64 intervals. The **outgoing** angle runs from
+z toward +x in glass. Specular return keeps the incident signed angle.
Each glass_bins entry gives background_W, scattered_W, interference_W
and total_W. The total integrates the squared coherent sum of the
specular amplitude and i√m F_lower/(4π) in angle. The quadrature
splits at both critical angles and each pupil discontinuity. The
diagnostics include the L1 change of bin powers and the discrepancy
from the separate full-port calculation, normalized by incident watts.
Check small dark bins individually. These ideal angular collectors
exclude aberrations, detector gain and angular blur.

以 30°–58° 均匀玻璃光瞳、焦点 [20,−40] nm、1 mW 入射为例。44°–58°
占一半角宽且全反射，故背景恰为 500 µW。TM 方格修正算例在 20 nm 格距下
给出约 +0.04617 µW 散射、−3.19075 µW 干涉和 496.85542 µW 总功率。
相反角窗无直接背景。安装后运行 `python benchmarks/open_plate.py` 检查
镜像焦点、角度反号、各通道求和和独立端口积分。

### Portable angular power operator / 可离线读取的角区功率矩阵

```sh
python -m os_photonics.glass_response build < examples/glass_response.json > glass.json
```

```python
import json
from os_photonics.glass_response import predict
with open("glass.json") as f:
    model = json.load(f)
print(model["validation"])
print(predict(model, [[[.01,0],[0,.02],[0,0]], [[0,0],[0,0],[.01,0]]]))
```

The predict CLI reads `{"model":...,"modes":...}` on stdin. Prediction uses
the Python standard library only. Another reader can use the following
contract. Keep the source, input including the device grid, focus and
detector edges, and solver revision with the model. One wavelength, one
polarization, one to six ordered disjoint glass angle bins. The phase
reference is the nominal glass focus and the convention is exp(−iωt).
Basis j has constant angular amplitude 1/√Δθ over its interval (radians),
with the specified focusing phase. Matrix entries and coefficients use
[real,imaginary]. Each row c of modes is one coherent drive in √W.
Different rows add incoherently. Incident watts are Σ c†c. Detector
watts are Σ c†Hc for each dimensionless Hermitian matrix H. The glass_i
indices start at zero. All glass bins, upper radiation and absorption
partition the input. No output phase is modeled.

For each pair, normalized drives (eᵢ+eⱼ)/√2 and (eᵢ+i eⱼ)/√2 give the
diagonal mean plus Re Hᵢⱼ and minus Im Hᵢⱼ respectively. Build invokes
n² basis solves plus one additional drive, saving its signed prediction
minus direct fractions and the largest solver metric. For one bin the
extra drive checks scaling only. The reader checks Hermitian structure,
positive semidefiniteness with a 1e−8 diagonal allowance and closure
within 1e−8 per entry. No clipping or projection of the recorded data.

矩阵只覆盖指定角区内的恒定复幅度和指定聚焦相位。改变器件、焦点、偏振、
波长或角区需要重新构建。留出误差检验矩阵重放。原始场的角积分、网格、
材料误差需另行评估。示例总入射 0.6 mW，包含两个互不相干模式。

### Compare two operators / 全角区输入的最大变化

`compare(reference, candidate, "absorbed")` from os_photonics.glass_response
also accepts "upper" or a glass_i channel. The compare CLI reads keys
reference, candidate and channel. Match wavelength, polarization, angular
basis, exterior media, invariant length, reference focus and detector
partition. The caller must check whether any geometry or material changes
are intended. For a mesh comparison, keep the physical geometry fixed.

For any one-watt drive the signed change is c†(H_candidate−H_reference)c.
Bisect both signs of the extreme Rayleigh quotient. An unsuccessful
Cholesky pivot of the shifted matrix supplies a trial vector via the
leading triangular solve. Re-evaluate its signed change with both saved
operators. The interval reports the largest **absolute** change per watt
with numerical padding. It also covers incoherent sums of total power one.
Each channel can require a different maximizing pupil. Floating point
diagnostics only. This does not bound either model's continuum error.

运行 `python benchmarks/open_plate.py`。在 20 nm 和 10 nm 两个离散模型间
找到吸收差最大的复角谱并分别重新求场。另用对角线相同、纯虚非对角差为
±0.2i 的解析矩阵检查。只比较各角区单独入射会漏掉 0.2 的最大功率份额差。

### Two populated bins / 双角区部分相干

For the example operator, with equal incident powers on the two outer
bins, use the calibrated dark windows to bound the absorbed power.
The middle input bin remains dark.

```python
from os_photonics.glass_response import constrain
q = dict(source="synthetic", powers_W=[.0005,0,.0005], readings=[])
for name, nW in [("glass_2",19.8738122),("glass_3",24.4159837)]:
    q["readings"].append(dict(channel=name,saturated=False,
        range_W=[(nW-.2)*1e-9,(nW+.2)*1e-9]))
    print(constrain(model,q)["channels"]["absorbed"])
```

The constrain CLI takes model and request. With exactly two known positive
input powers, all physical correlations γ=E[cᵢ* cⱼ]/√(PᵢPⱼ) fill the unit
disk. A response changes from the incoherent sum by
2√(PᵢPⱼ) Re(Hᵢⱼ γ). Each hard reading cuts out a strip. Enumerate disk
supports, line-circle contacts and line intersections to get extrema and
their γ witnesses. Membership tolerance 1e−12 in normalized coordinates.
Unknown saturation or missing feasible witnesses can return unresolved.
Treat near tangencies and weak sensitivity with caution.

合成 γ=0.6+0.3i，吸收留出值约 102.425 nW。没有读数或只有一个暗窗时
无法确认吸收不超过 110 nW。两个暗窗各给 ±0.2 nW 硬界后，吸收在
101 至 104 nW 内。示例以两个互不相干的复驱动重放每个端点。只在给定的
20 nm 离散模型和已知输入功率下成立，未计网格与材料误差。各输出极值可能
对应不同相关系数。

### Joint channel readings / 联合读数

Optional request.readouts defines new names with signed weights on the
original channels in [−1,1], e.g. `{"difference":{"glass_2":1,"glass_3":-1}}`.
Combine responses **before** taking extrema. A hard range_W on a difference
can include negative values. A summed reading needs its own calibrated
error on the sum, including background removal, gains and common drift.
Individual error bars do not imply an equally small error on the sum.

The installed example reuses the very same two synthetic dark readings
on the 20 nm model that generated them and on a 10 nm discretization.
All individual radiated-channel intervals overlap, while their joint
sum separates the two predictions by over 0.8 nW. Full collection with
an assumed ±0.2 nW error on 1 mW could distinguish these discrete models
in this example by energy balance. This is a demanding hypothetical
calibration. No such hardware precision or completeness is established.

固定合成参考读数，TM 中心吸收区保持 20 nm 宽。20 nm 网格预言约
101.692–103.157 nW，10 nm 网格约 104.013–105.489 nW。两者都满足
110 nW，若要求 104 nW 则判断相反。各自拟合时允许不同的相干系数。
该例不能说明粗网格更准确，读数本来就来自粗网格。两次求解均未给出连续极限误差。

### Raw photoelectron counts / 原始光电子计数

```python
from os_photonics.glass_response import count
q = dict(source="synthetic rounded means",noise="poisson",stationary=True,
         alpha=.05, powers_W=[.0005,0,.0005],shared_qe=[.45,.55],
         frames=[dict(channel=c,electrons=k,seconds=1e-5,
                      dark_mean_e=[4,6],saturated=False)
                 for c,k in [("glass_2",266130),("glass_3",326953)]])
print(count(model,q)["channels"]["absorbed"])
```

The count CLI accepts model and request. Use one raw count per optical
channel, up to six. Assume stationary illumination and Poisson counts
including independent Poisson dark events with a bounded mean per exposure.
Supply a single quantum efficiency interval common to all detectors.
Do not pass dark-subtracted counts, ADC levels or read-noise data.

For n observed electrons invert μ−n+n log(n/μ) ≤ log(2 N/alpha)
outwards for the mean (zero-count upper endpoint log(2 N/alpha)).
Bonferroni gives simultaneous coverage at least 1−alpha for N preselected
counts under the model. Subtract the dark mean interval and convert by
photon energy over exposure time to [lᵢ,hᵢ] bounding QE·Pᵢ. A common QE
requires lᵢ Pⱼ ≤ hⱼ Pᵢ for all pairs as well as compatibility with the
calibration interval. Keep these linear constraints in the correlation
disk. No posterior probability is assigned to individual solutions.

合成计数由期望值取整，未随机采样。固定 20 nm 离散模型、已知量子效率
0.5 时，0.1 µs 至 10 µs 的吸收区间明显缩小。若共同效率范围为
[0.45,0.55]，10 µs 仍可超过 110 nW。统计覆盖假设不包含网格偏差、
效率漂移、饱和与未知暗计数误差。饱和或未确认平稳时保留未决。

### Efficiency transfer and endpoint checks / 参考通道与端点复核

Before calling count above, optionally supply one separate same-line
calibration exposure. The optical power interval at the detector must be
known independently.

```python
q["reference"] = dict(source="synthetic transfer standard",power_W=[29.9e-9,30.1e-9],
    wavelength_nm=532,electrons=401728,dark_mean_e=[4,6],seconds=1e-5,
    max_qe_change=.001,saturated=False)
print(count(model,q)["channels"]["absorbed"])
```

Include this count in the simultaneous confidence allocation. Divide
its dark-corrected interval by the reference power interval, intersect
with physical efficiencies, expand by max_qe_change (absolute, not
relative), then intersect with shared_qe. The example bounds the upper
absorption below 105 nW. Allowing 0.06 absolute drift admits values
above 110 nW again. qe_at_limits gives a common efficiency for each
endpoint subject to 1e−10 numerical tolerance.

微弱通道的矛盾可能远小于总功率的 1e−13。恒定响应与读数在舍入尺度
不相容时保留未决。每个端点重新计算所有通道的效率交集。两个功率份额
均为 5e−14 的理想通道在 1 mW、1 s 下读到 25 和 100 电子时，所需效率
区间不相交。两路都为 25 电子时存在共同效率。此项仅检查数值判定。

### Incoherent detector pickup / 非相干串光

In count, each frame can specify pickup, a dictionary of fractions of
the **original optical powers** arriving at that detector. A frame named
glass_2 defaults to {"glass_2":1}. Supply pickup_source on the request
when specifying any pickup explicitly. Fractions in each original channel
must sum to at most one across the simultaneously collecting detectors.
Missing power is unobserved. Use this only for calibrated power mixing
after angular separation. Coherent field leakage requires phase data.
The shared efficiency applies after collection. Outputs retain the
original optical channels.

For the same synthetic pupil and correlation, use a 10 µs exposure,
QE 0.5 and dark mean [4,6] electrons. Rounded counts 333023 and
393943 come from the following rows.

```json
[{"channel":"glass_2","pickup":{"glass_2":1,"glass_1":0.00001}},
 {"channel":"glass_3","pickup":{"glass_3":1,"glass_4":0.00001}}]
```

每个邻近亮窗约 0.5 mW，十万分之一的串光已相当于 5 nW。
忽略串光会将吸收估至约 121 nW。使用合成标定矩阵后，区间包含
102.425 nW 且上界低于 110 nW。此处假定串光比例已知。另以无条纹、
全反射、理想暗窗复核零信号，不能把一秒内 100 个无暗背景电子视为相容。

### Independent pickup intervals / 串光系数的独立误差

A pickup entry may also be [low,high]. Require the sum of upper fractions
in each original channel to be at most one, so all combinations are
passive. Do not use this as an exact model for coupled calibration errors.
For fixed coherence, write the detector's achievable power range [Lᵢ,Uᵢ]
using the respective pickup limits. Before applying efficiency, every
intermediate value is attainable by linear interpolation. Replace the
pairwise tests by lᵢ Lⱼ ≤ hⱼ Uᵢ. Recheck all intervals with the same
efficiency at each reported endpoint.

把两行中的 0.00001 依次改为 [0.000008,0.000012] 和 [0.000005,0.000015]。
其余观测固定。较窄的串光标定给出约 98.276–106.575 nW，较宽标定给出
92.784–112.067 nW。只有前者能在所用置信区间和模型下支持 110 nW 限值。

### Shared angular registration / 两窗口共用角度零点

Use `python -m os_photonics.glass_response register < registration.json`
with `{"model": ..., "request": ...}`. The request has `source`, `powers_W`
(two populated bins), `offsets_deg` (2–65 increasing nodes covering the
continuous offset interval), and up to 16 simultaneous `windows`, each e.g.
`{"range_deg":[-44,0],"range_W":[1.96738e-8,2.00738e-8],"saturated":false}`.
Build the model with **every** nominal endpoint plus each grid offset
included in glass_edges_deg. Positive offset moves both limits toward +x.
Require a common source state, absolute hard power bounds and ideal angular
windows. This models a receiver moving relative to a fixed pupil.

For each offset cell [u,v] and window [a,b], [a+v,b+u] is always collected
(if nonempty), [a+u,b+v] always covers the collected rays. Nonnegative
angular intensity makes the former power no larger than the measurement
upper bound and the latter no smaller than the lower bound. Intersect these
necessary inequalities for all windows using one complex coherence.
If a relaxation is numerically unresolved, keep the unconstrained range.
Grid nodes use the exact shifted windows and return replayable witnesses.
`outer_W` covers absorption over the continuous offsets, conditional on
the model and floating point tolerance. Relaxed endpoints may be unattainable.
No witness alone does not rule out a solution between nodes.

安装后运行 `python benchmarks/open_plate.py`。沿用两个暗窗读数，零点误差
±0.0002°。对比两格与八格的外界，并逐一复算节点两端的相关系数及
实收功率。若只在节点搜索，可能漏掉中间位置。未合并网格离散误差、
探测器串光、光源漂移或统计噪声。

### A bright aperture as a registration reference / 增加亮区参考窗

合成 1 mW、20 nm 离散器件、两入射区各 0.5 mW，相关系数 0.6+0.3i。
在固定角度下积分，得到 −44° 至 0° 和 0° 至 44° 分别为
19.873812 和 24.415984 nW。各给 ±0.2 nW 读数误差时，若零点已知，
吸收为 101.692–103.157 nW。共同偏移 ±0.0002° 可使亮区边缘进入
某个暗窗，外界扩大到 88.615–103.157 nW，节点上已有低于 90 nW 的解。

第三个同动窗口 −65° 至 −51° 截取一部分亮区。给定读数
249672.003166 nW、绝对误差 ±10 nW，吸收下界约 100.826 nW，
可以在这个固定模型内确认超过 100 nW。若误差增至 ±50 nW，
存在小于 99 nW 的相容解。实际量程、线性和校准需另行核实。

复算时取 `offsets_deg = [i*0.00005 for i in range(-4,5)]`，
在 ±90° 之间插入 −65、−51、−44、0、44 各自加上所有偏移后的边界。
三窗不重叠。安装回放按每个节点的相关系数重新求和全部三个窗口。
这里的角度和功率精度只用于合成诊断，无仪器测量或精度保证。

The installed three-window check initially retained six infeasible cells
because a missing primal witness was inconclusive. For each excluded cell
with a triple certificate, verify nonnegative weights summing to one.
Sum the supplied normalized planes a x + b y ≤ c with these weights.
If the resulting right side is below −hypot(a,b), no correlation in
the unit disk can satisfy the joint readings. A single impossible plane
can still exclude a cell directly. Absence of a proof preserves the
unconstrained outer bound.

### Phase diversity / 相移复测

For `constrain` readings or `register` windows, `phase_rad` defaults to
zero. It is an exactly known phase step in [−2π,2π] on the higher-index
populated input. The multiplying field phasor is exp(+i phase_rad).
All records share the same initial correlation, incident powers and
receiver position. Rotate each linear constraint back before intersecting
the disk. Outputs and witnesses refer to the original **unstepped** state.
No unknown step error, motion or source drift is fitted.

再用两个暗窗曝光一次，去掉亮区参考窗。第二次给高序号入射区
加 π/2，相干系数由 0.6+0.3i 转到 −0.3+0.6i。读数变为
40.985953 和 19.642134 nW。仍按各 ±0.2 nW 和同一 ±0.0002°
安装偏移，原始吸收外界约 101.703–103.152 nW。若把相移记成
−π/2，四个读数联合不相容。用 `python benchmarks/open_plate.py`
复算，两个方向的符号由显式改变输入场的独立回放检查。

### Shared phase calibration / 共用相移标定误差

For `register`, optional `step_errors_rad` lists ordered nodes spanning a
common additive phase error in [−π,π]. Default [0]. Each window **with**
`phase_rad` receives the same offset, including an explicit zero setting.
Omit the field on unstepped observations. At most 33 error nodes and
256 angle/phase node pairs. Returned witnesses include both coordinates.

对每个相移误差小区间，中心值为 e，半宽为 δ。将读数约束转到
名义相移加 e 的坐标。任意 |γ|≤1 的交叉项变化量不超过
2√(P₁P₂)|H₁₂|·2 sin(δ/2)，H 是当前必收窗或覆盖窗的功率矩阵。
这给出保守外界，不能保证区间端点可达。相移与角度误差均连续，
只有节点上的可行解直接用于复算。

上例允许 ±0.1 rad 相移标定误差。单格下界 97.534 nW，
同一标定范围分八格后下界 99.067 nW，比精确相移情形更宽。
收紧来自更准确地保留共同偏移约束，未增加测量信息。

If the calibration interval includes zero, also test that nominal phase for witnesses without changing the continuous outer cells.
