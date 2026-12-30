# Coherent line focus / 相干线聚焦

After installation run `python benchmarks/line_focus.py` or

```python
from os_photonics import solve
case = solve({"task":"examples"})["linefocus"]
out = solve(case)["result"]
print(out["status"], out["collected_W"], out["heat"]["grid"])
```

device specifies [open2d](open2d.md) without angle_deg or absorption.
The object is invariant along y. Assign power_W to length_y_m, with the
simulation grid centered at center_m in bench coordinates and source a
provenance label. All examples are synthetic. Forward pupil bins are ordered,
nonoverlapping angle intervals (degrees from +z toward +x in [−90,90])
with complex amplitude [real,imag] per radian of Ey (TE) or Hy (TM).
Unspecified bins are dark. The optional focus_nm = [x,z] is a displacement
relative to the object center, implemented by a negative plane-wave phase.
Use exp(−iωt). No evanescent illumination or finite-y effects.

Normalize the angular spectrum A to ∫|A|² dθ=1. The incident field is
the integral of A exp(i k·r) over angle. Parseval in x cancels the normal
flux cosine against dkx/dθ, giving a reference width 2π/k (host wavelength).
reference_W_m2 scales this width to the specified power. It is not peak
irradiance. heat contains SI fields and the grid from open2d.

Solve once for the coherent incident field. With the open2d far-field
convention, the outgoing angular amplitude is A+iF/(4π). Integrate
its squared magnitude for transmitted_W and reflected_W. collected_W
is the forward subset inside collection_deg. Scattered power alone omits
the interference term. Integrate Im(conj(A) F)/k for extinction width.
flux_balance_error_W uses the discrete contour and balance_error_W
uses continuum angular radiation. Both require separate checks.

panels sets the target midpoint count per 180°, rounding each pupil
segment up independently. Collection weights partially intersected bins
by angular overlap without changing the incident field. Refine panels
for displaced beams and narrow features. Also vary pitch, PML and padding.
Converged describes the linear solve only. On the L-shaped TM sample
32→64 panels changes absorbed power from 3.6935 to 3.6914 µW. At 32
panels the continuum balance residual is 33.1 nW despite a discrete
residual below 1 pW. The cylinder benchmark uses analytic Fourier moments
of the uniform pupil with independent cylindrical scattering amplitudes.

给定沿 y 的归一化长度及对应输入瓦数。角谱按弧度积分，各段复振幅先相干
叠加再求解。输出前向功率包含入射和散射的干涉项，不能仅累加散射强度。
采集角区间的边缘面板按交叠比例计算。收敛状态只针对线性方程，另需检查
瞳面角度积分、空间网格、开放边界及连续远场的功率闭合。热源按台架坐标
和 SI 单位输出，位移只改变焦点相对器件的位置。

## Thermal moment check / 热源一阶矩

Install the [paired snapshot](../README.md) and run `python examples/focus_heat.py`.
Use `from os_photonics.subcell import quarter_grid` and pass either a linefocus
heat object or an open2d absorption object. quarter_grid returns a bench grid
with the same corner and y length, halved x and z spacing, x-fastest W/m³.
TE center power divides evenly. For TM allocate each staggered half-cell loss
equally to its two quadrants. moment_change_W_m is the change from assigning
all power at parent centers. This is a uniform half-cell reconstruction,
not a field refinement or localization of material within a curved cell.

Two identical absorbing regions exchange roles under opposite ±π/2 pupil
phase steps. Compare source watts, reflected x centroid about the object
center, heat rejected at the fixed left face and mean far-face temperature.
With homogeneous conductivity and insulated other boundaries the latter
rise equals the source first moment about the fixed face divided by area
and conductivity. The equal-power constraint alone cannot test the mapping.

双半瞳相对相位反转使左右热源交换，吸收总量不变。把 TM 每个交错半格的
功率均分到对应两个四分之一格，保留左右和前后偏置。示例以左边界为原点
独立核对一阶矩与远端平均温升，其他各面绝热。这里只检验热源映射，
未解决真实材料内部的亚格场。

## Opposed coherent pupils / 相向相干照明

```python
from os_photonics import solve
q = solve({"task":"examples"})["linefocus"]
for pol in ("TE","TM"):
    device = dict(q["device"], polarization=pol, indices=[[[1.25,.05]]])
    for sign in (1,-1):
        reverse = [dict(range_deg=[-45,45],amplitude=[sign,0])]
        r = solve(dict(q, device=device, opposed_pupil=reverse))["result"]
        print(pol, sign, r["absorbed_W"], r["balance_error_W"])
```

Give opposed_pupil as 1–128 additional bins using the same ordering,
units and global Ey or Hy basis as pupil. Local angle α means global
180°+α. Its wavevector is proportional to (−sin α,−cos α) in (x,z).
Both pupils use the same focus_nm and phase reference. Normalize the
sum of their incoming powers to power_W. Do not subtract counterflow.
The coherent sum drives one Maxwell solve. A change of direction
reverses the electric field associated with fixed Hy at normal incidence.

With opposed_pupil present the output reports forward_in_W and
backward_in_W by propagation sign, forward_out_W at +z and
backward_out_W at −z. The original transmitted_W and reflected_W
labels are omitted because each output can contain both paths.
collection_deg remains on the +z side. With only pupil present the
original contract remains unchanged.

At 1 mW total on a **single discrete cell**, even and odd TE give
about 8.2894 µW and zero heat. Odd Hy has a node but a large electric
field, giving about 4.4806 µW versus 0.1575 µW for even Hy. Mirror
symmetry requires equal outputs for either parity. The average of
the two absorbed powers equals the single-sided result. The nonzero
TM even response depends on discretization. Inspect both flux and
far-field residuals before using these numbers. This is a symmetry
control, with no continuum accuracy claim.

相向入瞳的局部角度加 180° 得到全局角度。按两侧入射功率之和归一化，
共用相位原点和焦点。相加的是相干场。TE 用全局 Ey，TM 用全局 Hy。
反向传播时相同的 Hy 在正入射下对应相反的电场。输出按传播方向区分两侧，
接收角仍在 +z 侧。单格算例仅检查奇偶性和功率账目，不能据此确定连续介质吸收。

### Finite disk under a standing wave / 驻波中有限半径圆柱

Reproduce with `python benchmarks/line_focus.py`. A pupil rotated by π
multiplies angular moment m by (−1)^m. Multiply the original moments by
(1 ± (−1)^m)/√2, including the incident term in forward collection
with amplitude reduced by √2. Integrate the harmonic reference over
the ±20° detector with 256 and 512 midpoint pairs. Their difference
is below 1e−7 of incident power.

| Mode and sign | Harmonic absorbed fraction | 8 × 8 disk | Harmonic collected fraction | 8 × 8 disk |
|---|---:|---:|---:|---:|
| TE + | .100525 | .100273 | .119818 | .119377 |
| TE − | .041326 | .042085 | .211193 | .210892 |
| TM + | .028354 | .027459 | .214500 | .214746 |
| TM − | .044246 | .045113 | .207040 | .206352 |

Radius 80 nm, n=1.5+0.04i at 532 nm in air. Opposed odd TE illumination
has a zero at the center but deposits energy elsewhere. The parity
average recovers single-sided absorption and scattering, not generally
one-sided collected power. These errors compare two models for the
specified example. In particular, small flux residuals do not imply
agreement with the cylindrical boundary solution.

相向两束取同号时只激发偶数阶，反号时只激发奇数阶。有限半径的圆柱跨越波节，
即使 TE 中心场为零，也有约 4.13% 的吸收。分别核对全空间散射、吸收和有限
接收角功率。以上使用空气背景与合成折射率。

### Two isothermal contacts / 两端恒温导热

Run `python examples/focus_heat.py` with OS Physics at
c02eef56d1c519d8b876d8063dbd834e85165fa2. Two 30 nm lossy regions
are separated by a 60 nm transparent gap. The object spans 30 nm in
x and 1 µm along y in the thermal model. Only optical constants vary.
Conductivity is uniform 1 W/(m K), including the gap. Both z ends
are at 300 K and remaining faces are insulated. Use a common bench
frame, z increasing from the first to the last row.

Send opposed pupils with relative phase +π/2, then −π/2, in the stated
Ey or Hy basis. Compute contact heat from the adjacent cell temperatures
with half-step resistance. Independently weight the quarter-cell source
powers by their distances from z− divided by the full depth. The sum
equals heat to z+ for homogeneous conduction under these boundaries.
Check the sum of both contacts against integrated absorption. Reversing
phase exchanges the two contacts and outgoing optical sides at fixed
total absorption. Equal Hy and Ey phase commands refer to different
electric-field phases. This is a synthetic source-mapping test.
Optical far-field residuals and spatial grid dependence remain separate.

正负四分之一周期相移使两端热流互换，总吸收相同。光学间隙也采用相同导热率。
对照两端半步热阻、热源深度一阶矩和总功率。输入为合成的全局 Ey 或 Hy，
两种偏振的同号相移不代表电场在反向传播时具有同一相对相位。

### Averaging relative phase / 相位驻留与部分相干

```python
from os_photonics.opposed import sample, average
case = {"task":"linefocus","source":"synthetic","power_W":0.001,"length_y_m":0.000001,"center_m":[0,0,0],"device":{"wavelength_nm":532,"pitch_nm":30,"indices":[[[1.3,0.04]],[[1.2,0.01]]],"polarization":"TM","padding_cells":2,"pml_cells":5},"pupil":[{"range_deg":[-45,45],"amplitude":[1,0]}],"collection_deg":[-20,20],"opposed_pupil":[{"range_deg":[-45,45],"amplitude":[1,0]}]}
packet = sample(case)
out = average(packet,[.6,.4],source="synthetic 3:1 dwell")
print(out["absorbed_W"],out["collected_W"],out["grid"])
```

Keep both pupils, relative powers, detector and medium fixed. Multiply
the opposing pupil by exp(iφ). In a linear system each power has form
a + b cos φ + d sin φ. Four solves at 0, π/2, π and 3π/2 recover these
coefficients in watts. Save the packet as JSON. Its device field contains
the original setup. The reader uses only the standard library and
requires the moment [mean cos φ, mean sin φ] inside the unit disk.
Use exposure-weighted **intensities**. No detector saturation, material
feedback, amplitude fluctuations or nonstationary optical transients.
The result includes a quarter-cell thermal grid in W/m³ and the optical
power residual. quadrature_mismatch_W sums absolute differences of
opposite-pair sums divided by four over channels and cells. It checks
linearity consistency, not angular or spatial convergence.

The example dwells three quarters at a phasor 0.6+0.8i and one quarter
at 0.6−0.8i. Neither phase was used for the four solves. Compare the
weighted direct solutions for each outgoing side, collector and every
heat cell. The example uses a small absorbing boundary for a consistency
test only. Unknown phase histories do not determine a unique moment.

固定双向入瞳和功率，反向入瞳统一附加相位。四次求场得到各通道和各热源格的
常数、余弦、正弦系数。输入曝光权重下的平均余弦和平均正弦。示例两相驻留
比例 3 比 1，另用两次独立全场求解核对，未由平均相位重构运动。

### Phase from a moving mirror / 带时间戳的相位输入

```python
from os_photonics import solve
from os_photonics.opposed import shutter
motion = dict(solve({"task":"examples"})["piston"], wavelength_nm=532,
              history_s_nm=[[0,-133],[.5,133],[1,-133]])
print(shutter(packet,motion)["nominal"]["absorbed_W"])
```

Apply [piston](piston.md) at the same vacuum wavelength to the
**opposed** path. Assume a separate normal-incidence mirror upstream
that changes only a spatially uniform phase. Add theta_rad as a
constant phase. No pupil shift or angle-dependent mirror motion.
The full-wave solve stays fixed. Use the complex signed mean phasor.
For the triangular input the phase covers −π to π uniformly and
the mean vanishes. Neither the mean displacement nor its RMS suffices.

For bounded motion, multiply the complex moment radius by the norm
of each cosine/sine coefficient pair. Intersect with the full phase
range. For a clock interval, use two quadrature projections of the
same motion, then bound the rectangle by a disk around the nominal
moment. For total heat sum coefficients before taking norms.
Coverage or interpolation failures stay unresolved. These are optical
powers averaged with the supplied exposure weights. A detector-only
gate does not shutter the heating of the sample. Never use its weighted
map as the physical time history for transient thermal calculations.

只在反向光路的上游施加正入射活塞相位，另加固定参考相位。未知采样间运动
或覆盖不足时保留未决。时钟区间用两个正交相位的外包构造复平面圆盘。
总吸收先求和再取模。若快门只作用于探测器，加权热源图不能代替实际加热历程。

### Common-clock weighted readings / 同钟差加权读数

`linear_readout(packet, motion, source=..., forward=1, backward=-1)`
from os_photonics.opposed bounds the difference of outgoing powers.
Optional dimensionless collected and cells coefficients weight the
+z collector and quarter-cell powers, with x varying fastest. Use
zero for excluded channels. The collector overlaps the +z hemisphere.
Adding both powers would double-count that aperture. For a uniform
thermal column with equal end temperatures, weighting cells by their
fractional depth instead yields heat to the +z contact.

Sum the coefficients to obtain a + b cos φ + d sin φ. Rotate the
piston phase by −atan2(d,b) and scale the scalar mean cosine by
hypot(b,d). This permits a single offset shared by all contributions.
linear_extrema_s, when available, applies to the piecewise linear
nominal motion. Motion allowances need not attain their own extrema
at those offsets. range_W can include negative values.

In tests/smoke.py an imposed 532 nm full phase turn in 1 s and a
quarter-second exposure have mean phasor magnitude sinc(π/4), with
sinc(x)=sin(x)/x. Center the ±0.125 s clock interval on maximum
output difference. The difference spans approximately 12.620–17.850 µW.
Independently shifting the outputs would admit 11.507–17.919 µW.

有符号权重先作用于各通道的常数和正余弦系数，再按同一活塞运动求极值。
接收窗是正向出射的一部分，应避免重复计功率。示例用整周匀速相位的解析积分
核对区间内部的极大值，分别对两侧取极值会引入无法同时达到的读数组合。

### Time order and thermal response / 加热顺序

Run `python examples/phase_history.py` with the same Physics pin as
focus_heat.py. Use the asymmetric TM case above with fixed incoming
watts. In one second move the upstream mirror from 0 to +266 nm
or −266 nm. Both histories sweep one full phase turn and give the
same mean phasor zero. Map all quarter-cell absorption into one
synthetic thermal node with capacity C = 1 µJ/K, conductance G = 3 µW/K,
initial and ambient temperature 300 K. This lumped model intentionally
discards spatial information. There is no gate, drift or feedback.

For signed frequency ω = ±2π rad/s integrate P(t) = a+b cos(ωt)+d sin(ωt).
The exact temperature rise after one turn of duration T is

    (1−exp(−G T/C)) [a/G + Re((b−i d)/(G+i ω C))].

Compare the physics engine's exponential update with constant mean
power over 8 and 32 consecutive subintervals. Each interval preserves
deposited energy. Check total input and heat balance independently
of final temperature. Exact refers to the specified thermal node driven
by the discrete optical response. The optical grid is held fixed.

两次反向位移在一秒内遍历同样的相位，平均热功率相同。热容有限且持续向环境
散热时，较晚吸收的能量对终温影响更大。逐段输入保持能量，再与指数卷积
解析式核对终温。该示例将全体吸收并入一个热节点，不推断空间峰值。

### Thermal load export / 逐时段热负载

`heat_history(packet, motion, times_s, node_centers_m, cell_nodes,
source=...)` in os_photonics.opposed returns extra_power_W (time
interval, then node), energy_J and the nodal minus quarter-cell first
moment moment_change_W_m in x,y,z order for every interval. Use a
prescribed linear piston with matching clock, wavelength and full
coverage. The thermal endpoints set the window. Omit window_s or match
them. Exclude detector gates and uncertain timing. Quarter cells
are given in x-fastest order. A single integer selects one zero-based node. Both
positions use the same bench frame in metres. Sum harmonic coefficients
by node, then integrate between thermal timestamps, preserving mirror
turning points. Keep the source record, node positions and assignments
with the optical request. A time-averaged load conserves energy but
can bias terminal temperature.

For example see phase_history.py. The opposite ramps each deposit
1.997372 µJ. The exact optical-drive convolution gives rises of
0.482743 K and 0.580512 K. Using 32 mean loads gives errors of
+0.000289 K and +0.000361 K. Using only one full-duration mean would
give both runs 0.632643 K.

按 x 最快的格序将每个四分之一格映射到一个热节点。坐标使用同一 bench
参考系和米。每段报告节点相对原格的三轴功率一阶矩变化、功率差和全程能量。
此映射没有恢复单元内部更细的场。温度误差还取决于热节点和时间离散。

A cell entry may instead contain one to eight [node,weight] pairs.
Require unique indices, finite nonnegative weights and a unit sum within
1e−12. Divide by the supplied sum to remove rounding drift. The center
of the weighted node positions determines the mapping moment error.
For example, on a rectangular x,z cross section, let u,v be fractional
coordinates of a quarter-cell center. Order nodes by x first, then z.

```python
allocation = [[0,(1-u)*(1-v)], [1,u*(1-v)], [2,(1-u)*v], [3,u*v]]
```

For the two-layer synthetic TM input, tests/smoke.py compares mapping
each depth layer to its center with distributing every quarter-cell
load to the four corners. The latter preserves all three first moments.
Moment preservation alone cannot establish local temperatures or heat
flux on a nonuniform medium. Each supplied weight must correspond to
the actual thermal discretization.

每格也可指定最多八个互异节点的非负分配比例。四角双线性分配能同时
保持总功率和三轴一阶矩。节点必须与实际热离散一致，仅靠矩守恒不能
推出局部温度或非均匀介质中的热流精度。

### Resolving a temperature difference / 端点温差

The second half of phase_history.py uses a linear thermal element
spanning z = −30 to +30 nm. Assign half the previous capacity and bath
conductance to each end. Link them by 1 µW/K. Distribute cell loads
with weights 1−u and u where u is fractional depth. Repeat after
replacing each quarter cell's depth with its optical layer center.
The temperature mean obeys the single-mass equation in both cases.
The signed difference T(+)−T(−) instead has capacity C/2,
conductance G/2 plus twice the link conductance, and is driven by
the sum of (2u−1) times the cell powers.

For the two mirror directions the continuous-time convolutions of
the quarter-cell source give approximately −0.02549 and −0.17222 K.
Compare to the 32-interval maps and the deliberately lumped depth
control. Exactness refers to the specified two-node equations with
the discrete optical source. It does not cover internal temperature
peaks, curved material interfaces or a real support geometry.

两端各分一半热容与环境热导，中间由 1 µW/K 的热导连接。直接按深度线性分配
与先合并到各层中心这两种做法的平均终温一致。端点温差由热源一阶矩驱动，
因而能检出总能量检查遗漏的位置误差。该对照只适用于给定的双节点模型。

### Inferring an unused response / 由读数约束未观测通道

```python
from os_photonics.opposed import predict
observations = [dict(channel=key, value_W=out[name], error_W=1e-9,
                     source="synthetic dwell", saturated=False)
                for key,name in [("forward_W","forward_out_W"),
                                 ("backward_W","backward_out_W")]]
print(predict(packet, observations, "absorbed_W"))
```

Use the fixed packet and out from the 3:1 dwell example. Each of
1–16 calibrated readings belongs to the same phase distribution.
The supported channels forward_W, backward_W, collected_W and
absorbed_W have the same meaning as the corresponding outgoing, aperture
and total absorption powers above. Use nonnegative watts with absolute
error_W. Require known unsaturated readings. Power calibration, optical
discretization and scatter in the pupil model require separate allowances.

Write x and y for the average cosine and sine. Each observation
restricts a + b x + d y to a strip in the unit disk. To project the
target, check free disk extrema and endpoints of every constraint
chord clipped by the other half planes. Return extremizing moments,
with small roundoff padding on the constraints. Near degeneracy
requires an independent precision check. Compatibility does not
establish a unique phase trajectory.

With ±1 nW error per reading, the forward side alone admits absorbed
powers spanning roughly 0.52–3.59 µW. Including the other side
narrows the range to about 1.12342–1.12741 µW. This inference is
conditional on the discrete synthetic model. Its far-field residual
alone is comparable to the assumed errors.

要求各读数对应同一次相位分布和相同光学模型，按绝对功率误差与单位圆盘
共同约束平均余弦和正弦。示例第二个方向使范围变窄。区间只表示模型内的
相容性，不能唯一恢复运动史。远场数值残差已与假设的读数误差相当。

### Comparing two discrete responses / 两种离散设置的共同相位

```python
from os_photonics.opposed import grid_change
other = sample(dict(case,device=dict(case["device"],pml_cells=8)))
print(grid_change(packet,other,"backward_W"))
print(grid_change(packet,other,"backward_W",observations))
```

Subtract the two coefficient vectors before optimizing over the unit
disk. change_W is signed (other minus packet) and moments gives the
extremizers. Hold all inputs fixed except panels, padding_cells,
pml_cells, pml_strength, rtol or max_iterations, or the uniform cell
replication described below. Optional readings constrain the
first packet only. This asks how much a prediction would change at
moments admitted by the original calibration. It does not refit the
second model or enclose the continuum value.

With 5 versus 8 absorbing cells in the asymmetric TM example, changing
the boundary alters the backward power by up to 2.73 nW. At the
specified 3:1 dwell, the change is about +1.15 nW. This exceeds the
assumed 1 nW instrument error. Keep the two error sources distinct.

比较两个模型时保持同一相位分布。给定校验读数时，先由第一种设置约束相位矩，
再求第二种设置相对第一种的有符号差值范围。这里没有重新拟合第二个模型。
开放边界变化的影响可能超过合成读数误差，仍不能由两种设置的差值推出连续解误差。

### Separating refitting and mesh changes / 区分重新拟合与网格误差

For explicit indices, grid_change also accepts a finer mesh obtained
by replacing every cell by an identical square block and dividing the
pitch by the same integer factor. No shifted boundaries, material changes
or disk approximations are allowed. Double both the padding and PML cell
counts here to keep their physical widths unchanged.

```python
fine = dict(case["device"], pitch_nm=15, padding_cells=4, pml_cells=10,
            indices=[[n,n] for [n] in case["device"]["indices"] for _ in range(2)])
refined = sample(dict(case,device=fine))
print(grid_change(packet,refined,"absorbed_W",observations)["change_W"])
print(predict(refined, observations, "collected_W")["range_W"])
```

At the true synthetic phase moment (0.6,0.4), refining the spatial mesh
changes the predicted absorption by about −123.60 nW. Fitting the same
two outgoing readings on the fine grid instead shifts the central phase
moment to approximately (0.52534,0.40655). Both fit those observations,
but the fine-grid fit misses the synthetic ±20° aperture reading by
about 3.94 nW at the center. With the ±1 nW reading tolerance the
third constraint rejects it. These data were generated **on the coarse
mesh**. The result exposes model error absorbed by fitting. It gives
no reason to prefer a coarse mesh for an actual instrument.

固定几何和边界层物理宽度，分别检查原相位下的吸收变化和再拟合后的孔径读数。
合成读数来自粗网格，细网格重拟合能匹配前两项却未通过第三项。这个对照说明
模型误差可能被拟合参数吸收，不能用合成留出结果断言实际器件应选粗网格。

### Shared incident monitor / 同一曝光的入射功率校准

```python
from os_photonics.opposed import efficiency
monitor = dict(source="synthetic total incident monitor",value_W=.001,
               error_W=1e-7,saturated=False)
print(efficiency(packet, observations, "absorbed_W", monitor))
```

Use simultaneous, linear, dark-corrected powers with positive lower
limits. The monitor measures total incoming watts. Both pupils scale
together with a fixed relative intensity. The moment must describe
the same exposure for all channels (power weighted if needed).
A saturated reading or one consistent with zero leaves this routine
unresolved. Separate channel drift and unknown pupil imbalance require
additional modelling.

Write t = nominal incident watts / actual incident watts. For each
affine nominal prediction P and reading v ± e, the permissible t lies
between P/(v+e) and P/(v−e). Require every lower limit to be below
every upper limit, including those from the incident monitor. These
are linear constraints on the same phase disk. Project the nominal
response and divide by nominal incident power to obtain **fraction**.
The two incident_W values are witnesses at the extrema, not a power
interval. Numerical padding and the precision cautions above apply.

In the previous example ±100 ppm on 1 mW widens the two-reading
absorption fraction to approximately 0.001024–0.001227. With the
withheld aperture included, both meshes now admit a fit. Tightening
the monitor to ±10 ppm excludes the finer mesh for this synthetic
dataset. This conclusion remains conditional on the discrete responses.

同一次曝光共用一个入射功率，把每路给出的功率比上下限两两比较，再求吸收率范围。
两个端点分别返回能解释读数的入射功率。示例中校准误差从 10 ppm 放宽到 100 ppm
会改变第三路留出能否排除细网格的结论。两束的相对强度必须已知且保持不变。
