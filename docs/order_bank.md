# Instrument diffraction bank / 整机衍射表

Install NumPy and Node 18+. Run from a matched checkout with a fresh filename.
安装后在对应检出目录执行，使用新文件名。

~~~sh
python -I -m os_photonics --python-example order_bank | python -I -m os_photonics.order_bank > cell.json
echo '{"lines":[{"wavelength_nm":600,"angle_deg":19,"azimuth_deg":31,"power_W":0.001,"jones":[[1,0],[0,0]]}],"axis":[0,0,1],"half_angle_deg":90}' | python -I -S os_photonics/order_meter.py cell.json
python -I tests/order_bank.py
~~~

order_bank.solve(**args) takes solver crossed or rcwa. Use the corresponding
[layered 2D pixel](crossed.md) or [1D segment](rcwa.md) geometry with
index values replaced by material names. Keep periods and layers fixed.
At each exact illumination node supply materials mapping names to n or
[n,k], real incident_n and substrate_n (default air), vacuum wavelength_nm,
angle_deg and optional azimuth_deg (zero for rcwa). No interpolation.
Keep source, material provenance and device recipe private where required.

固定周期与层结构，以材料名代替每格或每段折射率，各工况单独给材料表、
透明外介质和真空波长。入射角从 +z 起算，方位角从 +x 转向 +y。
严格匹配波长和有符号角度。导出的表含结构和材料，请保护私有配方。

Use exp(−iωt). Input s=(−sinφ,cosφ,0), p=s×direction. Each output
carries its own axes. The origin is the cell center on the first (R) or
last (T) face. Jones rows and columns are p,s power waves in [real,imag]
form. tolerance tests the combined Frobenius change across orders between
two increasing harmonics and a separate solver diagnostic (RCWA max_change
or crossed negative minimum loss magnitude if any). This does not bound
absolute errors. Retain both levels and check the actual collection cone.

order_meter.read(bank, **inputs) requires only standard Python and trusted
tables. Each line supplies a unit Jones vector and incident watts. Sum
incoherent lines and distinct orders inside a cone around a unit axis.
No mutual interference between lines or focusing optics. deficit_W
includes physical absorption and numerical error. Missing and unresolved
watts are separate and never assigned to the detector.

入射及逐级输出均按 p,s 功率波排列，反射相位参考首面，透射参考末面。
两级截断复矩阵合并差及求解器诊断分别检验，不能据此保证绝对误差。
独立脚本仅用标准库读取可信表，按单位轴与半角筛选，分列缺失与未决瓦数。
逐线非相干求和，功率缺口包括数值误差，不直接用作热源。

Without NumPy, the RCWA branch reports missing_dependency. Crossed banks
can still use Node and standard Python. 未安装 NumPy 时条纹分支报告缺依赖，
双周期分支仍可用。顶层 status 对所有节点汇总，接收时按节点判断。

## Manufacturing and holdouts / 制造与留出

Run with a new file / 使用新文件

~~~sh
python -I examples/grating_process.py study.json
python -I tests/order_process.py
~~~

order_process.solve accepts a common model (order_bank arguments except
geometry), designs mapping labels to geometries and scenarios mapping
names to one perturbation object per layer. List nominal explicitly.
Add depth_nm to thickness, dx_nm and (crossed only) dy_nm to absolute
layer shifts. For strips, edges_nm moves each internal segment boundary
toward +x, fixing the period. Screen each resulting thickness and each
individual segment width or pixel pitch against min_depth_nm and
min_width_nm. This conservative element rule does not merge like materials.

Each requirement gives a meter receiver and inclusive lower_W and upper_W
for collected power. Require all sampled scenarios. A classification
change between cutoffs or uncovered input leaves that check unresolved.
Use records[design][scenario]["bank"] with the standalone meter. Preserve
rejected geometries and keep holdouts separate. A holdout gives scenario,
receiver, source, kind, observed_W and absolute tolerance_W. The caller
must ensure independence. Finite scenarios do not certify yield or bound
intermediate deviations. Malformed requests and unsupported solves raise.

按候选和同一组工艺偏差逐项筛选。层厚与平移用增量，条纹各内部边界
独立位移，外边界不变。检查单段宽或像素间距，不合并同材质。要求所有
列出的工况都满足功率上下限，截断改变判定或有未覆盖功率时该项未决。
先固定入围名单，再对照有来源的留出值。独立性由调用者保证。合成例中
宽条偏差后余隙仅 83 nm，低于 90 nm。另两款均入围，独立傅里叶轴向
差分在 620 nm 给出 825.1705 µW，半周期款为 825.1598 µW，窄条款
867.9176 µW，后者未通过 1 µW 留出容差。离散情景不能推断实际良率。

### Two-dimensional etch / 二维刻蚀

For crossed designs use [unequal widths](crossed.md) and real-valued
edges_x_nm and edges_y_nm in each process change. Supply one signed
offset per internal grid line. Keep both period ends fixed and apply
dx_nm and dy_nm separately. For an isolated centered rectangle with air
on either side, [-b,b] widens the feature by 2b. Minimum width applies
to each partition interval even across unchanged material. All rows
share x boundaries and all columns share y boundaries. Check the
manufactured Jones orders with python -I tests/order_etch.py.

双周期制造情景可逐层移动内部列界与行界，外端固定。三段结构两边界
分别偏移 −b 与 b，中心增宽 2b。整层位移另计。最小线宽按分区逐段
筛查，包括同材料相邻格。只允许整条直线移动，不能单独移动局部边。

### Correlated tolerances / 连续相关公差

Use order_domain.solve with the order_process inputs replacing scenarios by
modes and points. Each named mode supplies a list of layer perturbations.
Multiply each list by one independent real coordinate in [−1,1] and sum.
Each point supplies all coordinates by name. Holdouts refer to point names.
For example, run `python -I tests/order_domain.py` after installation.

For an interval between two edges, subtract their slopes for each mode
before summing absolute slopes. This gives the full affine radius and an
attaining corner for each thickness or partition width. limits reports
the largest common coordinate scale in [0,1] satisfying these rules, null
if nominal fails. exact_scale uses decimal-rational arithmetic. Optical
calculations remain floating point at listed points only. candidates
requires full-box geometric compliance and sampled optical acceptance.
Check sampled.validation separately. No continuous optical bound or
yield estimate is implied.

用 modes 替代离散情景，逐项给出整套层偏差。每项由一个独立的
[−1,1] 实数统一缩放，所有项叠加。points 指定光学复算点。
先相减相邻边界的同源系数，再累加绝对值，给出每段的全域宽度范围、
取最小值的角点与按十进制有理数求得的共同允许倍率。示例中两项单独
通过，联合作用使中段缩至 124 nm，130 nm 限制仅允许 5/6 倍。
光学仍按指定点浮点复算，留出另看 sampled.validation，不能推断连续光学通过。

### Reduced spectral orders / 降阶复衍射谱

Run `python -I tests/order_spectrum.py` with NumPy and Node. Use
`order_spectrum.reduce(bank, knots_nm=[600,610], tolerance=.002, max_step_nm=10)`
on a trusted order bank at one angle and fixed transparent exterior indices.
Supply dispersive layer data in the original bank. Keep its original file.
Retain both endpoints. Reserve at least one other calculated interior
wavelength in each interval. The table stores those inputs and the
Frobenius error over all complex order matrices separately from harmonic
changes. It rejects untested intervals, changes in propagating sets,
failed tolerances and detected p,s basis discontinuities. Exact knots
have their own harmonic status. A narrow feature can escape these tests.

Read at w nm with order_spectrum.read(table,w), or run
`python -I -S os_photonics/order_spectrum.py table.json 607`.
Direction follows the grating equation. Complex power waves are linearly
interpolated in their local bases. For a cone use order_spectrum.receive
with the same arguments as order_meter.read. Recheck actual receiver
power at fresh wavelengths. A cone boundary can change acceptance even
for smooth matrix entries. Deficits include interpolation loss.

固定角度与透明端口，使用原始材料表计算全部节点，保留首尾及指定波长，
其余内部节点检验复矩阵插值，另列谐波变化。逐级方向按光栅方程重算，
局部功率波做复数线性插值。未检验、级次变化和超限段不提供插值。
独立标准库脚本可读取可信表。接收锥边缘会改变收集结果，仍须新波长
独立核验。测试中 605 nm 用于段内检验，607 nm 另算整机功率。
未保证区间误差，插值功率缺口不能作热源。

### Joint wavelength and incidence grid / 谱角联合复表

Run `python -I tests/order_grid.py` after installation. Pass a trusted
order bank with fixed azimuth, exterior indices and the same device at
every node. Supply consistent material dispersion. For example

```python
from os_photonics import order_spectrum as grid
table = grid.reduce_grid(bank, knots_nm=[600,610], angles_deg=[18,20,22],
                         max_step_nm=10, max_step_deg=2, tolerance=.002)
orders = grid.read_grid(table,607,19.3)
result = grid.receive_grid(table,lines=lines,axis=[0,0,1],half_angle_deg=80)
```

Save the table as JSON for `python -I -S os_photonics/order_spectrum.py table.json 607 19.3`.
Use order_meter line conventions. Each rectangle needs all corners and
a strictly interior test. Noncorner edge tests constrain both neighbors.
On a shared edge either accepted rectangle suffices. Interpolate complex
power-normalized local p,s entries bilinearly in nm and degrees. Rebuild
axes and direction from the grating equation. Check possible additional
orders in the coarse harmonic set using the minimum transverse wave number
over the rectangle in wavelength and sine of incidence. Avoid basis flips.
Sampling can miss resonances. Neither harmonic change nor held matrix error
bounds the continuum. No interpolated layer heat. Receiver lines sum
incoherently. A direction close to the acceptance rim needs a separate check.

限定同一器件、方位角和外介质，材料色散由调用方保证一致。每格需角点与
内部留出点。按波长与角度对局域 p,s 复振幅双线性插值，按光栅方程重建方向，
拒绝级次截止与基翻转。无留出格标未决，域外光线另计。合成示例留出矩阵差
0.001734，谐波差 0.007500。两条新光线共 2 mW，接收插值 1.968601 mW，
直接求解 1.968866 mW。仅作离散比较，不能据此保证带内误差或分层吸收。

### Coherent finite receivers / 跨角相干像元

Run `python -I tests/order_pixels.py` or
`python -I -m os_photonics.order_pixels table.json < input.json`.
Use order_pixels.read(table, **inputs) with the grid above, a single
wavelength_nm and side R or T. Example input for a table at azimuth 31°

~~~json
{"side":"T","wavelength_nm":607,
 "beams":[{"angle_deg":19.3,"azimuth_deg":31,"ps_sqrt_W_m2":[[600,0],[0,800]]}],
 "pixels":[{"center_nm":[51,34,800],"size_nm":[500,435],"u":[1,0,0],"v":[0,1,0]}]}
~~~

Each beam carries complex p,s coefficients at the incident face center.
The sum of squared magnitudes is the isolated beam's normal irradiance
in W/m². Reconstruct outgoing plane waves relative to the chosen face
center. Divide power amplitudes by √(n |direction_z|) for electric
fields, use n times direction cross E for magnetic fields, in units
where Re(E × H*) gives W/m². Integrate along u × v with orthonormal
pixel axes and the entire rectangle in the output half-space. Sum
every ordered pair with its center phase and two rectangular sinc
factors. Cost is quadratic in outgoing wave count per window. The
signed flux can be negative. Missing or unresolved beams suppress the
entire estimate. Retain the grid, beam phases and pixel inputs together.
Only propagating orders of an infinite periodic device are included.
Use away from interfaces and edges. No incident return term or detector
backaction is included.

同频各角度锁相，按入射面中心给 p,s 复振幅，模平方和为单束法向辐照度。
像元相对所选出射面中心定位，法向为 u 叉乘 v。逐对解析积分传播级干涉项。
仅含向外传播级，近界面倏逝场、有限光栅边缘和探测器反作用需另算。
缺束不报总值。合成 ±20° 两束例，独立项 240 nW，干涉项 −148.797 nW，
净通量与解析条纹相符。另验整周期双侧读出与逐级功率之和。

### Wavelength, incidence and azimuth / 波长、入射角和方位角

For a crossed grating use a trusted order bank with every corner of the
three-axis grid and at least one strictly interior held point per box.
Keep the same exterior media, device and material dispersion throughout.
For example, after installation run `python -I tests/order_azimuth.py`.

~~~python
from os_photonics import order_spectrum as grid
table = grid.reduce_grid(bank, knots_nm=[600,610], angles_deg=[18,20],
                         azimuths_deg=[30,32,34], max_step_nm=10,
                         max_step_deg=2, max_step_azimuth_deg=2, tolerance=.003)
row = grid.read_grid(table,607,19.3,30.4)
~~~

The order-volume/1 JSON reader also works standalone with
`python -I -S os_photonics/order_spectrum.py table.json 607 19.3 30.4`.
Azimuth is an increasing unwrapped degree coordinate. Use a consistent
branch for queries, e.g. 361° for 1° on a 359–363° grid. receive_grid
and order_pixels.read both accept this table. Local complex power waves
are trilinear. For each retained harmonic check extrema of the reciprocal
vector projected on the azimuth axis. Squared transverse wave number is
affine in this projection for fixed wavelength and incidence. Check the
extreme projections over the full wavelength and sine-incidence rectangle
for changes of propagation or basis. Face tests constrain both adjacent
boxes but cannot replace interior tests. Keep narrow resonances,
evanescent waves and higher harmonics outside the accuracy claim.

交叉光栅需三轴所有角点，每盒另留严格内部点。保持外介质、器件和材料
色散一致，方位按展开角递增，不自动跨周。局域 p,s 功率波复数三线性插值，
方向与基按光栅方程重算。以倒格矢在方位轴的投影极值检查传播级截止和
基翻转。面上留出同时约束相邻盒，不能替代内部留出。测试中 455 nm 周期
样例的角点和留出均无 −1 级，方位区间内部却出现，整盒拒用。另一合成
L 形器件两束新工况，接收锥插值与直接计算为 1.968539 和 1.968821 mW，
同相输入的有限像元为 855.575 和 855.698 nW。仅为离散计算对照，
未保证连续误差，未含倏逝场或未保留的高阶谐波。

### Exterior near fields / 外域近场

Call order_bank.solve with solver="crossed", exterior_fields=True.
For a trusted exact-node bank, call order_near.read or pipe its arguments
to `python -I -S path/to/order_near.py bank.json`. Use wavelength_nm,
angle_deg and azimuth_deg as in the bank, side R or T, ps_V_m (two complex
pairs, peak incident electric amplitudes), points_nm (each x, y and
nonnegative distance **outward** from that face), tolerance_V_m and
tolerance_A_m. Output contains outgoing E and H only, signed +z flux
and Euclidean changes under harmonic refinement. Check overall status,
which also retains the propagating matrix screen. Exact nodes only.
Use `python -I tests/order_near.py` for a two-sided decay and power check.

The optional crossed.exterior_fields flag exports dimensionless Kx,Ky
and signed complex q in units of vacuum k0, and xy_ps giving tangential
electric amplitudes per incident p,s electric amplitude at each face.
Each node saves both truncations. Evanescent components decay outwards.
Do not treat xy_ps as flux-normalized Jones orders. At a material step
the finite series does not resolve a pointwise discontinuity.

精确谱角方位节点可保存两次截断下的全部外域复谐波。入射 p、s 以峰值
电场复数对给出。坐标第三项从相应界面向外量取，反射侧不加原入射场，
通量仍取正 z 方向。用电磁场各自的绝对变化和传播级原判据联合判断。
倏逝分量不能直接当作功率级次，截断差不保证收敛。降阶插值仍只对传播级。

### Exterior grids and coherent windows / 外域复表和相干接收

With exterior_fields=True, call order_near.reduce_grid with the same
knots and tolerances as order_spectrum.reduce_grid plus tolerance_xy.
It checks cutoffs through the finer truncation. Each tested interior
point must also match both orders of the complex tangential E transfer
matrix (largest element difference per unit incident p or s field).
read_grid accepts the same point request as order_near.read. Interpolate
the two sets of face coefficients, reconstruct transverse wavevectors and
outgoing square roots at the requested illumination, then propagate.
Errors at held points do not bound other points or local fields.

Run python -I tests/near_grid.py. For order_near.receive supply a common
wavelength and side, beams with angle_deg, azimuth_deg and ps_V_m referred
to the same input origin, and parallel pixels with center_nm=[x,y,outward
distance] and size_nm=[width,height]. Sum complex fields before computing
signed outward watts. Compare n=samples_per_axis to 2n per axis and both
harmonic levels at 2n against tolerance_W, also checking each beam's
pointwise E,H change. A rejected beam withholds the entire coherent sum.
Outgoing fields only. No receiver perturbation, responsivity or independent
absorption model. Inspect the evidence even when within_tolerance.

启用外域导出，沿用谱角网格参数并增加 tolerance_xy。留出点分别检验两级
谐波的切向电场复矩阵最大元素差。按实际入射重建波矢与衰减，留出误差
不能保证其他点。共用入射原点的多束峰值电场相干相加后，逐平行像元
积分向外有符号功率。反射侧外距也取正。检查谐波、空间加倍与逐束场差，
缺束不补零。只含出射场，不含接收材料反馈或吸收。

### Finite absorbing receiver and return field / 有限吸收体与回扰场

~~~python
from os_photonics import order_near
# table from reduce_grid covering this illumination
packet = order_near.scatter(table,side="T",wavelength_nm=607,
    beams=[dict(angle_deg=18.4,azimuth_deg=31.7,ps_V_m=[[3,0],[0,4]])],
    cells=[dict(center_nm=[57,43,60],n=[1.6,.08])],pitch_nm=32,
    points_nm=[[57,43,0],[57,43,120]],
    tolerance_V_m=1,tolerance_A_m=.01,tolerance_W=1e-16)
~~~

Requires NumPy. Combine outgoing beams coherently at disjoint cubic
sites with absolute passive indices. On R the source beam itself is
excluded, as for read_grid. Centers and probes use outward distances
but all vector components stay in laboratory xyz. Return samples give
the scattered and total peak fields (including at the grating face).
Keep probes outside all cubes. Solve mutual scattering in the chosen
homogeneous exterior with the radiatively corrected dipoles of
[focus_loss](focus_loss.md). The grating field is prescribed.
grating_rescattering=False means no response of the grating to this
return and no further grating-mediated interaction. For strong surface
coupling a joint solution is needed.

Compare extracted_W from drive work to cell_absorbed_W summed over
sites plus radiated_host_W from the imaginary part of the homogeneous
Green tensor, including self radiation. This balance concerns the
cluster in the background field. Radiation here counts all directions
in an unbounded host. Do not add it to the grating's order budget.
Check the maximum change of those watt readings across both harmonic
truncations, the total field changes at probes and each beam's
read_grid status. Missing input withholds the solve. Refine cells
separately to test spatial resolution and avoid near-contact use.

外域各束出射场相干驱动等边体元，反射侧不含原入射束。各点第三坐标
为到界面的外向距离，矢量仍按实验室坐标给出。逐体元吸收可交热学，
探针可取光栅表面，返回散射和总复场。含体元间多次散射，未计光栅
对回扰场的再散射。无限均匀介质中的辐射功率不能再加入光栅级次总账。
运行 `python -BI tests/near_grid.py`，合成例透射侧单体元约吸收
1.383×10⁻¹⁸ W，另以包围双体元的闭球面积分核对辐射。谐波变化
不约束体元离散、表面强耦合和插值误差。

### Front return pupil / 前侧光栅再散射

For side R, set `include_incident=True` in order_near.scatter to add
the incoming plane waves to the prescribed reflected drive. Otherwise
the drive remains outgoing only. Independently pass `return_pupil` as
a list of angle_deg (0 to below 90), azimuth_deg, weight_sr (positive
solid angle weights, including the polar Jacobian). See
`python -I tests/order_return.py` for a glass interface and
`python -I tests/near_grid.py` for a patterned cell. Both use NumPy.

For dimensionless source coordinates k0 r, the propagating Weyl dyadic
has measure i n dΩ/(8π²) times the transverse projector. Project each
dipole onto incoming p,s, apply the table to both unit drives and solve
the dense system including the resulting reflected Green matrix at
each harmonic level. Propagate this field to the probes as part of
scattered E,H. Missing return directions are unresolved. Field change
checks include the two 1 V/m unit responses and the final fields.
extracted_W equals dipole absorption plus homogeneous radiated_host_W
plus signed return_work_W from the reflected field, up to roundoff.
The latter is an interference correction, not grating absorption.

通过 return_pupil 给定前侧传播角积分点及立体角权重，联立求解偶极与光栅
多次往返。include_incident 另行决定是否叠加入射场。表中可含出射倏逝级，
未包含入射倏逝谱、后侧回扰及积分域外的返回。需独立检查角域和采样加密。
能量恒等式只核对本离散系统，返回功带符号，不能作为光栅发热。

### Two-sided Weyl return / 两侧倏逝与传播返回

Build order_near.weyl_bank(table,wavelength_nm=600,side="T",nodes=nodes)
with Node at an exact wavelength knot. Each node gives K=[kx/k0,ky/k0]
and positive weight_K2 for dimensionless area dKx dKy. Include the polar
Jacobian if needed. Supply identical materials across angles. Store the JSON
and pass it as return_bank to scatter with the same table and side, omitting
return_pupil. The bank covers the declared points only. Inspect both harmonic
levels, refine the quadrature and increase its extent separately. Avoid
grazing orders. This calculation still uses one cluster on one side.

With local +z into the stack, v=(K,q) and outgoing square root q, use
i d²K/(8π²q) times I−vvᵀ/n² without conjugation. Propagate to the face
and multiply its first two rows by the reflected tangential response.
For T reverse layer order and swap media. Reverse Ez and Hx,Hy when
converting the local solution back. Distances start at the chosen face.

在指定波长节点按真空波数归一的横向面积给权，允许倏逝和传播节点混合。
T 侧将层序和介质反转，实验室系恢复时电场法向和磁场切向反号。只在所选
一侧放置偶极簇。保存复表后可离线更换簇和探针。分别检查求积范围、密度和
谐波截断。python -BI tests/order_weyl.py 用三点离散玻璃解析解核对两侧，
不能证明连续谱收敛。

### Simultaneous exterior clusters / 双侧同时回扰

Build one order_near.weyl_bank per face with both=True at a common
wavelength knot. Call order_near.bilateral as in
`python -BI tests/order_bilateral.py` (NumPy). Each of front and rear
supplies cells, pitch_nm, points_nm and return_bank in its own outward
distance coordinates. Use front-incident beams only. Both the incident
and reflected drive are present in front. E and H keep laboratory axes.
Each source spectrum drives both faces at each harmonic resolution.
Only same-side pairs use the direct homogeneous Green tensor. Inspect
faces.R and faces.T separately. The signed return_work_W includes
transmission between clusters. The work balance tests the discrete system
and gives no guarantee of quadrature convergence or far-field power.

两侧分别建含透射的表，旧单侧表须重算。共用前向照明，前侧自动含入射场。
距离从各自外表面向外量，场用同一实验室坐标。跨面只用透射格林张量，
反射和透射同时进入两组偶极矩方程。合成玻璃界面三个横波数、两颗粒
独立 TE 验算吸收约 6.799 和 9.657 × 10⁻¹⁹ W。分别加密两侧积分，
仍受偶极近似和衍射截断限制，未验证连续积分或实物。

### Fresh receiver checks / 新工况接收误差

Use order_pixels.validate with the read arguments, tolerance_W and
reference from order_bank.solve at new beam directions or wavelengths.
Keep the same material law, exterior indices, geometry, solver and two
harmonic cutoffs. The caller must verify material provenance. Knots and
qualification nodes are refused. Missing beams suppress the comparison.
For each signed pixel compare interpolation minus direct fine, then
direct fine minus direct coarse. Their absolute changes are added before
testing the threshold. Check reference_checks and prediction separately.

运行 `python -BI tests/order_validation.py`。合成 607 nm 双束 91 × 125 nm
像元直接细算为 40.8524 nW，插值差 −47.63 pW，加密差 −85.96 pW。
先相干合场再求通量。各差绝对值之和用于逐像元判定，仅限指定点和传播级，
不能作为连续误差界。须单独核对材料来源，未含仪器或实测误差。

### Split detector / 双端探测器

Use order_near.detect with bilateral arguments, tolerance_A and calibration
as in tests/order_bilateral.py. Register R and T rows by side, cell order
and outward center_nm. Supply wavelength_nm, source and kind, per-cell
A_per_absorbed_W and positive/negative collection fractions summing to at
most one. Each channel adds dark_A. Above limit_A, readings remain linear
predictions and status reports overload. Optical failures, inconsistent
overload decisions or excessive harmonic changes in either current, sum or
difference take precedence as unresolved.

两侧吸收体共同参与散射。即使电极收集率为零，该体元仍影响邻居。
逐格按吸收瓦数换算安培，双端按正、负顺序给出暗电流和线性上限。
超限不模拟饱和曲线。示例为合成标定，未计噪声、标定误差和连续积分误差。

### Use the frozen shortlist / 从制造筛选到仪器读数

Save the complete order_process.solve report, then call
`order_meter.instrument(report, channels=...)` or pass that file and
`--instrument` to order_meter.py with a channels object on stdin.
See python -BI tests/order_instrument.py for the standalone -IS check.
Each named channel gives an order_meter.read receiver, source and kind,
dark_A and required_A intervals, and response rows with exact wavelength_nm
and nonnegative A_per_W bounds. Lines add incoherently. Require every
manufacturing scenario and channel, both harmonic levels and all supplied
holdouts to pass. Missing holdouts leave validation unresolved. A bound
straddling a limit is unresolved. covered_current_A includes dark current
and only calibrated, resolved lines. Inspect omissions before use.

离线程序保留原入选名单，分列留出验证、各工况和系统结论。标定缺波长、
入射缺工况、截断结论不一致均未决。半宽合成光栅在 550 nm 的标称读数为
333.25–417.56 µA，刻蚀偏差后为 336.64–421.80 µA。窄条也满足电流范围，
却未通过 620 nm 独立数值留出。程序不证明留出独立性，未检工况、
制造连续域、实测标定和成本需另查。仅使用可信完整文件。

### Incoherent spectrum on a split array / 双端阵列多波长读数

Call `order_near.band(table, **job)` as in `python -BI tests/order_band.py`.
Supply lines of distinct wavelength_nm. Each has front, rear, beams and
calibration as for detect, with positive and negative contacts moved to the
top level alongside all four tolerances. Group phase-related beams in the
same line. Use identical cell centers, ordering and pitch across wavelengths.
Cell indices, calibrated collection and responsivity can vary with wavelength.
Use a registered pair of return banks at each wavelength knot.

Line readings exclude dark current. Sum photocurrents across lines and add
each dark current once. Inspect coarse and fine currents, overload and each
optical check. Missing fields suppress totals. Limits apply to the combined
load even when every line individually passes. This assumes linear response
and time averaging over beats, without noise or calibration error bounds.

同一波长先相干合场，各波长分别求双面耦合，再按电极累加电流，暗电流仅计一次。
每个波长须在表节点上，几何固定，允许材料与标定色散。合成玻璃界面
600/610 nm，独立 TE 两偶极方程核对正负端约 5.502、6.874 × 10⁻¹⁹ A。
逐线都未超限仍可能总过载。单点横波数只检验离散方程，未验证连续积分、
实测响应、拍频或噪声。

### Process acceptance with finite arrays / 工艺与有限阵列联合验收

Save the complete `order_process.solve` report with solver crossed and
exterior_fields enabled. Use `order_process.arrays(report, **job)` with
NumPy and Node as in `python -BI tests/order_arrays.py`. Keep report and job
together. Give grid arguments to order_near.reduce_grid, R and T quadrature
node lists and a band detector without return_bank. Each fabricated geometry
gets new reflection and transmission banks at every line. Detector positions
follow their respective faces at fixed outward distances. Specify required
intervals keyed by positive_A, negative_A, sum_A or difference_A.

Supply a separate holdouts list with scenario, reading key, observed_A,
tolerance_A, kind and source for the same detector and illumination.
The optical and current holdouts must both be present for acceptance.
The system check includes every requested window at both truncations for
every screened scenario. Overload fails. A missing wavelength knot,
disagreement across a boundary or absent evidence leaves the corresponding
check unresolved. The caller must verify calibration independence and
matching acquisition conditions. Holdouts cover only the supplied cases.

交叉光栅工艺报告须保存外场，冻结入选名单后，按各制造情形和波长重建
双向返回表。探测器随所在表面移动。电流窗口可约束有符号差分或各端读数。
光功率留出、电流留出、全部工况的读数窗口分别判定，三者全过才接收。
玻璃合成算例刻蚀 5 nm 后独立离散 TE 差分为 −1.37192 × 10⁻¹⁹ A，
留出改为零会拒收，预测不变。节点和求积有限，未覆盖连续工艺、标定误差
或实物。留出独立性与采集条件需调用方核查。

### Shared responsivity errors / 体元共用响应误差

Use `order_near.calibrate(readout, **errors)` on a saved band result, or
pass errors to order_process.arrays. Supply source, kind, positive_A and
negative_A dark radii, and lines in wavelength order with wavelength_nm,
R and T lists of center_nm and A_per_absorbed_W radii. All radii are
absolute symmetric bounds restricted to keep gains and dark nonnegative.
The independent box model holds optics and collection fixed. Both contacts
share the gain of a given cell on a given line, so its difference radius
uses the absolute difference of collection fractions. Inspect bounds at
readings and coarse separately. The overload flags describe nominal values.
The status accounts for possible overload and all current comparisons use
both intervals. These ranges exclude quadrature, optical and sampling errors.

在原始多波长结果上可离线更换误差盒。暗流只加一次，逐格逐波长按吸收功率
乘响应误差，双端共享该误差。合成 64 个角点复核差分范围
[−1.997, −0.748] × 10⁻¹⁹ A（约数），见 tests/order_band.py。
过载或验收跨界为未决。tests/order_arrays.py 检查加入暗流误差后系统窗口
仍通过，独立电流留出改为未决。未含收集率、光学离散与积分误差。

### Passive collection errors / 双端收集率误差

Each cell in the errors input to calibrate or arrays can also give
`collection=[da,db]`, absolute nonnegative radii on the positive and negative
fractions. The default is [0,0]. Intersect the box with a,b ≥ 0 and a+b ≤ 1.
The largest feasible a is attained at the smallest b and vice versa.
This bounds a−b even across zero. The largest sum is capped at one.
For each quantity multiply each extremum by the extremizing shared gain,
then add across independent cells, wavelengths and dark currents.

At each truncation, offsets_A gives signed [lower,upper] shifts from nominal
when varying gain alone, collection alone, both jointly, or dark alone.
Use joint plus dark for the total shift. The four quantities have marginal
intervals and need not reach their endpoints together. Optical fields remain fixed.

可选的逐格双端收集率半宽与非负、总和不超过一的条件取交集，差分允许变号。
每格两端共用响应，跨格跨波长独立。offsets_A 分列只变响应、只变收集率、
两者联合、暗流相对标称的偏移，总范围采用联合与暗流两项。
tests/order_band.py 独立枚举 1296 组顶点并计暗流，合成玻璃差分范围
约 [−6.429, 3.114] × 10⁻¹⁹ A。tests/order_arrays.py 中光功率留出仍通过，
制造场景电流窗口转未决。缺真实标定，不涵盖光学误差。

### Transverse coverage and current shifts / 横向求积覆盖与电流归因

For a finite-array job in `order_process.arrays`, replace the explicit R/T
node lists with, for example,

```python
job["quadrature"] = dict(disk=dict(edges_K=[1,1.5,1.8],radial=2,sectors=4,tolerance_A=1e-18))
result = order_process.arrays(report, **job)
```

Both faces use the same dimensionless transverse disk. Put boundaries at
the exterior light circles to separate propagating and evanescent inputs.
`order_process.disk(edges_K=[1,1.5,1.8], radial=2, sectors=4)` also returns
the nodes alone. From zero to each successive radius use equal-area rings,
midpoints in squared radius and uniform azimuth starting at +x. Avoid
grazing orders. For the audit give at least two increasing positive radii
and even positive counts. With N full nodes, each face and wavelength
uses 1.5 N distinct points at each harmonic cutoff, reusing responses with
new weights where possible.

In each scenario's readout, coverage reports the sampled maximum radius
and propagating and evanescent input weights by wavelength and face.
Inspect probes for three recalculations, removing the outer annulus,
halving radial density, or halving azimuthal count. shifts_A is full
minus probe at each harmonic level, as [nominal] or [nominal, low, high]
with calibration bounds. Compare separately with harmonic_change and
offsets_A. If a change exceeds the disk tolerance, statuses differ or a
solve is unresolved, keep current validation unresolved. For a passing
window every sampled interval must fit, including those of the probes.
These finite differences neither bound unsampled tails nor isolate all
interactions. They do not include detector cell size or model error.

给出按真空波数归一的正半径边界。各环按面积等分，在半径平方中点取样，
方位从 +x 均分。双侧各波长分别报告传播及倏逝输入权重。主盘与去外圈、
径向减半、方位减半三组分别比较，在两种谐波截断下检查标称及标定上下限。
tests/order_disk.py 合成玻璃用独立 TE/TM 方位解析平均及相同径向节点，
差分 −1.59826 × 10⁻¹⁹ A。主盘减三组差分依次为 +3.598、−6.033、
+4.179 × 10⁻²² A。宽系统窗口通过，窄留出跨界未决。未证连续谱收敛、
阵列离散或真实仪器误差。

### Batch replay without Node / 现场批次复算

Use the installed module or call estimate, arrays and replay directly.
Each command reads its named report and keyword arguments from stdin as JSON.

```sh
python -BI -m os_photonics.order_process estimate shortlist.json < sizing.json
python -BI -m os_photonics.order_process arrays shortlist.json < job.json > optical.json
python -BI -m os_photonics.order_process replay optical.json < batches.json > results.json
```

sizing.json contains only the detector and quadrature from job.json.
The estimate gives upper counts for Weyl kernel calls (including harmonics),
dense coupled solves, worker sessions and largest linear system dimension.
Set max_weyl_solves in job.json to stop before disk allocation and workers
when the count exceeds budget. Wall time and memory also depend on harmonics,
geometry, output points and serialization. The cap excludes the initial
shortlist solve.

Keep the trusted arrays archive and its original process report. Give replay
a new required window map, batches keyed by ID, and holdouts_csv as CSV text.
Each batch gives positive and negative contacts, calibrations (the ordered
calibration objects from detector.lines), and optional replacement errors.
CSV header and an illustrative synthetic row follow.

```csv
batch,design,scenario,reading,observed_A,tolerance_A,kind,source
B1,glass,nominal,difference_A,-1.59826e-19,9e-22,synthetic,illustration
```

Replay preserves optics and optical validation. It replaces electrical
calibration, error boxes, current windows and current evidence. It requires
evidence for each batch × design × scenario, checks every supplied row and
recomputes both truncations and all disk probes. Keep calibration fixed
before inspecting independent holdouts. It cannot certify independence or
matching illumination. Rebuild optics if any material, cell, beam or process
changes. Omitted errors mean exact electrical coefficients.

现场可先估算再限制横波数求解次数。tests/order_replay.py 的合成玻璃需
144 次，限 143 次提前返回未决。独立进程清空 Node 查找路径，以保存的逐格
吸收功率重新应用各批次标定和独立数值留出。原读数和求积变化逐值一致，
关闭前侧响应失败，缺留出或暗流误差跨界未决。保留原工艺和光学报告供追溯。
这只复核电学数据流，未独立验证光学模型、真实批次或仪器。

### Isolated-cell standards / 逐格独立标定

Use `order_process.reference(optical_report, **inputs)` or
`python -BI -m os_photonics.order_process reference optical.json < standards.json`.
Provide source, kind (synthetic or measured), positive_limit_A, negative_limit_A
and two CSV strings. The dark_csv header is

```csv
positive_A,positive_A_error,negative_A,negative_A_error
```

The cells_csv header is

```csv
wavelength_nm,side,x_nm,y_nm,distance_nm,absorbed_W,absorbed_W_error,A_per_absorbed_W,A_per_absorbed_W_error,positive_A,positive_A_error,negative_A,negative_A_error
```

For each wavelength and R or T cell at its exact center in outward
coordinates, expose only that cell. Supply independently known absorbed
power and full-collection gain. A contact current alone identifies only
the product of collection and gain after dark subtraction and power
normalization. All error columns are absolute hard radii in the preceding
quantity's units. Repeat rows as needed under one stationary dark,
gain and collection model. Freeze these inputs independently of holdouts.

Subtract the intersected dark range from each current and divide by the
positive reference power and gain intervals. Intersect repeat collection
ranges and project onto passive fractions. Decimal reference endpoints
are combined as rationals, then converted to floating point for replay.
The resulting box discards dependencies between dark, gain, power and
collection. Nonempty intervals alone cannot prove joint consistency.
Possible reference overload, missing cells and empty intersections
suppress the batch. Keep the raw record. On computed status put
`result["batch"]` under its ID in replay's batches.

按波长、两侧和向外距离登记单格照明，须独立给出吸收功率和全收集响应。
各误差为绝对半宽。暗流、响应和收集率分别取重复区间交集，再按双端无源
条件裁剪。各项相关性未保留，可能放宽外包。tests/order_replay.py 用
合成原始读数恢复正负端 0.8 和 0.1，加入功率和响应误差后留出未决。
缺格、重复数据矛盾或可能过载均不生成标定。尚无实测标准或漂移验证。

### Shared collection maps / 跨格关联标定

Call `order_process.masks(optical_report, **job)` or
`python -BI -m os_photonics.order_process masks optical.json < job.json`.
Provide source, kind (synthetic or measured) and anchors, a list of point
replay batches with the same contact limits and no error boxes. Also give
powers_csv and currents_csv with respective headers

```csv
exposure,wavelength_nm,side,x_nm,y_nm,distance_nm,absorbed_W
```

```csv
exposure,positive_A,positive_A_error,negative_A,negative_A_error
```

Each exposure has one current pair with absolute hard errors. List all
illuminated cells once per exposure with independently known absorbed
watts (omitted cells receive zero). Include at least one row even for
dark. A single vector of nonnegative weights summing to one mixes whole
maps across all exposures, cells, wavelengths, contacts and subsequent
readouts. Mix dark and gain-weighted collection fractions linearly.
Divide the mixed response by the mixed gain only to encode it for replay.
Freeze this model independently of validation. It assumes stationary
linear response and exact powers and anchors.

For n anchors and m exposures enumerate intersections of n−1 active
planes out of n+4m with the unit-sum plane in rational arithmetic.
max_systems (default 10000) caps this count. Inconsistency, possible
reference overload or excess work leaves no batch. On success save
weights and raw standards and use batch directly in replay. Bounds cover
all feasible mixtures by linearity, up to floating-point conversion
and readout. readings and coarse show the first vertex, vertex_readings
and disk shifts follow weights order, comparing the same map in each
probe. Crossing a window stays unresolved. Separate comparisons need
not identify a common best fit.

按曝光登记已知吸收功率和双端电流，整组暗流与各格有效响应共享一组凸权重。
求满足所有误差区间的顶点，连同权重留档，复算时同一顶点贯穿粗细截断和
各求积探针。tests/order_masks.py 的三组合成标定图、两次混合照明给出
55 组方程、4 个手算可行顶点。独立玻璃积分核得总电流约
[3.03265, 6.13400] × 10⁻¹⁹ A，等分收集使差分恒为 −10⁻²⁰ A。
限 54 组或读数矛盾时未决。仅适用于给定整图凸包内稳定线性响应，
不覆盖照明功率不确定性、标定图误差或实测漂移。

### Continuous fabrication box / 连续工艺盒

Use `order_process.continuous(**job)` or pipe JSON to
`python -BI -m os_photonics.order_process continuous`. Start with solve,
replace scenarios by axes (names to perturbations in the same format),
steps (positive integer per half-axis), max_cases (design × node cap)
and optional envelopes. A factor in [−1,1] scales each direction across
all layers. Sum all directions before applying them to the original
geometry. An axis can couple edge placement, overlay and etch depth.
On a tensor grid the origin is nominal, other labels are comma-separated
signed integer indices in axes insertion order. Save coordinates with
the report. Affine segment widths and depths attain extrema at corners.

For each design give envelopes in requirements order. Each object has
a source, slope_W keyed by axis, and error_W. Assume physical collected
watts change at most slope_W per unit factor globally with others fixed.
Assume both harmonic estimates at every node individually err by at most
error_W. Derive these independently. A harmonic difference alone cannot
establish them. Intersect node intervals and propagate upper limits along
every axis in both directions to check joint consistency. Add the
nearest-node allowance sum(slope_W)/(2 steps) on each side. A violation
at a node can rule out the design. Absent or contradictory bounds or an
ambiguous window stay unresolved. Only conditional passes also on the
sampled_shortlist reach shortlist. Holdouts stay separate. Subsequent
arrays calculations still apply only to sampled scenarios.

每条轴把归一化因子同时作用于各层，先叠加再检查线宽和深度。全盒角点
足以判定仿射几何约束。光功率另需逐轴全局变化率和两级解各自的误差上界，
条件成立时才能用最近格点覆盖整盒。tests/order_continuous.py 用合成均匀
玻璃、Airy 导数界及假定 10⁻¹² W 求解误差，九点采样 852.071–878.867 µW，
连续外包 811.165–919.773 µW，另核 601 个解析厚度。窄线设计在一个角点
违规，缺上界或误设零变化率未决。下游整机电流未作连续外推，无实测工艺保证。

### From fabricated cells to finite copies / 工艺结果到有限体元阵列

Use `order_process.patch(report, **job)` or
`python -BI -m os_photonics.order_process patch shortlist.json < job.json`
after crossed screening. Give periods [Nx, Ny], pixel_nm, meter lines,
tolerance_W per line and optionally missing and iterative as in
[array_patch](array_patch.md). max_solves (default 100) caps two finite
calls per line, design and scenario before workers start. Use a common
transparent host for cubewave or iterative, or a transparent substrate
as described below. All widths, depths and shifts must align
to pixel_nm. Each period spans up to 128 pixels per axis. Preserve signed
layer shifts at the edges without wrapping. The patch is centered before
shifts with its first face at z=0.

Each line specifies positive incident watts crossing the full projected
footprint before omissions. Use mutually incoherent lines. Compare the
signed periodic deficit at both saved harmonics with finite absorption
at pixel_nm and half pitch. Keep tile, layer and site powers and model
inputs. Only sum lines if each passes optical checks, harmonic deficit
change and the sum of absolute tile-by-layer changes at tolerance_W.
Inspect individual lines even then. The finite minus periodic difference
includes missing copies, edge effects and both discretizations. This
test cannot bound the remaining error or validate a detector.

从冻结的双周期名单读取非等宽矩形和各层实际偏移，按整数像素展开，
不对边缘回卷。删除副本前的完整投影面积决定辐照度。保留两档格距的逐体元
吸收，逐副本分层变化取绝对值后相加。tests/order_patch.py 以斜入射弱吸收
一阶体积分乘各轴 sinc² 核对格均值。两副本缺一，10 pW 标称有限吸收
1.44024 × 10⁻¹⁷ W，扩宽后约加倍。格距 40→20 nm 变化分别为 1.5733 和
3.1466 × 10⁻¹⁹ W，均超过 10⁻¹⁹ W，保留未决。1 pW 在相同绝对容差下通过，
相对误差并未改善。合成数据，非实测或空间收敛证明。

### Heterogeneous finite arrays / 异质有限阵列

In patch give layout=[[None,"rim"]] for periods=[2,1]. List rows in +y
order and entries in +x. Each null follows the current shortlisted
candidate. Named tiles come from the same shortlist and process scenario.
Use identical periods and layer depths, with any registered pattern and
layer shifts. Keep missing entries on null tiles. The periodic comparison
remains the unmodified candidate. Finite absorption and objective powers
include all tiles with mutual scattering, including a patterned rim.
Do not add the same scatterer again as a blank in photocurrent.
The unscattered specular beam still needs separate treatment.

按 y 行 x 列登记副本，空值随当前候选变化，名称取自同批入选设计。
共用工况、周期和层厚，图形及偏移可不同。缺片只设在空值处。
周期参考仍为原候选，有限解含边框与样品的相互散射。
tests/order_layout.py 在玻璃上以两种弱吸收材料拼片，独立展开为单个超胞
核对两档吸收与上半空间散射 6.54549、6.35018 × 10⁻²⁰ W，再读合成光电流。
相同求解器核配准，非实测。未计直达镜面光。

For larger supported layouts set support=dict(max_cells=96,
feedback_steps=24, feedback_rtol=1e-11, panels=6). Budget both pitches.
The [reciprocal matrix](subvoxel.md) permits up to 256 occupied cubes.
The old height and span limits still apply. Model a real stand-off
using a host layer in all screened designs so that the periodic
reference includes it. Changing the gap also changes the optical device.

tests/order_growth.py 合成 3×3 异质阵列，与玻璃间有 30 nm 空气层。
两片先核对压缩与原矩阵的做功、吸收、散射及收集。九片粗格默认反馈
下功率未决，细格 72 点超过默认预算。收紧反馈并将预算设为 96，
两档上方收集 1.26108、1.23152 aW，细格吸收 10.0765 aW，复算光电流。
压缩张量占 378432 字节，未测总峰值。高度及横向跨度限制不变。

### Growing a finite patch / 逐圈扩阵列

Use order_process.rings(report, **job) or the rings CLI operation
with a patch job for the central device plus, for example,

~~~python
rims = [dict(tile="rim", width=[1,0]), dict(tile=None, width=[1,0])]
change_W = 1e-19
~~~

Each step adds the indicated widths on both sides along x and y.
Keep the original layout, missing sites and coordinates in the core.
Plane wave watts grow with projected area at fixed irradiance.
Focused beams keep their total power and origin. max_solves covers
all sizes. Send any member of archives directly to photocurrent.
Under designs, select candidate, scenario and line. core_layer_W
lists the original core powers by size, pitch, then flattened tile
(x fastest) and layer (innermost). Compare adjacent sizes on both
pitches using the sum of absolute core changes and each whole-patch
objective change. Inspect each changes status separately. Passing
one increment gives no bound on larger arrays.

tests/order_rings.py 合成弱吸收核心含一处缺片，沿 x 从 2 格增至 4 和 6 格。
平面波投影功率 10、20、30 pW，中心位置与辐照度保持不变。首圈每片
吸收约为核心两倍，细格核心逐次变化 3.2114、1.0698 × 10⁻²³ W。
任一尺寸光学未决则相邻变化也未决。仅比较有限阵列，不外推无限极限。

### Focused total-field ports / 聚焦总场端口

To include the specular background self-consistently in patch, switch
all lines to a [glass-side focus](subvoxel.md) and each objective to a
coherent receive mode, for example

~~~python
lines = [dict(wavelength_nm=600, node_index=0, polarization="x",
              glass_pupil=dict(source="synthetic",power_W=1e-6,
                               na=1.4,inner_na=.8,origin_xy_nm=[9,15]))]
objectives = dict(reflection=dict(na=1.4,inner_na=.8,analyzer=[1,0,0],
    receive=dict(source="synthetic",reference_sqrt_W=[1e-4,0],phase_rad=[0])))
~~~

The zero-based bank node provides optical constants at that wavelength.
Keep the periodic shortlist as a separate screen. This illumination enters
from the substrate, with x unchanged and y,z reversed relative to the patch.
It has no corresponding plane-wave deficit comparison. Use the focused
source power and transported polarization, default x. Each mode uses the
same phase origin convention as subvoxel. selected_W contains signal_W
after adding the bare interface field, before mixing with the external
reference. Overlapping modes need not partition flux. Inspect beam.receivers
under finite for empty, scattered, interference and reference frames.
An empty patch stays unresolved. Do not supply background in photocurrent.
Check current changes separately from the tile absorption test.

玻璃侧聚焦从基板入射，材料取自同波长的存档节点，坐标相对样片绕 x 轴
转半圈。周期名单仅作初筛，不能直接比较平面波亏损。各单模先叠加空界面
背景，再用信号功率读电流，禁止重复添加背景。外参考仅供相移帧分析。
tests/order_focus.py 合成 1 µW 入射时反射模式约 71.8783 nW，另一接收
孔径与照明无交集，空背景与交叉项为零。核对两档能量收支、入射加倍
与电流判定。未做实测或任意光束校验。

### Replay a balanced reference / 回放平衡接收

In photocurrent on a focused archive, add frames for new channel names

~~~python
ref = dict(wavelength_nm=600, reference_sqrt_W=[1e-4,0], phase_rad=0)
frames = {k:dict(objective="reflection",output=k,references=[ref])
          for k in ("plus","minus")}
~~~

Register both channels normally. Use the same standards and a contrast
with coefficients={"plus":1,"minus":-1} to model sequential readings on
one calibrated detector. Give a complex reference per line in the mode's
phase gauge. Replay computes |signal ± reference exp(i phase)|²/2 at
both pitches from the saved total field, replacing the original external
reference. Each line has its own coherent reference. Different lines add
in power. No optical rerun, phase noise or shared reference drift model.

聚焦存档按谱线保存总场复振幅。回放时替换外参考，给出同一相位基准下
的实虚部及附加相位。两输出可顺序使用同一探测器做差，保留共同增益
和暗电流约束。tests/order_frames.py 合成 0.5 A/W，参考相位 0、
π/2、π 对应 −4.17365、−26.4833、4.17365 nA。核对复场投影和原相移帧，
未修改存档，未计相位漂移。

### One continuous reference phase / 共用连续参考相位

For frame channels with raw standards only, give photocurrent a
phase_halfwidth_rad in (0, π]. Add one common phase offset in that
symmetric range to all references, including across wavelengths and
both meshes. For each contrast, channel and signed pitch difference,
sum the constant, cosine and sine coefficients within each wavelength.
Split the arc at each wavelength's zeros so the gain endpoint giving
each extreme stays fixed between cuts. Test the combined sinusoid at
both ends and its stationary points, repeating for all dark knots.
These are floating-point extrema. There is no frequency-dependent
delay or independent phase jitter. Include the residual numerical
uncertainty when choosing acceptance windows.

所有通道须为带原始标定的参考帧。每个波长合并同频项，过零切分相位区间，
逐段按符号取增益端点，再查共用正弦的极值。两档网格差也用同一偏差。
tests/order_phase.py 合成全圆差分 ±26.8101 nA，求和恒为 41.1392 nA
（同档内）。限制 ±0.1 rad 后差分约 [−6.797,−1.509] nA。另核相反
两谱线共享相位及独立增益区间。不含色散延迟与独立抖动。

### Shared reference delay and dispersion / 共用参考臂延迟与色散

For the same raw standards and frame channels, add for example

~~~python
reference_delay = dict(reference_nm=600, delay_fs=[-.6,.8],
                       gdd_fs2=[-.3,.5], steps=[16,16])
~~~

In photocurrent this adds τ Δω + D Δω²/2 to each reference phase,
where Δω = 2π × 299.792458 × (1/λ − 1/reference_nm) in rad/fs for
vacuum wavelengths in nm. Positive delay uses exp(−iωt). Supply any
constant carrier phase in the frame or bound its common offset with
phase_halfwidth_rad. Give equal endpoints for a known τ or D.
Use one pair across all channels, lines and pitches for each reading.
At grid nodes optimize the common phase as above. For any fixed gains
and phase, tensor linear interpolation misses each sinusoid by at most
its amplitude times the sum of squared phase steps divided by eight.
Enlarge both bounds by these errors at maximum gain per dark knot.
This covers continuous τ and D under the quadratic model, with ordinary
floating point arithmetic. Optical lines remain discrete.

tests/order_delay.py 使用 450、900 nm 人工复场和 600 nm 参考，
上例延迟、色散区间及 ±0.1 rad 共用相位。差分为两个余弦之积乘
20 nA。二分外包未决，十六分 [12.4438,20.0212] nA 通过 [9,21] nA，
另核单谱线附加 π/2 相移符号。两轴分别按线性插值二阶余项外扩，
含网格差的同参数抵消。未计更高阶色散、独立抖动或实测数据。

### Detector voxel refinement / 探测器体元细化

Pass optional mesh to arrays and estimate, with max_unknowns (positive
integer), tolerance_W and tolerance_A (absolute nonnegative). Split every
detector cube on both sides into eight equal cubes. Reuse the same
grating response for both pitches. This doubles the linear solve count
and multiplies maximum dimension by eight. Cap the dimension before
starting workers. The cap does not include field storage or solver
workspace. Assume gain and collection uniform inside each parent.
Apply calibration once after summing absorbed watts. In each face,
octant_cell_absorbed_W and octant_coarse_cell_absorbed_W follow parent
order then increasing (x,y,outward distance) lexicographic order.

The readout shows refined results and keeps original alongside them.
mesh_change compares each disk and harmonic level separately. Check the
sum of absolute changes in parent absorption across sides and wavelengths
against tolerance_W and each signed reading change against tolerance_A.
Windows include both pitches. replay repeats the same checks on archived
powers with new calibration, including shared mask vertices. Two pitches
do not establish spatial convergence or validate uniform collection.

可选 mesh 先核矩阵维数上限，双面同步八分，复用光栅响应。按原格求和后
再标定，逐谱线逐格功率变化取绝对值后合计，各电流单独比较。每档谐波和
积分探针分别保留证据。tests/order_mesh.py 以弱吸收极限独立计算玻璃前驻波
和后行波，细格前后吸收约 7.10965、6.83139 × 10⁻²³ W，主盘格距变化
6.50188 × 10⁻²⁶ W。维数限 47 拦截 48，归档复算变化一致，零容差未决。
仅为合成对照，未验证格内响应均匀性或真实仪器。

### Drift and additional standards / 跨格漂移与补采

Optionally pass `drift={"max_change":[0.4,0.4],"at":0.75}` to masks
(two anchors here) and add time to currents_csv. Normalize all exposure
times and the target readout time at to the same physical interval [0,1].
A start and end weight vector each sum to one, with absolute changes
limited in anchor order by max_change. Interpolate weights linearly in
time, so every exposure constrains the same joint trajectory. For n
anchors and m exposures enumerate 2n−2 planes from 4n+4m plus the two
normalizations, subject to max_systems. trajectories records the endpoint
weights of each feasible vertex. weights and batch give their projections
at the requested time in matching order. Save each query independently.
Add new standards by appending to both CSVs and rerunning with the same
time scale. Use separate holdouts. This gives feasible sets under a
linear drift assumption, without a probability distribution.

可选 drift 指定各锚权重首尾变化上限和读出时刻。曝光电流表增加 time 列，
所有时间用同一物理区间归一化。补采后沿用原时间尺度，重新求可行轨迹，
不得用留出反调标定。tests/order_masks.py 合成首尾收集权重 0.2 和 0.6，
仅首笔时 0.75 时刻可行范围为 [0.05,0.50]，补末笔后锁定 0.50。
总电流窗口半宽 10⁻²¹ A 由未决转通过，10⁻²² A 仍因求积变化未决。
漂移限 0.39 时两次数据矛盾。未验证非线性漂移或实测标准。

### Shared power monitor and uncertain anchors / 共用功率计及收集锚误差

For masks, pass optional power_scale={"a":[0.2,0.8]} for exposure a
(and one positive ordered interval for every other exposure). Actual
absorbed watts equal powers_csv times one common factor per exposure.
Give the same dark pair on every map. After subtracting dark and clipping
the lower current at zero let [L,U] be the allowed signal on each contact,
x its nominal signal under the mixed map, and [l,h] the scale interval.
Require l x ≤ U, h x ≥ L and Lᵢ xⱼ ≤ Uⱼ xᵢ for both contact orders.
These six linear constraints exactly eliminate the scale even with zero
response. For independent cell errors see the interval CSV below.

Optional alternatives is one list per anchor, each containing additional
complete point maps. Model correlated response uncertainty by the convex
hull of that anchor and its alternatives, including gain and split jointly
in amperes per watt. Output anchor_index maps each expanded coordinate
to its original family (zero based). With drift, max_change caps family
weight changes. The internal mixture may vary freely between endpoints,
with expanded weights interpolated linearly. This does not enforce a
single fixed fabrication offset through time.

每次曝光的所有格及两触点共用同一功率倍率。扣除固定暗电流后，交叉
相乘消去倍率，每笔曝光六个平面。alternatives 为逐锚附加完整响应图，
以凸包描述相关误差。漂移上限约束整组总权重，组内首尾可重新分配。
tests/order_standards.py 中合成双触点电流扣暗后为 6 和 2 × 10⁻²⁰ A，
标称吸收 2 × 10⁻¹⁹ W，唯一倍率 0.4，平分和全正锚各占一半。
倍率下限 0.41 时矛盾。未计逐格照明误差，未用实测。

### Collection within detector cells / 格内收集

Use fine = order_process.octants(archive) on the original two-pitch
arrays output, or feed {} to the octants CLI with the archive path.
Keep the original for provenance. The compact result omits fields and
old decisions. Use it with reference, masks and replay. Its detector
lines provide the new coordinates with inherited nominal calibration.
Supply replacement maps for all eight subcells per parent, using the
same physical locations across wavelengths. The parent solve divides its
watts equally among octants. The refined solve uses actual saved octant
powers. The mesh power comparison now sums absolute changes at subcell
resolution and can detect redistribution even at fixed total absorption.
Previously accepted windows may therefore become unresolved.

原两档 arrays 归档经 octants 后，可按新坐标分别标定、拟合和复算。
保留原档备查，导出件省去旧判定及场值。粗格功率均分，细格使用实算
吸收。tests/order_octants.py 将玻璃前驻波中距界面 80 和 60 nm 的
半格分别接到正负端，粗格差分零，细格 5.88565 × 10⁻²⁴ A，对照
弱吸收解析 5.88561 × 10⁻²⁴ A。格内变化限为解析差值一半时未决。
这检验合成收集图，不是实测，也不证明进一步细化已收敛。

### Continuous current screening / 连续工艺电流

Use continuous → arrays → optional octants → currents. For the last
step use the replay request plus envelopes[batch][design][reading],
each like {"source":"translation symmetry and assumed solver error",
"error_A":1e-26,"slope_A":{"move":0}}. Include positive_A and negative_A
even for a difference-only requirement. Joint maps must share contact
limits. Use the currents CLI like replay. Only currents checks between
nodes. Old archives lacking process coordinates require regeneration.

Per node take the hull over harmonic levels, probes, calibration
extrema and pitches. Assume true readings lie inside that hull expanded
by error_A, and absolute changes per normalized axis are bounded by
slope_A throughout the box for every calibration. Check feasibility
of these intervals with the axis bounds, then expand global extrema by
the sum of slopes divided by twice steps. A node entirely outside the
requested window even with error is a failure witness. Missing models,
inconsistent bounds and overlap remain unresolved. These assumptions
must include model discrepancy. Ordinary holdout comparisons stay at
their measured nodes with original tolerances. Supply separate evidence
per scenario and keep the optical shortlist and its source data.

连续光功率筛选后由 arrays 保留工艺坐标，currents 在 replay 请求上
增加逐批、逐设计、逐读数的误差及变化率依据。先合并每点两档谐波、
探针、格距及标定范围，再加节点模型误差和半格变化量。正负触点分别
检查过载，留出仍按各点原容差。tests/order_currents.py 以均匀玻璃
横移 ±30 nm 和独立矩阵核算单节点返回场，差分约 −1.582325 × 10⁻¹⁹ A。
给定零斜率和 10⁻²⁶ A 误差时通过，缺负端依据、放大差分或负端变化率时
未决。实测及连续角谱截断误差不在此合成对照内。

### Finite patches on a substrate / 异质基底上的有限阵列

For unequal exterior indices patch automatically uses the actual
transparent substrate at the nominal back, even under missing tiles.
Use a substrate index between one and four times the incident index.
A host spacer must be part of the original stack. Optional support
selects [subvoxel](subvoxel.md) even for equal indices and accepts its
panels, azimuth_nodes, feedback_steps, feedback_rtol, quadrature_rtol,
rtol, max_iterations and restart. Do not combine with iterative.
Observe the 64-site and pair span limits at both pitches. Inspect
finite_model for the rotated frame and finite.sites for original
coordinates. The reflected field includes self feedback. Unlike
cubewave, use point sampling for the dilute limit.

异质基底由冻结工艺节点逐线读取，末层直接贴合，删去副本后仍保留基底。
tests/order_substrate.py 合成两片缺一，30° TE，玻璃折射率 1.5。
按入射和菲涅耳反射叠加后的驻波强度对深度积分，再乘弱吸收系数及
斜程，周期结果约 4.35569 × 10⁻¹⁷ W。有限片分别在距界面 15 nm 和
7.5、22.5 nm 采样，实算 2.15721 和 2.17273 × 10⁻¹⁷ W。
10 pW 入射时变化超过 10⁻¹⁹ W，维持未决。1 pW 在同一绝对容差下
通过。过大横向跨度单独标记 interface_span。未验证强界面耦合收敛。

### Finite dark-field detector archive / 有限阵列暗场探测归档

Pass 1–16 named objectives to patch. These select the contact solver
even for equal indices. Use [subvoxel](subvoxel.md) apertures with side
(upper or default substrate), na, optional inner_na, azimuth_deg,
span_deg and analyzer in the rotated frame (x,−y,D−z). Only scattered
power is included. Block the specular background independently. Treat
overlapping objectives as separate configurations. Inspect selected_W
by line and by pitch in original then refined order. A failed aperture
quadrature leaves the line unresolved.

~~~python
from os_photonics import order_process as op
# Frozen crossed report on glass, one 600 nm illumination in settings.
archive = op.patch(report, **settings, objectives={
    "front": dict(side="upper", na=1),
    "high": dict(inner_na=1, na=1.5)})
out = op.photocurrent(archive, source="illustration", kind="synthetic",
    channels={"high": dict(dark_A=1e-27, window_A=[0, 1e-25],
        tolerance_A=1e-27, response=[dict(wavelength_nm=600, A_per_W=.5)])})
~~~

The photocurrent CLI takes the saved patch JSON path and a calibration
request on stdin. Give one response per mutually incoherent line in
order. Each selected channel sums line signals plus one dark offset.
Check the sum of absolute per-line changes against tolerance_A before
testing both pitches against window_A. Retain separate decisions by
design and scenario. This postprocessing assumes exact gains and
dark current, with no saturation model or continuous process bound.

有限片启用 objectives 可归档上下两侧孔径，仅收集散射。需独立遮挡
镜面背景，不合计重叠孔径。photocurrent 可无 Node 更换各线响应，
先逐线取格距变化绝对值求和，再核两档总电流。tests/order_objectives.py
在 1 和 2 pW 合成照明下核上下半空间功率闭合，以及普通加超临界通道
等于正交检偏器之和。超临界电流含一次暗偏置，两档 6.72290 和
6.63179 × 10⁻²⁶ A。零变化限未决。未计暗电流和响应误差，非实测。

### Per-cell illumination intervals / 逐格照明区间

Append absorbed_W_error to the powers_csv header in masks and give an
absolute nonnegative half-width per row. Clip the lower endpoint at zero,
then apply optional power_scale. Errors are independent across rows. Both
contacts see the same actual power in each cell. For a cell with nonzero
width, normally all nonzero anchor responses at that location and wavelength must
split in the same ratio. Their magnitudes can differ. Exact-power cells
retain unrestricted splits.

For fixed mixture weights the two currents span a sum of line segments.
Test intersection with the measurement rectangle by projecting onto both
axes and every segment normal, in both directions. The fixed split makes
each support value linear in weights. With a common monitor eliminate its
reciprocal by pairing all lower and upper bounds after dark subtraction.
Many different ratios increase both projection cost and plane count.
Use the original CSV for the cheaper exact-power path.

每格功率加减绝对半宽，下端截到零，再乘曝光共用倍率。功率不确定格的
非零响应通常须在各锚保持相同分流比例。双触点共享各格实际功率，按各线段
法向及坐标轴投影，联合约束两端读数。tests/order_illumination.py
合成功率区间 [1,3] × 10⁻¹⁹ W 等分收集，权重范围 [7/15,1]，加
[0.5,2] 倍率后为 [7/30,1]。两端扣暗后不等即矛盾。不同分流的前后
两格得到 [0.3,0.6]，未通过原等分留出。以上均非实测。

One uncertain cell per exposure may instead change its split arbitrarily
across maps, with common dark currents and identical A/W pairs across maps
for each other illuminated cell. Different exposures can target different
cells. Divide the dark-subtracted rectangle by the common monitor and
subtract the remaining cells' segments. This convex polygon has edge
normals from the axes, radial edges through scaled corners and the
background segments. Project the changing cell on those normals and
eliminate its reciprocal power. Test zero power separately. This uses
the same rational vertex enumeration, drift and replay as fixed splits.

单次曝光允许一格不确定功率的分流比例随锚任意变化。暗电流以及其余
受照格的两端 A/W 须跨锚不变。先扣暗、除共用倍率、减背景线段得到
剩余电流多边形，再消去该格功率倒数，单独检查零功率。
tests/order_split.py 合成双端净电流 (12,8) × 10⁻²⁰ A，背景每端
[2,4] × 10⁻²⁰ A，前格分流权重 [5/8,2/3]，加入 [0.8,2] 共用
倍率后为 [31/50,1]。多格同时改变分流方向仍受限。

For arbitrary splits in multiple uncertain cells, set split_steps=4
in masks, optionally with fixed_choices or fixed_steps. Divide each power interval
whose response can rotate into that many bins before applying power_scale.
This costs steps raised to the number of such rows, across all exposures.
Within each box, project each anchor separately on the axes and all
anchor segment normals. Allowing each anchor to reach its own support
can only enlarge the feasible set. Take all surviving vertex maps into
replay as **outer bounds**. For witness only, recompute the exact
two-contact polygon with the original power intervals at a relaxed
centroid or vertex. Witness weights are expanded, start then end with
drift. No witness or insufficient max_systems suppresses the batch.
A finer partition may still miss an isolated solution.

多格任意分流可设 split_steps 分割各变方向格的功率区间。按锚分开投影
构成外包，再以原功率区间核验实际混合响应。未找到见证或超预算均不回放。
成本随变方向格总数指数增加，可搭配离散或连续固定锚。
tests/order_multisplit.py 合成两格净电流 (12,8) × 10⁻²⁰ A，共同分流
权重解析 3/5，四分外包 [9/17,15/23]，八分 [21/37,12/19]。反转
后格接法后覆盖解析 [2/3,1]，留出未通过。未使用实测。

### Time-invariant anchor choices / 跨时固定锚

For discrete correlated map errors, pass masks an optional
fixed_choices={"nominal":[0,0],"other":[0,1]} for two families.
Each name selects a complete instrument. Index zero selects the base
anchor, one its first alternative, and so on. Use the same choices in
all exposures and at readout. The family weights can still drift.
Store choice beside weights and trajectories, and excluded for choices
inconsistent with the data. Replay checks the union of feasible vertices.
max_systems is shared. A budget stop or possible overload suppresses
the whole batch. Only the listed joint realizations are considered.
There is no interpolation between choices.

逐组按索引选定一个锚，整套选择跨时间共用。各族之间仍可按 drift
变权。tests/order_frozen.py 以合成首末净电流 (6,0)、(3,3) × 10⁻²⁰ A
核对，同一族内部允许时变可解释，固定全正或平分均不可行。另验两族
权重漂移，半增益被排除，全增益读出权重 0.5。只检查列出的组合，
不插值，未使用实测漂移。

### Continuous shared anchor error / 连续固定锚误差

Use masks with fixed_steps=8 instead of fixed_choices and give one
alternative for each varying family, none for fixed families. A single
unknown parameter p in [0,1] blends every base with its alternative
linearly in dark, gain and collected A/W. It stays fixed through all
exposures and readout while family weights may drift. Prior restrictions
on the expanded maps (including common dark for power_scale) still apply.

In each equal parameter cell minimize every plane coefficient separately
at the endpoints. Nonnegative family weights make this a necessary
condition. Lift each relaxed vertex to both endpoints, covering the
bilinear readout by convexity. The returned batch, weights, trajectories
and parameter_cover are **outer bounds**. Some vertices can be impossible.
Only witness records a verified solution, with expanded weights in anchor
order, start then end for drift. Its parameter is found by intersecting
the original constraints for a relaxed vertex. A missing witness suppresses
replay even when the cover is nonempty. Try more steps in that case.
max_systems covers every cell. No probability model is implied.

fixed_steps 等分一个跨族、跨时固定的参数。每族从基准到唯一备选线性混合，
无备选则不变。分段放宽不等式系数，端点覆盖所有读出。输出是保守外包，
只有 witness 经原始约束验证。找不到见证时不交付 batch，空包才判矛盾。
tests/order_fixed_path.py 合成首末两次曝光分别要求 1/2 与 0，四段即排除，
单段未决。另一组增益为 1−p/2，末端有效权重 0.6 限定 p≤0.8，八段
保留至 7/8，并通过独立等分留出。未使用实测。

### Joint split and anchor calibration / 分流与固定锚联算

With split_steps and fixed_choices, inspect choice_evidence for each
surviving instrument's witness and box counts. With split_steps and
fixed_steps, every power box gets its own parameter subdivision. The
reported parameter_cover is the union over power boxes. Keep all
surviving outer vertices, including those from boxes without a witness.
At candidate family weights try the feasible parameter interval's ends,
midpoint and secant estimates where a segment aligns with net current.
Verify against the original joint current polygons across all exposures
before supplying a batch. This search can miss feasible points. The
max_systems budget counts linear systems across the whole product.

tests/order_fixed_split.py 联用 split_steps=4、fixed_steps=8、曝光倍率
[0.8,2]。两格合成净电流 (12,8) × 10⁻²⁰ A，公共分流比 3/5，
128 个系统外包 [3/8,3/4]，见证恰为 3/5。加入要求 2/5 的第二次
曝光，功率二分、参数八分仍未决，四分与十六分判矛盾。离散锚则
逐套列 choice_evidence。连续锚将各功率盒的参数外包取并，见证按
全部原曝光复核，不丢弃未找到见证的外包顶点。以上均非实测。

### Raw dark-field standards / 暗场原始标定

In photocurrent replace dark_A and response for any channel by limit_A
and standards_csv with this header

~~~csv
wavelength_nm,power_W,power_error_W,current_A,current_error_A
~~~

For each independent monochromatic standard give power reaching the
detector and current, with absolute half-widths. Clip power below at zero.
Use any listed wavelength for a zero-power dark exposure. Require at least
one strictly positive lower power per distinct wavelength. Use a single
nonnegative dark d per channel and a stable nonnegative gain g per
wavelength. At [p,q] watts and [L,U] amperes require d+qg ≥ L and
d+pg ≤ U. Intersect projected dark intervals across wavelengths.
At fixed d all signals increase with gain, as does the sum of absolute
per-line mesh changes. Test the lower and upper gain envelopes together
at feasible dark endpoints and their internal slope changes. Keep fits
and raw standards alongside the archive. Rational constraints convert
to floats for readout. Missing, inconsistent or potentially overloaded
standards and possible readout overload remain unresolved. Repeated
same-wavelength lines must see the same response.

按单色标准和绝对误差拟合非负暗流与各波长共用响应。先消去逐次功率，
再对暗流求共同可行区间，逐一检验上下包络折点。tests/order_dark.py
对超临界通道用合成标准 100 ± 20 × 10⁻²⁷ W、60 × 10⁻²⁷ A，
暗流 [0,20] × 10⁻²⁷ A。另用两波长代数数据核内部折点 d=2/3 处
最小电流 19/6 A。未测量真实探测器，也未覆盖漂移和非线性。

### Specular leakage / 镜面漏光

In photocurrent optionally give background by objective, for example
background={"ordinary":[dict(wavelength_nm=600,blank_W=[1e-15,2e-15])]}
for one line. Supply one entry per illumination in order and document
the blank and overlap evidence in source. Use the finite power B actually
passing the same analyzer and pupil from the bare interface, including
any stop. Use independently measured or modeled values for that beam
and alignment. Never infer B from infinite plane-wave irradiance alone.
The patch still assumes uniform local illumination of the copies.

For scattered power S add B and the cross term 2r√(SB), where r is the
real normalized field overlap, including temporal coherence. Default to
the full interval [−1,1] separately at each pitch. For known incoherence
give overlap=[[0,0],[0,0]]. Check the interior minimum in √B. In the mesh
difference the same B cancels and the remaining term is affine in √B
at fixed overlaps. Inspect total_ranges_W by line then pitch. Unlisted
channels still assume perfect rejection. Applies to fixed and fitted
gains. No field phase is reconstructed from power.

逐线给空白基底经同一光阑与检偏器后实际进入接收端的有限功率范围。
场重叠实部默认未知，双格距共用空白功率，重叠界分别给定。镜面项与
散射项相干，完全相消可能出现在功率区间内部。tests/order_blank.py
对合成普通角通道核对相消、非相干及原始标定联算。未求解完整有限束
照射下的散射，也未将平面波通量直接当作空白功率。

### Sequential detector contrasts / 切换孔径差分

In photocurrent give optional contrasts such as
{"Q":{"coefficients":{"x":1,"y":-1},"window_A":[-1e-6,0],"tolerance_A":1e-9}}.
Switch apertures on the same stable detector. Repeat identical raw
standards_csv and limit_A in every participating channel. Use the same
illumination each time. Check individual current windows and the signed
combination. Sum coefficients before applying dark, and combine power
ranges with signs at each wavelength before optimizing its common gain.
Individual calibration or mesh problems suppress the contrast.
The absolute coefficient sum weighted by individual mesh changes bounds
the contrast change. Background uncertainties across apertures are
treated independently. No simultaneous beamsplitter loss is assumed.

同一稳定探测器顺次切换孔径，逐波长先合并有符号功率再用共同响应。
差分消去暗流，各通道仍独立检查饱和和窗口。tests/order_contrast.py
合成正交检偏器各自电流范围重叠，联合差分两档合计范围为
[−2.117,−0.9335] × 10⁻²⁶ A，过载风险保留未决。

### Finite currents across fabrication / 有限片连续制造联判

After continuous → patch → photocurrent, the patch archive carries
the fabrication lattice. For those archives photocurrent automatically
checks the entire box. Old patch archives without process coordinates
remain sampled only. Recompute them for continuous screening. Give
envelopes[design]["channels"][name] and, if requested,
envelopes[design]["contrasts"][name] with source, error_A and slope_A
as in currents above. Attribute separate bounds to each reading.
Assume the hull of both pitches and all calibration and blank cases,
expanded by error_A, covers each true node current. Include uncertainty
in modeling the finite beam and detector. Global slopes must also cover
intermediate geometries that cannot be registered to the finite grid.

Inspect sampled_status and continuous separately. accepted requires the
optical screen and every current window over the box. A missing model,
unresolved patch or mesh, incomplete calibration or unsupported standard
wavelength leaves that check unresolved. Give standards_csv=null to
explicitly record missing calibration along with the detector limit and
window. Never extrapolate a calibration to a new line.

连续制造后 patch 保存工艺格点，photocurrent 同时检查各通道与差分。
逐项给模型误差和全域变化率，格点只需两档格距与标定范围的外包加误差
覆盖真值。未给依据时保留采样结果，全域未决。tests/order_finite_box.py
在玻璃上平移缺片阵列 ±30 nm，合成 1 pW 入射。按平移对称、假定
10⁻²⁸ A 模型误差，差分外包约 [−7.157,−3.011] × 10⁻²⁷ A。
改用每单位 4 × 10⁻²⁷ A 变化率即未决。缺标定、波长超域和未解节点
亦未决。未验证真实工艺和探测器。

### Independent finite comparisons / 有限片留出联判

Optionally supply holdouts_csv to photocurrent with this header

~~~csv
design,scenario,group,name,observed_A,tolerance_A,kind,source
~~~

Use group channels or contrasts. Use measured, synthetic, analytic or
independent_numerical for kind. Freeze standards, blank, process models
and windows first. Check independence and exact experimental conditions
outside the program. Compare each named node prediction minus observation
to ±tolerance_A without absorbing model or lattice errors into the
tolerance. Keep mesh and overload checks. accepted is unchanged.
accepted_with_holdouts additionally requires at least one observation per
requested channel and contrast for that design and all comparisons passing.
Inspect validation for missing entries and repeated observations. Passing
a synthetic comparison or one node cannot validate a real fabrication box.

固定名单后按设计、工艺点和读数登记独立留出。保留原判据，预测减观测
的残差全在容差内才通过，完全分离为失败，部分重叠未决。所有请求的
通道和差分各至少一次且全部通过才能进入附带留出的名单。调用者核对
独立性。tests/order_holdouts.py 的合成差分 −5 × 10⁻²⁷ A，半宽
3 × 10⁻²⁷ A 通过，缩至 1 × 10⁻²⁷ A 未决，再加反号记录失败，
均不改变原工艺名单。非实测验证。

### Invert phase-stepped currents / 多帧电流反演

Use NumPy and the same frame convention as photocurrent. Supply one
stable detector, a single objective and distinct spectral lines. The
following synthetic currents use a 1 nA dark offset. Frame 4 is withheld.

~~~python
import math
from os_photonics import order_process

frames = {str(i): dict(objective="mode", output="plus", references=[
    dict(wavelength_nm=600, reference_sqrt_W=[1e-4,0], phase_rad=i*math.pi/2)])
    for i in range(5)}
observations = {str(i): dict(current_A=v*1e-9, error_A=1e-12, holdout=i==4)
                for i,v in enumerate([11,6,1,6,11])}
fit = order_process.invert_frames(
    frames=frames, observations=observations, limit_A=1e-6,
    response=[dict(wavelength_nm=600, A_per_W=.5)],
    source="synthetic quadrature", kind="synthetic")
print(fit["signals"], fit["comparisons"]["4"])
~~~

Subtract half the gain-weighted reference power from each reading.
Fit a shared intercept (dark plus half the gain-weighted signal power)
and both signal quadratures per line against the signed, rotated reference.
Divide each training equation by its positive absolute current error and
normalize columns before SVD. Use at least 1 + 2 × line count independent
training frames. Vary relative line phases to distinguish wavelengths.
Possible training overload or deficient rank gives unresolved. Inspect
scaled singular values and component_error_sqrt_W even at full rank.

Errors propagate as sums of absolute linear coefficients times input
bounds, including training sample reuse in predicted-minus-observed
residuals. They assume exact gains, phases, amplitudes and stable signals.
No model error, drift, floating-point margin or confidence level is
included. computed records an estimate only. Inspect all comparisons,
including overloaded holdouts. Use kind measured, synthetic, analytic or
independent_numerical according to provenance. Verify independence externally.

同一探测器和接收模式逐帧读数，按谱线给定固定增益、复参考和相位。先减
参考自项，再联合反演共同截距和各线实虚分量。截距含暗流及信号自项。
训练帧按绝对误差倒数缩放，列归一后奇异值分解。训练可能过载或秩不足
均未决。留出帧不参与拟合。逐项核对预测减观测残差和误差界，假定参考、
响应度和模型准确，未计漂移和舍入。上例复场约 [0.0001,0] √W。
tests/order_invert.py 另核 450、900 nm 合成双谱线、改变留出帧、
退化相位及有限阵列两档网格正向电流反演。没有实测校验。
