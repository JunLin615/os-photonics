# Coherent returns / 多面相干反射

Run the installed aperture_return example with
`python -I -m os_photonics --python-example aperture_return | python -I -m os_photonics.aperture_return`.
Use a calibrated monochromatic vector input in the conventions of
[aperture_path](finite_aperture.md). Each ordered screen uses a step grid
and constant complex [real,imag] r,t for both sides and both local
tangential components. Each hop uses the target's subcells. The whole
target must lie in the emitting half space on every hop. Only adjacent
screens exchange light. The drive is fixed and the exit has no incident
field. For incident fields F from the front and B from behind, emit
t F + r B forward and r F + t B backward, with phase referenced to each
sheet and time exp(−iωt). Use physically appropriate coefficients.

The forward sweep uses the preceding backward fields, initially zero.
The backward sweep uses the latest forward fields. Stop on maximum
absolute component change in backward incidence (peak V/m), or report
unresolved after max_sweeps. Both output boundaries may feed aperture_path
as plane and frame. For reflected emission v reverses, row order reverses
and the v component changes sign. Keep the entire returned frame.
Inspect residuals and vary grids and subcells. Iteration convergence
does not establish field accuracy or passivity. Local prescribed screens
omit edge currents, angular dependence and nonlocal material coupling.
These finite windows do not supply a closed power budget.

输入为单色峰值矢量场。每面给局部切向场双向共用复反透系数，邻面必须
整体位于相应发射半空间。前扫与后扫交替，反向入射场分量最大变化按
V/m 判定，超限保留未决。反射场翻转行序、v 轴和对应分量，续算须带
完整坐标系。仅为局部指定屏，忽略边缘电流、方向依赖和非局域耦合，
不保证全空间功率守恒。tests/aperture_return.py 对照离散双面几何级数
与倾斜透明极限。

## Two-sided polarization / 双向偏振

A screen may replace r and t with one jones object. Supply four
aperture_path Jones grids named t_front, r_back, r_front and t_back.
Each is [row,column,output component,input component,real or imaginary].
Use the original u,v axes for every block, including back incidence.
Outgoing forward field equals t_front F + r_back B. The other side
receives r_front F + t_back B. The reverse chart conversion follows
this sum. Tests include cross-polarized transmission and unequal
reflection from opposite sides. The test checks algebra only. Provide
your own frequency-specific physically consistent data.

可逐面改用 jones 对象，四组矩阵分别描述两侧入射的透射与反射。
所有矩阵均用原面 u,v 基，按行、列、输出分量、输入分量、实虚排列。
反向场在相加后才换坐标。交叉偏振和正反不同反射的测试只核对代数，
实际使用须另行提供对应频率的物理数据。

## Coated screens and finite receivers / 镀膜面与有限接收机

Use a screen coating object with source, layers in [filmports](filmports.md)
order and signed front angle_deg in the local u-normal plane. Both exterior
media use the input real index n. Tangential p and s align with u and v,
respectively. Equal exterior admittances allow direct use of each power
scattering matrix for its corresponding electric component. Shift both
reference planes to the sheet midpoint by multiplying each S entry by
exp(−i 2π n cos(angle) depth / wavelength). Thus an index-matched film
adds no extra propagation. Inspect films for the original plane-wave
solutions with unit front drive and the shift. Their absorption is for
that reference drive only. Use this local approximation where a single
design angle describes each side and walkoff is negligible.

Optionally provide receivers with reflected and/or transmitted arrays
of aperture_path steps ending in detectors. The returned paths include
signed active_W. Check parent convergence before using either path.
Receivers do not feed back. Run python -I tests/aperture_coating.py
for the synthetic matched phase and absorbing pair.

每面可指定 coating，前侧入射角取局部 u 与法向平面内的有符号角度。
膜两侧同一透明介质，切向 p、s 对应 u、v。两参考面移至膜中心，
匹配膜不重复计相位。限单一代表角且横向走离可忽略。films 中吸收
只对应前侧单位平面波。receivers 可分别接反射与透射路径，末面探测器
给有符号功率，须先核对整体收敛，接收机无回馈。

## Angular film response / 非局域膜响应

Replace coating with `angular_coating={"source":"synthetic","layers":[{"n":2,"thickness_nm":100}],"fft_shape":[8,8]}`.
Requires NumPy. fft_shape gives rows and columns at least as large as
the screen. Each sweep zero extends both incident grids to that size,
applies the two-sided film in their local Fourier chart and crops back
to the screen. Tangential p follows the transverse frequency, s is its
positive quarter-turn, with u,v at DC. Each propagating radius uses
filmports and the same midpoint shift as above. This spatially uniform
film can move energy between samples. Even Nyquist indices use the
negative branch. Inspect films for angles, omitted bins and the last
discarded L2 fraction per applied block, using the complex tangential
field norm before filtering. This is not a power fraction. Grazing and
evanescent bins are removed, including for a matched layer. Vary pitch,
window, padding and propagation quadrature separately. Periodic images,
aliasing, cropping and absent edge currents can dominate. No total
power closure or near-field coating response is claimed.

用 angular_coating 指定均匀膜、来源和补零行列数。逐面按局部切向频率
分解 p、s，双向施加各角度的膜响应，再变换回有限面并裁切。限传播级次，
匹配膜也去掉掠射及倏逝分量。films 记录删除的频点数及各块末次入射
切向复场的被删范数比，不能解释为功率。分别加密网格、扩窗、补零及检查
传播积分。周期副本、混叠和边缘误差仍需核实。运行 tests/angular_sheet.py，
合成倾斜双面迭代四次达限，但截掉约 65% 场范数。另用斜向平面波核对单层
Airy 复振幅。

## Hemisphere accounting / 半空间功率账

Pass `radiation={"polar":12,"azimuth":32}` to solve (NumPy). For each
finite tangential grid treat cells as constant rectangles and the outside
as zero. Fourier transform peak V/m including rectangular sinc factors
and cell area in m². At the propagating transverse frequency in cycles/m
project onto radial p and azimuthal s. Integrate

    n (|Ep|² + μ² |Es|²) / (2 Z0 λ_medium²)

over the outward hemisphere with Gauss quadrature in μ = cos θ and
uniform azimuth. Each sheet reports both incident equivalent boundary
powers, both outgoing powers and signed input minus output. Reflected
and transmitted watts span their respective whole hemispheres. Forward
gaps start at the drive, reverse gaps are indexed by the receiving screen.
They compare one emission with the next finite re-emitting boundary.
Synchronized final incidence is used on each sheet. Check convergence
before interpretation. Negative differences are retained. Cropping,
sampling, omitted modes and iteration error can change either difference,
so neither is a heat source. The accounting residual tests arithmetic
only. This adjacent-window model omits bypass and edge scattering.
Vary both angular orders and spatial sampling. Run
`python -I tests/aperture_radiation.py` for a point limit, subdivision
and a lossless synthetic pair.

启用 radiation 后，将每块有限切向场视作窗外为零的分片常数矩形，
按上式以介质波长计算整个发射半空间的传播功率。polar 为方向余弦
高斯阶数，azimuth 为均匀方位采样数。各屏用末轮同步的两侧入射场，
列出等效入射、前后发射以及输入减输出。正向间隙从光源开始，反向
间隙按接收屏编号。反射与透射分别覆盖整个外侧半球。留意迭代状态、
角度积分、空间采样、裁窗和模式删减。差值保留符号，不能直接作热源。
总账残差仅核对算术。仍限邻面传递，未计绕过中间面的光及边缘散射。

## Spatial coupling / 跨位置相干反射

Use a screen coupling object instead of local coefficients for a
prescribed finite nonlocal surface. Declare source, kind (synthetic,
computed, fitted or measured), exact wavelength_nm and surrounding n.
Supply blocks with all four Jones names above, each a list of links.
For example the following r_front link reflects u at row 0 column 0
into v at row 1 column 2 with a quarter-cycle phase advance.

```json
{"input":[0,0],"output":[1,2],"matrix":[[[0,0],[0,0]],[[0,0.5],[0,0]]]}
```

Address pairs must be unique within each block. Indices start at zero.
Unlisted links are zero. Sum complex contributions before reverse chart
conversion. These discrete V/m ratios include any cell integration and
use the declared screen pitch, basis and phase plane. Recompute the map
if sampling changes. The solver does not infer phase from power, enforce
reciprocity or certify passivity. Run `python -I tests/nonlocal_sheet.py`.

以 coupling 指定有限面的离散复响应。声明来源、类型、准确波长和环境
折射率。blocks 含双向反透四个列表，逐项给零起算的输入及输出行列与
复矩阵。上例把左上角 u 分量乘 0.5i 反射到第二行第三列 v 分量。
每块中同一地址对只可出现一次，缺项为零。先相干求和再转换反向坐标。
离散系数已含所需面积权重，改变采样须重新提供。不能由功率推断相位，
互易性及无源性需另验。

### Open patches and two-sided sampling / 开放有限屏与双向探测

    python -I -m os_photonics --python-example aperture_patches | python -I -m os_photonics.aperture_patches

Use aperture_patches.solve for a transparent background outside finite
screens. Supply the same ordered sheets and optional phase-locked rear
drive with plane and frame facing the entrance. Set probes to step grids
with gap equal to the number of sheets before the probe. Include detector
for signed normal flux integrated over active pixels. Every tick of the
simultaneous iteration propagates forward contrast (t_front−I) F + r_back B
to every later sheet, and backward contrast r_front F + (t_back−I) B
to every earlier sheet, plus the original drives. A black patch subtracts
the incident field over its own footprint. A transparent patch adds zero.
This thin-mask diffraction approximation omits edge currents. Check the
change of both incident directions, grid sensitivity and order of surfaces.
All targets must fit in their respective radiating half spaces.

Probe E and H in local u,v,normal axes are summed before evaluating flux.
A zero net flux may coexist with a strong standing field. Model a reflecting
sensor as another sheet. The probe alone introduces no absorption or return.

有限屏以外为空背景。各屏只辐射相对无屏的差场，向两侧所有可达平面
传播。黑屏减去自身范围内入射场，透明屏不截断。可在后侧给相锁反向源。
探测面 gap 为前方已有屏数，先相加两个方向的复电磁场，再积分有符号
通量。驻波净通量可为零。探测本身无反作用，反射传感面需另建一屏。
同时迭代两向入射，超限保持未决。薄屏近似不解析边缘电流。

### Faceted terminal sensor / 分片传感面回返

Run `python -I tests/sensor_return.py`. Pass a nonempty sensor list to
aperture_patches.solve. Give each facet a screen with the usual local
frame and scattering data, and a detector in its local u,v coordinates.
Keep all active rectangles inside that screen. Use the front drive only.
screens now lists the upstream patches. probes may be empty or refer
to gaps up to and including the one just before the sensor. The sensor
can also run alone with empty screens and probes.

Every facet receives the primary and all upstream forward differences.
Its reflection participates in all upstream sweeps. The supplied facets
form a single boundary with no mutual illumination, self-shadowing,
or edge currents. Supply separate nonoverlapping visible patches with
consistent normals. The solver checks the upstream propagation half-spaces
but does not test facet intersections. Screen arrays append facets from
first_sensor_index. Inspect status before reading sensor_incident in
facet order. These are signed incident flux pixels with all upstream
returns, before the local reflection. They do not measure absorbed power.

前侧入射，传感面按给定位置和倾角分片。每片用独立薄屏和局部像元，反射回到
各上游面参与迭代。仅报告该片入射能流，不能直接当作发热。调用方须保证各片
互不重叠且无遮挡。未计片间传播、边缘电流和传感面自遮挡。测试将整屏拆成两片，
核对上游回波与探针复场，再移动并倾斜一片，核对无上游反射时的开放探针。
