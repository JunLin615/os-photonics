# OS Optics power tables / 整机原生膜表

~~~sh
python -I -m os_photonics --python-example optics_coating | python -I -m os_photonics.optics_coating
python -I tests/optics_coating.py
# Optional receiver, Python 3.11+ with OS Optics installed
python -I examples/optics_splitter.py
~~~

Call `os_photonics.optics_coating.solve(**case)`. Give a source note, uppercase
coating_id, OS Optics kind (e.g. ANTI_REFLECTION, DIELECTRIC_HIGH_REFLECTOR,
BEAMSPLITTER, BANDPASS), and a [film](film.md) stack with layers in incidence
order, substrate_n and optionally incident_n. Set increasing wavelength_nm
(vacuum) and aoi_deg (unsigned angle in the incident medium), at least two
per axis and up to 65536 pairs. No measured data are inferred.

Keep the complete result with the recipe. Compare direct s,p R,T to bilinear
power interpolation at all nodes, edge midpoints and cell centres. The larger
power can be rounded down to keep exact decimal R+T at most one for roundoff
overshoots up to 1e-12. Inspect worst per channel and max_abs_balance. If any
sample difference exceeds power_atol (absolute fraction), both exports stay
null. Refine around failures and check separate wavelengths. Midpoints can miss
narrow features, so sampled_pass gives no uniform guarantee.

For OS Optics [edf7a9e](https://github.com/JunLin615/os-optics/tree/edf7a9e28d51be02d736c5dc08bbd1c3da8c2996)
use project_coating as a declared PublicCoatingV1 or engine_coating as a
TabulatedCoating. Match both media and the front face. Use only single-pass
power paths. Neither export supplies phase or delay. Defaults in the receiving
engine cannot predict this film's interference or subsequent polarization
mixing. Treat COATING_OUT_OF_RANGE as uncovered even where tracing continues.
The synthetic example checks both models, then traces both splitter paths for
1 mW at 45 degrees in air with OS Optics. Compare 532 nm to direct film, then
526 nm between nodes. Both polarizations at 550 nm are outside the table.

无需安装整机引擎即可离线导出。膜系从入射侧排列，波长用真空 nm，入射角用
入射介质中的非负度数。保存原始配方与来源。每轴至少两个严格递增节点，
总共至多 65536 对。节点、边中点和单元中心逐一核对 s、p 功率双线性插值，
误差超出给定绝对比例就保留未决。最大通道可能为消除舍入导致的无源性
超差而下调，须看各通道误差和能量残差。窄带峰谷需另行加密和留出验证。

project_coating 用于原生项目声明，engine_coating 用于底层追迹。仅限
正向一次通过的功率，须匹配两侧介质。无相位或延迟，不能用整机默认相位
推断干涉和后续偏振混合。越界追迹可能保持边界值，须另列未覆盖。
上例为合成分光器，使用原生双支路追迹核对节点、插值和越界。

## OS Optics LC mirror and field / 液晶镜与复场

Run `python -I examples/lc_exchange.py` with Python 3.11+, NumPy, SciPy,
Node and [OS Optics LC fa6ce19](https://github.com/JunLin615/os-optics-lc/tree/fa6ce19e0e9566a2868807d45358653381184bc0)
installed. This path works independently of OS Optics.

1. `lc_exchange.mirror(**stack)` samples [film](film.md) layers (n,
   thickness_nm) and substrate_n at wavelength_nm, in order from LC down
   to a semi-infinite substrate. The returned native Mirror uses µm.
   Rebuild it at each wavelength. The accompanying normal-incidence complex
   reflection check uses incident_n (default 1) as a **test** medium. The
   actual cell supplies its own incident conditions.
2. `lc_exchange.pack(table, source=note)` converts a native normal-incidence
   LookupTable to JSON-compatible data, including cell parameters, selected
   drive levels, RMS voltages and sampling diagnostics. Keep the original
   solver inputs and revision. The active face is z=0, +Z outward, exp(−iωt).
   The LC table assigns the perfect mirror +I, so reflection_xy stores its
   negative to restore physical tangential E. No phase unwrapping is needed.
3. After JSON transport, `lc_exchange.outgoing(record, pattern=levels,
   incident_xy=field, dx_nm=5000, dy_nm=6000, z_nm=50000)` needs only NumPy
   to prepare a [waves](waves.md) request. Use integer levels [y][x] and
   complex (Ex,Ey), uniform or per pixel in the same device axes, arriving
   from +Z. Increasing columns and rows follow +X and +Y. Pass the result
   to solve. The outgoing periodic field starts at the first pixel centre.
   Missing levels are rejected. Check sampling and window dependence.

The synthetic example checks a dispersive stack against the native mirror,
then a local Berreman pattern field against the saved matrices and the mean
propagated field against the analytic zero order. Local pixels ignore gaps,
lateral coupling and diffraction inside the device. Sample power ratios do
not measure absorbed heat. No device measurements enter this example.

安装后可把色散膜系按单个真空波长转换为 LC 原生镜层，顺序从液晶到基底，
厚度从 nm 换成 µm。每个波长重建。复反射对照用指定透明介质，实际计算
由液晶模型提供边界。把正入射查找表保存为 JSON，保留电压、层参数和
采样诊断。原表以理想镜为单位矩阵，乘负号恢复切向电场的物理反射相位。
原点在首个像素中心，列沿 +X，行沿 +Y，光从 +Z 入射并向 +Z 返回。
可输入统一或逐像元复偏振矢量，按整数灰阶取矩阵，再以周期角谱传播。
接收侧不需要 LC 库，可用 tests/lc_exchange.py 核对。上述合成例不计间隙、
横向耦合和器件内部衍射，像素功率差不能直接当作热源。

### Oblique LC patterns / 液晶斜入射图案

Use native `lc.Incident(jones=(1,.5j),polar_deg=31,azimuth_deg=-17)`
with method="berreman" in pattern_field. Pack its table as above.
Normal records retain schema /1. Oblique records use /2 with polar_deg
from the normal and azimuth_deg from +X toward +Y. Pass tangential
Ex,Ey **without** the carrier phase to outgoing. Use this revision of
[waves](waves.md) to propagate the periodic complex envelope at the
saved angle. The specular reflection keeps the incident transverse
direction (sin θ cos φ, sin θ sin φ). The example checks three native
drive levels against the normalized full vector flux and the complex
field after 50 µm. These are simulated plane-wave checks. A patterned
device can generate unresolved orders or violate power closure in a
local model. Vary sampling and inspect flux before using it.

原生 Berreman 斜入射表另存 /2 格式，记录极角与从 +X 朝 +Y 的方位角。
入射与镜面反射的横向方向余弦相同。传入去载波的切向电场，
由当前版本 waves 按保存的载波方向传播包络。正入射 /1 格式兼容。
例中逐灰阶核对完整矢量功率和 50 µm 传播相位，均为软件模拟。
局部模型不计横向耦合，图案的未解析级次和功率闭合需另验。

### Active subpixels / 有效开口与子像元

Run `python -I examples/lc_subpixel.py` with the same native LC package.
Pass a native SubpixelField to
`lc_exchange.subpixel(native, source=note, incident_xy=[1,.25j], shape=[33,33], z_nm=10000)`.
Use uniform tangential incidence or one vector per native sample in
native order (rows toward **−Y**). These are envelopes. The returned
request for waves starts at the device centre, with rows toward +Y and
periods equal to the full device widths. Keep the incidence, drive,
director settings and source with the record. Only the request is needed
for propagation. Output shape is [rows,columns], 1 to 128 per axis.

Assume zero reflection in gaps and a constant reflected envelope over
each active rectangle. Integrate the rectangles analytically with sinc
factors at the selected signed Fourier orders. omitted_fraction counts
discarded transverse mean square relative to the original tiled field,
including dark gaps. It is independent of z and does not bound flux
error. Refine the native director, subpixel grid and retained orders
separately. The synthetic 3D example uses coarse lateral coupling,
zero electrode gap, optical fill 0.9 and local column optics. It checks
three propagated orders by separate midpoint integration.

直接使用原生子像元复场，原生行沿 −Y，输出首点位于器件中心，行沿 +Y。
假设开口外无反射，逐个矩形内包络常数，积分保留指定傅里叶级次。
遗漏比例只针对横向场均方，不能当作热量或功率误差界。示例三维指向矢
包含横向耦合，电极无缝，光学开口率 0.9，柱内局部光学不含横向传播。
需分别加密指向矢网格、子像元与传播级次。

### Finite LCOS output / 有限液晶阵列

With OS Optics edf7a9e and OS Optics LC fa6ce19 installed, run
`python -I examples/lc_array.py`. This creates a synthetic temporary project,
reopens the verified run and imports DEVICE_PLANE via lc_exchange.device_plane.
Use the complete JSON result, the model's [x,y] pitch_mm and area fill_factor,
and confirm normal_incidence=True. Supply a single polarized beam in vacuum,
pixel sampling and known delivered watts. Verify these assumptions against the
project. Pixel rows reverse into +Y, +Z points out. The active inner rectangle
is centred and scaled by sqrt(fill_factor) on both axes. Outside the reported
region assume darkness. The reconstructed constant fields are normalized
by the reported delivered watts with peak plane-wave impedance. Retain the
engine identity, issues, phase reference and original project. An absolute
interferometric phase and exact integrated diffracted flux are not implied.
Check centre-field agreement and propagation subdivisions separately.

原生 LC 模型经 Optics 项目核验后读回复场，指定模型节距与面积填充率，
仅用于真空法向单束已知偏振及瓦数的像元中心采样。按输出功率归一化，
反转行序使坐标沿正 Y，向正 Z 传播。有效区内场取常数，间隙和区外置零。
保留原项目、相位参考和问题记录。点采样高斯与原生孔径矩的误差见 #1990，
不能据此声称绝对相位或衍射功率已校准。

For several native polarized beams call lc_exchange.device_modes with
the same inputs and steps for the downstream camera. Pass its modes
to aperture_camera.solve. The native first axis already includes the
amplitude weights. Use one common scale to match total delivered power,
propagate each Jones field separately and add pixel watts. Beam IDs follow
zero-based native order. This does not supply mutual phase. Per-beam shares
are approximate when the centre sampling errors differ. The same example
checks a two-source project against separate runs at 1 and 2 mW.

多束原生偏振光用 device_modes 加入相机 steps，把 modes 交给
aperture_camera.solve。原生阵列首轴已带振幅权重，只按总交付瓦数统一
定标，逐束传递复场，像元上非相干加功率。按原生顺序从零编号，不推断
束间相位。各束中心采样误差不同会影响功率占比。上述示例对照双源项目
与 1、2 mW 分别运行。

### Oblique native beams / 原生斜入射多束

Use normal_incidence=False with device_modes or device_plane to read
arrays.summary.beams in native field order. Require specular unit
directions into +z. Reconstruct Ez by transversality, use the total
three-component norm to apportion delivered watts, and scale each
electric field by 1/√cosθ for normal flux. Vacuum only. Native pixel
centres already include tilt. carrier_uv adds exp(i k (u Δx + v Δy))
only within each active rectangle. Refine the first step's subcells to
resolve this phase as well as propagation. The equivalent local plane
waves do not guarantee total radiated power after aperture diffraction.

Run examples/lc_array.py. Two synthetic project beams tilted by +0.05
and −0.04 rad deliver 275.652 µW together. The finite sensor receives
49.4404 nW at eight subdivisions, matching the separate projects' sum.
Native LC response here is angle independent. Test angle-dependent
material response separately. The normal Gaussian check remains unresolved.

多束或单束可按原生顺序读取各束镜面方向，横向条件重建纵场，按三分量
强度分配交付功率后按法向通量换算。像元中心已含倾斜相位，只在有效矩形
内部续相。首段需加密子格，有限孔径辐射总功率另核。示例用真空和固定
液晶响应，未验证真实角度色散。法向高斯对照仍保留原未决。

### Per-beam native tables / 逐束原生角表

Use `lc_exchange.angular_modes` as in `python -I examples/lc_array.py`
with Optics edf7a9e and LC fa6ce19. Supply a complete native device
plane for directions and labels, vacuum LC cell, drive and a callback
`rerun(label, model)`. The callback must run only that source at its
original power, pattern and pose with the supplied model and return
the verified DEVICE_PLANE document. Each native Berreman table includes
polarization coupling. Label, wavelength, grid and specular direction
must match. The caller is responsible for the remaining project inputs.
Sum independently normalized modes incoherently. Keep the returned
tables and run identities. One angle per beam omits intra-beam angular
spread and interpixel coupling.

以原生输出中的逐束镜面方向生成全偏振角表，回调按标签单束重算，
保持原功率、图案和位姿。两束理想镜面合成对照，固定法向 Jones 表与
逐束 Berreman 表分别接收 58.8576、59.1003 nW，包含算法和角度两项变化。
0.84 反射率原算例另保留，改用 Berreman 时最大奇异值达参考场的
1.027406568，原生接口拒绝，未裁幅。仍需独立角分布和实测标定。

### Coherent incident spectrum / 束内相干角谱

Use lc_exchange.beam_spectrum as in python -BI tests/lc_spectrum.py
with OS Optics LC fa6ce19 and NumPy. Supply the sampled periodic complex
tangential incident_xy envelope on the pattern grid with carrier_uv
(direction cosines), pitches and wavelength in nm. The first sample
defines zero phase. Each nonzero propagating FFT bin uses a separate
native Berreman reflection table. Rephase each local result to the same
carrier before adding complex fields. Call solve on the returned request.
Bins include the tables and input components. omitted_fraction is the
discarded tangential L2 norm divided by input norm for grazing and
evanescent bins. Above max_omitted_fraction no request is emitted.
This is not a power bound. Refine pitch and window for aliasing, especially
after pattern multiplication. No lateral director coupling is modeled.

每束单独给周期像元复包络和共同载波方向余弦，首点零相位。逐传播频点
建原生角表，恢复相对载波相位后相干合成，再用 waves 传播。掠射和倏逝
分量按切向场二范数占比单列，超预算返回未决。需另核功率和空间混叠，
尤其是图案调制后的高频分量。每个非零传播频点需一次原生建表，限局部一维液晶。

### Finite LC pixels and receiver / 有限液晶像素与接收窗

Use lc_exchange.finite_beam with a sampled incident envelope as in
`python -BI tests/lc_window.py` (NumPy, OS Optics LC fa6ce19).
Supply two increasing FFT shapes windows_yx. Only the incident envelope
is zero extended. Reconstruct the native reflected field on active_nm
rectangles with the full phase of each bin inside each pixel, referenced
to the first center origin_nm. The physical array ends at the specified
pattern. Propagate through gap_nm using the nonperiodic vector kernel.
Use field_unit_v_m for peak field and finite_aperture detector settings.
Check each pixel for changes in window and detector sampling. Refine
subcells and the original incident pitch separately. max_omitted_fraction
limits discarded incident spectral norm. No lateral LC coupling is solved.

入射包络零填充，两次角谱求解共用原有限器件。各角度按实际载波在有效
矩形内积分，接收面不周期延拓。合成 532 nm 算例从 2×2 扩到 2×3 时，
两个像元分别改变 3.403 和 4.429 pW。逐角原生复场与显式子格核对使用
同一自由空间核。不能据此认为窗口已收敛。另需细化光源采样和器件子格。
