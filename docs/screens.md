# Multiple thin screens / 多面薄屏

```python
from os_photonics import solve
case = solve({"task": "examples"})["screens"]
out = solve(case)["result"]
print(out["saved"][0]["field"], out["field"], out["diagnostics"])
```

The synthetic slit transmits one of three samples, propagates 150 nm,
advances the first sample by π/2 and propagates another 75 nm. The
intermediate first sample is (2+i)/3. Replace the grids with your own
complex field and calibrated amplitude maps.

Follow [waves](waves.md) for the periodic grid, index n, vacuum wavelength,
pitches, normalization and exp(−iωt) phase. Start at z=0 with field or
tangential ex and ey. Each step first applies one optional screen at the
current plane, then propagates forward by gap_nm (zero allowed). Omit the
screen for a bare gap. Use mask for complex scalar transmission at each
[y][x] or jones for a complex 2×2 matrix per sample acting on column
(Ex,Ey). Every complex number is [real,imaginary]. Ez is reconstructed
after each screen. No interface reflections, passivity checks, pixel
averaging or resampling. A power table alone cannot define a phase screen.

The final fields are always returned. Set save to true on selected steps to
store their exit fields in saved. Step indices start at zero and z_nm is
cumulative. Compare incident and per-gap diagnostics, vary pitch and
window and check for periodic replicas and evanescent content. Changes
in forward flux at a prescribed mask do not establish absorbed power.
For incoherent mixtures supply the same steps to [coherence](coherence.md)
with method screens, placing the fields in modes. This returns final
statistics and per-mode diagnostics. Use separate screens runs for fields.

合成例在周期网格上先过单点狭缝，传播 150 nm，再将首点相位增加 π/2，
继续传播 75 nm。首面出口首点为 (2+i)/3。沿用 waves 的单位和相位约定。
每步先乘同尺寸的复振幅 mask 或逐点作用于 (Ex,Ey) 列向量的 jones 矩阵，
再沿正 z 传播 gap_nm。允许无屏或零间距。复数按实虚排列，纵向分量由角谱重建。
save 保存该步出口场，步号从零起，坐标累计。coherence 的 screens 方法
支持多模式不相干叠加。请检查采样、周期副本和倏逝波。本模型忽略界面反射，
不校验无源性，通量差不能直接当作吸收，单靠功率表也无法确定相位。

## Patterned isotropic coatings / 图案化各向同性膜

```python
from os_photonics import solve
mat = dict(source="synthetic", samples=[[450, 2, 0], [550, 2, 0]])
pattern = dict(stacks=[[], [dict(n=mat, thickness_nm=125)]], labels=[[0, 1]])
case = dict(task="screens", field=[[[1, 0], [1, 0]]], wavelength_nm=500,
            dx_nm=200, dy_nm=200, steps=[dict(film_map=pattern, gap_nm=0)])
print(solve(case)["result"]["field"])
```

A step can use film_map in place of mask or jones. Each zero-based label
selects one [film](film.md) stack in incident order. All fronts coincide.
Shorter stacks, including empty sites, end with the same transparent host
up to the thickest stack in the list. Its depth contributes to z_nm before
the free gap. The synthetic phase check above gives i for the host path
and −1 for the half-wave layer. See diagnostics.planes[i].film_map for
padding, evaluated indices, complex transmission and local power balance.

Use only as a local normal-incidence approximation on near-axis fields with
slow lateral variation. The two-pixel algebra check cannot predict a physical
grating. Internal reflections within each stack are included. Edge coupling,
feedback between screens and diffraction within the thickness are omitted.
Use [crossed](crossed.md) for a periodic full-wave comparison.

以 film_map 替代 mask 或 jones，labels 从零编号，stacks 按入射顺序提供膜层。
各区前表面对齐，较薄处在后侧补相同透明介质至列表最大总厚度，累计 z 含该厚度。
示例空区相位因子为 i，半波层为 −1。诊断列出各区补长、折射率、复透射与功率。
仅适用于近轴、横向缓变的局部正入射近似。保留各区内部多次反射，忽略区间横向
耦合、屏间反馈与厚度内衍射。两像素代数检查不能用于真实光栅预报。

Run `python -I examples/screen_study.py new.zip` from the checkout after
installation. Four synthetic wavelengths pass through a graded coating
and a soft stop. The example ranks the final on-axis squared amplitudes,
loads just the leading case and checks its intermediate plane and replay.
This discrete comparison does not establish spectral optimality or give
absolute detector watts.

安装后在仓库运行上述命令，指定新文件名。四个合成波长分别经过厚度渐变膜
和软光阑。按末面轴上振幅模方排序，仅取回首位算例，读取中间面并复算。
离散排序不代表连续谱最优，也不能直接给出探测器瓦数。

## Vector detector planes / 矢量探测面

```python
from os_photonics import solve
sensor = dict(shape=[1,3], center_nm=[0,0], pitch_nm=[100,200])
r = solve(dict(task="screens", wavelength_nm=600, n=1.5, dx_nm=200, dy_nm=200,
               ex=[[[0,0]]], ey=[[[0,1]]], field_unit_v_m=2,
               steps=[dict(gap_nm=100, save=True, detector=sensor),
                      dict(mask=[[[0.5,0]]], gap_nm=100, detector=sensor)]))["result"]
for plane in r["diagnostics"]["planes"]:
    print(plane["forward_W"], plane["detector"])
```

Set the common peak electric scale in V/m. Each optional detector observes
the step exit without changing the fields. shape is [rows,columns] up to
256 each. Pairs for center, pitch and optional active_nm (defaults to pitch)
are x,y. Center the array relative to the first sample at (0,0), increasing
with column and row. Only one period from −pitch_field/2 to
(N−1/2) pitch_field on each axis counts. The synthetic coverage fractions
are [0.5,1,0.5]. Halving the amplitude quarters the power.

pixel_covered_flux_W integrates (E × H*)z / 2 over each covered active
rectangle using the Fourier difference orders of the propagated field.
covered_flux_W sums these complex pairs. Real parts are signed net watts,
imaginary parts are reactive. pixel_W and active_W give real watts only
for fully covered pixels and arrays respectively (coverage tolerance 1e−12).
Check forward_W over the whole period against incident and inspect closure_W.
These probes model neither detector backaction nor quantum efficiency.
Use save for phase, and sum mode diagnostics with the supplied incoherent
weights when using coherence. Check sampling and window dependence.

统一给出峰值电场标度 V/m。各步出口可放无扰探测面，行列数分别上限 256，
阵列中心、节距、有效尺寸按 x,y 输入，缺省全填充。首样点为原点，边界外延
半个采样间距，超出这一周期不回卷。按傅里叶差频逐像元积分复坡印廷通量，
实部为有符号净瓦数，虚部为无功分量。示例覆盖率为半、全、半，振幅减半后
功率为四分之一。覆盖不全时完整读数为 null，另给已覆盖部分。未模拟探测器
反作用与量子效率。相位用 save 保存，非相干模式的通量按各自权重相加。

## Incoherent lines with specified watts / 按瓦数叠加非相干谱线

```sh
python -I -m os_photonics --python-example screen_power | python -I -m os_photonics.screen_power
```

Use os_photonics.screen_power.solve with the same keyword arguments.
Give each mutually incoherent mode a unique id, vacuum wavelength_nm,
positive power_W over one input period and complex ex, ey on a common grid.
All modes see the same steps. Fixed masks and Jones maps are assumed
achromatic. Use film_map for wavelength-dependent material evaluation.
Combine coherent contributions to each single mode before calling.

The synthetic 1 and 2 mW lines each fill the window. Both first-plane
pixels receive 1.5 mW. Halving the second polarization amplitude leaves
1.5 mW total at the second detector. The planes array sums signed real
watts only. Missing area keeps the full pixel and total null.
For individual phases multiply each mode's saved fields by its positive
field_unit_v_m. unit_diagnostics uses 1 V/m per amplitude unit, so scale
its powers by field_unit_v_m squared. Do not normalize near-zero forward
power or infer unmeasured spectral weights. Use explicit line powers,
with no automatic bandwidth or efficiency correction.

各模式在同一网格输入复场与单周期正向功率，谱线间非相干，同一模式内
先相干叠加。普通掩模和琼斯矩阵固定，材料色散可通过 film_map 引入。
合成例输入 1 和 2 mW，第一面两像元各收 1.5 mW，第二偏振振幅减半后
末面共 1.5 mW。各面仅相加实部净瓦数。单模式保存场乘 field_unit_v_m
得到峰值电场，单位标度诊断的功率乘该系数平方。避免用接近零的正向通量
归一化。权重由使用者给出，未自动补带宽、缺失谱线或量子效率。

## Resume from a CSV plane / 从外部复场继续传播

```sh
python -I -m os_photonics --python-example field_csv | python -I -m os_photonics.field_csv
```

Use os_photonics.field_csv.solve with the example arguments. Replace text
with the contents of a file from examples/read_field.py or an equivalent
external program. Declare source and kind (synthetic, simulated, fitted
or measured), phase exp(-iwt) or exp(+iwt), shape [rows,columns], pitches,
host n and new steps. The SHA-256 covers UTF-8 text as passed. Positive
time convention conjugates the input. The new masks and results always
use exp(−iωt). All coordinates in nm, vacuum wavelength, first point origin_nm=[x,y] defaults to [0,0].
Require a complete grid with no duplicates (coordinate tolerance 1e−9
sample). Supply field in input_units or ex and ey in input_units or
peak_V/m. Only peak_V/m enables watt calculations. An optional complete
ez grid is ignored and reconstructed assuming forward propagation.
Do not import mixed forward and reflected fields. A power map alone is
insufficient. output uses local z, output_z_nm includes the CSV offset.
Keep the original source and the model assumptions alongside the output.

上述工具按示例格式读入一个完整的周期网格。明确来源、数据类别、时间约定、
形状、采样间距、宿主和后续步骤。首点 origin_nm=[x,y] 默认 [0,0]，单位 nm，坐标允许偏差
为十亿分之一格。正时间约定的输入取共轭，后续屏和输出采用负时间约定。
仅峰值矢量电场可计算瓦数。纵向分量按正向传播重建，忽略外部 ez。
不能输入含反向波的总场或用功率图代替复场。output 中 z 从导入面起算，
output_z_nm 包含原面偏移。SHA-256 对传入的 UTF-8 文本计算。

## Uniform stacks at finite angles / 非近轴均匀膜层

```python
from os_photonics.utilities import guide
from os_photonics.screen_power import solve
case = guide("screen_power")["example"]
case["steps"][0]["stack"] = dict(layers=[dict(n=[2,.1], thickness_nm=80)], exit_n=1.5)
print(solve(**case)["planes"])
```

Replace a screen with stack to apply [pupil](pupil.md) at each populated
incident angle. The input must be a nonzero propagating vector field
on at most 64×64 samples. Use isotropic layers in entrance order.
exit_n defaults to the current transparent host. Supply a positive number
or the transparent Sellmeier model of waves to change the host for this
gap and subsequent steps. The total layer depth advances z before the gap.
A saved step includes reflection at the entrance in laboratory axes.
The reflected field travels toward −z and cannot be reimported directly
as a forward wave. Check diagnostics.planes[i].stack for R, T, A, layer
losses and angular coverage. With field_unit_v_m this includes powers.
No returns between steps are computed. Combine strongly coupled layers
into a single stack. A later film_map still uses the local normal model.
A zero, grazing or evanescent incident field can prevent a stack solve.

均匀膜用 stack 替代薄屏，对各入射角分别求解偏振响应。正向非零传播矢量场
每轴至多 64 点。exit_n 缺省沿用当前透明宿主，可改为正数或透明 Sellmeier
模型，作用于本步间距和后续各面。轴向位置先加膜厚再加间距。保存面内
reflection 为入口处沿负 z 传播的反射场，不可直接作为正向入射。逐层吸收及
功率见该步 stack 诊断。各步间无反馈，强耦合层应合并。后续 film_map
仍为近轴局部模型。零场、掠入射和倏逝入射可能无法计算。

## Line camera study / 双谱线线阵探测

```sh
python -I examples/line_camera.py new-camera.zip
python -I -S examples/read_field.py new-camera.zip wide --mode 500 --step 0
```

From an installed checkout, compare three sensor positions downstream
of a synthetic graded coating. The illumination includes wavefront
curvature, with 1 mW at 500 nm and 2 mW at 650 nm per periodic 200 nm
strip in y. The unselected 155 nm stack fixes the common exit plane
on every grid. Each of nine pixels is active over 460 of its 500 nm pitch.
The widest window gives 0.72349, 0.55647 and 0.41693 mW in the central
pixel. These are alternative probe planes. Do not add them.

At z = 15155 nm, changing x pitch from 200 to 150 nm at fixed 12 µm
width changes that reading by +1.85 nW. Widening to 18 µm at fixed
150 nm pitch changes it by −104 nW. Each case normalizes the incident
power on its own window. Neither difference bounds the local coating
approximation or establishes a continuous optimum. The second command
uses only the standard library to extract peak V/m for a single saved
mode by id. Never sum independent modal amplitudes as a coherent field.

合成曲面波前经渐变膜到达三个备选探测面，每个 y 向 200 nm 周期输入
500 和 650 nm 两线共 3 mW。列表额外的 155 nm 膜固定公共出口位置。
九个像元节距 500 nm，有效宽度 460 nm。首面中心像元在固定窗口加密后
改变 +1.85 nW，固定间距扩窗后改变 −104 nW。各窗口分别归一化。
仅比较离散位置，不给连续最优或局部膜误差界。第二条命令按模式编号
和保存步号提取峰值电场。不要相加各面功率或相干叠加独立谱线的振幅。

## Patterned crystal masks / 空间变轴晶体薄屏

```python
from os_photonics import solve
plate = dict(n_o=1, n_e=2, axis=[1,1,0], thickness_nm=300)
pattern = dict(stacks=[[], [plate]], labels=[[0,1]])
case = dict(task="screens", wavelength_nm=600, dx_nm=200, dy_nm=200,
            ex=[[[1,0],[1,0]]], ey=[[[0,0],[0,0]]],
            steps=[dict(gap_nm=0, crystal_map=pattern)])
print(solve(case)["result"]["ey"])
```

Use crystal_map in place of film_map for vector fields. Each label selects
a stack of [oblique](oblique.md) layers, evaluated at normal incidence in
fixed x,y axes. Material tables are evaluated per wavelength. A common
transparent spacer fills shorter columns at the rear. The padding is
included in layer_A where present. The reported R,T,A columns refer to
pure x and y inputs. Use the full complex Jones transmission for coherent
inputs, as screens does. The synthetic empty path gives −x and the plate
gives +y. The two pixels test algebra only. Use slowly varying near-axis
patterns, with no lateral scattering, coupling or return between steps.

矢量场可用 crystal_map 替代 film_map。标签指定 oblique 的晶体膜系，
取固定 x,y 坐标下的正入射复矩阵。每个波长分别求材料参数，较短列后方
补透明宿主，逐层吸收含补层。功率列分别针对纯 x 与 y 入射，相干输入
使用完整琼斯矩阵。空区得到 −x，半波片得到 +y。两点仅核对代数，
实际需近轴缓变，不含横向散射、耦合或步间回光。

## Calibrated frames / 相机标定和留出

Use `os_photonics.screen_power.compare(result, step=i, calibration=cal,
observations=frames, response=curve)` on a saved screen_power result.
Alternatively pass cameras as a list of these keyword dictionaries
(excluding result) to screen_power.solve. Use [pixelcal](pixelcal.md)
for registered calibration and observation maps in metres. The origin
is the first optical sample. Step indices start at zero.

The calibration wavelength has unit relative DN/W. For other lines
provide an independent curve such as
`dict(instrument="cam", source="synthetic", kind="synthetic", relative_DN_per_W=[[600,.5]])`.
Each pair is vacuum wavelength in nm and a nonnegative ratio to the flat
response per watt. Assume common ratios across pixels and polarizations.
Missing exact lines invalidate the frame prediction. Negative flux cannot
be converted into detected light. The method assumes a linear absorbing
camera in a forward field with negligible backaction. It does not propagate
curve uncertainty. Inspect per-frame flags, saturation and usable counts.

Run `python -I tests/screen_camera.py`. The two-line example delivers 1.5 mW
optically. A 500 nm calibration and half sensitivity at 600 nm give 1.25 mW
equivalent input, matching the synthetic 72.5 DN holdout. Stored optical
watts remain unchanged.

利用已保存的 screen_power 结果和 pixelcal 的逐像元标定数据，可按步号
比较独立观测。标定波长的每瓦响应比为一，其他谱线需给出同一相机的
独立相对响应，假定各像元和偏振共用。缺线时保留空预测，负通量不可直接
当探测功率。示例实际光功率为 1.5 mW，按 500 nm 参考折算为 1.25 mW，
符合 72.5 DN 的合成留出。未传播响应比误差，需检查饱和、覆盖和有效数。

## Incoherent lines on different grids / 不同网格的非相干谱线

```python
from os_photonics.screen_power import solve
from os_photonics.utilities import guide
case = guide("screen_power")["example"]
case["target"] = dict(shape=[1, 1], origin_nm=[100, 300])
green, red = case["modes"]
green["object"] = dict(dx_nm=100, dy_nm=100, origin_nm=[50, 150], magnification=2)
red.update(object=dict(dx_nm=200, dy_nm=200, origin_nm=[100, 300]),
           ex=[[[0, 0]]*2], ey=[[[0, 2]]*2])
r = solve(**case)
print(r["incident_W"], r["image_W"], r["planes"][1]["active_W"])
```

Supply a common target with shape and first sample coordinates, retaining
the top-level pitches for that target. Each mode needs an object grid.
Use [field_relay](field_relay.md) conventions for optional magnification,
phase_rad and periodic_extension on each object. A mode with incomplete
window coverage stops the sum unless periodic extension was requested.
Inspect modes[i].relay and unit_diagnostics for filtering and image-plane
power at unit field scale. Detector coordinates are local to the target.
The standalone CSV reader includes its origin. The synthetic example
launches 3 mW, crops half the red period leaving 2 mW total, then
attenuates the red amplitude by half, giving 1.25 mW.

target 指定公共像面形状和首点坐标，顶层节距用于像面。每个模式用 object
指定物面网格，可另设倍率、附加相位和周期延拓，约定同 field_relay。
覆盖不足且未指定周期延拓时停止求和。各模式在物面按入射瓦数归一，检查
relay 和 unit_diagnostics 获取滤除量和单位场标度下的像面功率。探测器坐标
相对像面首点，独立 CSV 读取器保留该原点。合成例入射共 3 mW，截去红光
半个周期后剩 2 mW，红光振幅再减半得到 1.25 mW。
