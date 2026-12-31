# Isolated scalar aperture / 孤立标量孔径

```python
from os_photonics.utilities import guide
from os_photonics.finite_aperture import solve
case = guide("finite_aperture")["example"]
r = solve(**case)
print(r["plane"]["field"], r["diagnostics"])
again = solve(**dict(case, plane=r["plane"], origin_nm=r["origin_nm"],
                     input_z_nm=r["output_z_nm"]))
```

Use JSON stdin with `python -m os_photonics.finite_aperture`. The example
samples a synthetic square aperture on a wider grid. Each input [real,imag]
value in [row][column] gives a constant complex scalar Dirichlet boundary
over one whole cell. Outside the aperture grid the field is zero. The
origins are [x,y] at the first sample centers. shape is [rows,columns].
Use vacuum wavelength, real positive n, exp(−iωt) and nm throughout.
At distance z=gap_nm>0 integrate over source area with the outgoing kernel

    z exp(i k r) (1 − i k r) / (2 π r³),    k = 2 π n / wavelength_nm.

Here r is the full 3D distance. The result retains absolute propagation
phase and input amplitude units. No power renormalization, periodic
replicas, vector boundary conditions or prediction of watts. Reusing
the sampled plane assumes a new finite stop and piecewise constant field.
Use [field_relay](field_relay.md) for a periodic continuation instead.

Increase midpoint subdivisions per axis (subcells) at fixed source pixels
and compare complex fields. Diagnostics bound phase variation by k times
the subcell diagonal and compare that diagonal to z. Resolve both before
drawing conclusions. Separately refine the aperture geometry. Direct work
scales as nonzero_subcells times target samples. See tests/finite_aperture.py
for an independent circular aperture axial check.

合成例将方孔衍射场取样到更大窗口。每个 [行][列] 的复数对指定整格恒定的
标量边界场，窗口外为零。两端原点是首格中心 [x,y]，形状为行列数，采用真空
波长、正实折射率、负时间约定，长度单位 nm。按上式沿正 z 对源面积积分，
r 为三维距离。保留绝对传播相位和原振幅单位，不作功率重归一，无周期副本，
未求解矢量边界或绝对瓦数。再次用作输入相当于重新截光并假定格内场恒定。

固定像素增加每轴中点细分数，比较复场。诊断给出子格相位跨度上界及对角线与
传播距离之比，另需独立加密孔径几何。计算量正比于非零子格数乘目标点数。
圆孔轴上解析对照见测试。

## Vector near field / 矢量近场

```python
from os_photonics.utilities import guide
from os_photonics.finite_aperture import solve
case = guide("finite_aperture")["example"]
plane = case["plane"]
plane.update(ex=plane.pop("field"), ey=[[[0,1]]], field_unit_v_m=2)
r = solve(**case)
print(r["plane"]["ex"], r["ez_V_m"], r["H_A_m"]["y"], r["flux_z_W_m2"])
```

For a nonmagnetic transparent half space, prescribe peak tangential
electric fields ex, ey with a common positive conversion factor to V/m.
Zero tangential field is imposed outside the input rectangle. The integral
of each boundary component against G = exp(ikr)/(2πr) gives U and V.
Use E = (−∂z U, −∂z V, ∂x U + ∂y V) and H = curl E / (i k Z) with
Z = 376.730313/n Ω. Derivatives act on observation coordinates and
are evaluated analytically before quadrature. The output plane stores
peak transverse V/m at unit scale. Additional arrays report longitudinal
V/m, xyz A/m and signed local Re(E × H*)z / 2 in W/m². Point values
give no integrated power. The prescribed boundary does not solve for
the fields induced on a physical stop. Refine subcells especially near
edges and for small gaps. See tests/vector_aperture.py for disk checks.

透明非磁半空间可给定切向电场 ex、ey 和共同峰值电场标度。矩形外切向电场
取零。以格林函数 G 分别积分两个分量得 U 和 V，按上式对观测坐标解析微分
后求积。输出面切向电场采用单位标度，另给纵向电场、三分量磁场和有符号
正向局部时间平均能流密度。点值不代表积分功率，给定边界不自洽求解真实
光阑的感应场。小间距及边缘应细分网格。圆孔核对见上述测试。

## Integrated detector watts / 像元积分功率

```python
# With the vector input above / 沿用上面的矢量输入
sensor = dict(shape=[1,2], center_nm=[0,0], pitch_nm=[400,400],
              active_nm=[360,380], samples_per_axis=2)
d = solve(**case, detector=sensor)["detector"]
print(d["pixel_W"], d["active_W"], d["active_change_W"])
```

The optional detector evaluates the vector integral directly at new
quadrature points on the observation plane, even outside the saved grid.
Use world [x,y] for the array center and [rows,columns] for shape.
Active rectangles default to pitch. Report signed net watts per pixel and
over all active areas, using 2m midpoint samples per axis for m supplied.
Changes are fine minus coarse (m) with source subcells fixed. These
differences do not bound errors. Vary source and sensor sampling separately.
No detector backaction, quantum efficiency or clipping of negative flux.

可选探测器在观察面独立布点重新计算矢量积分，可超出保存的取样网格。
阵列中心采用世界坐标 [x,y]，形状按行列，有效矩形默认全填充。报告逐像元
和全部有效面积上的有符号净瓦数。输入每轴 m 点，返回每轴 2m 点的中点积分
及其与 m 点结果的差。差值不代表误差界，源面与探测面应分别加密。未考虑
探测器反作用、量子效率或负通量截断。

## Oriented stops and sensors / 任意取向的光阑和探测面

```python
from os_photonics.utilities import guide
from os_photonics.aperture_path import solve
case = guide("aperture_path")["example"]
stop, sensor = solve(**case)["steps"]
print(stop["normal"], sensor["detector"]["active_W"])
again = solve(source=case["source"], frame=stop["frame"], plane=stop["plane"],
              steps=case["steps"][1:])
```

Use `python -I -m os_photonics.aperture_path` with JSON stdin. Supply the
same scalar or vector plane as above. Each frame gives the first sample
center origin_nm in bench xyz, orthonormal column direction u and row
direction v. Local xyz means (u, v, u × v) for all field components,
including incident tangential E, and flux_z_W_m2 projects onto this local
normal. Detector center_nm is relative to that first sample in local xy.
Observations and entire active rectangles must be strictly ahead of the
preceding plane along its normal. min_normal_gap_nm reports the smallest
such distance among grid centers and detector corners. Reversing the
sensor normal reverses the flux sign. The detector never modifies the field.

Every intermediate rectangle, including its half-cell margins, defines a
new finite boundary emitting along its own positive normal. Tangential E
(or scalar amplitude) is sampled at centers and held constant across each
cell. H is recomputed from this new boundary. This prescription neglects
backaction and can redirect power. Use one step per independent observation
to avoid inserting a stop. Refine subcells, intermediate pitch at fixed
extent and detector sampling separately. The example yields about
5.04e-20 W with coarse synthetic inputs. See tests/aperture_path.py.

相同标量或矢量输入，frame 的 origin_nm 为台架三维首点中心，u 和 v 为列、
行方向正交单位矢量。所有场分量取局部坐标 (u,v,u×v)，能流取局部法向，
探测器中心用首点为原点的局部二维坐标。各观察点、探测器整个有效面和
中间光阑全幅均须位于上一步的正向半空间。最小法向间距按网格中心和探测器
角点统计。反转法向会改变通量符号，探测器自身不改变场。

每个中间矩形含半格边缘，取中心切向电场或标量振幅，按格内常数向该面
正法向半空间重新辐射，重新计算磁场。这个规定边界可能改变能流，忽略反作用。
独立观察请分开单步求解，避免引入额外光阑。分别加密源积分、固定尺寸的
中间面网格及探测器采样。上述合成粗网格结果约为 5.04e-20 W。

## Complex stops / 复振幅光阑

```python
# Using the aperture_path example above / 沿用上面的倾斜光阑例
case["steps"][1]["mask"] = [[[0.5, 0]]*3 for _ in range(3)]
last = solve(**case)["steps"][1]
print(last["screened_input"]["ex"], last["detector"]["active_W"])
```

As in [screens](screens.md), each step may begin with either a complex
mask or a per-cell 2×2 complex jones matrix on the **emitting** grid.
Use [real,imaginary] entries and local (Eu,Ev) columns. The earlier
observation and detector are upstream of this operation. A masked step
returns screened_input in the emitting frame, including the incident
field scale. Restart there by omitting the already applied mask.
Half amplitude gives one quarter the signed watts. Prescribed masks
need phase information and impose no passivity or heat model.

每步开始时可在该步源面使用逐格复振幅 mask 或逐格 2×2 复数 jones，
复数按实虚排列，作用于局部 (Eu,Ev) 列向量。上一步场和探测值位于屏前。
screened_input 记录屏后的源面输入，沿用源面坐标与标度，从此处续算应去掉
已作用的屏。振幅减半后有符号瓦数为四分之一。需提供相位，不限制无源性，
不可据此推断吸热。

## Separate two sampling effects / 分开比较两种采样变化

```sh
python -I -m os_photonics --python-example aperture_sampling | python -I -m os_photonics.aperture_sampling
```

Use `aperture_sampling.solve` with aperture_path inputs, a zero-based
intermediate stop_index and integer factor ≥ 2 (default 2). Compare
three final observations. First multiply the outgoing subcells by factor,
holding each stop sample fixed. Then subdivide each stop cell along both
axes by factor, reevaluate the incident field at all new centers and
restore the original subcells per new cell. These two refined runs share
the same outgoing quadrature nodes. The physical footprint stays fixed.
Each child inherits its parent's mask or Jones matrix. This does not
refine a curved edge or change the sampling of the original illumination.

Final signed detector changes in the synthetic example are −1.136e−22 W
for quadrature and +1.475e−21 W for resampling. Changes are differences,
not error bounds. Vary each stop and the detector resolution separately.

输入为 aperture_path 参数加从零编号的中间面 stop_index 和每轴加密倍数
factor（默认 2）。先保持格内场不变，加密该面出射积分。再以相同的出射
积分节点重新细分网格，更新各细格中心的入射场，保持原光阑尺寸并继承
父格透射系数。合成例中两次末面探测功率变化分别为 −1.136e−22 W 和
+1.475e−21 W。差值不是误差界。曲线边缘、初始照明和探测器须另行加密。

## Multicolor tilted camera / 多色倾斜相机

```python
from os_photonics.aperture_camera import solve
from os_photonics.utilities import guide
case = guide("aperture_camera")["example"]
report = solve(**case)
print(report["signed_active_W"], report["equivalent_pixel_W"])
print(report["comparison"]["frames"])
```

Each mutually incoherent mode has an id and an aperture_path request
under path. Supply peak V/m scales and any wavelength-specific masks.
The final frame, detector center, pitch, active area and shape must agree.
Only final detector watts are summed, with no normalization. For comparison
to [pixelcal](pixelcal.md) readings, supply calibration and observations in
local detector coordinates, plus instrument-specific relative_DN_per_W
for each additional vacuum wavelength (reference gain 1). Use the same
exposure, angular and polarization response assumptions for each mode.
No interpolation or response uncertainty model is applied. Keep the
study input for raw readings and calibration maps.

The synthetic 500 and 600 nm example sums to 6.1404 pW. Half relative
gain at 600 nm gives 5.1273 pW equivalent at 500 nm and 74.091 DN versus
80 DN held out. Missing spectral response or negative net pixel watts
from a mode with nonzero response leaves the affected comparison null.
Status covers the optical prediction only. Review frame flags for
saturation, missing measurements and calibration failures. Requires Node.

每个非相干模式给出 id 及 path 下的 aperture_path 请求，填写峰值 V/m 标度
及对应波长的透射图。末面坐标系、探测器中心、节距、有效尺寸和形状必须
一致。仅叠加末面像元瓦数，不归一。用局部探测坐标输入 pixelcal 标定和
观测，另给同台仪器非参考波长的相对响应（参考值为 1）。假设统一的曝光、
角度和偏振响应条件，不插值，未传播响应曲线误差。请保留含原始数据的输入。

合成双色总计 6.1404 pW，600 nm 相对增益为一半，折算到 500 nm 为
5.1273 pW，预测 74.091 DN，留出读数 80 DN。缺响应或有响应的模式出现
像元负通量时，受影响的预测保留空值。顶层状态仅反映光学预测覆盖，
还应逐帧检查饱和、缺测和标定失败。需要 Node。

## Finite-path interference / 有限光路干涉

```python
from os_photonics.utilities import guide
from os_photonics.aperture_fringe import solve, read
result = solve(**guide("aperture_fringe")["example"])
for gamma in ([0,0], [0,1], [0,-1]):
    print(read(result["response"], gamma)["active_W"])
```

Supply two aperture_path requests under paths. Both need the same final
medium, wavelength, frame, detector geometry and quadrature. Prescribe
their relative phase reference in the inputs. For unit mean-square
amplitude factors a,b, coherence is [real,imag] of γ = ⟨a* b⟩ with |γ| ≤ 1.
A deterministic phase shift φ on path B means γ = exp(iφ). At every pixel
integrate the local signed normal component of

    Re[γ (Eb × Ha* + Ea* × Hb)] / 2

and add the separate path powers. The response stores individual_W
for both arms and real_W, imag_W for the contributions per unit real and
imaginary part of γ. Save this JSON for new coherence queries at fixed
inputs. Keep the full study for path provenance and coarse-to-fine
changes. Cross terms can be negative. No beam splitter or backaction is
implied. The synthetic second path already has a quarter-cycle shift.
The three cases above give about 1.00745e−19, 0 and 2.01490e−19 W.

两条路径末端介质、波长、坐标系、探测器和积分点须相同。输入须有共同相位
参考。设两臂随机振幅因子均方为一，coherence 为 ⟨a* b⟩ 的实虚对，模不超过
一。只给第二臂额外相移 φ 时取 exp(iφ)。按上式逐像元积分有符号法向交叉项，
再加两臂独立瓦数。response 中 real_W、imag_W 分别乘相干度实、虚部。
可另存 JSON 在固定光路下重算相干度，保留完整档案追溯采样变化。交叉项可负，
未引入分束器或反作用。合成例第二路已有四分之一周期相移。

## Reproduce a camera decision / 图像面项目验收与复算

Run from the installed revision's checkout with a new trusted filename.

```sh
python -I examples/image_project.py image.zip --revision "$(git rev-parse HEAD)"
python -I examples/image_project.py image.zip
python -I -m os_photonics.archive read image.zip nominal
```

For local inputs, add `--input study.json` to creation. Provide name, source
and cases, an object mapping IDs to complete aperture_camera requests.
Each needs criterion with holdout_ids and a caller-selected max_chi2 per
frame. Use `python -I -m os_photonics --python-example aperture_camera`
for the base input. Retain project files separately, including failed
requests. The ZIP stores successful inputs with raw DN, maps, paths,
limits and results. Supply the actual installed commit. Revision labels
are declarations. Environment comparison and zero-tolerance replay are
reported separately. Exit code 1 indicates row or replay failure.

Read selected acceptance separately from coverage and repeatability.
Each required frame needs all pixels, an independent holdout label
and an unsaturated prediction. A complete frame above the limit fails
the joint check. Otherwise missing or unusable evidence stays unresolved.
Scores are separate because frames reuse calibration. The synthetic
limit is 4. The nominal model passes at χ² ≈ 0.892, a half-amplitude
stop fails at 74.415 and absent red response stays unresolved. These
are illustrative fixed comparisons. Choosing a design using a held
frame requires fresh independent validation.

从实际安装的提交运行，指定新的可信档案名。创建时可加 `--input study.json`，
输入 name、source、按编号组织的 cases。每项是完整 aperture_camera 请求，
加 criterion，含预选 holdout_ids 和逐帧 max_chi2。成功行保存原始读数、
标定图、光路、判据和结果，失败行请另存原始文件。版本号由调用者声明，
另查环境差异和零容差复算。退出码 1 表示求解行或复算失败。

验收、预测覆盖与复现分开。每个必需帧须为独立留出、全像元可用且预测
未饱和。有完整帧超限则联合失败，否则证据不足保留未决。共用标定时不合并
各帧分数。合成阈值 4 下，原方案约 0.892 通过，半幅方案约 74.415 失败，
缺红光响应未决。若利用留出帧选择设计，须另取独立数据验证。

### Read an image project without the solver / 独立读取图像面

```sh
python -I -S examples/read_image.py image.zip nominal
python -I -S examples/read_image.py image.zip nominal --mode green --step 0
python -I -S examples/read_image.py image.zip nominal --mode green --step 0 --restart | python -I -m os_photonics.aperture_path
```

The reader needs only this script, standard Python and a trusted archive.
It checks the saved case digest. The first command emits JSON including
the inputs, raw readings and comparison. With a mode ID it emits CSV
of complex peak E and H in **bench** xyz, at observation grid centers.
Omit step for the final plane. These fields are simulated values before
any following mask, distinct from integrated detector pixels. Use
--restart at an intermediate stop to recover a local-frame JSON input
for the installed solver. The remaining masks are applied once.

读取端仅需脚本、标准库和可信档案。核对记录摘要后，默认输出含原始读数、
判据和比较的 JSON。指定模式后改为 CSV，给出观察网格中心在台架 xyz 中的
模拟复电磁场峰值，省略步号取末面。场位于后续光阑之前，与积分像元功率分列。
在中间面加 --restart 可恢复局部坐标输入，由安装的求解器续算余下光阑。

### Original camera CSV / 原始相机 CSV

```python
from os_photonics.utilities import guide
from os_photonics.aperture_camera import solve
case = guide("aperture_camera")["example"]
frame = case["observations"][0]
del frame["raw_DN"]
frame.update(shape=[1,1], csv_text="row,column,raw_DN\n0,0,80\n")
print(solve(**case)["csv_records"])
```

For local UTF-8 files use `os_photonics.camera_csv.load(path)` as csv_text
before archiving the request. Each embedded observation or calibration
requires shape matching the final sensor. Use zero-based local indices.
Replace all calibration maps together with CSV using this header.

```text
row,column,dark_DN,dark_sigma_DN,flat_DN,flat_sigma_DN,read_sigma_DN,electrons_per_DN,saturation_DN
```

Keep other metadata, including sources, acquisition IDs, flat_W_m2,
instrument and exposure. Blank values and missing rows remain null.
csv_records stores UTF-8 digests and line numbers, null for absent rows.
Duplicate cells are rejected. Study inputs preserve original text, even
with BOM and CRLF. A digest is not authentication.

归档前用 camera_csv.load 读取本地 UTF-8 文件，填入 csv_text 并给出
与传感器一致的 shape。局部行列从零计。标定图须按上面表头整组替换，
保留来源、采集编号、平场辐照度、仪器与曝光参数。空值和缺行均不补零。
csv_records 保存摘要和行号，缺行的行号为空。重复格报错。原文连同 BOM
及换行保存在归档输入中，摘要不能认证来源。

### Repeated holdouts with shared calibration / 重复帧共用标定

Add max_joint_chi2 to the aperture_camera criterion for repeated
independent raw exposures of the same prediction. Keep max_chi2 for
individual frames. The added joint check uses all required IDs together,
provided each is a complete unsaturated holdout. A missing frame leaves
this joint score null. Either a failed frame or a failed joint check
fails acceptance. No threshold is inferred from the observations.

Use [pixelcal](pixelcal.md) linearization. For each pixel and observation
let r=(Y−D)/(F−D) and k=A G/(F−D). The independent noise standard
deviation is k times the root sum of read and shot variances in DN.
Two common loadings k(r−1)σD and −k r σF apply across frames at this
pixel. A third loading A r σG applies across the entire sensor and all
frames. For residuals b, diagonal independent variance V and these columns
U, compute the minimum of

    (b − U p)ᵀ V⁻¹ (b − U p) + pᵀ p.

Givens rotations eliminate the two local pulls at each pixel before
combining the shared irradiance standard. flat_standard_pull is its fitted
standardized displacement for this diagnostic. Original calibration and
predictions remain unchanged. This assumes independent exposure noise,
independent dark and flat means and no interpixel coupling except through
the common irradiance standard. It cannot detect renamed copies of one
frame. See tests/camera_shared.py for a direct covariance comparison.

对同一预测的独立重复曝光，可在逐帧阈值外指定 max_joint_chi2。必需留出帧
缺测、饱和或不完整时联合分数为空。逐帧或联合任一超限即失败。沿用 pixelcal
线性近似，各像元的暗场和平场均值误差跨帧共用，平场辐照度标准误差跨像元、
跨帧共用。按上式消去各像元局部变量后求全局分数。报告标准化辐照度偏移，
不改标定和预测。假定曝光噪声独立，暗平场均值独立，除共同辐照度标准外
无跨像元耦合。无法识别改名复用同一帧。

### Pixel heat exchange / 像元热源交换

```python
from os_photonics.camera_heat import convert
from os_photonics.aperture_camera import solve
from os_photonics.utilities import guide
camera = solve(**guide("aperture_camera")["example"])
bands = [dict(wavelength_nm=w, absorptance=a, heat_fraction=h)
         for w,a,h in [(500,.8,.25), (600,.5,1)]]
report = convert(camera, source="synthetic film", kind="synthetic", bands=bands)
print(report["covered_absorbed_W"], report["heat"])
```

Use actual signed mode watts, independently of electrical gain or holdout
agreement. Supply uniform spectral absorption and the local fraction of
absorbed energy converted to heat. Missing exact wavelengths or backflow
keep heat null and leave only a covered subtotal. Each active rectangle
has uniform heat density, integrated W and bench center and edges in m.
Rows precede columns. No optical feedback, lateral transport, inactive
gap heating or subpixel structure is inferred.

With OS Physics installed run `python -I examples/image_heat.py`. The
synthetic tilted pixel absorbs 4.30445 pW and deposits 1.83593 pW.
Removing one receiving triangle leaves half unmapped.

按各模式实际有符号通量计算，与电响应标定和留出判定分开。逐波长给出
统一的吸收率和吸收后局部转热比例。缺谱线或反向通量时仅保留覆盖小计，
完整热源为空。各有效区假定均匀发热，逐行输出台架米制中心、边向量及积分瓦。
不含光学反馈、横向输运、间隙吸热或像元内部结构。两仓联算示例中倾斜
像元吸收 4.30445 pW、转热 1.83593 pW，去掉一个接收三角形后漏映射一半。

## Windowed output / 分块读写

For large final planes, request just one window with aperture_tiles.solve
or write a trusted archive of independently replayable windows.

```python
from os_photonics import aperture_tiles, archive
from os_photonics.utilities import guide
p = guide("aperture_path")["example"]
p["steps"][-1]["shape"] = [15,17]
manifest = aperture_tiles.write("new.zip", path=p, tile_shape=[8,8])
assert all(e["ok"] for e in manifest["entries"])
tile = archive.read("new.zip", "8,16")["result"]
print(tile["shape"], tile["frame"])
```

first and shape are [row,column] in the last plane, indexed from zero.
The ID joins first with a comma. frame starts at the first local center,
full_frame locates the original plane. Keep sources and intermediate
stops intact. Only tile 0,0 carries the separate detector, whose geometry
still refers to the full frame. A missing tile does not mean zero power.
Check manifest entries before consuming any subset. Optional project
metadata works as in archive.write. The manifest, full input,
intermediate fields, independent detector and one window must fit memory.
Every tile repeats the upstream solve and input storage. Trade this cost
against memory and random access. Run tests/aperture_tiles.py.

只分块末面输出，每块保留完整输入并重算上游，可按起始行列独立读取和复算。
局部首中心见 frame，全局首中心见 full_frame。独立探测器只随 0,0 块保存。
源、各中间面、探测器、清单和单块仍需放入内存。重复计算与存储换取按需
取场；先核对清单，损坏或缺块不能补零。

Use aperture_tiles.stream(path=p, tile_shape=[8,8]) to yield windows
in row-major order with one evaluation of intermediate stops.
aperture_tiles.boundary(p) returns the equivalent one-step path with
the final mask still unapplied. Keep the original input for provenance.
For archive output write(..., reuse=True) saves intermediate steps as
a separate upstream record when present and uses the prepared boundary
for all windows. It evaluates the prefix twice (preparation and archive
record) regardless of tile count. The boundary is still stored per tile.
Each replay compares its own saved inputs. Recreate the full archive
from the original path to propagate a changed upstream solver.

stream 逐块输出，前序面仅算一次；boundary 返回末次屏前的单步输入。
归档时 reuse=True 将前序步骤另存为 upstream，前序总计求解两次，各块
独立保存续算边界。单块复算不会替换已存边界；要检验上游改动如何影响
末面，请从原始输入另建完整归档。

## Resolved sensor heating / 亚像元热源

Set `save_subpixels=true` in each final detector with the same
samples_per_axis. The returned `subpixel_W` array holds signed midpoint
contributions in [row,column,subrow,subcolumn] order, with twice the
requested sample count along each active edge. Use
`camera_heat.convert(camera, subpixels=True, **job)` with the same
conversion arguments as above. Reshape the flat footprint lists using
footprint_shape. Each small rectangle has uniform density, preserving
the simulated spatial variation between cells. Material fractions stay
uniform across the sensor. A negative contribution excludes that mode
locally and withholds the complete heat even for positive pixel totals.
Check quadrature refinement before using moments. Run
`python -I tests/camera_subpixels.py` for a synthetic comparison with
a separately segmented 4 by 4 detector.

各末面探测器开启 save_subpixels，采样数保持相同。转换时指定 subpixels=True，
按像元行、列、子行、子列展开细网格，保留有符号中点积分瓦和台架坐标。
局部反向通量单独列出，即使像元总功率为正也不给出完整热源。
每小格内部均匀，材料比例仍全片统一。用加密检查热源矩。

## Returning motion / 探测器位移回读

With OS Physics (tested at 2ff79c803dbc003b2695ce916a96ad1ed01ae2b4)
run `python -I examples/camera_pose.py`. Pass camera_heat.return_pose
the original aperture_camera arguments as a dictionary, conversion
options and a single reference surface with nodal displacement in bench
metres. Physics interpolates the field at the requested footprint centers
and fits a common rigid motion. Check tolerance_m for projection and
max_residual_m for the peak sampled departure from rigid motion.
Insufficient span, missing samples and excessive distortion leave motion
unresolved. The routine applies the absolute pose once to the final
sensor only. It retains all earlier optics, response and calibration.
Supply separate moved observations and optionally a new criterion.
Use observations=None for prediction alone with comparison=None and
no criterion. The propagated status describes geometry only. Inspect
converted and camera coverage separately. A heat subtotal cannot
establish a complete mechanical load.

示例为规定的合成位移，未求解热弹性。调取 Physics 在有效区采样中心插值，
拟合统一刚体运动。指定投影容差和最大允许位移残差，缺测、跨度不足或
残差超限保持未决。只移动末面，重新计算光场与热源，响应与标定固定。
新观测单独传入，纯预测可指定 observations=None。合成台架绕 z 轴转
90° 后沿 z 平移 100 nm，通量由 6.14038 pW 变为 4.81644 pW。
此处不能处理自由曲面翘曲，仍须核对采样、热功率和响应覆盖。

To deduplicate paths use aperture_tiles.write(..., reuse=True, share_paths=True).
This opts into archive/2. Each aperture_tiles record replaces input.arguments.path
with {"sha256":digest} matching the manifest entry path_sha256. Read the JSON
bytes at paths/<digest>.json after checking both digests. archive.read and
replay expand the original study automatically. Damage to a common boundary
affects all dependent tiles. The default remains archive/1.

启用 share_paths 时相同路径只存一次，适用于重复的大场边界。新格式需用支持
archive/2 的读取器。逐块校验路径与记录后还原原输入。共享边界损坏时所有
引用块均不可用，独立上游仍可复算。默认格式和旧档读取不变。

## Deformed sensor / 变形探测面

Use camera_heat.return_surface with the reference case, conversion
(subpixels=True), displacement mesh and tolerance as in camera_pose.py.
For each active subcell Physics returns the moved center followed by
corners in local order (--,+-,++,-+). Use a single initially coincident
surface without folds or occlusion. Evaluate incident E and H at the
moved center and integrate half the real E cross conjugate H against
half the cross product of the moved diagonals. Inspect area_vectors_m2
in bench coordinates and signed_W by mode. material_conversion keeps
integrated heat on **reference** material footprints for the solid,
including original areas. Do not treat them as current spatial density.
Check mesh and quadrature independently. A crease inside a subcell,
a missed hole or rapid field variation may be unresolved. No updated DN,
shadowing or angle-dependent coating response is inferred.

按亚像元中心与四角回读位移，使用变形后中心的电磁场和有向面积矢量计算
通量。转热后按原材料坐标交给参考网格。仅用于无折叠遮挡的单一面，
检查网格与积分加密；不更新灰度或角度响应。示例局部 u 方向均匀拉伸
20% 后为 7.38839 pW，与直接放大探测器对照。

## Sensor equilibrium / 探测面热弹性回传

Run `python -I examples/sensor_equilibrium.py` with Physics 2ff79c8.
camera_heat.steady applies subpixel footprints directly to a static
assembly on the original geometry. The back face of this synthetic
200 by 200 by 100 nm body stays fixed at 300 K. Return each displacement
relative to the initial face. Reevaluate the same illumination on the
moved surface. Keep absorptance, thermalization and upstream optics
fixed. Stop on the sum of absolute footprint changes in W. Check input_heat,
equilibrium and optical separately. A converged iteration does not
establish stability, uniqueness or spatial accuracy. Inspect sink power
and balance independently. Invalid assembly inputs or missed load
projections can raise a Physics error.

合成倾斜薄片的背面恒温固定，前面各亚像元在参考网格加载，
每步回读相对初始位置的位移并重算入射通量。材料与上游光路固定。
三步最高温约 303.33923 K，子格热功率变化绝对值之和约
6.1e−18 W。独立核对散热与覆盖。未证明稳定性、唯一性或离散精度。

## Hot readout / 热态读数

Pass nodal temperature_K to return_surface or use the converged steady
result. See examples/sensor_equilibrium.py. camera_readout.extract with
drift saves center temperatures and fractional changes in area magnitude
(current over reference minus one). Reuse its state in camera_readout.solve
or the same JSON CLI without Physics. For each exact wavelength multiply
the nominal DN/W at each material subcell by

    1 + per_K (temperature_K − reference_K) + per_area_strain area_strain

Sum corrected powers within each pixel before applying its original
dark and flat maps. The reference wavelength also needs slopes. A missing
band or any subcell outside the inclusive ranges leaves the affected
pixel unresolved. Omit drift for fixed responsivity. Slopes are treated
as known. This model leaves the dark offset, saturation, detector noise
parameters and optical heating fractions unchanged. It does not fit
slopes or resolve shear. Calibrate independently for the instrument.

可在 return_surface 传入节点温度，或用收敛的 steady 输出。指定 drift 时
按材料子格保存中心温度及面积相对变化，离线按波长分别修正响应后再累加。
参考波长也须给系数。缺波长或超范围则相应像元未决。暗场、饱和阈值、
噪声参数和吸热比例不变，未计斜率不确定度及剪切。需独立标定。上述
合成算例预测 78.075 DN，留出 80 DN。tests/camera_drift.py 另以非均匀
温度与照度核对 88 DN。

## Last-hop self-shadow / 末程自遮挡

Set shadow_clearance_m on camera_heat.return_surface or steady to enable
geometric visibility. All supplied bench triangles after displacement
are opaque on both sides. For each nonzero final emitter quadrature point
and moved sensor center, skip the complex E and H contribution if their
segment intersects the mesh outside the specified clearance at both ends.
Choose clearance larger than projection and rounding errors but smaller
than the nearest distinct surface gap. Omission leaves visibility disabled.
Inspect each moved mode's visibility counts. Counts do not measure power.
Cost scales with emitter samples times detector subcells times triangles.

The cold reference and initial heat iterate remain unshadowed. Only the
returned material_conversion and moved modes include shadows. Recheck
quadrature and mesh alignment. This simple line-of-sight mask omits edge
diffraction, coplanar grazing intersections, reflections and heating of
the blockers. A negative signed flux remains excluded from heat.
Use on separated surfaces where geometric screening is appropriate.

显式给出端点避让距离才启用。位移后所有输入三角形视作双面不透明。
末段逐个发射采样与材料子格中心做可见性判断，在叠加复场前去掉遮挡项。
避让量要覆盖投影及舍入误差且小于相邻面间距。参考态与初始热源未计遮挡，
回传模式及材料热源计入。忽略挡边衍射、共面掠射、反射和遮挡体发热。
路径计数不等于功率比例。用 Physics 2ff79c8 运行 examples/camera_shadow.py，
合成挡边移入后遮挡 16/32 条路径，接收从 311.063 降至 133.488 pW，
与直接关掉对应光源逐子格相符。此小尺度算例只核对算法。

## Independent window reader / 独立读窗

Use the new.zip created above, or a trusted archive/2 written with
share_paths=True. Copy only the ZIP and examples/read_tiles.py to a
machine with standard Python. No solver installation is needed.

```sh
python -I -S examples/read_tiles.py new.zip --first 1 2 --shape 3 3
```

The arguments are zero-based row and column, then height and width in
samples. The JSON frame starts at the requested first center in bench nm.
From that center add column times dx_nm along u and row times dy_nm along v.
The local x,y,z components follow u,v,normal. Complex pairs are real then
imaginary in exp(−iωt). ex,ey,ez_V_m are peak V/m, hx_A_m,hy_A_m,hz_A_m
are peak A/m and flux_z_W_m2 is signed. Scalar field retains its input units.
This exports field grids only. Keep detector data and project records
in the original archive.

The script reads the manifest, requested window, intersecting records and
their common input path, including a shared boundary if used. These must
fit memory, with tile records processed one by one. It checks digests,
registration and exact single coverage of the requested window. Upstream
records and other tiles are not audited. The manifest is trusted. Digests
do not authenticate a file. Run tests/read_tiles.py from the checkout
after installation to generate both formats and exercise damaged records.

只需标准库及可信归档。起点为零基行列，大小为行数列数。frame 从窗口首中心
开始，列沿 u、行沿 v，长度用 nm。切向及法向峰值复场按实虚排列，电场 V/m、
磁场 A/m，有符号法向通量 W/m²，标量沿用输入单位。读取时逐块核对摘要、
共同输入和坐标，窗口内漏块或重叠报错。清单、共同输入、单块及所选窗口需
放入内存。未核验上游或窗外块，摘要不证明文件来源。探测器与项目记录保留在原档。

### Separate blocker load / 分离挡体热源

With OS Physics installed, run `python -I tests/blocker.py`. Pass a positive
shadow_clearance_m and blocker to camera_heat.return_surface or steady.
Supply source, kind and bands as for convert, plus zero-based triangle
indices and positive subdivisions m. Choose disjoint opaque front faces
outside active pixels, wound with normal pointing into the material.
Each displaced face uses m² equal-area centroid samples of the signed
Poynting flux. Visibility includes the whole supplied triangle mesh.
The blocker heat uses reference coordinates. Missing bands or negative
sample flux withhold joint_heat. Steady starts from shadowed initial
geometry and iterates both loads. The unshadowed reference stays available.
Check source sampling, mesh, clearance and m independently. Unabsorbed
power is untracked. Edge diffraction and scattered returns are omitted.

安装 Physics 后运行上述合成例。正端点间隙配合 blocker，除独立的来源、
类型与光热转换波段，还需给出从零起算的三角面 indices 和细分数
subdivisions。选不与像元重叠的挡体迎光面，按法向指入材料排序。
每面细分成 m² 个等面积三角形，在形变后重心处按全网格可见性计算
带符号通量，按原坐标传热。缺波段或回流不提供联合负载 joint_heat。
steady 由带遮挡的冷态启动联合迭代。仍保留无遮挡 reference。
需分别检查采样、网格、间隙和细分数。未追踪剩余功率、边缘衍射及散射返回。

### Thermal instrument archive / 整机热平衡档

With NumPy, Node, SciPy and OS Physics (tested at 2a7966e), run

```sh
python -I examples/return_camera.py hot.zip
python -I -S examples/read_thermal_camera.py hot.zip hot
python -I -S examples/read_thermal_camera.py hot.zip hot --extract | python -I -m os_photonics.camera_readout
```

In camera_readout.solve replace geometry, samples_per_axis, modes and
state by instrument. Each independent drive in instrument.drives provides
id, scattering ([aperture_return](aperture_return.md) arguments without
receivers), side (reflected or transmitted) and steps ending in saved
subpixels on the common detector. Supply instrument.thermal with
camera_heat.steady arguments except case. Optional instrument.drift uses
the displaced calibration above. The detector does not scatter back
onto the fixed screens. Scattering or equilibrium failure withholds
acceptance. Archive raw requests including CSV text. The standalone
reader recomputes returned heat from signed flux and fractions in
trusted completed records. Compare absolute_difference_W to your
tolerance. The last command repeats scoring without Physics. The
synthetic holdout tests file exchange only.

在 camera_readout.solve 中用 instrument 代替已有像元状态。drives 中
各独立模式指定 id、无 receivers 的多面反射请求 scattering、选取的
反射或透射侧 side 和通向同一探测器并保存子像元的 steps。thermal
给出 steady 除 case 外的参数，可另给 drift。固定屏面不接受探测器
回馈。光学或热迭代未决不作验收。保存含 CSV 原文的请求。标准库
读档可用带符号功率和转换率重新核算返回热源，按需判断绝对差。
最后一条命令脱离 Physics 重算评分。合成留出仅检验接口。

### Different frequencies and rolling exposure / 异频逐行曝光

Add `gate=dict(start_s=-1e-12,duration_s=2e-12,row_delay_s=3e-12)` to
aperture_fringe.solve to allow two vacuum wavelengths in a common
nondispersive output medium. Set coherence at t=0. Reuse the resulting
aperture_beat/1 table with `aperture_fringe.expose(table,coherence,**gate)`.
At row j, center t = start_s + j row_delay_s + duration_s/2.
Multiply coherence by exp(−2πi f t) sinc(π f duration_s), where f is
frequency B minus A and sinc(x)=sin(x)/x. Use zero row delay for a global
shutter. This integrates the difference term exactly for constant
envelopes after averaging out optical carriers. Use many optical cycles
per gate and a nearby phase origin. Large beat cycle counts lose phase
precision. active_W sums row averages over possibly different times.
active_J sums pixel_J. No responsivity or electronic bandwidth is implied.

输入 t=0 的复相干度。两路可异频，末端介质折射率仍须相同。矩形曝光按行
平移，行延迟默认零。只保留光学周期平均后的差频项。曝光应跨多个光学周期。
各像元返回有符号平均瓦数和焦耳数，滚动曝光各行对应不同时段。
运行 `python -I tests/aperture_beat.py` 核验同频极限、逐行时间积分和整拍消干涉。

### Reflecting material cells / 随动反射片

With OS Physics (tested at 1f1a78f), run `python -I tests/surface_return.py`.
Pass `reflectors` keyed by mode id to camera_heat.return_surface or steady.
Each entry gives source, complex electric r as [real,imag], screens in
aperture_patches order, max_sweeps and tolerance_V_m. The final emitting
stop after any mask is prescribed. Insert open screens between this stop
and the detector. Earlier stops receive no feedback. Each active subpixel
becomes one opaque patch at the displaced midpoint with the mean first
edge direction and integrated vector area. Shear and curvature inside
the patch are lost. detector=None reads midpoint flux times area.
Compare successive subdivisions. The unmodified reference is one-way.
Inspect returns for each echo residual before using material_conversion.
Supply absorption independently in conversion, including the heat fraction.
Any remaining power is unassigned. No inference from DN or mirror phase.

每个模式独立指定复反射与上游回返屏，用形变中心、平均横边和有向面积
构造等面积矩形。给定最后发射面，前级不参与回返。仅对有效区分片，
不解析片内剪切或弯曲。逐片中心通量乘面积，按独立吸收率和热化率回填
原材料坐标。未分配功率不计热。检查反射迭代及子格加密，合成算例不是实测标定。

For self-shadowing, also set positive shadow_clearance_m. The moved
triangles are opaque along every sampled path, including returns to
upstream screens. The clearance excludes segment endpoints and gates
both centre heights for mutually front-facing cells. These cells exchange
reflected fields by midpoint propagation inside each sweep. sensor_links
indexes geometric candidates from zero before masking, visibility counts
include repeats. No edge currents, back illumination
or near-contact singular correction. Use aperture_patches.solve with
sensor_mesh (nodes_m, triangles, displacement_m, clearance_m in bench
coordinates) directly for opaque scalar midpoint cells without probes.
See `python -I tests/sensor_links.py`.

另给正的 shadow_clearance_m 可启用随动三角网格遮挡。所有传播段扣除
端部余量，双方中心均超出该法向余量的相向分片按中心点传播反射场。
sensor_links 是遮挡前的候选，计数含多轮。仅限不透明面，不含
边缘电流或近接奇异修正。直接调用需在台架坐标给出完整遮挡网格。

Optional source plane.active_nm = [width,height] activates only the
central rectangle of each emitting pixel. The phase and amplitude are
constant inside, zero elsewhere. Retain the original pitches. Check with
`python -I tests/emitter_rectangles.py` against an explicitly gapped grid.
源面可给 active_nm，按原节距排布、仅对中心矩形积分。子格在矩形内均分。

### Joint echo and deposition / 联合回返与沉积

Supply both blocker and reflectors with positive shadow_clearance_m.
Each reflector may declare blocker_r (complex pair, default zero). Use
distinct active and blocker regions. All blocker samples must face the
source and sit downstream of all screens. Each moved subtriangle becomes
an equal-area square at its centroid. For links the blocker indices follow
active cells. Read blocker_incident separately in returns. Reflectance plus
declared absorptance must not exceed one on either surface. A missing band,
backflow or unresolved sweep prevents joint heat transfer. Compare subdivisions,
especially for oblique incidence. Pair tests scale quadratically in facet count.
Run python -I tests/blocker.py with Physics for two synthetic clamped pads.

同时传入两项与正端点间隙，每个模式另给挡体复反射 blocker_r，默认零。
挡体迎光面在全部屏幕后方，与有效像元分离。子三角用重心等面积方片，
编号接在像元后。独立检查两面的反射和吸收，缺谱、负流或未收敛不返联合
热源。逐片配对成本随片数平方增长，需核对细分。测试为合成双支座联算。

### Open radiation budget / 开放光路总账

Set radiation={"polar":24,"azimuth":48} on every reflector or directly
on aperture_patches.solve with one front drive (NumPy). Use the drive
normal to split forward and reverse hemispheres. Integrate at Gauss nodes
in absolute direction cosine and uniform azimuth. Add the primary once
and all outgoing difference fields coherently before squaring. Each
rectangle uses its active size, centre phase exp(−ik d·x) and two sinc
factors. For outward direction d and patch normal m the electric pattern
is (d·m)Et − m(d·Et) for tangential transform Et. Use n/(2 Z0 λ_medium²)
with areas and wavelength in SI. Vary both orders for angular fringes.

Inspect returns per mode and energy for the incoherent sum. difference_W
is drive minus both hemispheres. Subtract independently absorbed watts to
obtain signed unassigned_W including upstream screen losses, unmodelled
surfaces and approximation error. Never distribute it as heat. Visibility
gates internal hops only. At infinity each equivalent patch radiates into
its whole front half-space. Midpoint masks and missing edge currents can
violate passivity. computed indicates complete bookkeeping only. Check
steady's heat residual and bath power separately. Run tests/aperture_patches.py
and tests/blocker.py after installation.

给所有模式或单前驱动的开放屏传入上述角度阶数。按发射面法线分半球，
逐方向先叠加入射及各片差场，再积分功率。每片计有效尺寸、相位、法向
和矢量投影。模式间非相干加和。总差额扣除两类独立吸收后仍有带符号
未归属量，含前级屏损失和模型误差，不能直接算热。遮挡仅作用于内部
传播，远场为各等效片完整前半球。中心采样与缺失边缘电流可破坏无源性。
computed 仅表示账目齐备。需检查角度加密、热迭代差及热沉功率。

### Upstream screens / 前级屏分账

radiation.upstream excludes sensor and blocker facets. For each screen
compute both coherent outputs from the final pair of incident fields.
Estimate each channel's local normal power as n A |Et|²/(2 Z0) using
the full pixel area and peak tangential field. pixel_loss_W stores
incoming minus outgoing per pixel. screen_loss_W sums these signed
estimates. For a passive scalar sheet at normal incidence with no
other channels this estimates absorption. Check |t ± r| ≤ 1 for
both signs. Oblique or evanescent fields, diffraction and nonlocal
coupling can invalidate the estimate. Energy can move between pixels.

In camera_heat, unassigned_W = screen_loss_W + open_residual_W.
Neither term heats the sensor. tests/blocker.py separates 0.3660 nW
of estimated screen loss and 3.5028 nW of remaining discrepancy.
Keep signed results even if negative. This only covers screens in
the reflection solve downstream of its specified drive plane.

按末轮双侧入射相干计算两侧出射，以法向平面波阻抗和整格面积估算前级
屏逐像元有符号损失。仅对法向、无其他通道的无源局部屏可解释为吸收。
斜入射、倏逝波、非局域传递及衍射均会影响估计。范围仅含回返求解中驱动面
之后的前级屏。原未归属量分解为屏损估计和开放剩余差额，两者均不自动转热。

For oblique screen accounting in aperture_patches.solve or a returning
camera, set radiation.screen_fft_shapes to one [rows, columns] per
upstream screen, or null per screen for the normal estimate. Zero pad
each tangential field, apply the propagating admittance (p divided by
cos θ, s multiplied by cos θ), then difference the two coherent face
fluxes at each pixel. omitted_norm_fraction reports the field norm
fraction at or beyond grazing. The diagnostic leaves radiation and
thermal sources unchanged. Check sampling, padding and grazing bins.
Clipping, evanescent flux and edge currents remain unresolved.

逐屏可选二维角谱通量，包含双向相干叠加。像素差值带符号，未覆盖的
掠射和倏逝频点单列场范数占比，不直接转热。用
`python -I tests/aperture_patches.py` 核对正弦为 0.6 时等切向场
p、s 通量倍率 1.25 和 0.8，并复核双向无损屏。

### Conductive patches / 导电薄屏

Use sheet_heat.solve with aperture_patches inputs. On selected upstream
screens replace r,t by sheet with source, kind (synthetic, measured or
fitted), wavelength_nm, admittance_S as a real/imaginary pair, and
heat_fraction in [0,1]. At local normal incidence in the same host,
t=2/(2+ZY), r=t−1, Z=376.730313/n Ω. Each pixel dissipates
Re(Y)|t(Efront+Eback)|² area/2 using peak fields. Only the declared
fraction enters heat, a bench point source with rectangle edges after
convergence. Keep radiation loss_minus_absorbed_W for the optical audit.
FFT angular flux may disagree with this local constitutive model.
No heat is assigned to arbitrary masks or the discrepancy.

局部法向、同介质、标量面导纳模型。逐片标明来源、种类、波长、复面导纳
（西门子）及就地热化率。双侧相干相加后算焦耳耗散，收敛后按行优先输出
各像元中心米坐标、边矢量和瓦数。未转热部分及角谱收支差单列。运行
python -BI tests/sheet_heat.py 验证合成匹配电阻膜单侧半吸收、同相全吸收、
反相抵消及纯电抗零吸热。

### Angular sheet current / 角谱面电流

Call sheet_heat.angular as in `python -BI tests/sheet_angular.py`
(NumPy and SciPy ≥1.14). Give front and optional back vector planes
at the same surface with identical sampling, axes and lossless medium.
Use peak phasors exp(−iωt), including for a rear drive in the same
u,v basis. The first sample is frame.origin_nm. Give the sheet metadata
above with a single complex admittance in S or a row-major grid of pairs.
A zero entry is a gap. The grid repeats periodically. Refine both pitch
and period for an isolated patch. Exact grazing bins are unsupported.

With Y the outgoing spectral admittance and J the electric sheet current,
solve E + Y⁻¹J/2 = front + back. The TE and TM admittances are q/Z
and 1/(qZ), with q the outgoing direction cosine, including positive
imaginary q. The GMRES tolerance is the absolute Euclidean residual in
V/m over all components and pixels. Only converged results export heat.
The two outgoing arrays and current are indexed by component (u,v),
row, column and real/imaginary part. Check signed flux drop independently
of Joule work. Evanescent drives require a nearby source.

周期窗内逐格给复面导纳和统一热化率。前后入射同坐标，出射场和面电流
按 u、v 分量分别存行列复数对。保留倏逝谱和双向干涉，非局域场由
角谱导纳联立求解。合成单模核对两种偏振，七格条纹用独立标量矩阵逐格核对，
吸收 4.22167 × 10⁻¹⁷ W。未收敛不转热。单面周期解不含外部器件再次反射，
孤立有限膜需另核扩窗、边缘与格距。

### Coupled periodic sheets / 多面周期电流

Call `sheet_heat.stack` as in `python -I tests/sheet_stack.py`. Use the
angular inputs above with ordered sheets and one positive gaps_nm distance
between each pair. Front and back peak phasors refer to the first and last
planes respectively. In a common medium the field radiated by each current
is −Y⁻¹J/2 in each direction. Two sweeps propagate these terms with
exp(i kz d), including evanescent decay. A single GMRES residual in V/m
covers every sheet. Use layers[0].reverse_V_m and layers[-1].forward_V_m
as outgoing fields (dictionary keys). Check window and grid separately.

按 u×v 正向排列平行膜，首面给坐标，末面给反向入射相位基准。
各层可有不同的面导纳图和热化率，共用介质、周期和采样。
逐面返回复场、电流、通量差与吸收。整体残差未通过时各层都不交付热源。
合成三膜算例与逐对显式傅里叶矩阵对照，未验证开边界。

### Finite array window comparison / 有限膜阵列扩窗

Use sheet_heat.windows with stack arguments plus padding=[0,2] and
tolerance_W. Both incident planes and every sheet are zero outside the
original rectangle, including scalar admittances. Padding counts cells on
each edge. The enlarged periodic solve preserves bench coordinates.
The summed absolute pixel absorption changes over all layers must pass
and both solves must converge before fine.layers exposes heat maps.
A passing comparison cannot establish the isolated-array limit.

双向照明和面导纳一起补零。检查顶层状态，fine.status 仅指线性求解。
合成双膜 tests/sheet_windows.py 对照手工嵌入，0 到 2 格扩窗吸收从
4.0924 到 6.1703 ×10⁻¹⁷ W，逐格绝对变化之和 2.1267 ×10⁻¹⁷ W。
零容限未决，禁止交付热源。该差包含周期副本及入射谱采样变化，
不能作为开域误差上界。

### Dielectric gaps / 异质介质间隔

For stack or windows set media_n to one positive real index per medium,
from front.n through the gaps to back.n. Each sheet sits at an interface.
Zero admittance leaves a bare dielectric boundary even outside the
pattern in a padded window. Plane waves are referenced to the outer sheets.
The Fourier admittance times vacuum impedance is h I + k kᵀ/h, where
k is the transverse wave vector in vacuum wave number units and
h = sqrt(n² − |k|²) has nonnegative imaginary part. The solver matches
both gap waves and the magnetic jump simultaneously. residual_V_m covers
the electric propagation errors and the magnetic jump scaled by 376.730313 Ω.
Inspect evanescent_bins_by_side. Grazing bins are excluded.

stack、windows 可按前侧、各间隔、后侧给出 media_n 正实折射率。每层膜位于
两介质界面，补零区仍存在介质界面。首尾照明参考面在最外两膜。联立间隔
双向传播和磁场跃变，磁场残差乘真空阻抗。未知量较多，迭代不足时不交热源。
运行 python -BI tests/sheet_media.py，核对均匀背景三膜图案和异质双膜
TE、TM 独立四波解，含一侧或两侧倏逝。仍为横向周期窗，未覆盖有损间隔。

### Open sheet currents / 非周期有限膜片电流

```sh
python -I -m os_photonics --python-example sheet_open | python -I -m os_photonics.sheet_open
```

With NumPy use sheet_open.solve on one finite rectangular mesh in a
transparent host n. Supply the lower corner frame, [dx,dy] pitch_nm and
impedance_ohm rows along v, columns along u. Each cell is a nonzero
passive sheet impedance [real,imag] at wavelength_nm or null for a hole.
Refine until every conductor cell touches a supported interior node.
Set kind to synthetic, fitted or measured for the supplied impedances.
All outputs are computed. Each coherent plane wave gives side front (+normal)
or back (−normal), k_uv in host wave number units inside the unit disk,
and peak tangential E_uv_V_m phasors at the origin with exp(−iωt).
Both sides see the same tangential response on this single electric sheet.

Currents use continuous bilinear hats with zero edge coefficients.
active_ji indexes nodes from zero. The integrated local impedance uses
the exact tensor product mass matrix. Project the outgoing electric
reaction Z_host (I − p pᵀ)/(2 q) between the Fourier transforms of those
hats, where p is the normalized transverse vector and q² = 1 − |p|².
Each hat contributes dx dy times two squared sinc factors and the
translation phase. Use uniform even azimuth_nodes and radial_nodes
Gauss points separately in real q from 0 to 1 and imaginary magnitude
from 0 to evanescent_limit. The Jacobian cancels the grazing denominator.
scattered_W covers both hemispheres. extracted_W is incident work.
heat assigns heat_fraction of integrated cell loss to each conducting
cell footprint at its center. The dense solve is intended for small meshes.

Call sheet_open.refine(request=case,factor=2,quadrature=dict(radial_nodes=40,
azimuth_nodes=80,evanescent_limit=8),tolerance_W=0) on the example.
It increases quadrature counts, then cutoff, then subdivides each cell
and compares absorbed watts on common footprints plus scattered and
extracted powers. All changes must meet the specified tolerance for
the refined heat export. This is a sensitivity test. Edge singularities,
spatial variation inside cells and the remaining spectral tail can matter.

单层透明均匀背景，按网格左下角给坐标，列沿 u、行沿 v。每格给面阻抗实虚对，
空洞用 null。入射方向以介质波数归一，双侧切向峰值复场均参考原点。用双线性
帽函数与连续角谱反作用联立，边缘电流系数置零，稠密矩阵限小网格。积分含传播
与截断倏逝谱，不引入横向周期副本。热源按格积分并保留实际足印。refine 分列
求积、截断与空间网格变化，未达容差时无热源。变化量不能保证边缘与谱尾精度。
运行 python -BI tests/sheet_open.py 用 SciPy 独立球坐标积分核对方形单节点
吸收 4.491×10⁻¹⁷ W、散射 1.365×10⁻¹⁷ W，另核双侧抵消及缺角非均匀膜片。

### Parallel open patches / 非周期多膜与自由边

Run the installed example with NumPy. scipy is only used for the independent check.

```sh
python -BI -m os_photonics --python-example sheet_edges | python -BI -m os_photonics.sheet_edges
python -BI tests/sheet_edges.py
```

Use sheet_edges.solve with the same illumination, quadrature and transparent
host as sheet_open. Supply sheets in increasing normal coordinate with
offset_nm=[u,v,normal] from frame.origin_nm to each lower corner, independent
pitch_nm, impedance_ohm, heat_fraction, source and kind. All incident
phases refer to frame.origin_nm. The dense reaction between each pair uses
exp(i k q |Δz|), including evanescent decay. It includes all mutual returns.
For N shared conducting edges budget several N by N complex arrays and a
dense solve. max_unknowns caps N before dense allocation.

edge_axis_ji=[0,j,i] denotes +u current between columns i−1 and i in row j.
[1,j,i] denotes +v between rows j−1 and j in column i. Each rooftop is
linear along current and constant across, hence a squared sinc times a
single sinc. Only normal current vanishes at holes and outer edges.
Subdivide isolated cells. A single row or column can omit a polarization
entirely (missing_axes). Check thin features locally too. outgoing_W is
scattered power alone integrated toward front (−normal) and back (+normal).
Heat uses exact cell mass integrals on the supplied grid.

Call sheet_edges.refine as for sheet_open. It checks total absolute cell
changes across sheets, extracted power and each outgoing side separately.
Budget exhaustion or excess changes withhold heat. A passing change test
cannot bound the edge singularity or residual spectral tail.

均匀透明介质内，膜按法向坐标递增排列，偏移沿局部三轴，入射相位统一
参考原点。各膜独立平移、网格与空洞。共享边以正轴为电流方向，沿电流
用三角形分段线性基，横向为常数。自由边只约束法向分量。
单行或单列缺失的电流方向见 missing_axes，局部细线也要加密。
双侧输出仅含散射，热源按实际位置和格面积积分。稠密求解可用
max_unknowns 限制未知量。合成双条带独立极角积分核对电流，吸收
7.214×10⁻¹⁷ W。错位三膜加密网格后逐格吸收绝对变化和为
2.077×10⁻¹⁷ W，零容差未决，不能由功率平衡推断边缘已收敛。

### Transparent backgrounds and collection / 透明异质背景与收集孔径

For the example above call sheet_edges.solve with media_n=[1,1.25,1.5]
and collection_na=dict(front=.6,back=1). Each patch lies on an infinite
dielectric interface. Give one positive transparent index per region,
starting with n. No internal index may exceed both exterior indices
(guided poles omitted). k_uv gives direction cosines in the incident
exterior medium. E_uv_V_m is the tangential incident field extrapolated
to the frame origin in that medium. Avoid exact grazing in any medium.

The layered path matches tangential fields for TE and TM at each
interface, with a magnetic jump from each surface current. It integrates
transverse NA separately between all light lines and collection rims,
up to max(media_n) times sqrt(1+evanescent_limit²). radial_nodes applies
per interval. outgoing_W and collected_W count current radiation only,
excluding the bare stack field. extracted_W uses the background drive.
refine includes each requested circular pupil in its change tests.
Run python -BI tests/sheet_background.py for a Fresnel angular integral,
reversed stack and uniform limit.

每个膜片放在无限透明介质交界面，首项为 n，内部折射率不能超过两侧最大值，
不含导模极点。入射方向余弦按各自外介质给定，切向电场在该介质外推到原点。
避免任一层恰好掠入射。各光线截止与圆孔径边界分段，每段独立径向求积。
截断横向数值孔径为最大折射率乘 sqrt(1+evanescent_limit²)。
仅统计膜电流辐射，背景反射透射另计。合成双条带吸收 5.6745e−17 W，
前后收集 5.9509e−19 和 7.4174e−18 W。仍需核对网格与谱尾。

### Bounded Krylov storage / 限制迭代存储

Supply iteration=dict(restart=3,cycles=20,rtol=1e-10) to solve or the
request of refine with SciPy 1.14+. This selects the layered quadrature
even for a uniform background. Each GMRES product evaluates local
impedance integrals and sums Fourier sources per sheet before projecting
the returned field. For N edges, A azimuth nodes and L sheets budget
O(N × (restart + A) + L² + A × L) complex workspace plus input, output
and quadrature nodes. No N × N edge matrix is assembled. max_unknowns
still applies. Recomputing the spectrum costs time. A missed relative
linear residual returns unresolved without heat. Check quadrature,
cutoff and edge resolution separately.

设置 iteration 后采用分层求积与重启 GMRES，按膜汇总角谱后回投，
逐次重算以节约内存。restart 限子空间，cycles 限重启周期，rtol
仅核线性残差。运行 python -BI tests/sheet_iterative.py 核对错位双膜
双向照明的稠密解与迭代解，26 步相对残差 6.15e−11，单周期未决。

### Absorbing spacers / 有损间隔

For sheet_edges.solve or refine, use media_n=[1,2,1.5], gap_k=[0.2]
for a spacer of index 2+0.2i. Give positive extinction in every interior
gap and transparent exteriors. Higher internal indices are allowed with
loss. gap_scattered_loss_W integrates the normal flux difference of the
**scattered field alone** at each pair of faces, including evanescent
components up to the cutoff. balance_W subtracts these watts too.
The infinite incident beam, background absorption and interference with
that beam are excluded from these gap powers. Use only the sheet heat
maps for local thermal transfer. Refine narrow resonances independently.

逐间隔给正消光系数，外部透明。间隔功率只计散射场两端净通量差，
含同一横波数内的反向干涉。不能作总热源。片上发热仍按总电流计算。
运行 python -BI tests/sheet_loss.py 核对独立 Airy 场及反向双间隔。

### Guided emission / 导模功率

For transparent spacers set contour_depth (e.g. 0.36) to include
high-index guiding layers. Beyond the larger exterior light line,
deform transverse wavenumber divided by vacuum k along a parabola
below outgoing poles, returning at the original cutoff. The parameter
is the maximum imaginary excursion. Continue the testing factor as
conj(F(conj(rho))). guided_W gives the real work on this segment,
summed over all bound modes. It is separate from exterior radiation and
may show signed quadrature error. Check multiple depths, cutoffs and
node counts. Large lateral spans can amplify exponential cancellation.
Avoid exact cutoffs. No mode identification or certified tail bound.

透明间隔含导模时给正 contour_depth，以外侧最大光线和原截断点为两端，
向下绕过出射极点，分列导模总功率与两侧辐射。比较不同深度和网格。
运行 python -BI tests/sheet_guided.py 独立核对对称板两基模留数。
有限间隔损耗改用 gap_k。两种方式不混用。

### Extending the tail / 受限资源下的谱尾

Use tail_panels=4 to split the interval beyond the largest real index
into equal widths with radial_nodes per panel (layered formulation).
Double panels and double sqrt(1+evanescent_limit²)−1 to keep widths.
A cutoff difference is a diagnostic only. max_angular_samples limits
radial × azimuth samples per solve including repeated operator applications,
residual and radiation, counting both polarizations together. It excludes
incident waves, storage and linear algebra. Combine with max_unknowns.
Exhaustion returns unresolved without heat maps. Refine applies limits per stage.

谱尾按等宽分段，各段独立径向求积。扩大截断时保持段宽，
比较吸收与收集。每次求解可限制角点总数，含迭代重复，双偏振算一点。
超限不给热图。运行 python -BI tests/sheet_budget.py。

### Finite incident power on open sheets / 开域有限入射功率

Replace waves in sheet_edges.solve with a coherent list, e.g.
`beams=[dict(side="front",na=.85,radius_nm=450,center_nm=[120,60,0],E_uv_V_m=[[1,0],[0,0]])]`.
At the local waist center in frame coordinates, prescribe tangential E
times exp(−r²/R²) **before** a hard angular stop. Multiply its Fourier
transform πR² exp(−R² k_parallel²/4) by the translation phase and retain
k_parallel/k0 below na. Use absolute NA on either side. No renormalization.
All beams share a wavelength and phase reference convention exp(−iωt).
The admittance supplies longitudinal effects. This specifies boundary
fields even beyond the paraxial range.

incident_W integrates the admitted input. Original outgoing_W,
collected_W and gap_scattered_loss_W still describe scattering alone.
background, cross and total each give outgoing_W, collected_W and
gap_loss_W. Total uses the combined complex fields, including signed
interference at both ends of each gap. total_balance_W subtracts exits,
sheet absorption, gap absorption and any guided power from the input.
These are integrated losses without a spatial gap heat map. Refine
angular sampling, cutoff and mesh separately. The extra drive pass
counts against max_angular_samples.

把 waves 换成同频相干 beams。center_nm 按局部三轴给腰面中心，radius_nm
为截瞳前电场 1/e 半径，E_uv_V_m 为同处截瞳前切向复幅，双侧均用绝对
数值孔径，截后不重标。原散射量保留，另列背景、交叉、总场的出射、收集和
各间隔耗散。交叉可为负，间隔总量不能直接作局部热图。需逐项加密，
有限束驱动亦计角谱预算。用 python -BI tests/sheet_beam.py 复算合成
600 nm 单侧独立 Airy 积分及双侧相位。单侧入射 423.215 aW，间隔背景
187.453 aW、交叉 −13.839 aW，总计 177.966 aW。

### Guided receivers / 导模分窗接收

With contour_depth supply guided_splits=[] for TE and TM separately,
or an ordered list of effective indices between the larger exterior
index and the peak index. Place cuts **between** known poles. Each
contour returns to the real axis at its own ends. guided_channels reports
each interval up to the numerical cutoff. azimuth_W includes quadrature
weights in order 2πj/azimuth_nodes from +u toward +v. Sum it for power_W.
A band isolates a mode only when independently known to contain one
pole of that polarization. No root count or phase is inferred. Keep
signed numerical residuals, including negative empty bands. refine also
checks L1 change in band powers, excluding angular redistribution.

透明背景下按有效折射率分窗，切点避开极点，TE 和 TM 分列，方位功率已含
权重。从 +u 朝 +v 均分一圈。窗内单模须独立确认，多模时为合计。加密比较
逐窗功率，不判别窗内角分布。tests/sheet_guided.py 在 1.18 切开两基模，
深度 .125，96 点 TE 相对差 3.90e−6 未达 1e−8，192 点通过，空窗保留符号。

### Shared tail budget / 多档共用谱尾预算

Call sheet_edges.extend(request=job,max_total_samples=10880,max_extensions=3,
tolerance_W=1e-18,consecutive=2) with a solve request. This uses the layered
form even for uniform media. Each step doubles the radial tail width and
panel count while holding azimuth and nodes per panel fixed. Check the
sum of absolute changes across cell absorption, scattered exits, pupils,
gaps, guided total and requested angular channels, plus finite-beam
background, cross and total channels when present. This diagnostic counts
overlapping observables. It cannot certify the infinite tail. Request
caps still apply within each solve. No fine heat map on exhaustion.

按固定段宽倍增尾段，按连续达标次数停止。总额度跨求解，原单例限额仍有效。
绝对变化累计包含重叠观测，不能当成功率守恒残差或无限尾界。超限保留历史，
不给末档热图。tests/sheet_budget.py 三档 10880 点，减一点保持未决。

### Local spacer heat / 有限束间隔局部热源

With beams and gap_k pass sheet_edges.solve a gap_window such as

    dict(gap=0,source="synthetic",heat_fraction=.6,shape_xyz=[3,1,3],
         corner_nm=[-90,-30,0],pitch_nm=[60,60,50])

Count gaps from zero. Use local frame axes and absolute coordinates
relative to its origin. All cells must lie within one spacer. Reconstruct
the forward and backward fields from their nearest interfaces including
the opposite longitudinal TM signs. Integrate k₀ Im(n²)|E|²/(2 Z₀)
by cell midpoint. The returned background_W, scattered_W, cross_W and
total_W arrays vary fastest along local x. Only total enters the heat
fraction and bench point export. The window samples a subset of the
already accounted infinite-plane loss. Never add both. Vary window,
pitch, sheet mesh and spectrum separately. Angular work counts exclude
the extra storage proportional to cell count times azimuth nodes.
See tests/sheet_volume.py for an independent on-axis Airy check.

以局部坐标给体元角点和间距，编号从零。前后行波含 TM 法向分量，按中心
求积，局部 x 最快。仅总场损耗乘热化率转至台架米制点功率，不能再与
全平面收支相加。须分别检查扩窗、体元间距、薄片网格和频谱截断。

### Select slab modes / 自动选择平板导模

For two sheets and a transparent spacer set contour_depth and
guided_splits=dict(max_modes=32). sheet_edges.slab_modes uses the
strictly decreasing core phase minus both reflection lags to count
strictly bound modes per polarization, then bisects in effective index.
Order zero is fundamental. Adjacent brackets set contour band dividers.
Read orders in guided_channels, including empty bands as leakage checks.
The budget must cover both polarizations together. Floating
brackets do not certify cutoff classification or contour convergence.

两片之间单层透明平板允许非对称包层，按往返相位逐阶二分，两偏振共用
模数预算。相邻有效折射率之间分窗，空窗也保留。截止附近分类和积分精度
另核。tests/sheet_modes.py 对照手动分窗及独立色散方程。

### Sparse active pixels in one ZIP / 非整比像元共档

For a vector path with a final detector, retain only the selected active
rectangles. Pitch need not span an integer number of subcells. Use a fresh
file for each quadrature level. This example assumes at least two rows
and three columns.

```python
from os_photonics import aperture_tiles

aperture_tiles.write_pixels("pixels.zip", path=path, pixels=[[1,2],[0,0],[0,1]],
                            tile_shape=[3,2], A_W=.52, fine=True)
```

```sh
python -IS examples/read_tiles.py pixels.zip --pixels
python -IS examples/read_tiles.py pixels.zip --pixels --pixel 0 1 --pixel 1 2 --responsivity .31
```

The trusted pixels/1 ZIP holds the original job once in job.json, with
a manifest and tiles named pixels/row,column/local_row,local_column.json.
For optical replay pass the decoded job as keyword arguments to write_pixels
on a new file. Intermediate stops are reused in memory. The standalone reader
checks the job and each requested tile digest, reconstructs the tilted
first sample center and integrates signed normal flux over each active
area. It reports W and A in selection order. By default it reads all
archived pixels. An explicit subset skips the rest, including their integrity
checks. The index, original job and one tile at a time must fit in memory.
The returned full_shape is local to one active grid. A common linear
responsivity in A/W can be changed offline. Fine doubles samples per axis.
Compare coarse and fine separately to assess quadrature sensitivity.

矢量光路末端有探测器时，按零基行列选取有效区，允许双轴节距与子格不成整比。
每个精度各写新档，fine 将每轴采样数翻倍。原始光路和选区在 job.json 只存一次，
可解码后作为关键字参数另写新档复算。中间光阑在内存中复用。标准库读端按
选择顺序重建倾斜坐标，核对作业和所读分块摘要，积分带符号法向通量得 W，
按共用响应度得 A。可离线重设 A/W。默认读全部已存像元，指定子集会跳过其他
像元及其校验。仅用于可信归档，目录、原始作业和单块须能装入内存。full_shape
指单像元本地网格。粗细档差异反映求积敏感性。见 tests/field_sparse.py。
