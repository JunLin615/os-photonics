# Finite beams on a wedge / 楔形基底有限光斑

Install with NumPy and Node. Run the synthetic two-line experiment or pass the
same keywords to `os_photonics.wedge.solve`.

```sh
python -m os_photonics --python-example wedge | python -m os_photonics.wedge
python -I tests/wedge.py
```

The front is z=0, the rear z=d+x tan α with d=substrate_thickness_nm and
α=wedge_deg. Use [film](film.md) layers from incident medium to substrate,
back_layers from substrate to exit. Coatings can absorb and disperse.
For incident_n, substrate_n and exit_n use positive real constants or
the same material specifications as film, transparent at all input lines.
Both wedge and wedge_system evaluate each before computing the incident
spectrum, Snell angles, admittances and phases. See media_by_beam in
input order. Missing wavelength coverage and nonzero extinction at a
requested line are errors. Slits measure
signed outward normal Poynting flux over increasing intervals in nm.
slit_R_nm runs along x from (0,0), slit_T_nm along (cos α,sin α) from
(0,d) in the x,z plane. Both integrate over y. Missing power includes
uncollected light and cannot determine absorption.

Beams add incoherently in W. Each has wavelength_nm in vacuum, polarization
s or p, angle_deg toward +x from +z, power_W and surface waist_nm w.
The incident unit-flux spectrum is proportional to exp(−u²/4−iu x_nm/w),
u=w(kx−kx₀), with optional displacement x_nm (default zero).
Use exp(−iωt). For every coherence μ in [0,1] apply the same random
round-trip phase to all directions within a beam as in [backside](backside.md).
Orders i,j interfere with weight μ^|i−j|. μ=0 still preserves diffraction
within each order. by_beam follows input order.

An internal angle b at the front becomes b+α at the rear and b+2α
on return to the front. Propagation of the spectrum between reference
origins adds kz d per leg using the positive axial magnitude. Recompute
each film at its own angle with tangential E and normal flux normalization.
The transverse wave number Jacobian from initial glass angle b₀ to angle v
at a face is cos(v)/cos(b₀). Multiply the integrated spectral amplitude by
its square root. Sum all E,H pairs with the analytic slit sinc kernel.

Use even samples 16–512 (default 64) over −8<u<8. Include orders 0 through
returns (1–32, default 6) in each port, where order zero is prompt reflection
or first transmission. Compare half sampling and deleting the last order
separately. grid_change_W and order_change_W sum absolute beam changes
in R,T order. sampled requires their sum per port ≤ atol_W. Otherwise
inspect unresolved. These differences cannot bound aliasing or later echoes.
Require propagating sampled paths at both faces. Keep the entire beam far
from the apex, edges and grazing incidence. The geometric ±4w footprint
and slit checks cannot exclude diffraction at a physical edge. This is a
sequence of infinite-plane interactions without a model of the apex.

安装后按上例运行。前表面为 z=0，后表面沿 x 增厚时楔角取正。
反射狭缝以正面原点为零，透射狭缝从 (0,d) 沿斜面量距。每束光在
前表面给出高斯半径、偏移、真空波长、偏振、角度和瓦数。
光束间非相干，每束各角谱分量共享同一往返随机相位。每程重算角度、
膜系复振幅、相位和投影。各狭缝读数为朝外有符号能流，未接收部分
不能归为热量。对 R、T 分别逐束累加网格变化和截去末项的绝对变化，
总变化超限保留未决。此项检查不保证连续角谱精度或剩余回波上界。
限透明基底、传播端口、远离楔尖及边缘的二维入射，忽略边缘散射。

合成 532 nm s、660 nm p 各 0.5 mW，12° 入射，基底厚 60 µm、
楔角 0.08°，表面半径 30 µm。μ 为 0、0.5、1 时透射读数约
838.940、860.474、882.199 µW。测试以实验室坐标直接积分真空斜面
与一次楔面回返 E、H，另用平行板无限回波角谱对照双面有损镀膜。
没有实测或仪器标定。

## Shared coherence and multiple receivers / 共同相干度下的多通道判定

```sh
python -m os_photonics --python-example wedge_system | python -m os_photonics.wedge_system
python -I tests/wedge_system.py
```

Use `wedge_system.solve` with the wedge request minus coherence as plate.
Supply one continuous coherence_range [lo,hi] within [0,1], lo < hi,
shared by all beam lines. Each channel has a unique id, port R or T,
one weight per input beam in weights, and min_W or max_W or both.
Weights in [0,1] describe known throughput from the corresponding slit.
Zero excludes a beam. null means unknown throughput and leaves the
channel unknown. Channels can describe separate observations of the
same beam. Do not add overlapping channels to infer total power.

On the retained angular grid, sum the slit flux matrix by absolute
return-order difference j to get coefficients_W of μ^j, j increasing
from zero. On each of panels equal subintervals (default 128) enclose
the polynomial by its chord widened by M h²/8 for panel width h,
M = Σ j(j−1)|cⱼ| hi^(j−2) for j≥2. Use the same enclosure separately
for each beam's grid and order differences. Weight and sum absolute
change caps. Panels exceeding plate.atol_W remain unchecked. range_W
encloses the computed polynomial even there. The arithmetic assumes
exact operations. No physical uncertainty or truncation guarantee follows.

status checks **all** μ. A checked violation witness gives fail, then
missing data takes precedence over unresolved panels. pass requires
all channels within limits throughout. joint_pass and joint_fail list
closed panels where all pass or at least one checked channel violates
its limit throughout. joint_undecided lists the remaining panels with
shared endpoints. A feasible_witness checks a single setting. Its
absence alone cannot prove incompatibility.

将上例改为连续相干度 [0,1]。每个通道选反射或透射狭缝，依光束输入
次序给出效率，并以瓦为单位给出上下限。效率填零表示排除该束，null
表示未知。按回波阶差合并多项式系数，以二阶导数界包围各段，并对
每束光的网格和阶次变化分别取绝对界。变化超限段保留未决。整体状态
要求全区间通过，共同可用区间另列。该判定限所计算的离散模型。

合成例要求 532 nm 泄漏至多 430 µW、660 nm 信号至少 430 µW。
两个条件各自都无法覆盖全区间，但在 [0.421875,0.5546875] 同时
满足。左右各一个宽度 1/128 的边界段未决。将泄漏上限改为 425 µW
后，每个条件仍分别可达，已无共同可用相干度。测试另以直接回波配对
在 377 个相干度上复核功率和判定，并保留未知效率与不足回波的状态。

## Dispersive glass and ports / 色散基底和端口

```python
from os_photonics import wedge
from os_photonics.utilities import guide
request = guide("wedge")["example"]
request["substrate_n"] = dict(model="sellmeier", source="synthetic",
                              valid_nm=[500,700], terms=[[1.2,10000]])
print(wedge.solve(**request)["media_by_beam"])
```

入射介质、基底、出射介质均可采用膜系的材料表或色散模型。按各束光
的真空波长重算折射率，再算角谱、传播和回波。越界或工作波长处有
吸收的这三种介质均拒绝。膜层仍可吸收。上例的合成基底在 532、
660 nm 的折射率分别约为 1.497983、1.492714。
`python -I tests/wedge_dispersion.py` compares a synthetic Sellmeier
substrate and two tabulated external media against separate single-line
runs with manually evaluated indices. 此项为计算对照，没有实测。

## Spectrometer bins / 光谱仪通道

Replace a channel's weights by response and bin_nm to model finite
resolution and wavelength-dependent throughput together. The same
integrator works independently without Node or NumPy.

```python
from os_photonics import wedge_system
response = dict(source="synthetic", offsets_nm=[-2,0,2], rows=[
    dict(wavelength_nm=530,response_per_nm=[0,.5,0]),
    dict(wavelength_nm=534,response_per_nm=[0,.25,0])])
print(wedge_system.bin_weights(wavelengths_nm=[530,532,534],
                               bin_nm=[531,533], **response))
# [0.125, 0.5625, 0.0625]
channel = dict(id="bin", port="T", response=response, bin_nm=[531,533],
               min_W=.0002)
```

Each row is the absolute response in W per nm of indicated wavelength
per W of true monochromatic slit power. Specify offsets as indicated
minus true vacuum nm. Assume zero outside the stated offset support.
Use increasing offsets and true wavelengths. Supply nonnegative values
with row integral at most one. Interpolate linearly at fixed offset
between calibration wavelengths and linearly between offset knots.
Integrate clipped segments exactly for the specified indicated interval.
The resulting channel weights retain losses and mixing. Outside the true
wavelength calibration domain return null weight and unknown channel.
Use this only for discrete mutually incoherent lines and a response
independent of angle and polarization. Calibration uncertainty and
continuous source sampling require separate checks.

在通道中用 response 和 bin_nm 替代 weights。偏移为仪器示值减去真空
波长，表外偏移按零处理。各行给出单位狭缝输入瓦数在示值轴上每纳米的
输出瓦数，积分不得超过一，保留绝对损失。沿真波长和偏移分段线性插值，
分段积分到指定示值区间。真波长未标定时保留未知。限互不相干的离散谱线，
仪器响应与角度和偏振无关。合成例见 `python -I tests/wedge_lsf.py`，
三线在 μ=0、0.5、1 时的合计通道功率约为 315.307、316.414、317.471 µW。
没有真实仪器标定或标定不确定度。

## Two-face lot qualification / 双面镀膜批次判定

```sh
python -m os_photonics --python-example wedge_lot | python -m os_photonics.wedge_lot
python -I tests/wedge_lot.py
```

Pass the same keywords to `wedge_lot.solve` or use utility wedge_lot in
a study. Use deposition.import_batch spec, constants_csv and thickness_csv
as embedded UTF-8 text. Set spec.conditions to the wedge plate keywords
except source, layers, back_layers and coherence. Give substrate thickness
at x=0. At each registered site use d + x_mm × 10⁶ tan α. Center the
local front and rear slit coordinate origins vertically above one another
at the site's x. All sites share illumination, receiver settings and μ.
Assume uniform films over each beam and its returns. Both faces use
the registered thicknesses in front then rear layer order. Every site
must meet channels. Site weights do not average away a local failure.

Give observations unique ids distinct from system channels. Each names
a site, split fit or holdout, port and either weights or the calibrated
response and bin_nm. Use reading_W ± atol_W as a closed acceptance
interval. Keep observation records separate and reserve independent
data for holdout. Only fit rows constrain μ. Without them use the entire
range. Each site channel describes the original prior. The fit, excluded
and undecided panels summarize joint agreement with the fit readings.
Evaluate holdout and system independently. A violation on a fully fitted
panel gives fail. Pass requires a fully fitted panel and compliance on
all panels still possible, including undecided fit boundaries. Complete
exclusion gives inconsistent_fit. Other inconclusive outcomes stay
unresolved. A missing holdout is absent. Inspect per-channel unknown
weights and unchecked intervals before deciding whether to measure again.

将沉积折射率和双面膜厚 CSV 原文嵌入请求，层号从前膜接到背膜。
基底厚度以 x=0 为准，按测点横坐标和楔角重算当地厚度。光斑与
回波范围内各层视作均匀。所有点共用同一照明和相干度，逐点判定，
不以平均值代替局部要求。观测以瓦数和绝对容差给出，拟合仅约束
共同相干度，留出与系统各自检验，互不筛选。没有拟合数据时使用
原区间。拟合无解不判通过。通过要求至少一段拟合成立且所有仍有
可能的区间均达标。留出不符时即使系统预测为通过也需复查模型。

合成例仅按原区间判系统失败，加入 A 点拟合后确定相容区间
[0.40625,0.6015625]，两侧各宽 1/128 的边界段未决。B 点留出和
两点系统指标在所有可能区间均通过。人为改错留出值会单独触发
留出失败。该例无实测，未建模同一光斑内部膜厚变化或真实批次概率。

### Graded footprints / 光斑内非均匀沉积

For wedge.solve or wedge_system's plate pass profile with source, increasing
bench x_nm, thickness_nm rows (absolute positive depths in front then rear
order), odd beamlets and width_ratio between zero and one. Each beam is
represented by a coherent sum of narrower Gaussians of waist ratio r.
Their centres span ±5 w sqrt(1−r²) with Gaussian weights, sharing the
incident carrier. Normalize the sum to the incident watts. Track each
centre by geometrical refraction and specular reflection to sample both
films by linear interpolation at every encounter. No extrapolation.
Recombine complex spectra within each path before the coherence model.
The angular span grows by 1/r, so increase samples as r decreases.

For wedge_lot.solve pass profile with beamlets, width_ratio and thickness_csv
for additional support points in the original format. The original test sites
also serve as profile knots. Each site uses the line of identical y_mm, shifted
to its own x origin. Extra points do not enter acceptance. Save the extra
CSV with its digest. Run python -I tests/wedge_profile.py.

Use smooth profiles varying little over each propagated beamlet. This is
a local film approximation. It omits intra-beamlet gradients, edge diffraction
and steering of later centres by coating phase. Check the uniform limit and
vary count and width separately. Existing grid and tail flags do not test
the partition, material interpolation, or local approximation.

profile 按台架横坐标给出前后膜依次排列的绝对厚度。用较窄高斯束相干
叠加近似原束，按折射和镜反射追踪每束中心，每次到达重新按位置插值，
禁止外推。先合成同一路径复谱再处理往返相干度。缩小宽度需增加角采样。
批次可另给同格式厚度 CSV 作为辅助节点，连同原测点按相同 y_mm 分行，
以当前测点为局部原点。辅助点不参与验收。仅适用子束内变化缓慢的膜，
忽略子束内部梯度、膜相位对后续中心轨迹的偏转及边缘衍射。需另核均匀
极限、子束数和宽度，原网格与尾项判据不覆盖这些误差。

### Rear phase and diffraction / 背面相位转向与衍射

Supply exit_mask to wedge.solve or in the wedge_system plate. For example

    dict(source="synthetic",distance_nm=45000,terms=[
        dict(gradient_rad_nm=.001,coefficient=[.5,0]),
        dict(gradient_rad_nm=-.001,coefficient=[0,.5])])

After the rear film apply a prescribed thin transmission mask to the
unit-flux spectrum. Each term multiplies by its complex coefficient and
shifts tangential wave number by the stated gradient, referenced to
(0,d). Coefficients must sum to at most one in absolute magnitudes.
Propagate along the rear outward normal to a parallel slit at distance_nm.
All harmonics of one pass interfere even at zero round-trip coherence.
This assumes a common mask across lines and polarizations. Supply only
propagating orders. Quadratic slit work grows with harmonic count.
No return from the mask, inferred phase from deposition or apex scattering.
See tests/wedge_exit.py for direct E,H integration on the shifted plane.

背膜出射后对通量归一角谱施加给定薄屏，正梯度沿背面正切向增加波数，
再沿外法向传播至平行狭缝。各谐波在同一程内相干，振幅模之和不超过一。
所有谱线与偏振共用，仅允许传播级次。不从厚度反演相位，不含屏幕回返与楔尖散射。

### Finite deposited rear strips / 有限背膜分区与多次衍射

Use rear_screen in wedge.solve or wedge_system's plate. For example

    from os_photonics import wedge
    from os_photonics.utilities import guide
    job = guide("wedge")["example"]
    job.update(beams=job["beams"][:1], samples=128, returns=2,
               back_layers=[dict(n=2,thickness_nm=100)])
    job["rear_screen"] = dict(source="synthetic", edges_nm=[-17000,9000,42000],
                             thickness_nm=[[65],[135]], q_range=[.19,.24])
    print(wedge.solve(**job)["cases"])

Each strip runs between increasing rear tangent coordinates from (0,d).
Use one positive absolute thickness per back layer, or [] for bare glass.
Outside the strips both fields are stopped. The uniform front remains infinite.
At each encounter compute local complex r,t per incoming direction in the
unit-flux basis. Shift t to the nominal sum of back layer depths with the
exit medium axial phase. Transform each strip by integrating exp(i k (q−p)s)
over its support in nm. Retain samples midpoint directions p in q_range
(tangential wave number divided by vacuum k), on both outgoing sides.
Rotate the reflected spectrum back to the front, including the square root
Jacobian on each leg. All strips interfere within one order. Optional exit_mask
still applies after transmission. Do not combine with beamlet profile.

Increase samples and vary q_range, strip discretization and returns separately.
grid_change_W halves both angular counts at fixed range. No bound on missed
orders, nonlocal coupling or evanescent fields. This thin-screen approximation
models aperture diffraction without solving edge currents or the wedge apex.
The local angle-dependent screen does not enforce global passivity.
Use python -I tests/wedge_strips.py for a direct spatial quadrature comparison.

沿背面斜坐标给出分区边界，每区按背膜层序填绝对厚度，裸玻璃填空行。
区外双向截光。每程按入射角计算局部复振幅，透射相位折算到标称总厚度，
对各有限区间作解析傅里叶积分。反射角谱经前膜回到背面后再次衍射。
q_range 为保留的背面切向波数除以真空波数，需另做扩窗、加密与阶次检查。
不与子束 profile 并用。局部薄屏不保证整体无源性，不解边缘电流或倏逝场。
合成 532 nm 双区例在完全相干时反射和透射狭缝约为 103.911 和 336.496 µW。
独立空间求积接单层膜解析式，六项差值低于 3 nW，不能据此消除原未决。

### Batch strip maps / 批次分区膜厚

For wedge_lot.solve pass rear_map with edges_nm and q_range as above,
plus thickness_csv of additional registered sites in the batch format.
The same local aperture moves with each observation site. Project strip
midpoints onto bench x using cos α. Interpolate each rear layer there
on the same y from test and extra sites. No extrapolation. Keep the front
uniform at its test-site thickness. Only test sites enter the joint
coherence, holdout and system checks. Keep the CSV matched to
provenance.rear_map_sha256. Use this instead of profile. See
tests/wedge_map.py for two synthetic sites and four auxiliary points.

在 wedge_lot.solve 顶层给 rear_map，附加膜厚 CSV 按批次格式提供，
edges_nm 为随测点平移的局部背面分区，q_range 为保留角谱。
分区中心投影到台架横坐标后按同一行插值背膜，越界拒绝，前膜取测点值。
辅助点仅用于插值。另存原 CSV 与返回摘要核对。合成宽容差留出通过时，
两个系统通道的联合要求仍可在整个相干区间失败。

### Diffraction on both faces / 双面变厚膜衍射

Add the following to the rear strip example before solving. Either screen
can also be used alone. An omitted face remains infinite and uniform.

    job.update(layers=[dict(n=1.8,thickness_nm=80)],samples=256,
               front_screen=dict(source="synthetic",edges_nm=[-43000,-3000,31000],
                                 thickness_nm=[[103],[42]],q_range=[.175,.245]))

Use front x in nm and layer order from the incident medium to glass.
The glass boundaries remain fixed. In the local film calculation the
external path offset equals nominal minus local stack depth. Apply its
incident-direction axial phase twice to prompt reflection and once to
each transmission. Reverse the front stack for illumination from glass.
Each finite face projects both outgoing fields onto its own q_range on
every visit, including the first. Use the same plate in wedge_system.
For wedge_lot pass front_map in rear_map format, using front x directly
and a complete batch CSV for auxiliary sites. Each map uses its own
support and digest (front_map_sha256 or rear_map_sha256). As above,
check both angular ranges independently. Edge currents, evanescent
components and a global power bound remain outside this model.

前膜分区坐标取正面 x，膜层顺序从入射侧到玻璃，回返时倒序求解。
固定玻璃界面，标称膜厚减去当地膜厚作为外介质补偿距离，按当地
入射角计算轴向相位，直接反射补两次，透射补一次。每次到达有限面
都将两路出射场投影至该面的角谱窗。可只给一面，另一面均匀无限。
批次 front_map 与 rear_map 格式一致，各自用完整辅助点 CSV 和摘要，
前膜中心直接在台架横坐标上插值。仍需分别扩窗检查，未解边缘电流、
倏逝场或证明整体功率界。

Run `python -I tests/wedge_both.py` and `python -I tests/wedge_map.py`.
合成双面各两区、两次回返，完全相干时反透狭缝分别为 32.780 和
392.028 µW。三相干度六项与解析单层膜加独立空间积分相差均小于
1 nW。双面批次宽容差留出通过，整机要求全区间失败。无实测。

### Angular window checks / 扩角谱与联合判定

Use `q_padding=dict(front=64,rear=32)` in wedge.solve, the wedge_system
plate or wedge_lot spec.conditions with the corresponding finite maps.
Each entry adds that many midpoint directions on **each** end of its
q_range at the original spacing. Use nonnegative even integers, default
zero. Keep samples plus twice the padding at most 512 per face. All
expanded directions must propagate. The beam input grid stays unchanged.

Report powers and coefficients on the expanded windows. First widen
the front, then widen the rear with the front already expanded.
front_window_change_W and rear_window_change_W sum absolute per-beam
changes at each step in R,T order. A zero step measures nothing.
The grid check halves samples and padding together to preserve the
expanded intervals. Add both window changes to grid and order changes
when testing atol_W. Continuous studies bound each change polynomial
per beam and panel before combining with receiver weights. See
front_window_change_cap_W and rear_window_change_cap_W for maxima
over panels. This comparison depends on expansion order and cannot
bound light beyond the final windows.

在求解参数、整机 plate 或批次 spec.conditions 中用 q_padding 指定前后面
角窗两端各增加多少个方向。填非负偶数，每面总数至多 512，缺省为零。
原角谱步长和入射网格不变。先扩前窗，再保留新前窗扩背窗，两步分别
逐束取绝对差，未扩的一面没有检查。输出取扩窗后的读数，减半网格检查
保持新窗宽度。连续相干区间内对两步差值分别逐束包围，与网格及截阶
变化合计判断 atol_W，贯穿拟合、留出和整机。该检查随扩窗顺序改变，
不能界定最终窗外尾项。

Run `python -I tests/wedge_window.py` and `python -I tests/wedge_map.py`.
合成 532 nm、128 点、前后窗均为 [0.20,0.22]，透射上限 340 µW，
原窗口判通过。前后窗扩为 [0.19,0.23] 和 [0.195,0.225] 后，两步
变化上界约 38.163 与 6.553 µW，超过 1 µW 容差，全区间未决。与同模型
手动扩窗 384 点复算的六个狭缝功率差均小于 1 nW。无实测。
