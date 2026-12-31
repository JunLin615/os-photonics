# Thick substrates and partial coherence / 厚基底与部分相干

```js
const backside = require('./os_photonics/backside.cjs');
const slab = {wavelength_nm:600, polarization:'s', substrate_n:1.5,
              substrate_thickness_nm:1000000, coherence:0};
console.log(backside(slab).R);  // 1/13
```

This synthetic glass plate has two uncoated surfaces in air. The power
reflectance is 1/13 including all incoherent returns, versus 0.04 for the
front alone. Run `node tests/backside.cjs` for the analytic attenuation
check and a 128-point coherent phase ensemble with absorbing coatings
and oblique incidence for both s and p.

合成算例为空气中的双面裸玻璃。仅前表面的反射率为 0.04，计入所有非相干返回光后
为 1/13。运行上述测试可复核解析衰减及双面吸收镀膜在 s、p 斜入射下的 128 点
相干相位平均对照。

## Inputs and outputs / 输入与输出

Use the [film conventions](../README.md) for wavelength, angle, polarization
and materials. At exp(−iωt), +z points from incident_n (default 1)
through layers, finite substrate_n, back_layers and then into semi-infinite
exit_n (default 1). Both layer lists default to empty and run along +z.
Use positive substrate_thickness_nm normal to the surfaces. The substrate
requires a real index and propagating wave. Optional alpha_power_m_inv
(default zero) attenuates power along the ray path with no impedance change.
This models a matched lossy path. A complex-index substrate also changes
the boundary fields and requires a different model. Use the coherent
film solver with an explicit absorbing layer for that case.

采用[膜系约定](../README.md)，时间因子 exp(−iωt)。从 incident_n 沿 +z 依次经过
layers、有限厚 substrate_n、back_layers，进入半无限 exit_n。两侧外介质默认
折射率为 1，两组膜层默认空，均按 +z 排序。基底法向厚度 substrate_thickness_nm
为正，折射率须为实数且支持传播波。可选 alpha_power_m_inv（默认零）按光线路径
给出功率衰减系数，不改变阻抗。复折射率会改变界面场，相干情形可用 film 显式加入
复折射率基底层。

R, T, front_A, substrate_A, back_A are fractions of incident normal flux.
A sums the three losses. T crosses into the exit medium. forwardPower
and returningPower are internal directional powers just inside the front
face, relative to the same incident flux. They may exceed one.
balance_error = 1−R−T−A checks bookkeeping. Summed intensities do not
specify a unique phase, so no phase is returned.

以上功率均以入射法向能流归一化。A 为前膜、基底和背膜损耗之和，T 为进入出射介质
的功率。forwardPower 与 returningPower 分别为基底前端内侧正、反向功率，可能超过 1。
balance_error 检查能量收支。相位平均后的功率不能唯一确定相位，因此不返回相位。

## Phase model and checks / 相位模型与核验

Supply coherence μ from 0 (uniform phase) to 1 (coherent). Draw one
additional round-trip phase θ per realization, shared by every return.
For μ < 1 its wrapped Cauchy density is
(1−μ²)/(2π(1+μ²−2μ cos θ)). Thus Z = exp(iθ) has moments
E[Z^m] = μ^|m|. With substrate angle θs and thickness d in metres,
P = exp(−αd/cos θs) is single_pass_power. The complex round-trip gain
g multiplies the reverse-front and back reflection amplitudes by
P exp(i 4π n d cos θs / λ). Summing the geometric paths gives

    E[Z/(1−gZ)] = μ/(1−μg)
    Var[Z/(1−gZ)] = (1−μ²)/((1−|g|²)|1−μg|²)

The coherent limit uses zero variance. The front absorption includes
interference between external and returning illumination. The model
holds coating response and attenuation fixed under phase noise.
It excludes wedge walk-off and changing spectral response. For actual
spectral bandwidth, average separately evaluated wavelength cases.
Check thickness sensitivity around resonances and compare the coherence
model with the source before interpreting predictions.

必须指定 coherence μ，从 0（均匀随机相位）到 1（完全相干）。一次实现中的每次
往返共用同一附加相位 θ，其圆周柯西分布及矩如上。P 为基底单程功率透过比例，
g 含前膜反向反射、背膜反射、传播相位和衰减。两侧照明的干涉项计入前膜吸收。
相位扰动中固定膜系响应和衰减，不含楔角引起的光束偏移和光谱响应变化。
实际宽带源应逐波长求解再加权。谐振附近应检查厚度敏感性和相干模型适用性。

### Layer absorption / 分层吸收

```json
{"task":"backside","wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":2.2,"substrate_thickness_nm":1000000,"coherence":0.4,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93}],"layer_absorption":true,"back_layers":[{"n":[1.8,0.03],"thickness_nm":81},{"n":[2.3,0.1],"thickness_nm":49}],"alpha_power_m_inv":200}
```

Set layer_absorption to true. front_layers_A and back_layers_A give
fractions of external incident power in input layer order. substrate_A
remains separate. layer_closure gives the two layer sums minus their
respective face totals. Keep small signed roundoff residuals visible.

The front coating sees its incident illumination plus the mean returning
wave. Reverse the field order and interchange traveling directions before
adding the returning field. Integrate the [electric dissipation](film.md)
of that coherent mean field. Add the layer's reverse absorptance times the
incoherent remainder of the returning power, using the incident-to-substrate
admittance conversion. The back coating sees one-sided illumination with
the expected single-pass transmitted power. A separate test averages full
coherent film solutions over 64 phases for a substrate without attenuation.

The synthetic example gives 0.0537885 and zero on the front, 0.1642582
in the matched attenuator, and 0.0363957 and 0.0684493 at the back.
These are depth-integrated fractions under plane-wave illumination.

前膜叠加反向返回波的平均复场，积分电场耗散，再加入
返回功率中的非相干余项。后膜按到达后表面的平均功率缩放。前后列表均按
输入顺序，基底单独列出，全部以外部入射功率归一化。此结果未给层内或横向
热源分布，基底仍采用阻抗匹配衰减模型。

### Heat on a depth grid / 厚度方向热源

Add `"depth_cells": 32` above. depth.fractions contains absorbed
fractions of incident power on equal bins from the illuminated front
to the rear exterior, including both coatings. Bin j spans j to j+1
times spacing_nm. Multiply by incident watts and divide by actual bin
volume in m³ for W/m³. The signed closure is the sum minus A. Check
nonnegativity, closure and balance before thermal use. Use 1–4096 bins.

Inside a film integrate the electric dissipation with traveling waves
anchored at the slice entrance faces, including the reverse variance.
Use exponential attenuation in each propagation direction inside the
matched spacer. Intersect each bin with every material it crosses.
These integrated powers do not assume uniform absorption within a film.

Run `python examples/film_depth.py` with Physics
c02eef56d1c519d8b876d8063dbd834e85165fa2 and the installed optics package.
The synthetic homogeneous thermal model reverses the bins so z=0 is the
isothermal rear. One microwatt illuminates a 100 µm square. A matched
1 mm spacer at normal incidence with attenuation 1000 m⁻¹ gives the
analytic insulated-face rise P d exp(−1)/(area k). A separate coated
case checks total heat and the discrete first moment. The reported
location bound covers deposition at bin centers for known bin powers.
It excludes model uncertainty and lateral transport.

按前表面到后表面的顺序返回等厚分格吸收比例。交接给后表面为 z=0 的
热网格时要反转。膜内按格界电场积分耗散，基底按双向指数衰减积分。
合成例以 4、8、16、32 格比较热平衡与一阶矩。格内位置误差上界只适用于
给定功率和均匀热导率的一维模型。假设耗散全部转热，不含横向扩散和界面热阻。

#### Rear-referenced first moment / 距后表面的功率一阶矩

For depth_cells requests, depth.moment_nm is ∫ z dA with z in nm
measured from the rear surface toward the entrance, and A the cumulative
fraction absorbed along propagation. No division by a small total loss
is needed. midpoint_nm uses the bin centers. Multiply either by incident
watts and 10⁻⁹ to get W m. For a homogeneous 1D slab with insulated
front and isothermal rear, divide by area times conductivity for the
predicted front rise above the rear.

Within a layer of thickness L, local contribution about its exit plane
is the dissipation integrated with weight L−z. Use the layer integral
and the odd part about the midpoint. The latter depends on the difference
of the traveling intensities and on the derivative of sinc for their
interference. Series expansions resolve small phases.
Add the downstream distance times that layer's absorbed fraction.
For the spacer integrate both Beer attenuation profiles. This avoids
subdividing the optical films to approximate their first moment.

合成镀膜例中解析积分为 138263.82 nm，32 格中心近似为 139057.20 nm。
入射 1 µW、面积 10⁻⁸ m²、热导率 1 W/(m K) 时，格中心近似高估前端
温升约 79.34 µK。此处深度坐标从冷端向前取正，与分格列表顺序相反。
比较前先核对功率及界面方向。很弱损耗时应另查边界能流残差的舍入误差。

### Interfaces and thermal contacts / 界面温度与接触热阻

```python
from os_photonics import solve
from os_photonics.depth import plate_interfaces
plate = {"task":"backside","wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":2.2,"substrate_thickness_nm":1000000,"coherence":0.4,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93}],"layer_absorption":True,"back_layers":[{"n":[1.8,0.03],"thickness_nm":81},{"n":[2.3,0.1],"thickness_nm":49}],"alpha_power_m_inv":200,"depth_cells":32}
result = solve(plate)["result"]
temperatures = plate_interfaces(result, power_W=1e-6, area_m2=1e-8,
    k_W_mK=[1]*5, rear_K=300, contacts_m2K_W=[0,1e-4,0,0],
    source="synthetic thermal properties")
print(temperatures["faces_K"])
```

depth.elements follows the front stack, spacer, then rear stack.
Its nodal entries integrate each layer's dissipation against the two
linear endpoint functions, normalized to incident power. They sum to
fraction. Count the layer once. For length L, area S and constant
conductivity k, the exact drop across that element is L/(k S) times
the sum of incoming heat current and incident watts times the first
nodal entry. Current increases by the layer loss before crossing the
next contact.

Specify internal and optional front_m2K_W and rear_m2K_W area-specific
resistances. rear_K sets the rear reservoir. An omitted front_K
insulates the entrance. Otherwise use two reservoirs. faces_K gives
[entrance,exit] per layer. Currents are positive outward. Require positive
layer lengths, passive resolved nodal loads and steady one-dimensional
conduction. No solution for lateral spreading, interior extrema, or
temperature-dependent optical properties is implied here.

示例在前膜和基底间加入 10⁻⁴ m² K/W 的接触热阻，温度跳变约 0.538 mK。
单元按入射方向排列，每项依次给入面、出面温度。通量向外为正。两个节点
载荷之和等于该层的吸收，不能再与层总量相加。固定热导率的一维稳态解
只求界面，层内峰温需另算。脚本另核对等温双端分流及无光照下串联热阻。

### Interior temperature maximum / 内部峰温

Set depth_sections to true alongside depth_cells. Each layer reports
the intersections with the uniform grid, with range_nm measured from
that layer's entrance. section nodal weights use the local linear test
functions. Use plate_peak from os_photonics.depth with the same inputs
as plate_interfaces. Without sections the enclosure uses whole layers.

For constant conductivity and nonnegative absorption in a section,
temperature is concave. Its endpoints give a lower bound on the peak.
If the signed heat current changes from negative to positive, the two
endpoint tangents cross at the local source centroid. Their intersection
bounds the peak from above. Otherwise one endpoint attains the maximum.
Retain every section whose ceiling reaches the best observed temperature.
Layer numbering includes the spacer. The result bounds the temperature
in the solid only, conditional on the 1D model, without rounding guards.

Run examples/film_depth.py. With equal 300 K baths and the matched
exponential test above, the peak lies at −log(1−exp(−1)) times the
thickness from the front. The check uses 4, 16 and 64 bins and also
checks the insulated front limit of the coated plate.

等温双端的指数吸收例在距入射面约 45.87% 厚度处达到峰值。每段用
实际端点温度给下界；热流变号时用两端切线交点给上界。possible_sections
保留所有尚可能达到全局峰温的位置，坐标相对各自材料入面，层号从零算且包含
基底。模型要求各段热导率恒定、吸收非负，不涵盖横向热流或材料参数误差。

### Mean temperature and a weak probe / 均温与弱探测光相位

plate_peak also encloses the thickness mean temperature of each layer.
The endpoint chord is a lower envelope. The two thermal tangents give an
upper envelope. For section resistance R, deposited power P and normalized
local power centroid f, the average gap between these envelopes is
R P f(1−f)/2. Sum by thickness. This also works for monotone sections.

```python
from os_photonics.depth import plate_peak, probe_phase
plate["depth_sections"] = True
thermal = plate_peak(solve(plate)["result"], power_W=1e-6, area_m2=1e-8,
    k_W_mK=[1]*5, rear_K=300, source="synthetic thermal properties")
law = dict(n=1.5, dn_dK=-2e-5, expansion_per_K=2e-5)
print(probe_phase(thermal, wavelength_nm=633, reference_K=300,
    ambient_n=1, layers=[law]*5, source="synthetic probe"))
```

Use independent probe indices and derivatives at the stated wavelength.
For normal incidence between fixed planes, first-order single-pass OPD
per layer is L [dn/dT+(n−ambient_n)α] times its mean temperature rise.
Expansion displaces the same length of ambient. Preserve the sign before
summing interval endpoints. The phase is unwrapped with exp(−iωt).
Assume free axial expansion, fixed material laws and negligible probe
heating. Include no cavity, coating reflection, stress or diffraction
phase. This ideal path calculation does not predict the full complex
transmission of a reflective probe stack.

固定两参考面之间，热膨胀替代同厚度的环境介质。探测光折射率和温度系数
须在探测波长单独提供。先按厚度平均温升，再用含符号的一阶光程系数；
用峰温替代均温会改变结果。示例还核对系数完全抵消的情形。区间仅反映
上述热剖面上下界，不覆盖光学系数误差或非线性项。

### Weak absorption with rear reflection / 背面回波与微弱吸收

layer_closure checks aggregation. In particular the reported front
loss now uses the layer sum itself. Use face_balance_error for an
independent net flux comparison on each coating, front then back.
That residual can exceed the loss for very small extinction.

In tests/backside.cjs a 600 nm synthetic film of index 1 + i 10⁻¹⁸
at λ = 600 nm precedes a 75 nm vacuum spacer and n = 1.5 exit.
At coherence 0.6 the leading intensity is 1.04 − 0.24 sin(4π z/600)
for z in nm. The integrated absorption is 1.04 × 4π × 10⁻¹⁸.
Eight equal film sections reproduce this integral and its first
moment about the plate exit, 4.75688e−15 nm per unit incident power.
This is an arithmetic control only.

前膜总吸收由逐层结果求和，独立校验应查看两面的净能流残差。
测试用微弱消光极限的正弦驻波分别核对各小段热源、节点总和及关于出射面的
一阶矩。边界能流残差可能大于极小吸收本身。

### Held spectra and interacting errors / 留出光谱与误差交互

```sh
python -I -m os_photonics --python-example plate_residual | python -I -m os_photonics.plate_residual
```

Use plate_residual.solve with a finite plate, a UTF-8 holdout_csv string
and metadata for spectra.read_spectrum with hard absolute errors. Supply
material_id and thickness_nm for both faces' layers. Two sourced indices
maps provide alternative film constants. Each CSV row centers a rectangular
response of full widths width_nm and width_deg, uniform per nm and degree.
Use two [wavelength,angle] midpoint counts in grids. Unpolarized rows
average s and p powers. Do not fit to the holdout. Save the full request
with study.record to retain the original CSV text.

Each measured channel receives eight predictions. The baseline uses zero
coherence, the first grid and first material set. Effects are signed changes
from switching each factor and inclusion-exclusion interaction terms.
For example, subtract both single changes from the joint change to obtain
the two-factor interaction. Adding all seven terms to baseline recovers
the final prediction. residual_range subtracts the observed interval from
that prediction. These are scenario contrasts. They do not establish the
cause of disagreement or bound the remaining quadrature error.

两面膜层按材料编号与厚度输入，两组有来源的材料表对应相同几何。
留出 CSV 采用 spectra 的绝对误差列，按中心波长和外角的全宽矩形响应积分，
非偏振取 s、p 等权。将相干度从零换为指定值、加密谱角网格、替换材料，
逐项列出相对基准的变化及全部交互差。测量误差单列，残差为末项预测减观测。
这只量化给定方案的差异，不能确定偏差原因或证明网格已收敛。运行
python -BI tests/plate_residual.py 核对独立相干递推和更换留出值后的盲算。
合成示例单独加密改变反射率约 0.00000128，相干与加密交互却有 0.05804。

For an independent two-dimensional line scan, add response with source,
kind (synthetic, measured or fitted), matching instrument and text.
Use CSV header wavelength_bin,angle_bin,weight. Number equal-width bins
from zero in ascending wavelength and angle over the same full widths.
Include each pair exactly once, including zero response. Nonnegative
integrated weights are normalized together. One response translates with
every center. A zero width allows only one bin. No independent wavelength
and angle factorization is assumed.

grids now counts midpoint samples **per bin**. The uniform and calibrated
predictions share evaluations at identical points, sent in batches of at
most batch_size (default 128). The fourth factor response gives sixteen
predictions and fifteen contrasts. Neither scan uncertainty nor truncation
outside the declared widths is included.

独立谱角响应 CSV 按等宽二维格给积分权重，编号从零递增，缺格拒绝。
全部工况平移同一线型。每格按 grids 细分，均匀响应与标定响应复用求解。
运行上述测试，合成斜向权重 7、0、2、1 的独立递推 T=0.74140026，
单独替换响应改变 0.00003905，与相干交互改变 −0.06840。
测量容差仍单列，未估计响应标定误差和谱外贡献。
