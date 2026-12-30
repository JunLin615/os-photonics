# Reference-plane shifts and de-embedding / 参考面移动与反嵌

```js
const portdata = require('./os_photonics/portdata.cjs');
const moved = portdata({
  wavelength_nm:1000, channels:['left:TE0','right:TE0'],
  source:'synthetic through', propagation_source:'synthetic vacuum',
  reference_planes_nm:[0,1000], target_planes_nm:[-250,1250],
  outward_sign:[-1,1], beta_rad_m:[2e6*Math.PI,2e6*Math.PI],
  S:[[[0,0],[1,0]],[[1,0],[0,0]]]
});
console.log(moved.S[1][0]); // approximately [-1,0]
const restored = portdata({...moved,target_planes_nm:moved.original_planes_nm});
console.log(restored.S[1][0]); // approximately [1,0]
```

Both synthetic vacuum paths add a quarter wave. Run
`node tests/portdata.cjs` to check scattering cascades, inverse shifts,
bounded perturbations, three-channel fits and spectral-table reuse.

两侧合成真空通道各增加四分之一波长。运行上述测试可复核散射级联、逆变换、
有界扰动、三通道拟合和光谱表复用。

## Data and coordinates / 数据与坐标

Use 1–32 distinct channel labels in the [multiport](multiport.md)
orthogonal propagating power-wave basis. S rows are outgoing waves and
columns are incident waves at the same positive vacuum wavelength_nm.
Supply complex [real, imaginary] entries and record the dataset and
propagation model separately in source and propagation_source.
A multiport result supplies channels, source, wavelength_nm and S.
Provide the missing plane locations and propagation parameters explicitly.

For each channel, reference_planes_nm and target_planes_nm give old
and new coordinates along the same physical axis. outward_sign is +1
if increasing coordinate points away from the device and −1 otherwise.
For a straight device with +z to the right use −1 at the left port and
+1 at the right. Retain this sign convention for inverse shifts.
In exp(−iωt) convention, signed added length in metres and one-way
propagation are

    d_i = outward_sign_i (target_i − reference_i) 10⁻⁹
    D_i = exp[(i β_i − α_i / 2) d_i]
    S_new,ij = D_i S_old,ij D_j

Supply beta_rad_m > 0 per channel and optional alpha_power_m_inv ≥ 0
(default zero). The latter attenuates power per metre. Reflections
traverse the same line twice. Negative d removes a known path.
The returned reference_planes_nm denotes the new planes.

按[多端口](multiport.md)约定使用 1 至 32 个互异的正交传播功率波通道，
矩阵行对应出射，列对应入射。真空波长单位 nm，复数为 [实部,虚部]。
source 和 propagation_source 分别记录数据集与传播模型来源。可直接取用
multiport 结果的通道、来源、波长和复矩阵，另行提供参考面及传播参数。

每个通道沿同一物理轴指定原坐标 reference_planes_nm 和目标坐标 target_planes_nm。
坐标增加朝向器件外部时 outward_sign 为 +1，否则为 −1。若 +z 朝右，则左端取 −1、
右端取 +1，逆变换仍沿用原方向。按 exp(−iωt) 约定应用上式。
逐通道提供正传播常数 beta_rad_m 及非负功率衰减系数 alpha_power_m_inv（默认零）。
反射经过同一路径两次，负的附加长度表示反嵌已知路径。输出参考面为新位置。

## Tables / 光谱表

Alternatively pass increasing samples of {wavelength_nm,S} in place
of the single wavelength and matrix. Rows can override propagation
and uncertainty arrays. Shared arrays otherwise apply unchanged across
the table. For a dispersive line supply each row's constants explicitly.
Repeated channel or plane metadata must agree. A two-channel output
table feeds [network](network.md) with kind set to calculated and
wavelengths_nm provided. Keep held-out rows separate and shift them
with the same convention. Recompute any delay compensation for the
new planes. A delay used by network for interpolation is not a physical
reference-plane shift.

也可用按波长递增的 samples 代替单个波长和矩阵。每行包含 wavelength_nm 和 S，
可覆盖传播及误差参数。未覆盖时全表共用同一组值。色散通道应逐点提供常数。
重复的通道与参考面元数据须一致。双通道结果表可传入 [network](network.md)，
补充 kind 为 calculated 以及 wavelengths_nm。留出数据应分开用相同约定变换，
并按新参考面重新确定插值延迟补偿。插值延迟补偿不移动物理参考面。

## Identifiability and errors / 可辨识性与误差

For the matched-path method the paths must be uniform, reciprocal, matched, uncoupled and known.
No phase recovery from intensity, line-parameter inference, fixture
reflection removal, evanescent de-embedding or modal basis rotation is
performed. Check the mode and phase convention independently. Save the
original inputs and calibration. before and after report worst coherent
power gain, passivity, unitarity and reciprocity at tolerance (default
1e−10). Lossless shifts preserve singular values. Removing attenuation
may reveal gain or amplify noise. No passive correction is applied.

amplitude_factors gives |D_i D_j|, the multiplier of complex measurement
error with exact paths. Optional absolute_error is a common absolute
complex-distance bound per entry. Supply nonnegative arrays
extension_error_nm (error in the signed distance difference),
beta_error_rad_m and alpha_error_power_m_inv when available.
Unspecified path errors default to zero. With absolute_error ε present,
absolute_error_bounds uses the conservative per-entry estimate

    |D_i D_j| [ε exp(B) + |S_ij| (exp(B) − 1 + min(2,Φ))]

B and Φ sum the two channels' log-amplitude and phase error bounds.
For example each phase bound is β Δd + Δβ (|d| + Δd). This ignores
floating-point error, unknown calibration bias and unmodeled physics.
Without ε the bounds are null. A large bound cannot establish a small
signal. The solver rejects unresolved propagation scales.

上述方法仅适用于已知、均匀、互易、匹配且不混模的通道。不能从强度恢复相位，不能自动
辨识未知线参数、消除夹具反射、反嵌倏逝波或旋转模式基。须核对模式与相位约定，
保存原始输入和校准。before、after 分别给出最大相干功率增益、无源性、幺正性及
互易性检查，默认容差 1e−10。无损移动保持奇异值，反嵌衰减可能放大噪声或显露
增益，程序不强制修正。

amplitude_factors 是路径精确时复数测量误差的放大倍数。可提供每个元素共用的
复数距离误差上界 absolute_error 及逐通道有符号长度差、传播常数、功率衰减系数
的绝对误差上界。未指定的路径误差按零处理。上式中的 B 和 Φ 分别是两通道对数振幅
与相位误差界之和，包括误差乘积项。未提供测量误差时总界为空。误差界不含浮点
误差、未知校准偏差及未建模物理效应。误差较大时无法据此确认微弱信号。

## Remove calibrated reflecting fixtures / 反嵌已标定的反射夹具

```js
const portdata=require('./os_photonics/portdata.cjs');
const mirror=[[[.6,0],[0,.8]],[[0,.8],[.6,0]]];
const q={wavelength_nm:1000,source:'synthetic probe',propagation_source:'fixture calibration',
  channels:['P'],outward_sign:[-1],reference_planes_nm:[-10],target_planes_nm:[0],
  S:[[[1/7,0]]],absolute_error:.001,fixtures:[{source:'synthetic mirror',channel:'P',
    wavelength_nm:1000,reference_planes_nm:[-10,0],S:mirror,absolute_error:0}]};
const r=portdata(q);
console.log(r.status,r.S,r.S_error_frobenius_bound);
```

```python
from os_photonics import solve
mirror = [[[.6,0],[0,.8]], [[0,.8],[.6,0]]]
fixture = dict(channel="P", source="synthetic mirror", wavelength_nm=1000,
               reference_planes_nm=[-10,0], S=mirror, absolute_error=0)
q = dict(task="portdata", wavelength_nm=1000, source="synthetic probe",
         propagation_source="fixture calibration", channels=["P"], outward_sign=[-1],
         reference_planes_nm=[-10], target_planes_nm=[0],
         S=[[[1/7,0]]], absolute_error=.001, fixtures=[fixture])
r = solve(q)["result"]
print(r["status"], r["S"], r.get("S_error_frobenius_bound"))
```

For an instrument looking into one known fixture per port, supply
fixtures in channel order on a **single** wavelength request. Each
fixture is a calibrated two-port using the same power-wave convention,
with source, channel, wavelength_nm and reference_planes_nm equal to
[instrument position, device position]. S is ordered instrument first
and device second on **both axes**, even at the right end of a bench.
For the right fixture in a left-to-right cascade, reverse both rows
and columns. The full measured matrix remains in external channel order.
Each absolute_error is a mandatory nonnegative hard radius per complex
entry, dimensionless. Give a separate radius on the measured matrix
and on every fixture. Zero means exact data. Record origin, mode
and phase basis, port calibration and its range in the sources.

The fixture matrices already include propagation between the stated
planes. Do not supply matched-line parameters as well. Independent
fixtures can be asymmetric, reflective, lossy or nonreciprocal.
The device can mix ports. The model excludes direct coupling between
fixtures, evanescent overlap, missing modes at the joints and unknown
basis changes. The geometry does not infer the ordering. Use one
calibration per frequency. Check status before reusing S.

Write each fixture as [[r,t′],[t,s]] and let M be the measured matrix.
All external ports launch unit basis waves in turn. Row i of the
device outgoing matrix B and incident matrix A follows from

    Bᵢⱼ = (Mᵢⱼ − rᵢ δᵢⱼ)/t′ᵢ
    Aᵢⱼ = tᵢ δᵢⱼ + sᵢ Bᵢⱼ.

The [multiport](multiport.md) solver fits B = S A including all
returns. For measurement error e and fixture radius dᵢ, the entry
bounds are

    bᵢⱼ = [e + dᵢ(δᵢⱼ + |Bᵢⱼ|)]/(|t′ᵢ| − dᵢ)
    aᵢⱼ = dᵢ δᵢⱼ + |sᵢ| bᵢⱼ + dᵢ(|Bᵢⱼ| + bᵢⱼ).

If either fixture transmission may vanish or σmin(A) is unresolved
against ‖a‖F, return unresolved and null S. Otherwise the returned
S_error_frobenius_bound is

    (‖B − S A‖F + ‖b‖F + ‖S‖₂ ‖a‖F)/(σmin(A) − ‖a‖F).

This follows by multiplying the device error on the right by the
perturbed launch matrix. It also bounds outgoing amplitude error for
a unit incident norm. This is an outer estimate without directed
rounding, frequency drift or model error. The after diagnostics describe
the nominal device, with no passivity correction. A large condition
number or a small minimum singular value can limit practical reuse.

In this synthetic mirror example geometric summation gives instrument
reflection 0.6 − 0.64D/(1−0.6D) for device reflection D. The observed
1/7 implies D=0.5, so the nominal reflected power fraction changes from
1/49 at the instrument to 1/4 at the device. The amplitude error bound
is approximately 0.001423. Run `node tests/portdata.cjs` for this
check, an independent asymmetric two-probe cascade and blocked cases.

给每个外部通道单独标定一个双端口夹具时，可在单波长请求中按通道顺序提供
fixtures。每个夹具声明来源、通道、真空波长、两参考面坐标和复数矩阵。
本地坐标和矩阵的行、列均按仪器端在前、器件端在后排序。若从左到右级联，
右侧夹具通常需要同时反转行和列。整机观测矩阵保持外部通道顺序。测量矩阵及
每个夹具都须显式提供无量纲 absolute_error，表示每个复元素的绝对误差硬界，
零表示准确。来源中记录模式、相位基准和标定条件。

夹具矩阵已经包含传播，不再叠加匹配引线参数。夹具可有反射、损耗、方向不对称
或非互易性，器件可混合端口。夹具之间无直接串扰，接口不包含倏逝场重叠、
遗漏模式或未知换基。各频率须分别给出标定，复用结果前检查 status。

按上式从测量矩阵 M 恢复器件出射矩阵 B 与入射矩阵 A，再以多端口求解器拟合
B = S A，自然包含往返反射。若任一方向的夹具透射可能为零，或最小入射奇异值
不能与误差区分，则返回 unresolved 与空 S。否则给出 S 的 Frobenius 误差上界，
也可界定单位范数输入的出射振幅误差。未含定向舍入、频漂和模型偏差。after
只描述标称器件，未强制无源性。

合成反射夹具下，器件反射振幅 D 在仪器端呈现为 0.6 − 0.64D/(1−0.6D)。
读到 1/7 时恢复 D=0.5，标称功率反射率从仪器端 1/49 变为器件端 1/4。
本例振幅误差界约为 0.001423。测试还以不同非对称夹具的独立级联检验方向
约定、测量与标定联合扰动及无法辨识的情况。
