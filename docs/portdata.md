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

## Calibrated crosstalk / 已标定的夹具串扰

```js
const portdata=require('./os_photonics/portdata.cjs');
const o=[0,0],a=[.8,0],b=[.6,0],c=[-.6,0];
const joint={source:'synthetic rotation',wavelength_nm:1000,absolute_error:0,
  channels:['p','q','L','R'],reference_planes_nm:[-10,40,0,30],
  S:[[o,o,a,b],[o,o,c,a],[a,c,o,o],[b,a,o,o]]};
const q={source:'synthetic return',propagation_source:'joint probe calibration',
  wavelength_nm:1000,channels:['p','q'],outward_sign:[-1,1],
  reference_planes_nm:[-10,40],target_planes_nm:[0,30],
  S:[[[.416,0],[.288,0]],[[.288,0],[.584,0]]],absolute_error:.001,
  coupled_fixture:joint};
const result=portdata(q);
console.log(result.status,result.channels,result.S,result.S_error_frobenius_bound);
```

```python
from os_photonics import solve
o,a,b,c = [0,0],[.8,0],[.6,0],[-.6,0]
f = dict(source="synthetic rotation", wavelength_nm=1000, absolute_error=0,
         channels=["p","q","L","R"], reference_planes_nm=[-10,40,0,30],
         S=[[o,o,a,b],[o,o,c,a],[a,c,o,o],[b,a,o,o]])
q = dict(task="portdata", source="synthetic return", propagation_source="joint calibration",
         wavelength_nm=1000, channels=["p","q"], outward_sign=[-1,1],
         reference_planes_nm=[-10,40], target_planes_nm=[0,30],
         S=[[[.416,0],[.288,0]],[[.288,0],[.584,0]]], absolute_error=.001,
         coupled_fixture=f)
r = solve(q)["result"]
if r["status"] == "solved":
    print(r["channels"], r["S"], r["S_error_frobenius_bound"])
else:
    print(r["reason"])
```

If the calibration includes inter-channel leakage, supply one
coupled_fixture at the measurement wavelength instead of fixtures.
Use 1–16 instrument and equally many device modes. Its square S has
all instrument ports first and all device ports second on both axes.
Supply 2n distinct channel labels and plane coordinates in this order.
The first labels must match the measured channels. The second labels
are the returned channels. Both blocks of planes must match the
request. outward_sign still describes coordinate directions, without
any independent propagation correction. Use matched power-wave bases
on each shared interface. Preserve calibration provenance, polarization
directions, phase conventions and uncertainty evidence. A full
calibration is required. Do not replace missing entries with zeros.

Write the joint fixture in block rows [R,G] and [F,L]. For unit
instrument launches, measured M and device S satisfy

    G B = M − R
    A = F + L B
    S A = B

Here B goes out of the device and A into it. The first and last
equations use the multiport solver, with ordinary transpose for the
first solve. The fixture may mix modes, be nonreciprocal and return
waves repeatedly. Inspect fixture_diagnostics and the singular values
of both transmission blocks. Neither a passive whole fixture nor
nonzero diagonal transmissions imply a complete observable mode basis.

Let e be the per-entry measurement radius and d = n times the
fixture per-entry radius. Every block perturbation has Frobenius
norm at most d. If the minimum singular value of either G or F
cannot be distinguished from d within numerical resolution, return
unresolved with null S. Otherwise use

    ΔB = (‖G B − (M−R)‖F + n e + d + d ‖B‖F)/(σmin(G) − d)
    ΔA = d + ‖L‖₂ ΔB + d (‖B‖F + ΔB).

These upper bounds replace ‖b‖F and ‖a‖F in the final device
reconstruction above. The same launch-rank check applies. The
uncertainty estimate assumes complete, synchronous calibration
and excludes missing modes and unmodeled near-field coupling.

The example uses a real rotation U with rows [0.8,−0.6] and [0.6,0.8].
The synthetic device D = diag(0.2,0.8) returns M = Uᵀ D U. Ignoring
cross terms in U and removing two independent 0.8 probes would infer
a false device amplitude 0.288/0.8² = 0.45. The joint model recovers
the diagonal D with a Frobenius error bound of 0.002. In a separate
test both transmission blocks equal the projector onto [1,1]/√2.
The orthogonal projector and a zero-return device then have identical
external responses. Even exact measurements cannot recover that
unseen difference. Run `node tests/portdata.cjs` for both cases and
a separate reflective, complex [circuit](circuit.md) comparison.

存在已标定的串扰时，在单波长请求中用 coupled_fixture 代替 fixtures。
仪器侧与器件侧各有相同数量的模式，每侧 1 至 16 个。矩阵两轴均先列全部
仪器端，再列全部器件端。按此顺序给出 2n 个互异标签和对应坐标。前半标签
必须匹配测量通道，后半标签作为恢复结果的通道。两组坐标须与输入平面和目标
平面相符。outward_sign 描述坐标方向，不再附加传播。相接处功率波基须匹配，
须保留标定来源、偏振方向、相位和误差证据。缺失矩阵项不能直接填零。

联合夹具块矩阵的两行分别为 [R,G] 和 [F,L]，单位仪器激励下由上述三式
恢复器件出射波 B、入射波 A 和器件 S。首式用普通转置，不做复共轭。
模型包含夹具混模、非互易传输和反复回波。夹具整体无源、各对角透射非零
仍不足以保证每个模式都可观测。请检查夹具诊断和双向透射块的奇异值。

e 为测量复数逐项误差半径，d 为夹具逐项半径乘 n。任一透射块的最小奇异值
在数值精度下不能与 d 区分时返回 unresolved 和空 S。否则用上式计算出射
与入射误差界，再沿用独立夹具的入射秩检查和器件误差公式。假设同步标定完整，
未含遗漏模式及未建模近场耦合。

合成旋转矩阵 U 的两行为 [0.8,−0.6] 和 [0.6,0.8]。器件 D = diag(0.2,0.8)
的测量值为 Uᵀ D U。若忽略串扰并按两个透射振幅 0.8 的独立夹具反嵌，
会误报交叉振幅 0.45。联合标定恢复对角 D，Frobenius 误差界约为 0.002。
另一测试将双向透射块均设为同相模式投影，此时反相模式完全反射和零反射
两种器件的外部测量完全相同，即使测量准确也无法恢复差异。测试还用独立
电路级联核对含回波的复数非对称夹具。

## Observable combinations at partial rank / 低秩夹具的可观测组合

```js
const portdata=require('./os_photonics/portdata.cjs');
const z=[0,0],s=Math.SQRT1_2,a=[s,0],b=[0,s],c=[0,-s];
const f={channels:['p','q','L','R'],source:'synthetic quadrature probe',
  wavelength_nm:1000,reference_planes_nm:[0,0,10,10],absolute_error:0,
  S:[[z,z,a,c],[z,z,z,z],[a,z,z,z],[b,z,z,z]]};
const request={channels:['p','q'],source:'synthetic observed return',
  propagation_source:'exact fixture',reference_planes_nm:[0,0],target_planes_nm:[10,10],
  outward_sign:[-1,-1],wavelength_nm:1000,absolute_error:.001,coupled_fixture:f,
  S:[[[.3,.4],z],[z,z]]};
const result=portdata(request);
console.log(result.status,result.S,result.observable);
```

```python
from os_photonics import solve
s = 2**-.5
z,a,b,c = [0,0],[s,0],[0,s],[0,-s]
f = dict(channels=["p","q","L","R"], source="synthetic quadrature probe",
         wavelength_nm=1000, reference_planes_nm=[0,0,10,10], absolute_error=0,
         S=[[z,z,a,c],[z,z,z,z],[a,z,z,z],[b,z,z,z]])
q = dict(task="portdata", channels=["p","q"], source="synthetic return",
         propagation_source="exact fixture", wavelength_nm=1000,
         reference_planes_nm=[0,0], target_planes_nm=[10,10], outward_sign=[-1,-1],
         coupled_fixture=f, absolute_error=.001, S=[[[.3,.4],z],[z,z]])
r = solve(q)["result"]
m = r.get("observable", {})
if m.get("status") == "projected":
    print(m["inputs"], m["outputs"], m["projected_S"], m["absolute_error_bounds"])
```

When a coupled fixture transmission block loses rank, the full result
remains unresolved with S=null. Check observable separately. It addresses
unexcited or undetected modal directions **within a known calibration**.
Keep every entry of the fixture and measurement matrices. Missing data,
unknown fixture paths and uncalibrated ports cannot be replaced by zeros.

Use the notation of the coupled fixture above. For exact calibration,
let Y=M−R. The following witnesses are stored as column vectors.

* Each outputs entry contains a normalized device mode q and instrument
  witness w such that q=G†w. Its row of observed is w†Y=q†B for the
  original unit instrument launches. output_bounds gives the per-entry
  error e‖w‖₁. These measurements can still be useful if an internal
  input basis cannot be determined.
* Collect q as columns of Q and w as columns of W. The hidden return
  changes the incident wave through L(I−QQ†). Its Frobenius norm is
  hidden_feedback_norm. When this vanishes, A=F+LQW†Y is determined.
  Each inputs entry stores a normalized device launch p and instrument
  witness v satisfying p=A v.
* Only when observable.status is projected, the rectangular array
  projected_S has entries q† S p = w† Y v with outputs as rows and
  inputs as columns. In particular the output witness is conjugated.
  Use the reported bases even if their ordering or phases differ
  from the original channels. There is no completion on the orthogonal
  complement. A missing output is not evidence of zero reflected power.

With L=0, hard measurement error e propagates to a complex radius
e‖w‖₁‖v‖₁ per entry. With L nonzero this projection currently requires
exact measurement because the excitation basis can move. Calibration
error in a deficient fixture, a visible consistency failure, empty spans
or unresolved hidden feedback suppress the device projection. The solver
checks return range and redundant launches. These necessary checks do
not establish joint data consistency. Pivoted Gram–Schmidt with two
passes resolves each span above 256 n machine epsilons times the larger
of one and the largest column norm. Numerical rank, feedback and
consistency tests have floating tolerances. Error radii do not cover
roundoff or discarded physical coupling.

In the example p=q=(1,i)/√2 and v=w=(1,0). The inferred scalar is
0.3+0.4i with radius 0.001. Both (0.3+0.4i)pp† and the same device
plus 0.5(I−pp†) give exactly these data. A second test uses
G=F=diag(0.5,0), R=0 and only L₁₂=0.5 nonzero (one-based indices).
With only the first device column populated, [0.4,0] and [0.32,0.4]
both give M₁₁=0.1. The visible return is 0.2, but the device launch
changes from 0.5 to 0.625. No device coefficient is reported.

当联合夹具的传输块缺秩时，顶层仍为 unresolved 且 S 为空。单独检查
observable。此处处理已知完整标定中未激励或未观测的模式方向。缺少矩阵数据、
夹具路径未知和未标定通道不能直接填零。

沿用上节符号，令 Y=M−R。outputs 中的 mode 是归一的器件出射分析模式 q，
witness 为仪器权重列 w，满足 q=G†w。observed 相应行给出各仪器单位激励下
的 w†Y=q†B，逐项误差上界为 e‖w‖₁。把 q 和 w 分别按列组成 Q 和 W。
未观测返回经 L(I−QQ†) 改变入射，其 Frobenius 范数为 hidden_feedback_norm。
该项为零时可恢复 A=F+LQW†Y。inputs 中的 mode 为归一器件入射 p，
witness 为仪器激励 v，满足 p=A v。

仅当 observable.status 为 projected 时，projected_S 才给出各出射模式为行、
入射模式为列的 q† S p = w†Y v。须采用实际返回的模式次序与相位。正交补上
没有补齐矩阵，未观测出射也不能当作反射功率为零。L 为零时复差界为
e‖w‖₁‖v‖₁。L 非零时测量误差可能改变入射基，目前只在测量准确时给器件投影。
若低秩夹具标定有误差、观测不相容、子空间为空或隐藏回波影响入射，则不给
器件投影。返回范围和冗余激励检查仅为必要条件。两遍选主元正交化采用上文
数值阈值，误差半径不含舍入或被数值截断的实际耦合。

示例 p=q=(1,i)/√2，v=w=(1,0)，复振幅 0.3+0.4i，半径 0.001。
给器件叠加正交投影 0.5(I−pp†) 不改变观测。另一反例取
G=F=diag(0.5,0)，R 为零，L 仅第一行第二列为 0.5。器件仅首列非零，
分别取 [0.4,0] 与 [0.32,0.4]，均得 M₁₁=0.1。可见回波相同，均为 0.2，
器件入射却分别为 0.5 和 0.625，因此不报告该器件系数。
