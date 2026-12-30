# Paired multiport circuits / 多端口配对消元

```js
const circuit = require('./os_photonics/circuit.cjs');
const z=[0,0],o=[1,0],S=[[z,o],[o,z]];
const input={wavelength_nm:1000,components:[
  {source:'synthetic A',channels:['L','a'],reference_planes_nm:[0,1],S},
  {source:'synthetic B',channels:['b','R'],reference_planes_nm:[2,3],S}],
  links:[{source:'ideal splice',channels:['a','b'],through:o}]};
const result=circuit(input);
console.log([result.channels,result.S,result.condition_inf,result.balance_error_W_m]);
```

This synthetic ideal splice leaves an external through connection and
zero power residual. Run `node tests/circuit.cjs` to compare a two-link
circuit with [ports](ports.md), a self-connected four-port coupler
with [ring](ring.md) at critical coupling and off resonance, and a
terminated junction with three exposed ports.

此合成理想接续的外部响应为直通，功率残差为零。测试用双端口级联复核两条连接，
用环形谐振器复核临界耦合和失谐时的四端口自连接，另检查带终端的三外端口结点。

## Exchange / 交换约定

Use one vacuum wavelength in nm, exp(−iωt) and the [multiport](multiport.md)
power-wave convention. Each component supplies source, globally unique ordered
channel names, reference_planes_nm and a square complex S with outgoing rows,
incident columns. All waves are [real, imaginary] in √(W/m). Each port has
a matched incoming/outgoing modal basis. Keep measured, calculated and fitted
origins, local axes, mode phases and calibration in the source records.
If supplied on a component or link, wavelength_nm must agree with the request.

统一真空波长（nm）、exp(−iωt) 和每单位长度功率波。组件提供来源、全局唯一
的有序通道名、参考面坐标和行出列入的复数方阵 S。复振幅为 [实部,虚部]，
单位 √(W/m)。每个端口的入射与出射基须配对。保留实测、计算或拟合来源，
局部坐标轴、模式相位和校准记录。组件或连接自带的波长必须与请求一致。

Each link pairs two distinct unused labels, including pairs within one
component. Its passive complex through coefficient (or through_table below) transfers waves between
the two stated planes in **both** directions, including attenuation and
phase. No distance or mode conversion is inferred from coordinates.
Use explicit scattering components for reflections, nonreciprocal links
or mode conversion. At most 64 total channels and 1–32 external channels
are supported. Unpaired channels remain external in component and local
channel order. Use incident in that order or supply incident_coherence below.
Omitting both drives the first external channel with a unit wave. The original request carries the component matrices.

每条连接将两个互异且未使用的通道配对，可在同一器件内部。被动复透射系数
through 对两个方向相同，包含两参考面之间的衰减和相位。坐标本身不决定
传播或模式转换。反射、非互易和模式转换需显式建成散射组件。总通道最多
64，外部通道 1–32。未配对端口按组件及局部通道顺序保留。incident 依此
排列，亦可改用下文的 incident_coherence。两者均省略时默认从第一个外部通道单位激励。原始矩阵保存在输入请求中。

## Feedback and power / 反馈与功率

Let T be the block diagonal component matrix and P the internal link map
from outgoing to incoming waves. With external E and internal I indices,

    A = I − P T_II
    A X = P T_IE
    S = T_EE + T_EI X

Partial pivoting solves all external columns and the inverse together.
condition_inf = ‖A‖∞ ‖A⁻¹‖∞ and inverse_gain_inf = ‖A⁻¹‖∞ use maximum
absolute row sums. A near-resonant scalar multiple of identity has condition
one despite large inverse gain. With n internal channels the heuristic
floor is 64 n ε (1 + ‖P T_I,:‖∞). A pivot at or below this floor or
an inverse gain times the floor ≥ 1 gives unresolved with null S. This
conservative choice includes singular dark loops with nonunique internal
fields. A solved linear system does not certify temporal stability.

取块对角器件矩阵 T，P 将内部出射波送回入射端。按上式使用列主元消元，
同时求解所有外部激励列和逆矩阵。无穷范数采用绝对行和最大值。接近谐振时
若 A 为单位阵的标量倍数，条件数仍为 1，需查看逆增益。主元过小或逆增益
乘启发式阈值达到 1 时保守返回 unresolved 和空 S，包括内部场不唯一的暗模。
稳态求解不代表动态稳定。

Recomputed link errors use the largest absolute wave mismatch per basis
excitation and for the incident vector. relative_residual divides by the
sum of the largest internal and returned incident magnitudes. Internal
powers are directional, so summing circulating waves overcounts throughput.
Component deficits are incident minus outgoing power and may include
unmodeled channels or gain. Link losses are (1−|through|²) times the
power leaving both attached ports. balance_error_W_m subtracts both
from the external power deficit. Passivity, reciprocity and unitarity
diagnostics apply to the external S only.

重算每个外部基激励与指定激励的连接振幅最大失配，相对残差按内部入射及返回
振幅最大值之和归一。内部功率按方向记录，循环功率不能累加成总通量。
组件功率差可能包含遗漏通道或增益。连接损耗按两端出射功率乘透射功率亏损
计算。能量残差为外部功率差减各组件功率差和连接损耗。无源、互易及酉性
诊断仅针对外部 S。

## Reuse local power responses / 复用各处的功率响应

```python
from os_photonics import solve
from math import sqrt
z, o = [0, 0], [1, 0]
t, c = [sqrt(.5), 0], [0, sqrt(.5)]
q = dict(task="circuit", wavelength_nm=1000, power_operators=True,
    components=[
        dict(source="synthetic hybrid", channels=["x","y","a","b"],
             reference_planes_nm=[0]*4, S=[[z,z,t,c],[z,z,c,t],[t,c,z,z],[c,t,z,z]]),
        dict(source="load A", channels=["A"], reference_planes_nm=[1], S=[[z]]),
        dict(source="load B", channels=["B"], reference_planes_nm=[1], S=[[z]])],
    links=[dict(source="half power", channels=["a","A"], through=t),
           dict(source="ideal", channels=["b","B"], through=o)])
result = solve(q)["result"]
ops = result["power_operators"]

def power(matrix, a):
    return sum(a[i].conjugate()*complex(*z)*a[j]
               for i, row in enumerate(matrix) for j, z in enumerate(row)).real

for sign in [-1, 1]:
    a = [sqrt(.5), sign*1j*sqrt(.5)]
    print([power(m, a) for m in ops["component_deficits"]],
          [power(m, a) for m in ops["link_losses"]])
```

Set power_operators to true to export dimensionless Hermitian matrices
for a solved circuit. The rows and columns follow the external channels
at their stated reference planes. Both indices refer to **incident**
waves. With column vector a in √(W/m), a†Ma gives W/m. For a stationary
ensemble with known covariance C = ⟨aa†⟩ use trace(MC). The real diagonal
alone suffices only for mutually incoherent inputs or vanishing cross
terms. Keep the same wavelength, geometry, component matrices, links
and phase basis for reuse. No frequency interpolation is implied.

For each component, let F and G map external drives to its incident and
outgoing waves, including feedback. Its component_deficits matrix is
F†F − G†G. Each link_losses matrix uses G for its two attached outgoing
waves and equals (1−|through|²)G†G. Lists preserve input order.
external_deficit equals I−S†S up to rounding. balance_error_inf is the
maximum absolute row sum of the difference between external_deficit
and the sum of all local operators. Inspect inverse gain and residuals
before using small differences of large circulating powers. No local
passivity or thermalization is inferred. Unresolved circuits do not
export these matrices.

The synthetic hybrid sends (x+i y)/√2 into the first arm and
(i x+y)/√2 into the second. For y=−i x the first arm receives 1 W/m,
split equally between the link and load A. For y=i x only load B
receives 1 W/m. External S is zero in both cases. Treating equal input
powers as incoherent would predict 0.25 W/m each at load A and its
link and 0.5 W/m at load B for both phases.

已求解电路可设 power_operators 为真，导出无量纲厄米矩阵。行列均按外部
入射通道及原参考面排列。复列向量 a 的单位为 √(W/m)，二次型 a†Ma 给出
W/m。已知平稳输入二阶矩 C = ⟨aa†⟩ 时平均功率为 trace(MC)。只保留对角元
要求输入互不相干或交叉项抵消。复用时须保持波长、几何、组件、连接和
相位基准不变。

含反馈的外部激励到器件入、出射振幅映射分别记为 F、G，按输入顺序导出
组件功率差 F†F − G†G 与连接损耗 (1−|through|²)G†G，后者取连接两端
出射振幅。external_deficit 对应 I−S†S。balance_error_inf 检查外部功率差
矩阵与全部局部矩阵之和的最大绝对行和误差。强循环时须同时检查逆增益和
残差，避免误读大数相减。未判定局部无源性，也未把功率差视为发热。
未解出的电路不导出矩阵。

合成正交混合器将 (x+i y)/√2 和 (i x+y)/√2 分别送入两臂。y=−i x 时第一臂
获得 1 W/m，连接和负载 A 各占一半。y=i x 时仅负载 B 获得 1 W/m。
两次外部 S 均为零。若只按非相干输入计算，则两次都会得到负载 A 和其
连接各 0.25 W/m、负载 B 为 0.5 W/m。

## Measured mutual coherence / 已知互相干矩阵与功率区间

Continue the synthetic hybrid example above with this Python fragment.
The phase switches between y=i x for 80% and y=−i x for 20% of the
integration time with equal incident powers of 0.5 W/m per port.
This gives C_xy=−0.30i W/m. Load B receives 1 or 0 W/m respectively.
Its mean is 0.80 W/m. Swapping the dwell times changes it to 0.20 W/m.

接上节 Python 合成例。两端各输入 0.5 W/m，相位在 y=i x 和 y=−i x 间切换，
分别占积分时间的 80% 和 20%，故 C_xy=−0.30i W/m。负载 B 在两种状态下分别
获得 1 和 0 W/m，平均 0.80 W/m。对调驻留时间则为 0.20 W/m。

```python
for error in [0.01, 0.10]:
    q["incident_coherence"] = dict(
        kind="synthetic", source="80/20 quadrature mixture, exact powers",
        wavelength_nm=1000, channels=["x", "y"], reference_planes_nm=[0, 0],
        C_W_m=[[[.5, 0], [0, -.3]], [[0, .3], [.5, 0]]],
        absolute_error_W_m=[[0, error], [error, 0]])
    r = solve(q)["result"]
    assert r["status"] == "solved"
    b = r["ensemble"]["component_deficits"][2]
    print(b, b["range_W_m"][1] <= .85)
```

For this ideal matched load P_B = 0.5 − Im C_xy in W/m. With an illustrative
limit of 0.85 W/m the narrow range [0.79,0.81] meets it. The wider range
[0.70,0.90] leaves the decision open. Endpoints in this example are
realizable by changing the mixture. No measured device is implied.

For a single fixed frequency use incident_coherence **instead of** incident.
Supply source, kind (synthetic, calculated or measured) and the same
wavelength_nm, external channels and reference_planes_nm in exactly the
output order. Record the mode and phase calibration, acquisition conditions
and error model in source. C_W_m is the uncentered second moment
Cᵢⱼ = ⟨aᵢ aⱼ*⟩ in W/m including any coherent mean. Give a real symmetric
nonnegative matrix absolute_error_W_m of hard entrywise complex-distance
bounds in W/m. Use zero for an exact entry. A standard deviation alone
does not establish such a bound.

The nominal matrix must be Hermitian with nonnegative diagonal and
zero rows at zero power. A pivoted Schur complement test on the
normalized correlation matrix checks positive semidefiniteness with
tolerance 64 n times machine epsilon. numerical_rank uses this scale.
Even loose errors cannot rescue an invalid nominal input. For example
three unit powers with every pair correlation −0.75 pass pairwise checks
but have an eigenvalue −0.5. There is no matrix repair or inverse fit.

On success ensemble retains evidence and reports incident total, outgoing
per external channel, component_deficits and link_losses in request order,
external_deficit and nominal balance_error_W_m. There is no single vector
of internal amplitudes. Check status before reading powers. For a singular
loop only evidence and coherence diagnostics remain in ensemble.
The nominal value_W_m uses trace(MC). For range_W_m, restrict diagonal
powers to nonnegative intervals. Each distinct pair contributes twice
Re(Mᵢⱼ Cⱼᵢ). Bound this real part by projecting its error disk and
intersecting with ±|Mᵢⱼ|√(Pᵢ,max Pⱼ,max). Sum these enclosures. They ignore
joint correlations across pairs and may be unattainable or extend below
zero. No directed rounding, circuit parameter error or spectral drift is
included. The example interprets a deficit as received power only for its
explicit matched terminations.

对于上述理想匹配负载，P_B = 0.5 − Im C_xy，单位 W/m。若示例限值取 0.85 W/m，
区间 [0.79,0.81] 满足要求，而 [0.70,0.90] 无法判定。此例区间端点可由改变
驻留时间实现。数据全部为合成。

单频下用 incident_coherence 替代 incident，两者互斥。给出来源 source、类型
kind（synthetic、calculated 或 measured）、波长及严格对应的外部通道顺序和
参考面。在来源中说明模态、相位标定、采集条件及误差依据。C_W_m 为含相干
均值的未中心化二阶矩 Cᵢⱼ = ⟨aᵢ aⱼ*⟩。absolute_error_W_m 为实对称非负矩阵，
每项表示复差的硬上界，准确项填零，二者单位均为 W/m。标准差不能直接作为硬界。

标称矩阵必须厄米，功率非负，零功率通道的整行须为零。归一化相关矩阵经选主元
舒尔补检查半正定性，容差为通道数乘 64 倍机器精度，数值秩也按此尺度判定。
即使误差宽也不接受非物理标称值。例如三通道单位功率、两两相关均为 −0.75，
逐对可行但整体存在特征值 −0.5。计算不修正矩阵或反演输入。

先检查 status。成功时 ensemble 保留 evidence，并报告输入总功率、各外部出射功率、
各组件功率差、连接损耗、外部总功率差和标称守恒残差，无唯一内部复振幅。
奇异反馈时仅保留输入证据和互相干诊断。标称值取 trace(MC)。区间对角项限制
功率非负，非对角项按复差圆盘投影，并以两通道最大功率几何平均乘矩阵元素模值
限制实部，计入共轭项后求和。忽略不同通道对的联合约束，外界可能不可达或延伸
到负数。未含定向舍入、电路参数误差和光谱漂移。此处只有明确的匹配终端才按
接收功率解释其功率差。

## Two inputs with power monitors / 两输入与功率监测

Use incident_coherence with exactly two external channels. Its C_W_m
and absolute_error_W_m describe **prior** evidence. To leave the cross
moment unknown, set its nominal value to zero and its error radius to
at least the geometric mean of the two upper power bounds. The diagonal
powers themselves can have hard errors. All measurements must describe
the same stationary ensemble and circuit. This example has four
simultaneous matched loads numbered 1–4 after the analyzer at index 0.

仅用于两个外部通道。incident_coherence 中的 C_W_m 和 absolute_error_W_m
给出监测前的先验。互相干量未知时标称值填零，半径至少为两路功率上限的
几何平均。对角功率也可有硬误差。各次读数须对应同一平稳输入与同一电路。
本合成示例中分析器索引为 0，四个同时接收的匹配负载索引为 1 到 4。

```python
from os_photonics import solve
z, h = [0, 0], [.5, 0]
v = [h, [-.5, 0], [0, .5], [0, -.5]]
analyzer = dict(source="synthetic four-arm analyzer", channels=list("xyabcd"),
    reference_planes_nm=[0]*6, S=[[z,z,h,h,h,h], [z,z,*v]] +
    [[h,a,z,z,z,z] for a in v])
loads = [dict(source="matched load "+s, channels=[s],
              reference_planes_nm=[1], S=[[z]]) for s in "ABCD"]
links = [dict(source="ideal lead", channels=[s,s.upper()],
              through=[1,0]) for s in "abcd"]
prior = dict(kind="synthetic", source="two inputs at 0.45 ± 0.05 W/m",
    wavelength_nm=1000, channels=["x","y"], reference_planes_nm=[0,0],
    C_W_m=[[[.45,0],z],[z,[.45,0]]], absolute_error_W_m=[[.05,.5],[.5,.05]])
for band in [[.45,.45], [.40,.46]]:
    prior["monitors"] = [dict(source="synthetic load A", saturated=False,
        quantity="component_deficits", index=1, range_W_m=band)]
    r = solve(dict(task="circuit", wavelength_nm=1000, components=[analyzer,*loads],
                   links=links, incident_coherence=prior))["result"]
    assert r["status"] == "solved"
    post = r["ensemble"]["conditioned"]
    assert post["status"] == "outer_only"
    print(post["component_deficits"][3]["range_W_m"])
```

Use 1–8 sourced monitors with explicit saturated=false. Use zero-based
index within outgoing, component_deficits or link_losses. A component
deficit is comparable to an instrument reading only with independent
evidence for the same observable. Gain can give signed deficits.
Confirm the circuit solved and check ensemble.conditioned.status
separately. Saturation or unknown clipping gives unresolved. Crossed
bounds or a nonzero reading on an identically zero operator signal
inconsistent_or_numerical_failure. Discard those ranges. outer_only
neither proves joint feasibility nor promises attainable endpoints.
The original ensemble values and ranges remain prior predictions.
In particular a nominal input need not fit the monitors.

Let P,Q be incident powers and Z=C₀₁. A Hermitian operator M gives
aP+bQ+d Re Z+e Im Z with a,b its diagonal and d+ie=2M₀₁. To bound
either sign of the target, subtract a real weighted sum of monitor
operators. Add back the monitor upper endpoint for positive weights,
lower endpoint for negative weights, multiplied by the respective
weights. For the residual take the smaller of two upper bounds.

1. Use the diagonal intervals and the given disk for Z independently.
2. Keep positive semidefiniteness |Z|² ≤ PQ and drop the disk. Maximize
   aP+bQ+hypot(d,e)√(PQ) over the diagonal rectangle. Homogeneity
   permits a maximum on its boundary, including the origin when
   allowed. Each edge is quadratic in one square root.

Each positive or negative certificate gives upper_W_m for that sign
and weights in monitor order. Two bounded coordinate sweeps seek
tighter certificates. Even a suboptimal multiplier gives a bound in
exact arithmetic. The small floating margin is heuristic. Device error
and measurement biases outside the specified intervals are excluded.

For the example, the powers are |x±y|²/4 and |x±i y|²/4 averaged over
the input. With total t=P+Q in [0.8,1] and first reading 0.45, Re Z is
0.9−t/2. Thus |Im Z|² ≤ (t/2)²−(0.9−t/2)² = 0.9t−0.81. The extreme
third powers t/4 ± √(0.9t−0.81)/2 occur at t=1 and equal 0.10 and
0.40 W/m. Both are achieved by x=1/√2, y=(0.8±0.6i)x. Widening the
first reading to [0.40,0.46] raises the upper limit to 0.45 W/m.
An illustrative 0.42 W/m limit can then no longer be confirmed.

monitors 给出 1 到 8 个含来源和硬区间的读数。须明确 saturated=false，
index 为 outgoing、component_deficits 或 link_losses 中从零起算的下标。
组件功率差可因增益为负，须独立证明测量量与之相同。先检查电路已求解，
再看 ensemble.conditioned.status。饱和或未知饱和状态返回 unresolved。
上下界交叉或恒零算子对应非零读数时返回 inconsistent_or_numerical_failure，
此时不可采用区间。outer_only 仅表示外界，不保证联合可行或端点可达。
原 ensemble 数据仍为先验预测，标称输入未必符合监测读数。

用 P、Q 表示输入功率，Z=C₀₁。目标正负两个方向分别减去监测算子的实加权和，
再按权重符号乘相应区间端点补回。剩余响应取两种上界的较小值。一种保留给定
复圆盘和对角区间，另一种仅保留对角区间与半正定条件 |Z|² ≤ PQ。后者利用
齐次性在功率矩形四条边上求一元平方根变量的二次函数最大值。positive 和
negative 分别记录对应符号的上界与按监测顺序排列的系数。两轮有限坐标搜索
未必最优。浮点余量为经验值，未包含器件误差与区间外的测量偏差。

合成例取总功率 t=P+Q。首臂读数 0.45 W/m 时，Re Z=0.9−t/2，
于是 (Im Z)² ≤ 0.9t−0.81。第三臂极值在 t=1 取得，范围为
[0.10,0.40] W/m，两端点可由上述相干输入独立复现。首臂读数范围扩大
到 [0.40,0.46] 时，上界升到 0.45 W/m，无法再确认低于示例限值 0.42 W/m。

## Spectral links in feedback / 反馈中的频谱连接表

```python
from os_photonics import solve
from math import cos, sin, pi
z, t, c = [0,0], [.8,0], [0,.6]
bus = dict(source="synthetic bus", channels=["L","a","R","b"],
           reference_planes_nm=[0]*4,
           S=[[z,z,t,c],[z,z,c,t],[t,c,z,z],[c,t,z,z]])
def sample(f):
    p = 2*pi*(f-300)
    return dict(wavelength_nm=299792.458/f, through=[.8*cos(p),.8*sin(p)],
                absolute_error=0)
for delta in [.5,.05,.01]:
    table = dict(kind="synthetic", bound_source="analytic 1 ps delay",
                 curvature_per_THz2=.8*(2*pi)**2,
                 samples=[sample(300+delta), sample(300-delta)])
    link = dict(source="synthetic round trip", channels=["a","b"], through_table=table)
    r = solve(dict(task="circuit", wavelength_nm=299792.458/300,
                   components=[bus], links=[link]))["result"]
    print(r["S"][1][0], r["link_uncertainty"])
```

A matched reciprocal scalar link can replace through by through_table.
Query one vacuum wavelength per solve and supply all components at
that wavelength. A table holds 2–4096 samples in strictly increasing
vacuum wavelength_nm with complex through and absolute_error, a hard
dimensionless complex-distance radius at each node. Keep mode identity,
direction pairing, geometry and phase planes fixed. Supply kind
(synthetic, measured, fitted or calculated), the link source and
bound_source documenting the curvature evidence. No extrapolation.
The returned links retain input samples and add through and interpolation
details. Reuse the **original** input links for another query.

Interpolate the complex amplitude linearly in ordinary frequency
f = 299792.458 / wavelength_nm in THz. This convex blend of passive
samples remains passive, but can create apparent loss. Each table
requires a nonnegative curvature_per_THz2 K bounding |d²through/df²|
on every interval. Do not infer K from endpoint phases alone. The
complex error radius combines linearly blended node errors with
K |f−f₀| |f−f₁| / 2 from the linear interpolation remainder.
An exact node has no interpolation term. Indices and weight_right
refer to the supplied wavelength order. Source uncertainty in a fitted
transfer must already be covered by these bounds.

For the nominal internal solution above, let b and b′ be nominal and
true internal **outgoing** waves for a unit external basis drive.
D is diagonal with each link radius repeated for its two directions.
The correction to the incident wave is A⁻¹ ΔP b′, where ΔP swaps the
paired outputs with coefficients bounded by D. Consequently

    g = ‖T_II A⁻¹ D‖∞
    ‖b′‖∞ ≤ ‖b‖∞ / (1−g)                          if g < 1
    |ΔS_ij| ≤ ‖(T_EI A⁻¹ D)_i,:‖₁ ‖b_j‖∞ / (1−g)

Here b_j denotes the full internal outgoing vector for external column
j. link_uncertainty reports feedback_factor g and entry_bounds in S
order. The Frobenius norm of these bounds limits external amplitude
error for unit incident norm. Adding it to the nominal largest singular
value and squaring gives power_gain_upper. passivity_bound_met is a
sufficient check at the queried frequency. False is inconclusive.
If g approaches or exceeds one the error test returns unresolved even
when the nominal circuit is solved. No bound on continuous-band passivity,
temporal stability or component errors follows. Arithmetic
uses ordinary floating point. All existing incident and ensemble results
are nominal. Monitor conditioning with nonzero spectral link error is
rejected because it assumes fixed operators.

For the independent synthetic check the bus real through coefficient
is 0.8. With round-trip amplitude z = 0.8 exp(i 2π(f−300)) the sum of
direct and circulating paths is (0.8−z)/(1−0.8z). At 300 THz the
exact external transmission vanishes. The ±0.5 THz endpoints hide
a full turn. Interpolation gives amplitude 0.97561 and g ≈ 1.93.
At ±0.05 THz the predicted amplitude is 0.100057 and the entry bound
is 0.100957. At ±0.01 THz the bound falls to 0.004372 or less.
Tests also compare the unsampled frequencies 300.017 and 299.971 THz.

匹配互易的标量连接可用 through_table 替代 through。一次求解一个真空波长，
器件矩阵须对应此次波长。表内 2 至 4096 个样本按真空波长 nm 严格递增，
含复振幅 through 和无量纲复差硬界 absolute_error。保持模式、双向配对、几何
和相位参考面一致，记录来源、类型 kind 与曲率依据 bound_source。禁止外推。
输出连接保留原表并增加插值细节。下一次查询请使用原始输入。

按普通频率 THz 线性混合复振幅，名义无源性保持但可能产生表观损耗。
curvature_per_THz2 须独立给出全表复振幅对频率二阶导数模的上界 K。
仅凭端点相位无法确定 K。复差半径为两端误差的线性混合加
K |f−f₀| |f−f₁| / 2。精确节点只有节点误差。索引和右端权重按输入波长顺序。

按上式对每个外部单位激励求内部出射波 b_j，D 将各连接误差半径按两个方向
重复排列。反馈因子 g 小于 1 时给出各外部 S 元素误差界及其 Frobenius 范数，
再由标称最大奇异值计算功率增益上界。passivity_bound_met 为真仅说明查询点
满足充分条件，为假无法判定。g 接近或达到 1 时，名义电路即使求解成功，
误差仍可为 unresolved。未验证连续频带无源性、时域稳定性或组件误差。采用普通浮点运算。激励和统计功率仍按标称值计算；连接表误差非零时
不接受假设算子固定的监测约束。

合成环路直通系数为 0.8，往返振幅 z 对应 1 ps 延迟。独立求和得外部透射
(0.8−z)/(1−0.8z)，在 300 THz 应为零。相距 ±0.5 THz 的端点隐藏一整圈，
插值得 0.97561，g 约为 1.93。改为 ±0.05 THz 后振幅为 0.100057，
单项误差上界为 0.100957。改为 ±0.01 THz 后上界小于 0.004372。
测试还用 300.017 和 299.971 THz 两个未入表频点复核。

## Circulating power under link uncertainty / 连接误差与循环功率

A low external transmission can coexist with large internal power.
Run the installed example below without adding its query frequency
to either table. It compares the returned interval to an independent
geometric sum. The 2.5 W/m limit is illustrative.

外部透射低时，回路内仍可能有较大功率。安装后运行下例，查询频率未列入
任一张表。示例用几何级数求和独立核对区间。2.5 W/m 仅为演示限值。

```python
from math import cos, sin, pi
from os_photonics import solve
z, t, c = [0,0], [.8,0], [0,.6]
bus = dict(source="synthetic lossless bus", channels=["L","a","R","b"],
           reference_planes_nm=[0]*4,
           S=[[z,z,t,c],[z,z,c,t],[t,c,z,z],[c,t,z,z]])
def node(offset):
    return dict(wavelength_nm=299792.458/(300+offset), absolute_error=0,
                through=[.8*cos(2*pi*offset),.8*sin(2*pi*offset)])
for step in [.05, .01]:
    link = dict(source="synthetic delay", channels=["a","b"],
        through_table=dict(kind="synthetic", bound_source="analytic 1 ps",
            curvature_per_THz2=.8*(2*pi)**2, samples=[node(step),node(-step)]))
    r = solve(dict(task="circuit", wavelength_nm=299792.458/300,
                   components=[bus], links=[link]))["result"]
    assert r["status"] == "solved"
    u = r["link_uncertainty"]
    assert u["status"] == "bounded"
    p = u["power_ranges"]
    lo, hi = p["internal"][1]["outgoing_W_m"]
    assert lo <= (.6/(1-.8*.8))**2 <= hi
    print(r["internal"][1]["outgoing_W_m"], [lo,hi], p["link_losses_W_m"][0])
```

For 1 W/m input the outgoing wave at b is 0.6i/(1−0.8z), where z is
the round-trip transfer. At 300 THz, z=0.8, so b carries 25/9 W/m,
16/9 W/m returns at a and the link loses 1 W/m. External transmission
vanishes. With ±0.05 THz spacing the nominal circulation is 2.351 W/m,
but the interval is approximately [1.9562,2.7818] W/m. This cannot
settle the 2.5 W/m decision. At ±0.01 THz, [2.7391,2.7778] W/m
establishes an exceedance under the supplied bounds. Tests repeat at
300.017 and 299.971 THz, reverse the drive and check two uncertain links
in a separate reflecting cascade.

Read link_uncertainty.power_ranges only after a solved circuit and
bounded link status. internal follows internal_channels order.
incident_W_m denotes the wave entering a component after crossing the
link. outgoing_W_m leaves that component before the crossing. Each
pair is [lower,upper]. link_losses_W_m follows link order and includes
both directions once. The top-level internal powers, when present,
remain nominal. For mode ensemble, the ranges apply to **mean** powers
including the stated input coherence errors. Assume one fixed uncertain
circuit during integration. No instantaneous peak or temperature bound
follows.

For coherent mode take ordinary magnitudes. For ensemble mode take RMS
amplitudes using the nominal basis responses and prior moment bounds.
Write [lᵢ,hᵢ] for these amplitude intervals. With B=|T_II A⁻¹|D
(entrywise magnitude), an upper envelope u for the true outgoing
amplitudes bounds the perturbation by δᵢ = Σⱼ Bᵢⱼ u_mate(j).
The mate permutation matters because the link carries each outgoing
wave to its opposite end. Start with max(h)/(1−g) and repeat
uᵢ ← min(uᵢ,hᵢ+δᵢ) sixteen times. The triangle inequality preserves
the enclosure after each step. Recompute δ and square the interval
[max(0,lᵢ−δᵢ),uᵢ]. The incoming power follows by multiplying the mate's
outgoing range by [max(0,|z|−r)²,(|z|+r)²] for link radius r. Bound
the signed power deficit by interval multiplication with 1−|z|².
The disk may permit gain. A negative lower bound then cannot establish
gain. Ignoring correlations can also give a loss upper bound larger
than incident power. There is no spatial heat allocation.

单位输入 1 W/m 时，b 端出射振幅为 0.6i/(1−0.8z)。在 300 THz 处，往返
系数 z 为 0.8，b 出射 25/9 W/m，a 返回 16/9 W/m，连接损耗为 1 W/m，
外部透射为零。取 ±0.05 THz 两节点时，标称循环功率仅为 2.351 W/m，
区间约 [1.9562,2.7818] W/m，尚不能判断是否超过 2.5 W/m。改用 ±0.01 THz
后区间约 [2.7391,2.7778] W/m，在给定误差假设下确认超过限值。

先检查电路 solved 且连接误差 bounded。link_uncertainty.power_ranges 中
internal 依内部通道排列，incident_W_m 为经过连接后入射组件的功率，
outgoing_W_m 为进入连接前的组件出射功率，均为上下界。link_losses_W_m
按连接次序合计两个方向。原有顶层功率仍表示标称值。ensemble 模式按输入
二阶矩范围计算平均功率界，假设积分期间电路固定，不能推断瞬间峰值或温度。

按上式对相干振幅取模，对统计输入取均方根。先用反馈因子给出统一上界，
再按每个节点实际连接方向及扰动权重收紧 16 次。每步用三角不等式保留外界，
不依赖迭代收敛。返回功率由另一端出射功率与连接功率透射率区间相乘得到。
双向出射功率之和乘功率亏损率区间给出连接损耗界。误差圆盘可能允许增益，
此时负下界不能证明有增益；忽略相关性也可能使损耗上界超过总输入。未分配
空间热源。

## Coherent output pair / 双通道相干读出

```js
const circuit=require('./os_photonics/circuit.cjs');
const z=[0,0],o=[1,0],u=Math.SQRT1_2,t=[u,0],c=[0,u];
const mirror=[[[.6,0],[0,.8]],[[0,.8],[.6,0]]];
const splitter=[[z,z,t,c],[z,z,c,t],[t,c,z,z],[c,t,z,z]];
const readout={source:'synthetic matched analyzer',channels:['X','Y'],
  reference_planes_nm:[3,3],mode:[t,c]};
const input={wavelength_nm:1000,readout,components:[
  {source:'front',channels:['L','a'],reference_planes_nm:[0,0],S:mirror},
  {source:'rear',channels:['b','d'],reference_planes_nm:[1,1],S:mirror},
  {source:'splitter',channels:['e','idle','X','Y'],reference_planes_nm:[2,2,3,3],S:splitter}],
  links:[{source:'calibrated gap',channels:['a','b'],through_table:{
    kind:'synthetic',bound_source:'constant transfer',curvature_per_THz2:0,
    samples:[900,1100].map(wavelength_nm=>({wavelength_nm,through:[.9,0],absolute_error:.03}))}},
    {source:'splice',channels:['d','e'],through:o}]};
for (const theta of [0,.6]) {
  const mode=[t,[-u*Math.sin(theta),u*Math.cos(theta)]];
  const r=circuit({...input,readout:{...readout,mode}});
  console.log(r.readout.rejected.range_W_m,r.link_losses_W_m[0]);
}
for (const d of [.1,.3]) {
  const phase_calibration={source:'synthetic phase tolerance',offset_rad:[-d,d]};
  const q=circuit({...input,readout:{...readout,phase_calibration}});
  if (q.status!=='solved'||q.readout.rejected.status!=='bounded') continue;
  const {rejected,pair_power}=q.readout;
  const [lo,hi]=rejected.range_W_m;
  console.log(d,[lo,hi],pair_power.range_W_m,
    hi<=.01?'within':lo>.01?'exceeds':'undecided');
}
```

Use readout for an ideal, nonreflecting two-mode analyzer downstream
of the solved circuit. Supply two distinct **external** channels, their
reference_planes_nm in that order, source identifying calibration and
phase convention, and a unit complex mode [u,v] in that power basis.
The two waves must be coherently accessible. For a polarization analyzer
use two orthogonal polarizations of the same spatial mode. Explicitly
model any combining optics, loss or feedback not contained in this
ideal basis change. The solver checks labels and coordinates but cannot
check physical overlap. An unmeasured relative phase cannot be assumed.

For outgoing amplitudes X,Y the selected wave is u*X + v*Y, the rejected
wave −vX + uY. The two powers sum to the outgoing power of this pair.
Each response is a complex row in external incident order. nominal
contains the amplitude for a coherent drive and value_W_m for either
drive type. With incident_coherence use the prior second moment and
entry errors. Monitor conditioning is separate and does not narrow
these readouts. Keep the same phase calibration when reusing a row.

Check circuit status first, then selected.status and rejected.status.
range_W_m on each projection includes spectral link errors if supplied.
A failed feedback bound gives unresolved with null range. For analyzer
row w on the external outputs compute w T_EI A⁻¹ **before** taking
absolute values. Multiply the magnitude of each entry j by the link
radius and the upper outgoing amplitude at its mate, then sum to bound
the amplitude perturbation. Widen nominal magnitude or RMS bounds by
this amount and square. This retains cancellation of common transfer
errors that independent bounds on X and Y would lose. An optional phase calibration for w is described below.
Other component matrices are treated as exact. Independent
extrema of selected and rejected may not occur together.

The synthetic cavity above has equal mirrors with reflection 0.6 and
transmission 0.8i. For real spacer transfer g, geometric summation gives
T = −0.64g/(1−0.36g²), R = 0.6−0.384g²/(1−0.36g²). With 1 W/m input
at L, g=0.9 gives 0.661132 W/m total pair power, 0.025897 W/m returned
and 0.312971 W/m spacer loss. The pair is T(1,i)/√2. A mode matched
to this ratio rejects zero power even for the whole spacer error disk.
Changing the analyzer phase by θ routes |T|² sin²(θ/2) into the other
output. At θ=0.6 rad this is 0.057738 W/m with range approximately
[0.05069,0.06524] W/m. Neither return nor spacer loss changed.

readout 表示理想无反射双模分析器。给定两个不同外部通道、对应参考面坐标、
标定与相位约定来源，以及在功率基下归一的复模式 [u,v]。物理上必须可相干
合束。偏振读出应使用同一空间模式的两个正交偏振，额外合束光学、损耗和反馈
需显式建模。程序只能核对名称和坐标，不能确认空间重合或推知未知相位。

对出射 X、Y，选中通道振幅为 u*X + v*Y，正交通道为 −vX + uY，两者功率之和
等于该对通道总功率。response 是按外部入射顺序排列的复响应行。nominal 给出
相干激励下的振幅和两种输入下的标称功率。统计输入采用先验二阶矩和逐项误差，
不会使用监测条件进一步缩小此处区间。复用时保持相位标定不变。

先检查电路求解状态，再读 selected 与 rejected 的状态。range_W_m 纳入连接表
误差，若反馈界未决则为空。先复数合成分析器响应 w T_EI A⁻¹ 再逐项取模，
乘对应连接误差半径及另一端出射幅度上界求和，按三角不等式扩展振幅或均方根
幅度区间并平方。这保留了共用传递误差的相消。下节可选分析器相移校准，未含其他组件矩阵误差，
两路区间端点也不一定能同时达到。

合成双镜腔每面反射振幅 0.6、透射振幅 0.8i。由上述几何级数公式，单位输入
1 W/m、间隔传递系数 0.9 时，输出对总功率为 0.661132 W/m，返回 0.025897 W/m，
间隔层损耗 0.312971 W/m。输出对为 T(1,i)/√2，匹配读出时即使间隔系数在误差
圆盘内变化，正交通道仍为零。分析器相位偏移 0.6 rad 后，正交通道标称功率为
0.057738 W/m，范围约 [0.05069,0.06524] W/m，返回功率和间隔层损耗均不变。

### Shared analyzer phase calibration / 分析器共用相移校准

For the example above, an error of ±0.1 rad keeps rejected power below
0.00187 W/m even with the spacer uncertainty. At ±0.3 rad the interval
is approximately [0,0.01668] W/m. The illustrative 0.01 W/m limit
is undecided. In fact the nominal spacer alone permits both zero
leakage and 0.01476 W/m. The pair total retains the same interval
[0.58046,0.74705] W/m to displayed precision.

Supply readout.phase_calibration with a source and an ordered, unwrapped
offset_rad interval (endpoints within ±10⁶ rad). A single fixed offset δ
changes the analyzer mode to [u, v exp(iδ)] in **both** complementary
outputs. A common phase multiplying both entries would not change power.
For example [5.9,6.5] crosses a full turn. Use [0,2π] for an unknown
relative phase. The interval can exclude zero. response and nominal
remain at the supplied unshifted setting and need not lie in the range.

Up to an overall phase each output is A + exp(−iδ) B. Its mean power
varies as a constant plus 2 Re(exp(−iδ) ⟨A*B⟩). Check both endpoints,
the argument of ⟨A*B⟩ and its opposite modulo 2π. nominal_phase_extrema
records a minimizing and maximizing offset with fixed nominal link and
input data. For uncertain input moments add a uniform input_error_W_m
of Σᵢⱼ Eᵢⱼ hᵢ hⱼ with entry radii E and peak response magnitudes h over
the calibration interval. Apply the same analytic peak calculation
to each complex link correction before bounding the total amplitude
error. Different terms may peak at different offsets. Returned outer
ranges can be loose. roundoff_padding_W_m is a heuristic allowance,
not directed rounding. Do not decide a limit at numerical resolution.

For any one offset the powers sum to |X|²+|Y|². Use pair_power for that
offset-independent total and balance_error_W_m for the nominal residual.
Do not add separate upper endpoints. If feedback is unresolved there is
no combined range. The calibration describes a static uncertainty, with
fixed mode magnitudes. Detector gain, differential attenuation, time
variation and phase correlations across separate experiments are outside
the model.

上例中共用相移偏差为 ±0.1 rad 时，即使计入间隔层误差，正交输出仍低于
0.00187 W/m。改为 ±0.3 rad 时范围约为 [0,0.01668] W/m，无法确认满足
0.01 W/m 的示例限值。仅取标称间隔，零泄漏与 0.01476 W/m 都可达到。
两路总功率区间仍约为 [0.58046,0.74705] W/m。

在 readout.phase_calibration 中提供来源 source 与有序、展开的 offset_rad
区间，端点绝对值不超过 10⁶ rad。两路共用同一固定偏差 δ，分析器模式变为
[u, v exp(iδ)]。给两个模式分量同时乘同一相位不会改变功率。跨整周时可写
[5.9,6.5]，相位完全未知时可写 [0,2π]。区间可不含零，response 和 nominal
仍对应未偏移的标称设置，此时不一定落在校准范围内。

忽略整体相位后，两路均形如 A + exp(−iδ) B。检查区间端点与 ⟨A*B⟩
辐角及其相反方向的整周等价值，可求连续区间极值。nominal_phase_extrema
给出标称输入和连接下的最小、最大功率及对应偏差。输入二阶矩误差按各响应
模值峰值与复差半径乘积求和；对连接修正也先解析求峰值再合成幅度误差。
各项未必在同一偏差达到峰值，故外界可能偏宽。舍入余量为经验值，接近数值
分辨率时不能据此判断限值。

任意同一偏差下，两路功率之和为 |X|²+|Y|²。总功率应读 pair_power，
不能相加两路各自的上界。balance_error_W_m 检查标称守恒残差。反馈未决时
不提供联合区间。假定偏差恒定、模式分量模值固定，未含探测器增益、差分
衰减、时变漂移或跨次实验的相位关联。

## Finite-band receiver / 有限带宽接收

```js
const circuit=require('./os_photonics/circuit.cjs');
const u=Math.SQRT1_2,z=[0,0],o=[1,0],t=[u,0],c=[0,u];
function bin(f,width_THz,power) {
  const a=2*Math.PI*(f-300);
  return {source:'synthetic flat frequency band',width_THz,
    differential_delay_ps:1,profile_error_W_m:0,
    center:{wavelength_nm:299792.458/f,incident:[[Math.sqrt(power),0],z,z,z],
      components:[
        {source:'balanced hybrid',channels:['source','idle','X','a'],
         reference_planes_nm:[0,0,0,0],S:[[z,z,t,c],[z,z,c,t],[t,c,z,z],[c,t,z,z]]},
        {source:'ideal relay',channels:['b','Y'],reference_planes_nm:[0,0],S:[[z,o],[o,z]]}],
      links:[{source:'1 ps path',channels:['a','b'],through:[Math.cos(a),Math.sin(a)]}],
      readout:{source:'ideal analyzer',channels:['X','Y'],reference_planes_nm:[0,0],mode:[t,c]}}};
}
function measure(bins,offset_rad) {
  const r=circuit({band_readout:{source:'synthetic receiver',bins,
    phase_calibration:{source:'shared phase correction',offset_rad}}});
  if (r.status==='bounded') console.log(r.selected.range_W_m,r.rejected.range_W_m);
}
measure([bin(300,1.5,1)],[0,0]);
measure([bin(300,0,.5),bin(300.5,0,.5)],[0,2*Math.PI]);
```

Use task circuit with band_readout in place of the single-frequency
fields. A slow detector adds powers across mutually incoherent
frequencies. Within each frequency preserve coherence between the two
outputs. The common analyzer error is static across all bins. Supply
source, phase_calibration with source and ordered offset_rad endpoints
and 1–32 disjoint bins in increasing ordinary frequency. Each bin needs
a source and a complete center circuit including readout. Use the same
output labels, order and planes throughout. Record basis conventions,
dispersion evidence, spectral calibration and the reason for the stated
profile error in the sources. Keep the original input for replay.

- center.wavelength_nm is the vacuum wavelength at the frequency
  midpoint. width_THz is the full rectangular width in frequency,
  zero for a line. Supply incident or incident_coherence explicitly.
  Drives represent **integrated bin powers** in W/m, so scale amplitudes
  by the square root of power. No automatic spectral weights apply.
- Within each bin assume the output pair and analyzer are constant
  except that Y relative to X acquires exp(i 2π Δf τ), with Δf in THz
  measured from the center and τ = differential_delay_ps. The center
  calculation already includes the center phase. Keep any nominal
  analyzer dispersion in the center mode. One shared offset interval
  applies to all bins. No local phase_calibration or conditioning
  monitors are accepted.
- profile_error_W_m is a supplied nonnegative absolute bound **per
  output** on the integrated discrepancy of that approximation,
  uniform over allowed analyzer settings and center uncertainties.
  Use zero only for an exact bin model. Near resonances, mode changes,
  unequal losses or nonflat illumination, derive an independent bound
  or refine bins using additional data. Center samples alone cannot
  validate the assumed bandwidth or group delay.

For each analyzer output write the mean power at offset δ as
D + 2 Re(exp(−iδ) H). Flat-bin integration leaves D unchanged and
multiplies H by sin(π width_THz τ)/(π width_THz τ), with limit one at
zero. Sum these **power coefficients** across bins before finding extrema
over the common offset. records retain each contribution. If center
input errors contribute r W/m and the link amplitude error is e, the
power error is at most r + 2e√(Pmax+r) + e² using a full-phase maximum
Pmax. Add profile errors and numerical allowances. A failed center or
feedback bound gives unresolved without dropping that bin. A bounded
result is conditional on supplied errors. nominal_pair_W_m gives the
sum before projection. balance_error_W_m bounds nominal pair imbalance
over all phases. The two separate output maxima need not coincide.

First example, with 1 W/m input, selected power at 300 THz is 1 W/m.
Directly averaging cos²(π(f−300)) from 299.25 to 300.75 THz gives
1/2−1/(3π) ≈ 0.393897 W/m. The other output gets 0.606103 W/m.
The signed sinc matters here. Tests also split the band into four bins.
In the second example each line alone can be extinguished, but their
fringes are opposite. Their sum gives 0.5 W/m in each output for every
common offset. Independent per-line maximization would miss this.

调用 circuit 时以 band_readout 替代顶层单频字段。慢探测器对互不相干的各频率
累加功率，同频两路仍保留相干项。给出来源 source、共用的 phase_calibration
及按普通频率升序排列的 1 至 32 个互不重叠频段。每段写明来源，center 是含
readout 的完整电路请求，各段使用相同分析通道、顺序和参考面。保留原始输入、
基准约定、延迟与误差依据。

center.wavelength_nm 对应频率中点的真空波长。width_THz 为频率矩形谱全宽，
零表示单谱线。必须给 incident 或 incident_coherence，功率按每段积分结果
W/m 输入，振幅按功率平方根缩放。段内假定两路及分析器恒定，仅 Y 相对 X
增加 exp(i 2π Δf τ)，Δf 是相对中点的频率差（THz），τ 为 differential_delay_ps。
中点相位已在单频电路中给出。标称分析器模式可随中点变化，校准偏差由所有频段
共用。段内不接受单独相移校准或监测反演。

profile_error_W_m 是每路积分功率相对上述近似的绝对误差上界，须覆盖全部校准
设置和中点不确定性。仅在模型准确时设为零。共振附近、模式切换、两路衰减变化
或非平坦谱需独立估计误差或补充数据细分，中点采样不能自行验证带宽或群延迟。

均值功率写为 D + 2 Re(exp(−iδ) H)。积分对 H 乘上文带符号的 sinc 因子，
各段功率系数相加后才对共用偏差求极值。输入和连接误差按整周最坏情况传播，
再加谱段模型误差与数值余量。若任一中心求解或反馈界未决，整体返回 unresolved。
nominal_pair_W_m 为投影前总功率，balance_error_W_m 检查各相位下的标称守恒。
两路上界未必同时达到。

第一例中心选中功率为 1 W/m，对 299.25 到 300.75 THz 的余弦平方独立积分后
仅为 0.393897 W/m，另一路为 0.606103 W/m。拆成四段也得相同结果。第二例
两条等功率谱线相差半个干涉周期，分别都可调暗，但共用静态偏差下两路总读数
始终各为 0.5 W/m。逐谱线单独求最坏值会丢失这一约束。
