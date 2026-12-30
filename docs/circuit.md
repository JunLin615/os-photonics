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
component. Its passive complex through coefficient transfers waves between
the two stated planes in **both** directions, including attenuation and
phase. No distance or mode conversion is inferred from coordinates.
Use explicit scattering components for reflections, nonreciprocal links
or mode conversion. At most 64 total channels and 1–32 external channels
are supported. Unpaired channels remain external in component and local
channel order. Supply incident in that order, default unit wave at the first
external channel. The original request carries the component matrices.

每条连接将两个互异且未使用的通道配对，可在同一器件内部。被动复透射系数
through 对两个方向相同，包含两参考面之间的衰减和相位。坐标本身不决定
传播或模式转换。反射、非互易和模式转换需显式建成散射组件。总通道最多
64，外部通道 1–32。未配对端口按组件及局部通道顺序保留。incident 依此
排列，默认从第一个外部通道单位激励。原始矩阵保存在输入请求中。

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
