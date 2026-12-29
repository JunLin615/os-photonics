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
