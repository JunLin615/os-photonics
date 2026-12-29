# Periodic grating gap / 周期光栅间距

Run `node tests/crossedgap.cjs`. From the checkout:

```js
const gap = require('./os_photonics/crossedgap.cjs')
const input = {source:'synthetic',gap_nm:1200,gap_n:1,atol:0.001,
  device:{wavelength_nm:600,period_nm:480,layers:[
    {indices:[[2,1],[1,1]],thickness_nm:70},
    {indices:[[1,2],[1,1]],thickness_nm:70}]},
  incident:[{side:'front',m:0,n:0,polarization:'p',amplitude_sqrt_W:[1e-5,0]}]}
const r = gap(input)
console.log(r.status,r.error_frobenius,r.slowest,r.condition_inf)
```

Supply a [crossedports](crossedports.md) device with exactly two patterned
slabs, a positive gap_nm and real positive gap_n (default 1). The carrier
must propagate in the gap and both exterior media. Use a common x,y
origin, periods and material shifts. The output reference planes are at
the first entrance and final exit. Supply any coherent exterior incident
list as in crossedports, or omit for the matrix-only comparison.

采用 crossedports 的双侧切向功率波约定。device 中按顺序给两层，层间
另加厚度 gap_nm、实折射率 gap_n（默认 1）的均匀介质，均须为正。
载波须在两外介质和间隙内传播。两层共用横向原点、周期，各自平移
均相对此原点。外参考面位于首层入口和末层出口。可省略相干入射列表，
只比较矩阵。

## Two calculations / 两种计算

reference_S comes from one three-layer solve, keeping the gap's propagating
and evanescent harmonics. S connects separate component solves through
[circuit](circuit.md). Match each gap order and polarization, preserve
tangential momentum across index changes and apply exp(i 2π q gap_nm/λ)
in both directions, including any basis sign. All propagating round trips
are included. The circuit allows up to 64 total and 32 exposed channels.
A failed internal elimination gives status unresolved and S null.

reference_S 来自未切分的三层解，保留截断内的传播级和倏逝级。S 由
circuit 分别连接两块器件，折射率改变时保持横向动量不变。按级次及
偏振配对，双向施加各自的间隙传播相位和基符号，计入全部传播级
往返。最多 64 个总通道、32 个外通道。内部消元失败时 S 为 null。

circuit_input is replayable in circuit. Incoming and outgoing amplitudes
there use √(W/m) along the y width. Multiply by √(period_y_nm × 10⁻⁹)
and the corresponding circuit_to_ports_sign to obtain the reported
per-cell √W amplitudes. Apply the signs on both matrix axes, without
width scaling the dimensionless S. At nonzero transverse momentum,
testing S against its own transpose is generally inappropriate. Use
the opposite-carrier check described in crossedports.

可独立复算 circuit_input。circuit 按 y 宽度采用 √(W/m)，乘 y 周期
米数的平方根与对应 circuit_to_ports_sign 得到本模块每周期的 √W。
无量纲矩阵两轴只需变换符号。非零横向动量时不能直接以原矩阵转置
检验互易，须与反号载波解比较。

## Acceptance / 适用判断

error_frobenius = ‖S − reference_S‖F bounds the Euclidean output amplitude
difference for any unit input at this cutoff. column_errors lists the
individual basis errors. For the supplied input, compare output_error_sqrt_W
to incident_bound_sqrt_W = error_frobenius √incident_W. within_tolerance
requires error_frobenius ≤ atol and both matrices passing numerical
passivity checks. This compares two truncated models. It cannot bound
physical errors due to missing higher harmonics. Inspect condition_inf,
repeat at a larger cutoff where feasible and test the actual device gap.

slowest lists the longest retained evanescent amplitude decay length
λ/(2π √(|K|²−gap_n²)) and its single-pass attenuation, or null if no
closed modes are retained. Attenuation alone ignores coupling strength,
multiple reflections and resonances.

error_frobenius 是两矩阵差的 Frobenius 范数，给出当前截断下任意单位
输入的出射振幅向量误差上界。column_errors 逐列给出误差。实际激励
的上界另乘入射功率平方根。within_tolerance 要求该矩阵范数不超过
atol，且两解均通过数值被动性检查。这里只比较两种截断模型，不能
界定未保留高阶的物理误差。检查内部条件数并在预算内提高截断复算。
slowest 给出保留的最慢倏逝级、振幅衰减长度及单程衰减，无此级则为
null。单程衰减未考虑耦合、往返与共振。

| Period nm / 周期 | Gap nm / 间距 | Decay length nm / 衰减长度 | error_frobenius |
|---:|---:|---:|---:|
| 480 | 50 | 127.32 | 0.16807 |
| 480 | 600 | 127.32 | 0.001879 |
| 480 | 1200 | 127.32 | 0.0000169 |
| 595 | 1200 | 735.05 | 0.83972 |

These synthetic H=1 cases use the device above. Both calculations conserve
power in the lossless examples even when their output amplitudes differ
substantially. A 1200 nm gap passes at 480 nm period and fails near the
595 nm period cutoff. Tests also check a uniform glass path analytically
at an 8 nm gap and replay a six-link tilted example with two incident waves.

合成 H=1 例中，两种无损解均守恒，但振幅可能显著不同。同样 1200 nm
间距在 480 nm 周期下通过，在接近截止的 595 nm 周期下失败。另用
8 nm 间隙的均匀玻璃光程核验相位，并独立重放六条内部连接与两路
相干入射的斜入射算例。
