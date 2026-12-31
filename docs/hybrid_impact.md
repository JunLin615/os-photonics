# Compliant guide carriage / 柔性接触导波滑台

Use NumPy, SciPy, Shapely and a read-only OS Physics installation.
The synthetic example uses 0ceacafe2468f0dd710f88d9a0ab3d8e25fa85cb.
Record the actual revision in physics_source. Run outside the checkout.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI -c 'import json; from os_photonics.hybrid_impact import example; print(json.dumps(example()))' |
  python -BI -m os_photonics.hybrid_impact > carriage.json
python -BI /path/to/checkout/tests/hybrid_impact.py
~~~

Call hybrid_impact.solve(**hybrid_impact.example()). Start from
[hybrid_dynamic](hybrid_dynamic.md). Replace cell capacities and conductivities
with the materials below. Supply interval normal_N, force_N, duration_s,
faces and lead_delta_n. Time knots use the next interval's loads. The last
observation uses the final loads. Inspect steps, rejected and status.

## Normal and tangential response / 法向与切向

normal_mount uses the mass, damping, spring and state keys of carriage.
Block j translates by block_axes[j] times normal_mount.x_m along bench z.
The prescribed shift is added to each disconnected clamped solid's P1
displacements and contact gaps. Stress and strain use only local deformation.
The thermal reference mesh stays fixed axially. Keep shifts small compared
with a slice. One inertial normal mode and one transverse mode are retained.
Internal elasticity is quasistatic. No distributed inertia or rigid impulses.

impact takes starting free_gap_m g, compliance_m_N C and gap_slopes a
(difference of adjacent axial coefficients at each overlay vertex).
For stroke increment d solve unilateral contact with gap g + a d + C f
and compression f. The condensed energy is fᵀC f / 2. Use its secant
slope as the resisting force in a midpoint step of duration h. Near zero
stroke use the limiting derivative and inspect gradient_error_J.
The additional compressive force per node is loss_s_m times mean_N
times max(0, −a d/h). mean_N uses Simpson sampling of elastic forces
along the stroke. Inspect normal.impact_J and node_loss_J. This dissipative
load acts on the reduced mount only. P1 and friction use elastic pressures.
Inspect balance_J for the midpoint work residual. reload_change_J gives
the jump from predicted end energy to the next recomputed contact energy
due to thermal change and transverse remeshing. This separate term has
no reciprocal heat or motion correction.

shear uses one tangential stiffness_N_m and signed extension_m per stop
in generalized stroke coordinates. Limit spring forces by the mean
elastic reaction times friction coefficient times relative axis length.
Integrate the clipped linear force over a monotonic stroke. Excess energy
on a reduced limit and sliding work both enter motion.friction_J. Damper
losses are external. Divide shear heat by mean force share, then split
normal and shear heat equally between sides. Inspect contact_cell_J and
unmapped_contact_J, including release without a loaded footprint.

## Heat and optical powers / 热量与光功率

transport accepts materials with x-fastest cell volume fraction arrays,
inlet_fraction, capacity_J_m3K and k_W_mK. Fractions sum to one per cell
and at the inlet. All constituents move with their slab in xy. Translate
each volume and enthalpy independently by rectangular overlaps after
the exponential thermal step. Mix at a common temperature, using volume
averages of capacity and conductivity for the next step. transport.ledger
gives pre-mixing inlet_J, outgoing unmapped_J and balance_J per material.
Repeated projection diffuses fractions. Refine spatial and time resolution
separately. Frozen contact geometry and load sampling can miss reversals.

lead_delta_n adds a real index shift to the thermally updated outermost
finite lead core and its following port on each side. The large switch
in the example is synthetic. At 330 THz native counts change from 4+4
to 2+4, while the cold matched 2+2 remain. At 250 THz counts stay 2+2.
Inspect port_power for count_delta, retained, other guided, absorbed and
net escaping watts by line. Use ports for edge waves. The same exp(−iωt)
power waves are defined on moving lead planes. No modulation work,
Doppler, pulse delay or optical force. Thermal power uses left samples.
An incomplete drive stops advancement. Preserve attempt_ports and
attempt.mapping or attempt.steps, including missing frequencies,
unstable counts, mapped partial heat and optical outside_W.

## 复算与适用范围

上述命令可在仓外运行。全部输入为合成。沿用惯性滑台，在每段给出法向力、
切向力、时长、热边界及两端实折射率增量。法向位移乘各块系数叠加在夹持
P1 固体上。以各点自由间隙、相对行程系数和柔度矩阵解单侧约束。法向惯性
用中点法与接触势能割线，压入时按平均弹性反力和压入速度加耗散。切向每隙
一根广义弹簧，库仑限幅，滑移和降限释放能转为热。两侧平分，窗外和失去
接触后的无归属热另列。外阻尼不加热。接触功残差、割线残差和重新求温度与
网格后的势能变化分别查看 balance_J、gradient_error_J、reload_change_J。
最后一项没有反向功热修正。内部弹性静力，小位移，轴向热网格固定，无分布
惯性。分别加密时间、位移和温差，步内反转可能漏检。

分材给出每格和入口体积分数、体积热容和导热率。热步后各材随片横向平移，
分别守恒转移体积和以零开为基准的焓，再按总热容求共同温度并更新导热率。
反复投影有扩散。端口随外段导波芯调制，330 THz 原生 4+4 变 2+4，保留
冷态匹配 2+2，250 THz 维持 2+2。逐频分列接收、额外导模、吸收和净逸出。
运动端面用 exp(−iωt) 功率波。无调制功、多普勒、传播延迟和光力。缺频或
模数不稳定时保留失败诊断和已算部分，停止推进。未映射功率不补齐。
