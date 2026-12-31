# Inertial guide carriage / 惯性导波支座

Use NumPy, SciPy, Shapely and OS Physics. The synthetic example records
Physics 6a0a9ebf15e7bc1c10e32de021dfc7742ecc4526. Set physics_source to
the actual installation when reproducing elsewhere.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI -c 'from os_photonics.hybrid_dynamic import example; import json; print(json.dumps(example()))' |
  python -BI -m os_photonics.hybrid_dynamic > carriage.json
python -BI /path/to/checkout/tests/hybrid_dynamic.py
```

Call hybrid_dynamic.solve(**hybrid_dynamic.example()). Start from the
[sliding guide](hybrid_facet.md) with fixed offsets_nm. Each block moves
in the bench plane by block_axes[i] times the scalar stroke x_m, converted
to nm. Give intervals with duration_s, faces and force_N. At each accepted
step solve shifted axial P1 equilibrium, recompute normal reactions,
move the optical geometry and reload all frequencies. Only the transverse
carriage has inertia. The axial guide remains quasistatic.

For each contact the generalized Coulomb force limit is friction[i]
times total compression times the length of the relative block axis.
Sum these limits. Use advance with implicit midpoint on
m x″ + c x′ + k x = F − L sign(x′), allowing any friction in [−L,L] at
rest. Supply mass_kg, damping_Ns_m, spring_N_m, x_m and velocity_m_s.
F adds force_N_K times (T[cell] − neutral_K) to the imposed force.
This is an externally powered actuator. Freeze F and L over a trial.
If velocity would reverse, land on zero velocity by solving the midpoint
equation for duration, then start the remaining interval with new loads.
Inspect motion for work, kinetic and spring changes, external damper loss
and friction_J. The latter is split equally across the two contacting
thermal cells at each lumped reaction point. Out-of-window dissipation
appears in unmapped_friction_J. No impact or tangential compliance.

Use ascending stop face indices to split the bench into xy slabs.
Integrate mapped optical power plus friction power with the frozen
network and exponential Physics solver. Then transport the cell enthalpy
C T by exact rectangular overlap for a piecewise constant initial field.
This translates whole planes including background. Capacity must be
uniform across each plane. Set inlet_K for entering material. Inspect
transport.inlet_J, unmapped_J (outgoing), change_J and balance_J with
zero enthalpy at 0 K. No wrap or renormalization. Thermal intervals give
environment loss separately. Check mapping.sections and mapping.leads
for sampled heat_W, mapped_W, outside_W and quadrature_delta_W. The
latter two are optical absorption before applying heat_fraction.
The final step is observation only. Refine max_dt_s, max_move_nm and
max_step_K separately. Repeated remapping diffuses cell averages.
The limits bound sampled excursions only. Intra-step contact changes
can be missed. A failed trial leaves the accepted prefix and diagnostics.

The [vector load](hybrid_track.md) uses distance_nm + distance_slopes
times stroke in nm, independently per external channel. Supply null
for unloaded gaps. Examine ports for emitted and returned amplitudes
in the same exp(−iωt) power basis as S at the moving lead planes.
Count net escape only. Each frequency retains matched cold blocks.
The example drives 250 THz left0 at 9 µW and 330 THz left1 at 4 µW.
Native counts are 2+2 and 4+4. Both retain 2+2. Inspect other_guided_W
for excluded outputs. Sum incoherent line powers. Motion changes phase
between snapshots, without Doppler or delayed waves. The thin wedge
uses approximate edge currents. An incomplete drive stops advancement.
For partial cold coverage inspect attempt.mapping.uncovered_incident_W,
for wholly absent lines attempt.mapping.receiver.uncovered_incident_power
and for hot failures attempt.steps[-1].receiver. Unstable counts stay
in attempt_ports[].trial_counts.

## 复算与边界

以上命令和 Python 入口均可仓外执行，全部数据为合成。按轴向顺序给出各块
基准偏移和二维位移系数，标量行程以米计。轴向 P1 仍取静平衡，横向由质量、
线性弹簧、外置阻尼、分段推力和单格温控执行器驱动。每隙摩擦系数乘总法向
压力与相对位移系数模长，累加为广义库仑力上限。隐式中点积分到速度过零即
拆步重算。机械账分动能、弹性能、驱动功、外置阻尼和摩擦耗散。不含冲击及
切向柔度。节点摩擦热平分到接触两侧，窗外遗漏单列。

步首光热与摩擦热接 Physics 指数积分，再按接触面分片平移整层材料和背景。
同一平面热容均匀，矩形交叠转移以 0 K 为基准的热量，移入采用指定温度，
移出热量不回填。检查环境散热、平移进出、未映射、光吸收窗外功率及求积差。
重复投影有数值扩散。分别加密时间、位移与温差限制，步内开闭可能漏检。
测试独立积分冻结载荷下的动力学与热网，核算双频散射、回程相位和热量转移。

250 和 330 THz 各侧原生秩分别为 2 和 4，统一保留每侧 2 个端口，额外导模
功率分列。不同频率非相干加功率，各外部通道单程距离随行程线性变化，净逸出
只扣一次回返。未计多普勒、传播延迟及严格楔边电流。缺频或不稳定端口保留
诊断并停止推进。末步仅观测。使用不同 Physics 版本时需更新来源。
