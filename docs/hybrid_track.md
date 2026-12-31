# Moving guide carriage / 导波支座连续横移

Use the same Physics installation as the numerical checks below, NumPy,
SciPy and Shapely. Run after a noneditable installation from any directory.
The example is synthetic. The thermal solver and linear solid solves use
OS Physics 16165e48c177889d799c9574dc83cb5779d1b6f4.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI -c 'import json,os_photonics.hybrid_track as m; print(json.dumps(m.example()))' |
  python -BI -m os_photonics.hybrid_track > track.json
python -BI /path/to/checkout/tests/hybrid_track.py
```

Call hybrid_track.solve(**hybrid_track.example()). Use the
[post-slide inputs](hybrid_facet.md) with one bench [x,y] translation in
nm per block per knot in trajectory_nm, replacing offsets_nm. The N
intervals define N+1 knots. The imposed motion is piecewise linear.
Specify max_move_nm, max_step_K, max_halvings and event_tol_s. Every
trial recomputes overlap, normal equilibrium, photoelastic tensor and the
two-polarization scattering problem from the shifted cold geometry.
Compare the retained modes to the unshifted reference through the shifted
cold anchor. Only mapped absorption heats the fixed bench grid. Thermal
links and power are frozen at the left endpoint for each exponential
step. Split on excessive temperature change or stroke, and bisect observed
contact or branch switches. Each retry starts from the last accepted
temperature and branch. An unresolved_step leaves the completed prefix.
The last step is an observation.

The optional carriage adds travel_nm times q to the trajectory. Provide
one vector per block, zero-based thermal cell, initial preferred branch
(+1 or −1), neutral_K and bias_per_K. The dimensionless potential is
q⁴/4 − q²/2 − bq, where b = bias_per_K (T[cell] − neutral_K).
Inspect mount.states for every root and tangent stiffness. Follow a
positive-curvature equilibrium of the same sign while available. At
a fold switch to the remaining stable root. A snap may exceed max_move_nm.
This assumes quasistatic transverse displacement control and frictionless
normal contact. There is no inertial trajectory during the snap, work
heating, thermal advection or feedback of guide reactions on the carriage.

Contact vertices are identified by nonzero barycentric support at
tolerance 1e−9. Changed supports generate remesh events. Stable supports
generate opening or closure brackets. Brackets bound the two numerical
observations only. Opposite switches within one trial may be missed.
Check smaller stroke, time and temperature limits separately. Use
attempt.mapping.receiver for missing incident power on a cold failure,
and attempt.steps[-1].receiver on a hot failure. Check attempt_ports for
native and retained counts and base, fine and wide trial counts on
unstable_port_count. Incomplete drive coverage stops integration.

## Vector edge return / 双偏振外部回扰

Each open spacer still has a single radial H residue per direction.
For even azimuthal order N form N real standing ports by stacking √2
times the real and imaginary parts of its first N/2 rows. For each row
use angles_rad to inject it into two external polarizations with weights
cos and sin. Stack all first components before all second components.
In edge_returns supply one such N-vector, 2N one-way distances in
distance_nm and a complex symmetric strictly contractive 2N × 2N matrix
of [real,imag] pairs. With exp(−iωt) multiply each row and column by
exp(i k n d) for vacuum k in rad/nm to get R. For injection P at the
gap plane, emitted amplitudes are (I+R)⁻¹P, returned amplitudes are R
times those, and gap_ports apply the positive square root of I−R†R to
the emitted amplitudes. The impedance correction −2 PᵀR(I+R)⁻¹P feeds
the complete vector cascade. The orthogonal polarization combination
has zero prescribed H at this ideal coupler. This is a supplied external
scattering model with a thin-wedge interior. It omits exact edge currents.

Read steps[].ports[].edge_waves per unit incident amplitude in the
same channel order and phase planes as S. Emitted and returned fields
are separate. Count only their net power as escape. Their reconstruction
requires a scalar constant spacer index. A closed spacer has no port.
The example uses a 194 THz, 9 µW input on left0 and 32 external channels
at the first stop. Tests compare 50 independent echoes, full radiation
power matrices, actuator roots, rectangular overlap, scalar P1 stiffness, force and gap work,
and independent Runge–Kutta heat integration. Missing 195 THz and an
unstable basis count are separate negative controls.

合成例用上面的命令复算。把原固定偏移改成每段首尾的分块横移轨迹，
单位 nm，段间共享端点。在固定热网按步首吸收与接触热阻推进，温差或
位移超限时二分。用交叠顶点的重心支撑识别开闭，换网另列。事件区间
只约束数值采样点，可能漏掉步内反复开闭。可选双稳态支座由单格温度
控制偏置，按势能曲率分列稳定、失稳与折叠根，原稳定根消失时跳变。
未解冲击、摩擦、平移携热、支座反力反馈或跳变机械功。

每个掠射方向只有一个径向磁场留数，先把对向波转为实驻波基，再投向
外部双偏振通道。复对称收缩矩阵允许跨角跨偏振回送，含逐通道往返相位。
按 S 的参考面与通道次序分别给出发射、回返与净逸出复振幅，功率账只计
净逸出。闭合隙无辐射端口，薄楔近似不含严格边缘电流。不得用缺频、
端口数未决或支路跳变前的过期光功继续加热。独立复算包括多次回返求和、
支座三次方程、重叠面积、接触力与功、热网积分，均非实测。
