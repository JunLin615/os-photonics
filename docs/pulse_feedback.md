# Pulse train and probe drift / 脉冲列与探测光漂移

Use OS Physics at [c02eef56](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
alongside this package. Run `python examples/pulse_drift.py`.
The Python function `os_photonics.pulse_feedback.pulse_drift` accepts
the JSON-compatible request in that example and returns its input,
a trace at every time knot and energy audits at every interval.

* Use scalar pulse amplitudes in √(J/m), front to back layer order
  and a fixed real substrate. Each layer supplies [n,k] at reference_K,
  dn_dK and dk_dK per kelvin and optional alpha_per_K for thickness.
  Assume constant indices across the narrow pump grid and probe.
* layer_nodes maps each layer once to a zero-based node. Repeated
  indices are allowed. Width in metres and counts in each interval
  convert integrated loss to joules. Use a linear thermal network
  with constant links, capacities, ambient convection and baseline
  powers. Supply initial_K, increasing times_s and valid_K.
* First predict the half-step with initial optical loss. Evaluate the
  pulse again at those temperatures and advance a full interval from
  its original initial state. Keep the midpoint power constant for
  that interval. Only the full step contributes to the ledger.
  tolerance_J_m controls the optical check and tolerance_J the thermal
  input and balance checks. The probe has negligible heating.
* Keep the pulse time window resolved and repeat with smaller thermal
  steps. The model averages energy over pulse trains. It cannot
  resolve intrapulse heating or predict material damage.

算例给两层各分配一个等温节点，基底半无限。由 OS Physics 的 with_pulse
把逐层 J/m 乘以宽度和脉冲数，一次分配到对应节点。以区间初值预测半步，
再用中间温度更新折射率、消光系数和膜厚，重新从初值算整步。输出探测光
的复振幅和反射、透射、吸收功率比例。恒定材料时用对称温度及温差的解析
指数衰减校验两个时间常数。变系数时将加热和冷却间隔分别细分为 1、2、4
段，检查探测反射漂移变化。光学与热学各自的分辨率都需独立检查。
合成系数不对应实测材料。
