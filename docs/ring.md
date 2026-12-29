# Dispersive traveling-wave ring / 色散行波环形谐振器

```js
const ring = require('./os_photonics/ring.cjs');
const response = ring({
  wavelengths_nm:[999,1000,1001], length_nm:100000,
  n_eff:{source:'synthetic',samples:[[900,1.51,0],[1100,1.49,0]]},
  coupling_power:0.2, drop_coupling_power:0.2, input_W:1
});
console.log(response.samples.map(s => [s.wavelength_nm,s.through_power,s.drop_power]));
```

At 1000 nm the synthetic matched ring has zero through power, unit
drop fraction and 5 W circulating immediately after the first coupler.
Run `node tests/ring.cjs` to check critical coupling, energy, dispersion
and a 300-pass independent coherent sum.

合成匹配环在 1000 nm 处直通功率为零，下载端功率比例为 1，首个耦合器后
环内循环功率为 5 W。运行上述测试可核对临界耦合、能量、色散及独立 300 圈
相干求和。

## Geometry and normalization / 几何与归一化

length_nm is the full circumference, wavelengths_nm are vacuum values.
Supply the modal n_eff, including bend dispersion when available, as a
real constant, [n,k], or supported [material specification](../README.md).
Use the modal index rather than the bulk core index. Tables require
source and strictly increasing [nm,n,k] rows. Extrapolation is rejected.
Optional nonnegative alpha_power_m_inv adds distributed power attenuation
to 4πk/λ in SI units. Avoid counting the same loss twice.

Excite a single forward bus wave with positive input_W (default 1).
Assume exp(−iωt), no incident add wave, a single circulating direction
and an optional second coupler half a circumference away. With K =
coupling_power and J = drop_coupling_power (default zero), both couplers
are ideal, reciprocal and independent of wavelength within the scan.
The first has real self amplitude t = √(1−K) and cross amplitude i√K.
The second has u = √(1−J) and i√J. All reference planes touch the
couplers. No access delay is included.

length_nm 为整圈长度，wavelengths_nm 为真空波长，均用 nm。n_eff 为导模
有效折射率，已有弯曲色散时应计入。可输入实常数、[n,k] 或材料模型。表格须含
来源及波长递增的 [nm,n,k] 行，禁止外推。可选 alpha_power_m_inv 为额外分布
功率衰减系数，与消光系数贡献相加。避免重复计入同一损耗。

单向总线输入功率 input_W 默认为 1 W，时间因子 exp(−iωt)。环内单向传播，
可选第二耦合器与第一耦合器相隔半圈，添加端无入射。两个耦合器理想、互易，
扫描内功率耦合率固定为 K 和 J，后者默认为零。自耦振幅为正实数，交叉振幅
具有 +π/2 相位。参考面紧邻耦合器，不含接入段延迟。

## Response and limits / 响应与局限

Let p = exp(iπ n L/λ − α L/4) describe half a ring, where α is the
total power attenuation and lengths use consistent units. The denominator
D = 1 − t u p² sums round trips. With amplitudes relative to the input,

    ring_after_bus = i √K / D
    through = (t − u p²) / D
    drop = −√(K J) p / D

buildup is |ring_after_bus|². through_power, drop_power and loss_power
are fractions of input power, with loss integrated over both half rings.
round_trip_power excludes both couplers. lost_W can include radiation
or other distributed losses, so it cannot automatically be assigned
to heat. Wrapped output phases are null below amplitude 1e−14.

At resonance the through port vanishes for nonzero K when
K = 1 − (1−J) exp(−αL). regime compares K to that value using
critical_tolerance (default absolute 1e−10). detuning_rad gives the
separate phase offset from the nearest order. A decoupled empty cavity
has no driven field. unresolved_phase flags feedback whose denominator
is below the floating-point phase scale. Check resonance sensitivity
to physical uncertainties separately.

上式中 p 为半圈传播因子，α 为总功率衰减系数，D 汇总多次往返。复振幅相对
输入归一化。buildup 为首个耦合器后循环功率与输入功率之比，直通、下载和
分布损耗均按输入功率归一化。round_trip_power 不含耦合器。lost_W 可能含辐射，
不能自动当作热源。振幅低于 1e−14 时包裹相位为空。

共振时满足非零 K = 1 − (1−J) exp(−αL) 可使直通振幅为零。regime 按绝对容差
critical_tolerance（默认 1e−10）判断耦合状态，detuning_rad 单列相位失谐。
未驱动空腔取零场。分母小于浮点相位尺度时报告 unresolved_phase，应另行检查
物理参数的不确定性。

For available positive group index ng, round_trip_s = ng L/c and
local_fsr_Hz is its reciprocal. stored_energy_J integrates circulating
power over the two lossy arcs assuming group velocity equals energy
velocity. This approximation can fail with strong absorption or anomalous
dispersion. At table edges, derivative kinks or unavailable group index
these quantities are null. Resolve narrow lines with additional wavelength
samples. Excluded effects include backscatter, nonlinear shifts, coupling
dispersion within one scan and coupler storage.

当正群折射率可得时，以 ng L/c 计算往返时间，倒数为局部自由光谱范围。
stored_energy_J 假设群速等于能量速度，沿两段有损弧长积分计算储能。强吸收
或异常色散下须重新评估此近似。表格端点、导数突变处或无法获得群折射率时
相关量为空。窄共振需细化波长采样。未计后向散射、非线性频移、单次扫描内的
耦合色散及耦合器储能。
