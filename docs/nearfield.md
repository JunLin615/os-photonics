# Exterior vector fields / 体素外部矢量场

Run `node tests/nearfield.cjs` from the checkout with Node 18+.
在仓库根目录使用 Node 18+ 运行上述测试。以下样例采用合成材料。
The example uses synthetic inputs.

```js
const nearfield = require('./os_photonics/nearfield.cjs')
const device = {
  wavelength_nm:532, pitch_nm:20,
  cells:[{ijk:[0,0,0],n:1.5}]
}
const result = nearfield({device,points_nm:[[0,0,100],[0,0,10000]]})
for (const s of result.samples) {
  console.log(s.total.E, s.total.H, s.total.flux, s.far.E_error)
}
```

## Sampling and normalization / 采样与归一化

Use a [voxel](voxel.md) case in device and absolute right-handed xyz
positions in points_nm. Probe positions are independent of the dipole
grid. Each must lie strictly outside all occupied cubes. Samples on
surfaces are rejected. The calculation solves the grid once, then sums
the outgoing field of every point dipole at each probe. It uses a
homogeneous, lossless host, exp(−iωt), unit incident electric amplitude
at the global origin and the specified propagation direction and
polarization. Keep the inputs and material sources with results.

device 填写[体素模型](voxel.md)，points_nm 填写右手 xyz 系绝对坐标，
单位 nm。采样点独立于偶极网格，必须严格位于全部占用立方体之外，
表面点会被拒绝。求解一次网格后，在各点叠加所有偶极的出射场。假设
均匀无损背景，采用 exp(−iωt)，全局原点入射电场模为 1，方向和偏振
由输入指定。保留输入及材料来源。

incident, scattered and total each contain complex xyz vectors E and H
and a real flux vector. Complex components are [real,imag]. E is divided
by the incident electric amplitude E₀. H means Z_host H_physical/E₀,
where Z_host is the host wave impedance. For physical phasors, multiply
E by E₀ in V/m and H by E₀/Z_host in A/m. Multiply flux by incident
irradiance in W/m² for the time-averaged Poynting vector. Total flux
includes coherent interference.

incident、scattered、total 分别给出复矢量 E、H 和实能流矢量 flux，按
xyz 排列，复分量采用 [实部,虚部]。E 以入射电场模 E₀ 归一化，H 表示
Z_host H_physical/E₀，其中 Z_host 为背景波阻抗。恢复实际相量时，
电场乘 E₀（V/m），磁场乘 E₀/Z_host（A/m）。flux 乘入射辐照度（W/m²）
即得时间平均坡印廷矢量。总能流包含相干干涉。

For a dipole moment p in [volume units](dipoles.md), let r be the center
distance in nm, u the unit vector toward the probe and k the host wave
number in inverse nm. Each center contributes the following fields.

对于以[体积单位](dipoles.md)表示的偶极矩 p，r 为格心到采样点的距离
（nm），u 为格心指向采样点的单位矢量，k 为背景波数（nm⁻¹）。
各偶极的贡献如下。

```text
E = exp(ikr)/r × [k²(p − u(u·p)) + (1/r² − ik/r)(3u(u·p) − p)]
H = exp(ikr)/r × (k² + ik/r)(u × p)
flux = Re(E × conj(H))
```

## Resolution and radiation zone / 分辨率与远场

clearance_nm is the shortest distance to any cube, clearance_over_pitch
divides that distance by pitch_nm, and nearest_kr uses the nearest center.
The point model omits intra-cell field variation. A probe just outside
a cell can have large discretization error. Refine the device at fixed
physical probe positions and monitor clearance, host_kd and max_internal_kd.
The grid's integrated balance_error_nm2 does not certify local fields.

clearance_nm 为到立方体的最短距离，clearance_over_pitch 为该距离除以
格距，nearest_kr 采用最近格心距离。点模型省略格内场变化。紧贴体素
外侧时可能有较大离散误差。应固定采样点物理位置并加密网格，检查净距、
host_kd 和 max_internal_kd。网格整体的 balance_error_nm2 无法验证局部场。

far evaluates the leading radiation term F_nm exp(ikR)/R about origin_nm,
where R is the probe radius from that origin. It is null at R = 0.
For a nonzero origin O, F_nm differs from the global [dipole](dipoles.md)
angular amplitude by exp(ik direction·O). max_phase_error_rad is the
largest absolute path phase discarded by linearizing the distance.
E_error and H_error compare radiation-only and complete scattered field
vectors. absolute is the norm of the complex difference and relative
divides by the complete scattered norm, null for a zero denominator.
Inspect absolute differences at radiation nulls.

far 以 origin_nm 为展开原点，按到该点的距离 R 计算首项辐射场
F_nm exp(ikR)/R。R 为零时返回 null。展开原点 O 非零时，F_nm 相对
全局[偶极](dipoles.md)角振幅多出因子 exp(ik direction·O)。
max_phase_error_rad 为线性化距离所舍去的最大绝对光程相位。
E_error 和 H_error 比较辐射近似与完整散射场。absolute 为复矢量差的模，
relative 再除以完整散射场模，分母为零时取 null。辐射零点附近应检查
绝对差。

| R (nm) | nearest_kr | Relative E error / 电场相对差 | Relative H error / 磁场相对差 |
| ---: | ---: | ---: | ---: |
| 100 | 1.181 | 1.24269 | 0.64619 |
| 10000 | 118.105 | 0.00847 | 0.00847 |

The table compares two evaluations of one discrete model. Tests check
both Maxwell curl equations by finite differences outside a lossy pair,
the analytic single-dipole axis, radial flux and complex far-field phase.
The sample cost after the solve is proportional to cells × probes.

表中对照同一离散模型的两种场计算。测试在一对有损与无损体素外部用
有限差分核对两条麦克斯韦旋度方程，并检验单偶极轴向解析解、径向能流
和远场复相位。求解后的采样耗时与体素数乘采样点数成正比。
