# Symmetric directional coupler / 对称定向耦合器

```js
const coupler = require('./os_photonics/coupler.cjs');
const core_mask = Array.from({length:13},(_,j) =>
  Array.from({length:19},(_,i) => Number(Math.abs(j-6)<=2 && Math.abs(Math.abs(i-9)-3)<=1)));
const result = coupler({wavelengths_nm:[1000],length_nm:50000,spacing_nm:500,
  n_core:1.47,n_clad:1.45,core_mask,refine:true});
console.log(result.samples[0].cross_power, result.samples[0].refined.cross_power);
```

For these synthetic guides, cross power changes from 0.12362 to 0.13458
when halving the pitch. The associated exchange length changes from
218.60 to 209.09 µm. Refine further and enlarge the cladding window
before making design decisions. Run `node tests/coupler.cjs` for
phasor recombination, parity, material coverage and exchange checks.

合成双芯算例的网格间距减半后，交叉端功率比例从 0.12362 变为 0.13458，
首次完全交换长度从 218.60 变为 209.09 µm。设计前应继续细化并扩大包层窗口。
上述测试可复核相量合成、奇偶性、材料范围和交换长度。

## Geometry and scope / 几何与适用范围

Use the [scalar channel](channel.md) grid with a binary core_mask[y][x].
On each side of x = 0, ones form a single four-connected core.
The two halves must mirror exactly with zero cladding at the rim and
in the central column (two columns for even width). Ones select n_core,
zeros n_clad. Supply positive real indices or sourced, strictly ordered
tables such as `{"source":"synthetic","samples":[[900,1.471,0],[1500,1.465,0]]}`.
Linear interpolation uses vacuum wavelength in nm. No extrapolation.
A sample outside either table or the positive weak-guidance domain
has an explicit status. solved_count counts solved primary grids only.

采用[标量通道](channel.md)网格和二值 core_mask[y][x]。在 x = 0 两侧各有
一个四连通芯区，严格镜像。边缘和中间一列（偶数宽时为两列）必须为零。
1 和 0 分别取芯层和包层折射率。支持正实常数或带来源、波长递增的实数表，
按真空波长 nm 线性插值，禁止外推。超出材料范围或弱导适用域的点记录状态。
solved_count 仅统计原网格成功求解的点。

## Transfer and checks / 传输与检查

For exp(iβz−iωt) solve the two highest effective indices. Require a
resolved splitting and profiles e,o with x reflection M satisfying
‖e−Me‖ and ‖o+Mo‖ ≤ parity_tolerance (default 1e−4).
A second mode odd in y but even in x fails this test. Choose the sign
of o so (e+o)/√2 concentrates on the left. localization is the fraction
in that half plane, splitting a central column equally. A value near
0.5 indicates poorly separated channels. No single-mode guarantee is
made for either guide. Check additional orders with channel.

Take a unit excitation in (e+o)/√2 at z = 0. The through and cross
complex amplitudes [real, imaginary] at length_nm are the half sum and
half difference of exp(iβe L) and exp(iβo L). The cross basis is
(e−o)/√2. The beat length is λ/(ne−no), and coupling_length_nm is
half that length. through_over_cross_dB gives 10 log10 of the power
ratio and is null when either amplitude is below 1e−14. This two-mode
projection excludes access transitions, reflections, polarization
conversion, bend loss and radiation.

取 exp(iβz−iωt)，要求前两阶模式有效折射率之差可分辨，且关于 x 反射的
偶、奇误差均不超过 parity_tolerance（默认 1e−4）。若第二模仅沿 y 为奇，
则拒绝计算交换。选择奇模符号使 (e+o)/√2 集中于左侧，localization 给出其
左半平面占比，中间列平分。接近 0.5 表示两通道分离差。应另用 channel 检查高阶模。

在 z = 0 以单位振幅激励左侧组合模，长度 length_nm 处直通和交叉端的复振幅
分别为两个传播相量之和、差的一半。拍长为波长除以有效折射率差，
首次完全交换长度为半拍长。直通与交叉功率比用 dB 表示，任一振幅小于
1e−14 时为空。此模型忽略接入过渡、反射、偏振转换、弯曲损耗和辐射。

residual_scale_n sums the two first-order residual scales δ(n²)/(2n).
It excludes scalar approximation and mesh errors. The optional refine
flag replaces each pixel with 2×2 identical pixels at half pitch.
Initial grid dimensions are limited to 32 per axis with refinement,
65 otherwise. mesh_delta gives absolute differences when both solves
succeed. Boundary placement also shifts slightly with pixel refinement.
Use separate padding checks and inspect the larger modal edge_fraction.

residual_scale_n 汇总两模由迭代残差得到的一阶尺度，不含标量近似和网格误差。
refine 将每个像素替换为 2×2 个同值像素，间距减半。开启时原网格每轴最多 32 点，
否则最多 65 点。两次求解均成功时 mesh_delta 给出绝对变化。加密也会略微改变零场
边界位置，应单独增加包层留边并查看两模中较大的 edge_fraction。
