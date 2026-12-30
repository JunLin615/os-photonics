# Dispersive polarization delay / 色散偏振延迟

Run `node tests/pmd.cjs` with Node 18+ in the checkout.
在仓库根目录用 Node 18+ 运行上述测试。下例为合成数据。
The following resonant plate is synthetic.

```js
const solve = require('./os_photonics/pmd.cjs')
const input = {
  task:'pmd',solver:'anisotropic',side:'T',wavelength_nm:600,
  incident_n:1,substrate_n:1,relative_step:1e-4,
  layers:[{n_u:1,n_v:1.5,axis_deg:27,thickness_nm:600}]
}
const r = solve(input)
console.log(r.status,r.delay_extrema_fs,r.dgd_fs,r.incident_states,r.change_fs)
const glass = {model:'sellmeier',source:'synthetic',valid_nm:[400,800],terms:[[1.1,10000]]}
const dispersive = solve({...input,solver:'oblique',angle_deg:25,
  layers:[{axis:[1,1,0],n_o:glass,n_e:[1.6,0.01],thickness_nm:250}]})
console.log(dispersive.channels,dispersive.conditional_spread_fs)
```

## Input and reference / 输入与参考面

Choose [anisotropic](anisotropic.md) for normal incidence with n_u,n_v
or [oblique](oblique.md) for n_o,n_e and a 3D axis. Use side R or T.
All indices accept [materials](materials.md) constants, sourced tables
or analytic models. Exterior indices default to one and must be real
and positive throughout the stencil except for the absorbing load below. sources lists the entrance and exit
sources, then each layer in index_keys order. Keep original material
parameters and validity ranges alongside results.

正入射平面主轴选 [anisotropic](anisotropic.md) 的 n_u,n_v，三维轴向
选 [oblique](oblique.md) 的 n_o,n_e。side 选择 R 或 T。各折射率都可
使用 [materials](materials.md) 常数、附来源的表格或解析模型。外介质
默认折射率为 1，传播端口在全部采样点均须为正实数，反射侧可按下文使用有损负载。sources 依次记录入口、
出口和各层按 index_keys 排列的来源。另行保留材料参数及有效范围。

Hold the incident angle fixed as angular frequency ω varies. Use exp(−iωt),
ω = 2π × 299.792458 / wavelength_nm in rad/fs. The reflection plane is
the front face. Transmission goes from front to rear face. For incidence
cosine c and signed output direction cosine z, convert fixed tangential
electric matrices to local right-handed p,s power waves using

固定入射角改变角频率 ω。采用 exp(−iωt)，ω = 2π × 299.792458 /
wavelength_nm，单位 rad/fs。反射参考前表面，透射参考前后表面。
入射余弦为 c，出射带符号方向余弦为 z。将固定切向电场矩阵按下式
转为局域右手 p,s 功率波。

```text
J = √(n_out |z| / (n_in c)) diag(1/z,1) J_xy diag(c,1)
```

The output basis follows refraction at each sample. Delay includes the
chosen reference planes and material dispersion. No external propagation
or frequency-dependent detector projection is included.

输出基随各频点折射方向变化。延迟包含选定参考面和材料色散，未计
外部传播或随频率变化的探测器投影。

## Observable / 观测量

For a fixed unit input x and y = J x, the narrowband conditional delay
of the selected output is Im(y† J′x)/(y†y), with prime denoting d/dω.
Extremize this real quotient by diagonalizing the Hermitian output matrix
H = (B − B†)/(2i), B = J′ J⁻¹. Map each eigenvector back through J⁻¹
and normalize it for incident_states. delay_extrema_fs lists the extrema
in increasing order. conditional_spread_fs gives their difference.

单位固定输入 x 对应 y = J x，所选输出的窄带条件延迟为
Im(y† J′x)/(y†y)，撇号表示 d/dω。令 B = J′ J⁻¹，求厄米输出矩阵
H = (B − B†)/(2i) 的本征值即得到该实数商的极值。本征向量经 J⁻¹
映射并归一得到 incident_states。delay_extrema_fs 按升序给出极值，
conditional_spread_fs 为其差。

A lossy or polarization-selective port can have nonorthogonal input
extrema. Even a lossless multilayer can split power unevenly between
ports. dgd_fs is reported only for a resolved, locally scalar gain.
The center gain diattenuation (g_max − g_min)/(g_max + g_min) must
be ≤ 1e−9, with g the squared singular values of J. The eigenvalue
gap of (B + B†)/2 must be ≤ delay_tolerance_fs. Otherwise use the
conditional delay description. This is a local first-order observable.
It does not predict a distorted pulse peak or the proper delays of the
full scattering matrix. See [portdelay](portdelay.md) for unitary ports.

有损或偏振选择端口的极值输入可能不正交。即使无损膜系，也可能因
反射与透射分配不同而出现偏振相关增益。仅在数值通过且增益局部
为标量时输出 dgd_fs。以 J 的奇异值平方为 g，中心二向衰减
(g_max − g_min)/(g_max + g_min) 须 ≤ 1e−9，且 (B + B†)/2 的本征值
间隔须 ≤ delay_tolerance_fs。其他情形按条件延迟解读。这是一阶局部
观测量，无法预测畸变脉冲峰值或全散射矩阵的本征延迟。酉端口见
[portdelay](portdelay.md)。

## Diagnostics and limits / 判据与限制

- The angular frequency offsets are [−1,−½,0,½,1,1/√2] times
  h = ω relative_step. The default relative_step is 1e−4 (1e−9…0.05).
  The off-grid point can expose hidden wraps. Compare several step sizes
  near resonances. The checks cannot exclude all aliasing or roundoff.
- channels[output][input] gives scalar group delay from phase increments.
  Magnitude below amplitude_floor (default 1e−10) gives undefined_phase.
  Large increments or the off-grid phase discrepancy give large_step.
- material_knot suppresses derivatives across any interior table sample.
  No table extrapolation is permitted. A change in exit propagation
  regime gives exit_cutoff for reflection. Evanescent transmission is
  rejected.
- rank_unresolved suppresses inversion if the smallest sampled amplitude
  gain falls below the floor or below 1e−8 times the largest. large_step
  also suppresses inversion-based delays when the maximum Frobenius
  excursion ‖(J_sample − J_center) J_center⁻¹‖ reaches 0.5.
- change_fs compares H at central steps h and h/2 in Frobenius norm.
  Above delay_tolerance_fs (default 0.001 fs), step_sensitive keeps
  estimates for diagnostics only. Near degeneracy, incident_states is
  null if the spread is ≤ max(2 change_fs, 1e−10 fs).

采样角频率偏移为 [−1,−½,0,½,1,1/√2] 乘 h = ω relative_step，默认
relative_step 为 1e−4（范围 1e−9…0.05）。非等距点可识别部分整周
相位绕转。共振附近应比较多个步长，仍需防范混叠和舍入误差。
channels[输出][输入] 按相位增量计算单通道群延迟。振幅低于
amplitude_floor（默认 1e−10）标记 undefined_phase。相位增量或非
等距点偏差过大时标记 large_step。

区间内部存在表格节点时 material_knot 停止求导，禁止外推。若出口
传播状态变化，反射端标记 exit_cutoff，倏逝透射直接拒绝。最小采样
振幅增益低于阈值或低于最大值的 1e−8 倍时标记 rank_unresolved。
相对矩阵变化 ‖(J_sample − J_center) J_center⁻¹‖ 的 Frobenius 范数
达到 0.5 时也停止计算矩阵延迟。change_fs 为步长 h 与 h/2 所得 H
之差的 Frobenius 范数。超过 delay_tolerance_fs（默认 0.001 fs）
则 step_sensitive，仅供诊断。极差不超过 max(2 change_fs, 1e−10 fs)
时不指定近简并输入态。

At simultaneous resonances in the first example, each nondispersive
axis has delay (1+n²)d/(2c₀) including internal reflections. The two
delays are 2.001385 and 3.252250 fs and the difference is 1.250865 fs.
Tests also use an analytic group index, lossy isotropic film phase slopes,
a twisted stack and hidden integer phase wraps.

首例两轴同时谐振，计入内部多次反射后各无色散轴延迟为
(1+n²)d/(2c₀)，分别约 2.001385 与 3.252250 fs，差 1.250865 fs。
测试还核对解析群折射率、有损各向同性膜系相位斜率、扭转层组和
隐蔽的整周相位绕转。

## Mixed crystal spectra / 混合晶体色散

With solver oblique, use any sequence of [oblique](oblique.md) layer
types. layer_index_keys lists the order of each layer's spectral indices.
index_keys retains a common list when possible and becomes null for mixed
layouts. The material sources and sampled values use the corresponding
layer order. Axes and bias directions are constant over the sampled band.
Tabulated slope changes remain subject to the pmd knot check.

```python
from os_photonics import solve
layer = dict(bias_axis=[0,0,1], n_plus=1.5, n_minus=1, n_parallel=1,
             thickness_nm=600)
case = dict(task="pmd", solver="oblique", side="T", substrate_n=1,
            wavelength_nm=600, layers=[layer])
print(solve(case)["result"]["delay_extrema_fs"])
```

合成圆偏振本征态正入射，两支均处于半波整数倍共振。空气两侧时，
透射相位对角频率的导数为 (1+n²)d/(2c)，对应约 2.001385 和 3.252250 fs。
[脉冲测试](../tests/polarpulse.cjs) 对两个入射态分别用有限带宽包络质心复核。
该解析式仅用于当前无色散共振点。

### Dispersive absorbing substrate

```sh
echo '{"task":"pmd","solver":"oblique","wavelength_nm":600,"side":"R","relative_step":0.00001,"substrate_n":{"model":"lorentz","source":"synthetic","valid_nm":[500,700],"epsilon_inf":2,"terms":[[0.3,600,0.2]]}}' | python -m os_photonics
```

For oblique reflection only, a sourced index table or analytic model
may have positive extinction throughout the stencil. Each sample then
reports substrate_n as [n,k] and exit_q2 as null. A transition between
absorbing and lossless samples stops the estimate (load_transition or
material_knot). The returning beam propagates in the real incident medium.
This is a phase slope of the reflected signal at the entrance. No delay
is assigned to a transmitted beam at infinity.

In the synthetic normal-incidence example, writing x = ω/ω₀,
ε = 2 + 0.3/(1−x²−0.2ix). At x=1 the index is 1.5+0.5i and
dε/dx = −15−1.5i. The derivative of log r is (dε/dx)/(n(ε−1)),
independent of reflected p sign. Its imaginary part divided by ω₀ is
1.573049376 fs for both axes. The example uses an analytic oscillator
and makes no claim about any specific substrate.

### Oriented resonances

PMD and polarpulse also accept oblique layers with
[oriented_lorentz](oblique.md). In this case layer_index_keys labels
the entries of indices as susceptibility[i] (complex dimensionless
oscillator coefficients in input order). Keep the supplied directions
and ε∞ with them. In general the axes need not be orthogonal and no
fixed real principal frame is assumed. Each sample must be within the
specified validity range.

```python
from os_photonics import solve
import json
with open("examples/crystal_analyzer.json") as f:
    stack = json.load(f)["stack"]
print(solve(dict(stack, task="pmd", solver="oblique", side="T",
                 wavelength_nm=600))["result"]["delay_extrema_fs"])
```

For this synthetic orthogonal pair the extrema are 1.21294 and 1.53302
fs. [Pulse tests](../tests/polarpulse.cjs) compare an equivalent model
in principal coordinates and the centroids of 81-bin pulses along the
two diagonals. General lossy extrema need not be orthogonal. The two-port pulse path uses real constant exterior indices. See [pulse returns](polarpulse.md) for an absorbing load.
