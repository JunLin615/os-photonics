# Flanged rectangular waveguide / 无限法兰矩形波导开口

```js
const rectopen=require('./os_photonics/rectopen.cjs');
const input={wavelength_nm:1000,box_nm:[750,400],n_guide:1.2,n_exterior:1,polarization:'Ey'};
const r=rectopen(input);
console.log(r.fine.r,r.fine.R,r.fine.radiated_W);
const grid=x=>Array.from({length:3},()=>Array(12).fill([x,0]));
const receive={na:0.9,inner_na:0.4,azimuth_rad:[0,Math.PI/2],ex:grid(0),ey:grid(1)};
const q=rectopen({...input,receive}).receive_mode;
console.log(q.eta,q.collected.stokes_W,q.delta_eta,q.basis_delta_eta);
const launch={...receive,offset_nm:[180,-110,300],rotation_rad:0.4};
const v=rectopen({...input,receive:launch}).receive_mode;
const d=v.alignment;
console.log(v.eta,d.phase_only_eta,d.rotation_eta,d.rotation_delta_rad,d.eta_gradient_per_nm);
```

## English

A homogeneous nonmagnetic guide of index n_guide at z < 0 ends flush
in an infinite PEC flange. The half-space z > 0 has index n_exterior.
box_nm is full [x,y] width, wavelength_nm is the vacuum wavelength.
Launch 1 W with exp(−iωt) at z=0. Ey selects TE10. Ex swaps axes, so
reported local harmonic indices always refer to TE10 incidence.
The electric reflection coefficient preserves the transverse basis on reversal.
The fields at the mouth are solved, including excited evanescent modes.

Use real positive indices, n_exterior ≤ 3, aspect ratio ≤ 8 and sides at
most two wavelengths in vacuum and both media. Require propagating incidence
and avoid all retained guide cutoffs. harmonics L (2–5, default 3) includes
odd m and even n through L in the excited symmetry sector. Use TE for n=0
and both TE and TM for n>0. Other symmetry sectors decouple. The flange and
perfect walls are essential. This is a narrower problem than coupling a
dielectric-core port to open space.

### Matching and normalization

Use RMS-normalized transverse electric patterns. In units of 1/Z₀ the guide
admittances are b and n_guide²/b for TE and TM, with b=β/k₀ positive real
or positive imaginary. With incident coefficient one, solve

    (Y_guide + Y_open) e = 2 Y_guide e₁
    r = e − e₁ .

The reflected power of a mode is |r_j|² Re(Y_j)/Y₁ W. fine.r is the leading
amplitude [real,imaginary], fine.R sums all reflected powers for 1 W input.
The retained evanescent amplitudes affect matching even with zero net flux.
fine.load is the open admittance diagonal for the incident pattern alone.
fine.prescribed_W is the radiation with its incident trace imposed unchanged,
as in [rectpupil](rectpupil.md) for a homogeneous interior.

In transverse Fourier coordinates normalized by k₀, use each pattern's
area-average transform, split into radial P and azimuthal S amplitudes.
Write t for the absolute axial wavenumber divided by k₀. The plane-wave
admittance times the radial Jacobian gives these matrix integrands per
dt dφ, multiplied by area/λ₀² and integrated in all quadrants.

    propagating      n_ext² P Pᵀ + t² S Sᵀ
    evanescent     i(−n_ext² P Pᵀ + t² S Sᵀ)

The evanescent integral extends to twice tail (integer 6–32, default 12).
A second angular grid integrates the actual far-field flux.
basis, spectral and quadrature compare a lower harmonic limit, halved
evanescent range and coarser quadrature against fine. Signed delta_R
is fine minus comparator. Changing L by one may add several modes.

green solves the same aperture problem using an independent spatial load.
Lengths in vacuum wavelengths give the kernel −i exp(i2π n_ext r)/r,
weighted by n_ext² times pattern cross-correlation minus cross-correlation
of the transverse curls divided by (2π)². The rim has zero tangential E.
Analytic displacement correlations and two triangular substitutions
remove the singularity. Both methods share the guide basis and linear solver.

The synthetic example gives r ≈ 0.168004 + 0.188248i, R ≈ 0.063663 and
0.936337 W radiated versus 0.679465 W prescribed. The independent spatial
r differs by 0.000036, changing the modal limit by one shifts r by 0.006164.
Energy closure alone does not bound truncation. Run node tests/rectopen.cjs
for spatial and angular comparisons, the TE10 analytic autocorrelation,
a multimode reflection case, axis exchange and cutoff rejection.

## 中文

均匀无损非磁矩形金属波导在 z=0 处终止，齐平嵌入无限理想电导法兰，向 +z
均匀半空间辐射。box_nm 为横向全宽 [x,y]，波长为真空波长，时间因子
exp(−iωt)。Ey 取 TE10 入射，Ex 交换横轴，输出阶数始终按局部轴表示。
参考面在开口，沿用同一横向电场基定义反射振幅。此处内侧材料必须均匀。

要求外侧折射率不超过 3，长宽比不超过 8，边长不超过真空及两介质中的两个波长。
入射模须传播，保留模式不得正处截止。harmonics 默认 3，可设 2 至 5，
激励对称扇区内 m 奇、n 偶，n 为零时只保留 TE，其他同时保留 TE 与 TM。
tail 默认 12，可设 6 至 32，细解倏逝纵向波数上限为其两倍乘真空波数。

按上式联立开口电场，导波侧导纳与外侧角谱导纳相加，保留倏逝项。
fine.r 是首模复反射振幅，fine.R 汇总 1 W 入射下所有传播模反射。
fine.radiated_W 用另一套角网格积分，fine.prescribed_W 仅代表规定入射场迹时的辐射。
basis、spectral、quadrature 分别改变模态、倏逝截断、积分阶数。
green 独立用空间格林函数及解析相关积分重算导纳，沿用相同模基与线性方程求解器。

合成例总反射率约 0.063663，自洽辐射约 0.936337 W，给定端面场时仅为
0.679465 W。空间解的首模复振幅相差约 0.000036，模态上限改变一阶则相差
0.006164。能量闭合不能保证模态截断收敛。测试还覆盖高阶传播反射、
解析基模相关函数、横轴交换及截止拒绝。

## Reciprocal illumination / 互易接收

```python
from os_photonics import solve
q = solve({"task": "examples"})["rectopen"]
a = solve(q)["result"]["receive_mode"]
print(a["eta"], a["pixel_limit"], a["cone_limit"])
print(solve(dict(q, receive=a["matched"]))["result"]["receive_mode"]["guided_W"])
```

receive.na spans 0 < NA ≤ n_exterior. ex,ey are rectangular complex arrays
of **angular power amplitudes** (√W/sr^(1/2)), not electric fields in V/m.
Rows cover equal intervals in 1−cos θ from the axis to the NA edge.
Azimuth columns are centered on 2πj/M, j=0…M−1. The outward ray is
(sin θ cos φ, sin θ sin φ, cos θ). Illumination travels in the opposite
direction. Rotate the input x,y components into radial and azimuthal
coordinates, using the outward p,s electric axes for both directions.

By reciprocity the amplitude delivered to the selected mode is the
bilinear integral against its radiated field per square root of solid
angle, with the reference phase at the center of the opening. The
outgoing radial and azimuthal factors are P and cos θ S, multiplied by
√(w h n³/Y₁) with dimensions in vacuum wavelengths and actual solved
mouth coefficients. The arbitrary overall phase does not affect power.
The time-reversed pixel average, normalized to one watt, is matched.
No other guide input is present. guided_W counts only the selected mode.

全半球 3×12 均匀 y 输入的效率约 0.75811。优化各像元复矢量后
pixel_limit 约 0.91462，连续控制的 cone_limit 约 0.93634，后者等于
独立全半球辐射积分。delta 指每像元两轴 6 点与 3 点高斯积分之差。
像元内积分收敛不代表导模阶数或倏逝谱尾已经收敛。

## Annular sectors and polarization / 环形扇区与偏振

The JavaScript example above collects one quadrant of an annulus.
receive.inner_na defaults to zero and must be smaller than receive.na.
Rows now cover equal intervals of cos θ between those two edges, ordered
from smallest to largest θ. Optional azimuth_rad = [start,end] sets
**edges** in radians, measured from +x toward +y. Use |start| ≤ 2π and
a positive span up to 2π. With explicit edges, column j is centered at
start + (j+1/2)(end−start)/M. Omitting the interval retains the original
full circle with column 0 centered at zero. matched retains the aperture.

collected reports radiation for a 1 W guide drive. radial_W and azimuthal_W
resolve the local p and s components. Rotate them into pupil coordinates
X = p cos φ − s sin φ, Y = p sin φ + s cos φ before integrating x_W, y_W
and stokes_W. The Stokes convention is the angular integral of

    [ |X|² + |Y|², |X|² − |Y|², 2 Re(X*Y), 2 Im(X*Y) ].

This uses transported axes, as for an ideal polarization-preserving
collimator. The first element equals cone_limit for this 1 W drive.
For the reciprocal input, amplitude_sqrt_W is the complex overlap in the
radiated-spectrum phase convention above. Its modulus squared is guided_W.
delta_stokes_W compares the two angular quadratures. basis_delta_eta,
basis_delta_cone and basis_delta_stokes_W subtract the lower guide order
from the fine result at equal pixel quadrature. Neither bounds spectral-tail
error. Test independent angular power closure, mirrored Stokes signs and
the analytic small-NA slope with node tests/rectopen.cjs.

上方示例接收 NA 0.4 至 0.9 的第一象限扇区。inner_na 默认零，须小于 na；
行按 cos θ 等分，由内向外。azimuth_rad 可指定从 +x 向 +y 的起止边界，
单位 rad，正跨度至多一周。指定后首列中心位于起点后半格，省略则保持原本
首列中心在零的整圆约定。matched 保留孔径设置。

collected 按波导端 1 W 激励给出局部径向、方位功率，以及把各方向电场旋回
入瞳坐标后的 x、y 功率和上式定义的 Stokes 向量。互易输入的复重叠为
amplitude_sqrt_W，模方等于 guided_W。示例收集 0.130892 W，均匀 y 偏振
接收效率约 0.121306，角积分加密变化约 5.8×10⁻¹¹，导模阶数变化约 0.000186。
两种差值均不能代替倏逝谱尾检验。测试含互补孔径功率闭合、镜像扇区交叉项变号
和独立小 NA 斜率。

## Alignment / 相位与偏振对准

Set receive.offset_nm = [dx,dy,dz] or receive.rotation_rad to request
receive_mode.alignment. Missing values default to zero. Translate the
incoming beam relative to the fixed opening, with no change to angular
support. For the outward direction d, the incoming wave is proportional
to exp(−ik d·r). Translation by D adds exp(+ik d·D), k=2π n_exterior/λ₀.
The axial carrier is retained. Rotate the transported Jones vector from
+x toward +y before projection. This is a polarization rotation about
the optical axis, with the spatial pattern fixed.

For a complex delivered amplitude A the derivative with respect to D_j
inserts i k d_j in the same integral. amplitude_gradient_per_nm gives
the three complex derivatives in √W/nm, and eta_gradient_per_nm gives
2 Re(A* ∂A)/incident_W. delta_gradient_per_nm compares the two angular
quadratures. phase_span_bound_rad bounds phase variation in a pixel.
Above 2π, phase_sampling_warning flags possible aliasing. Subdivide
pixels with their original values and recheck convergence before use.

Two separate optima retain the supplied angular support and offset.

* phase_only multiplies both components of each pixel by the same unit
  phasor to align its complex contribution with the positive real axis.
  Replay this object as receive to attain phase_only_eta with unchanged
  incident power and local polarization.
* rotation_delta_rad is the extra global rotation to add to rotation_rad.
  The amplitude becomes A cos δ + B sin δ, where B uses the same input
  rotated another π/2. The top eigenvalue of the real two-component
  power form gives rotation_eta. rotation_contrast is its eigenvalue gap
  in efficiency units. A gap below the numerical threshold gives a null
  angle. This optimum leaves pixel phases unchanged.

The example gives eta 0.074418, phase_only_eta 0.092224 and rotation_eta
0.098856 at an added −0.520387 rad. Neither result assumes joint control.
The existing matched output allows arbitrary complex vector pixel weights.

设置 receive.offset_nm（入射光束相对固定开口的三轴位移，单位 nm）或
receive.rotation_rad（入瞳偏振从 +x 向 +y 旋转，单位 rad）即可启用 alignment。
缺省为零。位移相位采用上式正号，保留轴向载波，光束角域不变。
复振幅和效率梯度均按 x、y、z 顺序返回。像元相位跨度上界超过 2π 时，
须保持原场值细分像元并复核收敛。

phase_only 保持各像元强度与偏振，只改变公共相位，可直接作为 receive 回放。
rotation_delta_rad 则只给整体偏振的附加转角，相位不变；旋转不影响效率时
角度返回 null。上例初始效率 0.074418，单独调整像元相位可达 0.092224，
单独追加 −0.520387 rad 转角可达 0.098856。两项分别优化，不能叠加。

## Centered dielectric port / 居中介质芯端口

```js
const rectopen=require('./os_photonics/rectopen.cjs');
const grid=x=>Array.from({length:3},()=>Array(12).fill([x,0]));
const input={wavelength_nm:1000,box_nm:[750,400],n_exterior:1,polarization:'Ey',
  guide:{core_nm:[450,200],n_core:1.8,n_clad:1.2},
  receive:{na:0.9,uncertainty:{phase_rad:0.05,rotation_rad:0.1},ex:grid(0),ey:grid(1)}};
const r=rectopen(input);
console.log(r.fine.R,r.fine.radiated_W,r.receive_mode.amplitude_sqrt_W,
  r.receive_mode.eta,r.receive_mode.sensitivity);
```

Give guide in place of n_guide for a centered dielectric core in the
same perfectly conducting guide and infinite flange. Use full core_nm
dimensions strictly inside the box and real n_core ≥ n_clad > 0.
The size restriction uses n_core. The selected incident wave is the
leading hybrid mode of the requested symmetry sector. Compare the
lead index with cladding separately. A box port can propagate below
the cladding index. This geometry differs from an isolated dielectric
channel in infinite cladding.

Reuse the [rectfacet](rectfacet.md) outgoing impedance Z in the local
frame, with U = (−Ey, Ex)/Z₀. For local TE/TM pattern coefficients
X,Y, the corresponding columns of T are (−Y,X), omitting the absent
zero-order component. Form the aperture admittance Tᵀ Z⁻¹ T, and
drive it with twice the magnetic trace of the 1 W mode in the same
basis. The leading electric harmonic is real positive. Multiply by
fine.lead.rectfacet_sign to use the same-order rectfacet port gauge.
The spatial and spectral exterior impedances share the same lead.

fine.trace contains solved electric pattern coefficients in local
(m,n) order, increasing odd m then even n, TE before TM. Multiply
by √(2 Z₀ / box area in m²) for peak V/m. These are expansion terms,
so their individual moduli squared do not represent modal powers.
fine.r projects the reflected field onto the selected mode, other_R
contains the remaining net reflected power. prescribed_W reports the
radiation of the unchanged projected trace. [rectpupil](rectpupil.md)
uses a given trace and a different input normalization. Supply angular
power amplitudes as in the reciprocal illumination section above.

Optional receive.uncertainty gives nonnegative absolute phase_rad and
rotation_rad bounds up to π for each pixel. Each pixel gets a common
complex phase and a real Jones rotation, with power unchanged. Its
complex contribution changes from A to exp(i p)(A cos q + B sin q)
where B uses a 90° rotation. Sum the triangle bounds
(2 sin(pmax/2) + 1 − cos qmax) |A| + sin(min(qmax,π/2)) |B|.
The resulting sensitivity disk gives eta_interval (also capped at
pixel_limit) and phase_error_rad. Phase is indeterminate if the disk
contains zero. This deterministic bound applies to the discrete receiver.
Compare angular_amplitude_delta_sqrt_W and basis_amplitude_delta_sqrt_W
separately. No statistical independence or numerical accuracy is assumed.

The example gives R 0.105483 and radiated power 0.894517 W under 1 W
guide drive. Reciprocal input gives amplitude [1.464313,0.197830] √W,
efficiency 0.615998, interval [0.540846,0.657453] and phase error at
most 0.06303 rad under the specified perturbations. The harmonic
change in imaginary amplitude is about 0.00944 √W.

使用 guide 代替 n_guide，矩形芯居中，外壁与无限法兰仍为理想导体。
采用 rectfacet 出射阻抗，旋转到开口电场正交基后与半空间导纳联立。
首个横向电场谐波取实正，乘 fine.lead.rectfacet_sign 可转换到同阶
rectfacet 参考相位。fine.trace 为场展开系数，不能把模方逐项当作功率。
此模型保留金属侧壁，不代表无限包层中的独立介质芯。

receive.uncertainty 指定每个像元共同相位和实偏振旋转的绝对误差上限，
单位 rad。按上式求复振幅误差圆盘，若包含原点则不报告相位误差。
离散模型的扰动界与积分和基函数变化分开记录。示例发射 1 W 时反射率
0.105483，辐射 0.894517 W。接收效率 0.615998，扰动区间
[0.540846,0.657453]，相位误差上限约 0.06303 rad。谐波加阶使接收
振幅虚部变化约 0.00944 √W。入瞳使用角功率幅度，不能直接代入 V/m。

## Instrument return / 仪器接口往返

```js
const rectopen=require('./os_photonics/rectopen.cjs');
const grid=x=>Array.from({length:3},()=>Array(12).fill([x*1e-6,0]));
const input={wavelength_nm:1000,box_nm:[750,400],n_exterior:1,polarization:'Ey',
  instrument:{length_nm:180,guide:{core_nm:[360,180],n_core:2.25,n_clad:1.35}},
  guide:{core_nm:[450,200],n_core:1.8,n_clad:1.2},
  receive:{na:0.9,uncertainty:{phase_rad:0.05,rotation_rad:0.1},ex:grid(0),ey:grid(1)}};
const r=rectopen(input);
const q=r.roundtrip;
console.log(q.full.guided_W,q.direct.guided_W,q.single.guided_W,
  q.reciprocity_error_normalized,q.basis_delta_eta);
```

Supply guide and receive as above. Optional instrument connects the
uniform guide section behind the aperture to a different semi-infinite
instrument guide in the same PEC box. Both cores are centered. The
junction is at z = −instrument.length_nm. The original receive_mode
and fine still describe the bare guide extended to infinity. Use
roundtrip for the connected port. Its leading mode has the same
positive electric harmonic convention at the junction. Use
port.rectfacet_sign when joining to the rectfacet gauge at equal order.

The transverse electric propagation operator is exp(i k₀ D L), where
D is P Z⁻¹ in the [rectfacet](rectfacet.md) notation rotated to the
aperture basis. Scaling and squaring propagates only the outward branch,
including evanescent decay. For that operator E, aperture reflection A
and guide junction reflection J seen from inside the finite section,
the backward wave at the aperture obeys (I − A E J E) b = b₀.
The direct drive b₀ projects the reciprocal incident pupil onto aperture
test functions before matching. For the reverse solve launch 1 W in
the instrument lead and close the feedback at the junction. Contract
its transmitted aperture trace against the same pupil. The two routes
use 8 and 6 Gauss points per pixel axis and share the material operators.
reciprocity_error_normalized divides their complex amplitude difference
magnitude by the square root of incident pupil watts.

| roundtrip result | section channels | multiple reflections |
| --- | --- | --- |
| full | all retained | included |
| direct | all retained | omitted |
| single | leading only | included |
| single_direct | leading only | omitted |

Each has amplitude_sqrt_W and guided_W in the selected instrument mode.
The three reduced calculations diagnose omitted paths. Their changes
include coherent interference and need not be positive. R and
higher_return_W refer to reverse 1 W excitation. basis_delta_eta compares
the fine and lower harmonic limits. sensitivity uses the reciprocal trace
and covers pixel errors alone. This model assumes lossless media, no
reflections farther inside the instrument and no absolute detector noise
or sensitivity model.

The synthetic 180 nm section gives 2.276 pW in full, 2.172 pW in direct
and 2.275 pW in single. The efficiency changes by 0.00351 with harmonic
limit. In the wider 1000 × 950 nm test over 0.02 W of the reverse drive
returns outside the selected port. Tests compare the one-mode result
to a scalar geometric series, a flush junction to the bare instrument
guide and matched leads to simple one-way and round-trip phases.

给定 guide 和 receive 后，instrument 可在开口后方接入另一半无限介质芯波导。
芯层同轴且共用金属侧壁，接口位于 z = −instrument.length_nm。
原有 fine 与 receive_mode 仍指未连接的开口，连接后的结果在 roundtrip。
直接照明先投影到开口试函数，反向检验从仪器端激励 1 W 后与入瞳相干积分。
两条路径共用材料算子，像元每轴分别采用 8 点与 6 点积分。

full 包含全部保留通道及往返，direct 关闭往返，single 仅让首模传播并保留往返，
single_direct 仅保留首模单程。它们的功率差含相干交叉项，不能当作独立损耗。
示例完整解为 2.276 pW，关闭往返为 2.172 pW，首模往返为 2.275 pW。
反向所得 R 含全部传播模，higher_return_W 为首模之外的反射功率。
数值误差与像元误差须分别核验。本模型没有加入探测器噪声或仪器深处的反射。
