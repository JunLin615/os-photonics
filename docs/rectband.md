# Finite-band modal interference / 有限带宽模态干涉

```js
const rectband=require('./os_photonics/rectband.cjs');
const input={wavelength_nm:1550,n_core:3.48,n_clad:1.44,core_nm:[500,220],
  length_nm:5000,incident_sqrt_W:[[1,0],[1,0]],bandwidth_THz:10,degree:8,intervals:4};
const r=rectband({...input,interface_check:true});
console.log(r.status,r.fine.visibility,r.fine.plus_W,r.fine.minus_W,
  r.frequency,r.basis,r.shifted,r.compensation);
const audit=r.interface_check;
console.log(audit.coarse.plus_W,audit.fine.plus_W,audit.plus_interval_W);
```

## English

Use the straight open [rectphase](rectphase.md) guide with constant real
indices. The two modal inputs have a fixed coherent ratio at every frequency.
incident_sqrt_W is a pair of complex amplitudes whose squared magnitudes
give the **band-integrated** powers in watts. The spectral density is flat
per unit frequency, with full width bandwidth_THz centered at the frequency
of wavelength_nm. The fractional width is in [1e-10,0.25]. A slow detector
integrates intensities across frequencies. There is no cross-frequency
beating, material dispersion, or junction loss in this model.

Apply an extra delay_fs and phase_rad (both default zero) in the Ey arm.
With exp(−iωt), the relative phase is

    φ(f) = phase_rad + 2π f delay_fs × 0.001 − (βx − βy) L

for f in THz. fine.gamma is the mean of exp(iφ). coherence_W is the input
product Ex* Ey times gamma. Denoting this complex value by C, stokes_W is
[P, Px − Py, 2 Re C, 2 Im C]. plus_W and minus_W are P/2 ± Re C at the
two output ports of an ideal equal-weight modal combiner. Fringe visibility
under a uniform phase scan is 2|C|/P. The degree of polarization is the
length of the last three Stokes components divided by P. These refer to
the modal basis, with a consistent input and analyzer convention at each
frequency. A single occupied channel has zero fringe visibility and unit
degree of polarization.

Choose even intervals from 4 to 16 (default 4). Use a fixed physical
Hermite scale across frequency. Require binding witnesses and adjacent
same-parity magnetic overlaps of at least 0.99. A failed check withholds
the affected average. For each interval integrate the **unwrapped linear**
phase exactly as exp(i midpoint phase) sinc(half phase change), with
sinc(x)=sin(x)/x. Even a full cycle between two equal endpoint phasors
therefore contributes zero. max_midpoint_error_rad measures observed
phase curvature against the coarser grid. Unseen variation can remain.

frequency, basis and shifted compare the fine result to every other
frequency point, two fewer Hermite orders, and 35% wider functions.
Signed differences use fine minus comparator. compensation fits a linear
delay to the unwrapped propagation difference by least squares at sample
nodes. It then sets the residual phase for maximum plus power, or null
when modulation is negligible. Replace both delay_fs and phase_rad with
these settings to replay. The fitted delay need not maximize visibility.

The synthetic 10 THz case gives visibility 0.963828 and powers 1.884881 W
and 0.115119 W. A fitted delay of 14.899 fs gives visibility 0.999939 on
the same grid. Frequency refinement shifts plus power by −0.001768 W,
but changing degree 6 to 8 shifts it by +1.232088 W. This setting is
sensitive to the transverse model. Run node tests/rectband.cjs for analytic
sinc fringes, full-cycle cancellation, replay and the monochromatic limit.

## 中文

沿用 rectphase 的无色散直波导，入射复振幅模方表示两个模态在整个频带内的功率，
单位 W。以真空波长对应的频率为中心，bandwidth_THz 为全宽，功率谱密度按频率
均匀。每个频点两模态保持相同比例和相干关系，慢探测器跨频率累加强度。
Ey 通道可附加 delay_fs 和 phase_rad，正号约定如上。输出为理想等权模态合束器的
两路功率。Stokes 和偏振度定义在模态基中，单通道有光时偏振度为一，可见度为零。

intervals 为 4 至 16 的偶数，默认 4。固定物理基函数尺度，逐频检验两个模态均
有导模证据及相邻磁场重叠至少 0.99。检验失败时不返回对应平均量。对未绕回相位
做分段线性解析积分，即使端点相量一致，也能检出区间内整周相消。中点偏差
衡量已观测曲率，不能排除遗漏变化。frequency、basis、shifted 分别对比频率网格、
基函数阶数和尺度，差值取细解减对照。compensation 给出按采样点拟合的附加延时
及最佳常相位，回放时替换两个参数。延时拟合不保证全局最优。

合成例可见度 0.963828，两路功率 1.884881 W 和 0.115119 W。14.899 fs 的拟合
延时使本组采样的可见度达到 0.999939。频率加密时正端功率变化 −0.001768 W，
而基函数从 6 阶增至 8 阶改变 +1.232088 W，结果仍明显受横截面离散影响。

## Independent interface check / 独立界面检验

Set interface_check to true for a tracked band. At every node a second
magnetic trial solves the two reflection sectors using piecewise cubic
Hermite functions. The original basis uses global Hermite **functions**
with Gaussian tails. The new basis uses local polynomial interpolation of
values and derivatives. Use the same divergence-free field construction.
Place one or two elements across each core half-width and add knots at
distances 1 and 5 in units of λ/(2π n_clad) outside the core. Vanishing
value and slope at the last knot permit zero extension on the whole plane.
The four-point Gauss rule exactly integrates polynomial products on each
element. Recover a negative direction from the failed Cholesky pivot and
recheck its quadratic form at a slightly lower index. Missing witnesses
suppress that spline prediction. Both spline spectra use the original
piecewise linear phase integration.

For the **leading index in each sector**, take the largest available
numerical witness as lower limit. Extend the core separately along x and
y to form two enclosing slabs. Retaining mirror parity across each slab,
the sector with even normal electric field admits even TM and odd TE.
Its upper limit is max(TM0, TE1), ignoring missing branches. The opposite
sector uses max(TE0, TM1). Lateral propagation can only reduce the axial
index. Keep the smaller slab limit. Subtract intervals with opposite
endpoints before multiplying by k₀L to obtain phase_interval_rad.

Between sample nodes, increasing frequency enlarges the normalized
rectangle in vacuum-wavelength units. The inverse-permittivity curl
form cannot increase, so the largest bound index per sector cannot
decrease. Combine the lower limit at the low-frequency edge with the
upper limit at the high-frequency edge. Evaluate the analyzer phase
range over both frequency endpoints and both resulting index difference
endpoints. Integrating the smallest and largest possible cosine per
interval gives plus_interval_W, even with hidden phase cycles. This is
a conservative numerical enclosure under the leading-sector and
constant-index assumptions, without interval arithmetic for roundoff.
It does not apply to an arbitrary higher mode followed through a crossing.

In the example, spline plus power moves from 1.36568 to 1.40954 W.
At band center both spline indices shift by about 0.054, largely cancelling
in the phase difference. The allowed center phase spans 6.401 to 23.508 rad
and the allowed plus power still covers 0–2 W. At 100 nm length the lower
power limit exceeds 1.8 W. The test checks axis exchange and the symmetric
TM slab dispersion independently.

启用 interface_check 后，用界面对齐的分片三次插值独立检验每个频点的两个扇区。
在半芯宽上分别取一格和两格，包层节点距界面为 λ/(2π n_clad) 的 1 倍和 5 倍，
最外节点的值与导数均为零，可在全平面零延拓。每段四点高斯积分，复核负方向。
取各类试探场中最高的数值见证作为该扇区最大有效折射率的下限。将芯层分别
沿两轴延长成平板，按法向奇偶性选取 TM0 与 TE1 或 TE0 与 TM1 中较高者，
再取两个平板上限中较小者。两偏振的区间按相反端点相减得到相位范围。

无色散时，频率越高，以真空波长计的芯层越大，磁场旋度能量形式不会增加，
故各扇区最大折射率不会下降。逐频段取低频下限和高频上限，结合延迟相位，
累加余弦极值界定平均功率。仅适用于扇区首模，未对浮点舍入作区间证明。
示例中分片基加密使正端功率由 1.36568 变至 1.40954 W。中心相位区间仍达
6.401 至 23.508 rad，功率范围覆盖 0 至 2 W。缩短至 100 nm 时下限超过 1.8 W。
