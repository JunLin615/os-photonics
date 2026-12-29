# Vector HE11 port projections / 矢量光纤端口投影

```js
const fiberport=require('./os_photonics/fiberport.cjs');
const grid=x=>Array.from({length:8},()=>Array(12).fill([x,0]));
const input={wavelength_nm:1550,n_core:1.8,n_clad:1,radius_nm:350,
  focus:{na:0.9,n:1,focal_length_nm:10000,ex:grid(1),ey:grid(0)}};
const r=fiberport(input);
console.log(r.pupil_W,r.fine.forward,r.forward_to_pupil,r.backward_to_pupil,r.forward_delta);
for (const tilt_xy of [[0.25,0],[0,0.25]]) {
  const trial=fiberport({...input,tilt_xy,max_relative_drop:0.05});
  console.log(tilt_xy,trial.alignment);
}
```

## English

Use the [fiberhe](fiberhe.md) step-index fiber at one wavelength with
either a [focus](focus.md) pupil or weighted plane samples. By default both x and y
linear HE11 members are solved. See the optional higher modes below. The forward electric field is real
positive on its axis at the center. The reverse basis preserves transverse
E and reverses transverse H. For exp(−iωt) and unit-watt modal fields,

    a± = ∫ (E × Hm* ± Em* × H)·z dA / 4 .

forward and backward hold the x,y complex amplitudes in √W. The
corresponding powers sum the squared magnitudes within each direction.
For actual total tangential fields in a uniform fiber, these are port
projections. A field prescribed in another medium generally fails the
full boundary conditions. In particular, projecting a focus assumes that
trace on the fiber plane. The backward component is not a calculated
Fresnel reflection. Ratios to pupil power need not be efficiencies bounded
by unity. A physical entrance problem also needs reflected and radiation
channels. The scalar [fiberlaunch](fiberlaunch.md) has different inputs.

### Weighted trace

Provide source and samples, at most 16384 entries. Each uses point_nm
[x,y] relative to the fiber axis, positive weight_nm2 and E_V_m, H_A_m
arrays of peak phasors [real,imaginary] with at least the two transverse
components in order. Use area quadrature including the Jacobian, with
separate samples either side of the core boundary. The reference is the
common sample plane. Input H is mandatory. input_net_W integrates signed
Poynting flux. modal_window_W integrates each basis on that same grid.
Deviation from 1 W reveals missed tails or quadrature error. The code
does not renormalize cropped modes. unassigned_net_W is input net power
minus signed projected power. It may include truncation and interference
and cannot be assigned directly to absorption or radiation.

### Focus pupil

Supply focus without nested wavelength or points, up to 8192 pixels.
center_nm=[x,y,z] locates the fiber center and plane relative to the focus.
The transverse mode traces have angular orders zero and two. For one
order l, let F be the radial Bessel factor normalized to 1 at the core
radius. With q the transverse ray wavenumber times radius, put
B = F′(1) J_l(q) − q J_l′(q). The dimensionless integrals of
ρ F(ρ) J_l(qρ) are B/(q²−u²) inside and −B/(q²+w²) outside,
using the corresponding one-sided slope. Evaluate the removable q=u
limit by differentiation. Multiply by 2πa² and the angular factor
(−i)^l. Thus the cladding extends to infinity. q is limited to 120.

coarse uses the focus rays at pixel centers, including its −i phase and
aplanatic rotation. fine subdivides each angular pixel twice along both
axes at unchanged complex pupil values. Inspect forward_delta and vary
sampling. phase_sampling_warning only tests the center in focus.
The synthetic example has pupil power 3.37734×10⁻¹³ W and projected
forward and backward ratios 0.78105 and 0.02822. The forward ratio
changes by 0.00413 under angular refinement. Run node tests/fiberport.cjs
for independent real-space quadrature with displacement and complex
cross-polarization and a known bidirectional superposition.

## 中文

沿用 fiberhe 的圆形阶跃光纤，同时求 x 和 y 两个正交线偏振 HE11 模。
按上式积分，反向基保持横向电场并反转横向磁场。forward 和 backward
分别给出两偏振的复振幅，单位 √W。已知均匀光纤内总切向场时可作端口分解。
若指定另一介质中的焦场，则仅作给定端面场近似。后向分量不能视为端面反射，
投影功率与入瞳功率之比也不能直接作为物理耦合效率。

可提供 source 和至多 16384 个 samples。每点给出相对纤轴的 point_nm、
含雅可比的面积权重 weight_nm2 和横向复峰值场 E_V_m、H_A_m。务必在
芯包界面两侧分别积分。modal_window_W 与 1 W 的偏差反映截断或离散误差，
不按窗口重新归一。unassigned_net_W 为有符号余量，不能直接解释为损耗。

也可提供至多 8192 个像元的 focus 入瞳，顶层 center_nm 表示纤轴中心和
端面相对焦点的三维位置。按上式对零阶和二阶角谐波作全空间解析径向积分。
coarse 对应原始像元中心，fine 在两角方向各细分两份。示例入瞳功率
3.37734×10⁻¹³ W，前后向投影比例为 0.78105 和 0.02822，角积分加密
令前向比例变化 0.00413。测试覆盖双向已知叠加场和独立焦场面积积分。

## Tilt and displacement / 倾斜和位移

For focus only, tilt_xy = [tx,ty] gives **direction cosines** of the fiber
axis in lab coordinates, with positive longitudinal component. The plane
pivots at center_nm in lab coordinates. The mode axes rotate by the shortest
rotation taking +z into the fiber axis. Rotate each ray and both complete
field vectors into this frame before taking transverse components. The
Debye weights remain in the original pupil coordinates. Translation phase
is k times the lab ray dotted with center_nm. Nonzero tilt requires
tx² + ty² + (NA/n)² < 1 so the full pupil illuminates the front face.
The independently sampled trace option expects fields already in local
coordinates. The prescribed-field entrance approximation still applies.

Set max_relative_drop in [0,1) to compare this pose against zero offset,
zero tilt with the same pupil. relative_drop is one minus the ratio of
summed forward projected powers. Negative means improvement. This tests
one pose, with no assumption of monotonic loss or optimal centering.
drop_drift is the absolute coarse to fine change of this relative drop.
Status is within or outside, and unresolved if the distance to the target
is at most drop_drift or the center has a phase sampling warning. Also
unresolved with null drop if either centered forward ratio to pupil power
is at most 10⁻¹⁴ or no larger than the absolute centered refinement change.
These tests are sampling diagnostics. They cannot bound aliasing or
the effect of missing facet scattering.

For the synthetic x-polarized example above the two tilts give 5.583% and
4.570% drops. Increasing the input grid from 8×12 to 32×48 gives 5.643%
and 4.631%, preserving opposite decisions at 5%. The tilted, displaced
complex-pupil test integrates E and H on the rotated physical disk
independently of the angular transform.

仅 focus 支持 tilt_xy，给出纤轴在实验室坐标下的两个方向余弦，
轴向分量取正。端面绕实验室坐标 center_nm 旋转，模式基按从 +z
到纤轴的最小旋转确定。对每条光线的方向、电场和磁场做完整旋转，
保留原入瞳权重与中心平移相位。非零倾角要求 tx² + ty² + (NA/n)² < 1，
避免背入射。samples 则直接采用端面局部坐标。仍采用给定场近似。

可选 max_relative_drop 取 [0,1) 内数值。以同一入瞳零偏移零倾角为基准，
relative_drop 为前向两偏振投影总功率的相对降幅，负值表示改善。
每次只判定一个姿态，不假定中心最优或单调。若距限值不超过粗细网格降幅差
drop_drift，或中心相位采样告警，返回 unresolved。若任一基准投影比
不超过 10⁻¹⁴ 或其加密绝对变化量，降幅同时返回 null。该诊断不能界定混叠
或遗漏端面散射引入的误差。上述合成例沿 x、y 倾斜分别下降 5.583%、
4.570%，改用 32×48 入瞳后为 5.643%、4.631%，在 5% 限值两侧。
测试另以倾斜及偏移圆盘上的实空间电磁场独立积分核验复振幅。

## Higher modes in sampled fields / 采样场的高阶模分解

Set `include_higher: true` with samples and source to add the guided
[fiberhigher](fiberhigher.md) branches. The focus pupil path supports
HE11 only. The shared range is 0.8 ≤ V ≤ 5. Use mode_names for the
ordering of forward, backward, modal_window_W and beta_rad_per_nm.
The first two are HE11_x and HE11_y. Above cutoff TE01 and TM01 follow,
with positive azimuthal electric and magnetic fields respectively at
the core boundary. The reverse basis retains transverse E and reverses
transverse H in all four cases. The powers sum over all returned members.
higher_status is below_cutoff, cutoff_band or higher_modes_guided.
In the cutoff guard band single_mode is null and only HE11 is projected.

A finite window can create apparent backward waves. For real unit-power
transverse modes on the actual quadrature let

    Gᵢⱼ = Σ weight_m² (Eᵢ × Hⱼ)·z / 2 .

window_response.forward and .backward are (Gᵀ+G)/2 and (Gᵀ−G)/2.
Column i predicts amplitudes returned from unit forward input i.
max_forward_error and max_backward_leakage measure the largest absolute
entry of the departure from identity and zero respectively. These
matrices test sampling on the retained basis. No matrix inversion or
window renormalization is applied. Inspect each diagonal power
modal_window_W and independently refine and expand the samples, especially
for long cladding tails. Other hybrid modes, radiation, evanescent fields,
interference and sampling errors can affect the signed unassigned_net_W.
It does not measure radiation loss.

Run `node tests/fiberport.cjs` for a synthetic 1550 nm example with
500 nm radius and indices 1.8 and 1. At the common sample plane the
forward amplitudes are (0.5, 0.2i, 0.3+0.4i, −0.5+0.1i) and backward
(0.2i, −0.1, 0.2−0.1i, 0.3i) in √W. This gives 0.80 W forward,
0.19 W backward and 0.61 W net. The HE11-only residual of 0.37 W
falls below 3×10⁻⁹ W with all four members. Removing one quadrant gives
about 0.0393 maximum spurious backward amplitude per unit forward input.
A separate imposed third angular harmonic retains a 1 W residual.

在 samples 和 source 接口设置 `include_higher: true`，按是否导引加入
fiberhigher 的两支模式。focus 入瞳仍仅支持 HE11。共同范围为 0.8 ≤ V ≤ 5。
按 mode_names 读取复振幅、窗口功率和传播常数，顺序为 HE11_x、HE11_y，
越过截止后追加 TE01、TM01。两者在芯边界分别取正的方位电场、磁场。
全部反向模式保持横向电场并反转横向磁场。总功率包含所有返回成员。
截止保护带内 higher_status 为 cutoff_band，single_mode 为 null，仅投影 HE11。

上式按实际采样求积。window_response 中前后向矩阵第 i 列预报输入单位正向
第 i 模所得振幅。max_forward_error 和 max_backward_leakage 分别为相对单位阵、
零阵的最大绝对元素偏差。仅诊断所选基组，不反演或重新归一。需逐模检查
modal_window_W，独立加密并扩展窗口，尤其留意近截止的长包层尾部。
其他混合导模、辐射、倏逝场、干涉和求积误差都会影响有符号余量，
不能从中直接读出辐射损耗。

上面的合成叠加例前向 0.80 W、后向 0.19 W、净功率 0.61 W。加入两支高阶模后，
HE11 的 0.37 W 未分配余量降到 3×10⁻⁹ W 以下。去掉一个象限后，单位正向输入
可产生约 0.0393 的最大假反向振幅。另一个指定三阶角谐波例仍留下 1 W 余量。

## Circular sample window / 圆盘采样窗口

For a full disk centered on the fiber, add e.g.
`"disk_window":{"radius_nm":1000}` to the samples request. The disk
must cover the core. modal_tail_W gives each unit mode's signed flux
outside, while modal_tail_norm_W uses the positive transverse form

    N(E,H) = ∫ ( |Et|² / Z₀ + Z₀ |Ht|² ) dA / 4

on the exterior, with vacuum impedance Z₀ and peak phasors. input_norm_W
is the same integral for the input **inside** the disk. Net power cannot
replace N. A standing wave with zero tangential H at this plane can carry
zero signed flux and still have large forward and backward projections.

For conditional full-plane intervals supply a documented upper bound B
on the **outside** input N in watts. For example, with independently
known synthetic annular fields and a separate allowance beyond the annulus,

```json
{"disk_window":{"radius_nm":1000,"exterior_norm_limit_W":0.04308,
  "source":"synthetic four-mode test, exterior quadrature plus allowance"}}
```

The bound is caller evidence. It cannot be inferred from these samples.
The disk must be fully sampled with proper area weights. Compare total
quadrature area with πR² and the sampled matrix G above with the diagonal
1−modal_tail_W. If the largest absolute entry error or relative area
error exceeds quadrature_tolerance (default 10⁻⁴), status is
unresolved_quadrature and no interval is returned. A missing B gives
missing_exterior_limit for otherwise consistent disks. Passing these
checks cannot certify input quadrature or rule out holes. Conditional
intervals exclude sampling, material, mode-solver and roundoff errors.
Independently refine coordinates, weights and mode normalization.

**Tail calculation.** For x=wR/a up to 300 use

    ∫ₓ^∞ t Kν(t)² dt = x² [Kν−1(x) Kν+1(x) − Kν(x)²] / 2 .

HE11 transverse harmonics have orders 0 and 2. Integrate each from its
cladding boundary amplitude with angular factor 2π. TE01 and TM01
have order 1. Their cladding flux scales by the integral ratio at
x and w, and their norm to flux ratio is (q+1/q)/2 for
q=Z₀|Ht|/|Et|. For either propagation sign the projection kernels
are angularly orthogonal on the exterior disk, with squared norms Nⱼ
for the unit modes. Cauchy–Schwarz gives |δaⱼ| ≤ √(B Nⱼ) and Bessel's
inequality gives ‖δa‖₂ ≤ √(B max Nⱼ) = Δ. These are
amplitude_error_sqrt_W and vector_error_sqrt_W. For each direction
disk_window.forward_W or backward_W is the interval

    [ max(0, √P−Δ)², (√P+Δ)² ]

where P is the corresponding sampled projected power at the top level.
Each interval covers only the reported modes. The two separate worst
cases need not coincide. No inference of radiated power follows.

The four-mode test at R=1000 nm leaves 0.0980% of each unit HE11 flux,
2.080% of TE01 and 10.255% of TM01 outside. Its synthetic B≈0.04308 W
gives a forward interval about [0.629,0.857] W containing 0.80 W.
The test also synthesizes the exterior TM01 projection kernel and
checks that direct annular integration approaches the amplitude bound.

圆形窗口以纤轴为中心，必须完整覆盖芯区。samples 中增加 disk_window，
指定 radius_nm，即可求每个单位模式的窗外功率 modal_tail_W 和按上式
计算的正定横向范数 modal_tail_norm_W。input_norm_W 是输入场在窗内的
同类积分。净通量不能替代此范数，例如驻波平面上横向磁场可以为零，
前后向投影却都很大。

如有独立证据，可在 disk_window 内给出窗外输入场范数的上限
exterior_norm_limit_W 以及 source。窗口内样本无法独立确定此上限。
若面积相对误差或采样矩阵 G 相对预期对角阵的最大元素绝对误差超过
quadrature_tolerance（默认 10⁻⁴），返回 unresolved_quadrature，
不报告区间。缺少上限时仅给诊断。即使核验通过，也应独立加密采样。
区间以窗内积分准确为前提，不包含采样、材料、求模和舍入误差。

包层中用上述修正贝塞尔函数积分，要求 wR/a 不超过 300。HE11 分零阶、
二阶积分，TE01 和 TM01 取一阶。利用圆盘外的角向正交性，分别给出
各模式振幅和整组振幅向量的遗漏上界。disk_window 内的 forward_W 与
backward_W 为所选模式全平面功率的条件区间，顶层仍保留窗口积分值。
正反向最坏情形可能不同，不能由此推断辐射功率。

四模算例窗口半径为 1000 nm。HE11、TE01、TM01 单位模式窗外功率占比
分别约 0.0980%、2.080%、10.255%。合成窗外上限约 0.04308 W 时，
正向区间约 [0.629,0.857] W，包含已知值 0.80 W。另用环形区域直接积分
核对模式尾部，并构造趋近振幅界的 TM01 投影核场。
