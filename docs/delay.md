# Spectral phase derivatives · 光谱相位导数

Run `node tests/delay.cjs` from a checkout. Use this synthetic example
from the same directory. 在仓库根目录执行上述测试，以下为合成算例。

```js
const delay = require('./os_photonics/delay.cjs');
const result = delay({
  wavelength_nm: 600, substrate_n: 1, polarization: 's',
  layers: [{n: 2, thickness_nm: 37.5}]
});
console.log(result.t.gd_fs, result.t.gdd_fs2, result.t.difference);
```

## Convention and diagnostics

Use the [film inputs](../README.md), vacuum nm and exp(−iωt), +z into
the stack. Hold incident angle and s or p polarization fixed. Use the
complex tangential electric reflection at the entrance and transmission
at the exit, without removing vacuum travel time. GD = dφ/dω in fs,
GDD = d²φ/dω² in fs², ω = 2πc/λ, c = 299.792458 nm/fs. For this
symmetric etalon both ports give about 0.24407129 fs and −0.02680686 fs².
These local phase derivatives do not predict pulse reshaping or arrival
times in a strongly filtering system.

Set h = relative_step × ω (default relative_step 0.001). The returned
samples retain complex amplitudes in order of frequency offsets
[−1, −½, 0, ½, 1, 1/√2] times h. Centered differences of phase increments
arg(conj(a) b) give second-order estimates with steps h and h/2. Each
port r or t reports the fine result, coarse estimate and absolute
difference. Compare multiple steps and material models. The difference
indicates sensitivity, with no guaranteed error bound. Tiny steps can
worsen cancellation, especially for GDD.

- sampled means only that local checks passed. Full phase turns between
  samples can evade detection even with the extra off-grid probe.
- undefined_phase gives null derivatives at a zero or below amplitude_floor
  (default 1e−14) anywhere sampled. Near a zero, use a floor appropriate to
  the uncertainty in your model.
- phase_step_too_large flags adjacent half-step increments or an off-grid
  deviation from linear phase of at least π/2. Try a smaller step.
- material_knot flags a tabulated sample strictly inside the stencil,
  where linear interpolation can change slope. Narrow the interval or
  supply a smooth local model. Leaving a material table throws an error.
- numerical_failure indicates nonfinite derivative differences. Invalid
  inputs or failures in the film calculation throw. Keep all model inputs
  and sources with the result. No measured phases were used.

## 约定与诊断

沿用[膜系输入](../README.md)，真空波长以 nm 计，取 exp(−iωt)，沿 +z
入射。固定入射角和 s 或 p 偏振。反射与透射切向电场分别以首界面和
末界面为相位参考，不扣除真空传播时间。ω = 2πc/λ，其中 c = 299.792458
nm/fs。群延迟 dφ/dω 以 fs 计，群延迟色散 d²φ/dω² 以 fs² 计。本例两端口
均约为 0.24407129 fs 和 −0.02680686 fs²。强滤波时局部导数无法描述完整
脉冲形变或到达时间。

角频率步长 h = relative_step × ω，默认比例 0.001。samples 按频偏
[−1, −½, 0, ½, 1, 1/√2] × h 保存复振幅。用相邻相位差 arg(conj(a) b)
作二阶中心差分。r 与 t 各自返回 h/2 的结果、h 的粗估计以及绝对差。
绝对差不能保证误差上限，尤其二阶导数会因步长过小损失精度。

sampled 仅说明通过局部检查，额外采样点仍可能漏检整周混叠。任一点
振幅为零或低于 amplitude_floor（默认 1e−14）时，undefined_phase
对应空导数。按模型不确定度选取阈值。半步相位增量或附加点偏离线性
相位达到 π/2 时返回 phase_step_too_large，宜减小步长。区间内部存在
材料表节点时返回 material_knot，因线性插值可能在此处改变斜率。缩小
区间或提供局部光滑模型。导数差非有限时返回 numerical_failure。
超出材料表范围、输入非法或膜系计算失败时抛出异常。请随结果保留
完整输入及来源。本例未使用实测相位。

## Local analytic derivatives / 局部解析导数

```python
from os_photonics import solve
q = dict(task="delay", wavelength_nm=600, polarization="s", substrate_n=1,
         layers=[dict(n=1, thickness_nm=6_000_000)])
for request in [q, dict(q,method="local")]:
    print(solve(request)["result"]["t"])
```

A 6 mm matched vacuum spacer advances exactly ten full cycles per
default coarse step. Even the off-grid residual passes the phase check.
The sampled derivative is nearly zero. The local result is 20013.84571 fs
with zero dispersion, equal to distance divided by c. The matched
reflection has undefined phase.

Use method="local" on a single isotropic front stack. Keep the same
incident angle and reference planes as above. No frequency step is used.
The one returned sample is the carrier. Differentiate the complex
scattering recursion using coefficients of 1,u,u² where u is fractional
angular frequency offset. For amplitude a+b u+c u² the first and second
phase derivatives in u are Im(b/a) and Im(2c/a−(b/a)²). Divide by
carrier angular frequency and its square for fs and fs². For transmission
sum the derivatives of interface and round-trip factors and the
unwrapped propagation phases. For reflection differentiate the combined
amplitude. No absolute phase branch is selected.

Supported materials are constants, strict interiors of linear table
segments, and smooth Sellmeier or Lorentz models. Table knots, analytic
validity endpoints and unsupported laws return null derivatives with
diagnostics. The floor applies at the carrier only. Very small amplitudes,
near-cutoff roots, large phase arguments and resonant denominators can
still lose floating-point accuracy. Local differentiation gives no
interval guarantee or finite-pulse arrival prediction.

默认采样模式保留步长差值和额外探针。上述真空间隔的粗步长跨过
十个整周期，差分接近零，探针也未报警。local 只使用载频处的
复振幅及其前两阶导数，透射端直接累加传播相位导数。
线性表节点、解析材料有效域端点、温度模型和相位零点不给出
导数。导数是给定材料模型的局部结果，未计入实测色散不确定度。

For a resolved local derivative and propagating transparent exterior
ports, power_log_amplitude_slope_fs is d ln|S|/dω of the complex
**power-normalized amplitude**. Transmission includes half the log
derivative of the exit to entrance admittance ratio. This differs
from the tangential electric amplitude derivative in dispersive media.

功率归一复振幅的对数模导数用于[脉冲二阶矩](pulse.md)。
透射时包含出入端导纳比的平方根项，不能直接用切向电场模导数替代。

## Wrapped phase readings / 包裹相位读数

For a nonzero complex transmission at unchanged planes and polarization
with exp(−iωt), test a constant delay and unknown phase intercept.
In turns the predicted phase is a + (f−f₀)τ. Use the same incidence,
channel basis and clock throughout. Phase intervals must come from
complex measurements or independent bounds. Power alone is insufficient.

```sh
echo '{"frequency_Hz":[193000000000000,194000000000000,195000000000000],"phase_turns":[0.49,0.19,-0.11],"radius_turns":[0.002,0.002,0.002],"delay_s":[-5e-12,5e-12],"budget":1000}' | python -I -m os_photonics.delay_alias
```

The installed solve accepts exact decimal or rational strings. Sort by
strictly increasing exact frequency. Each symmetric radius below half
a turn includes measurement error and any independently bounded
departure from the affine law. Fix the first winding to zero. For each
integer lift keep the intersection of delay constraints from every
pair. At fixed delay these are precisely the pairwise overlaps of
allowable intercept intervals, sufficient for a common intercept.
Each branch gives a closed delay range and an exact midpoint witness
with phase at the first frequency. Budget counts tested lifts. Exhaustion
returns unresolved with no partial list. A compatible slope need not
equal the derivative of a dispersive transmission.

Run `python -I benchmarks/delay_alias.py` for an
[independent vertex comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238096661).
Five synthetic delays in ±5 ps each allow 10 or 11 branches with
1 THz spacing. Including the held reading at 193.37 THz leaves one
for each. All ten sets match independent enumeration and contain truth.

在固定参考面、偏振、入射方向及非零复透射下，输入以周为单位的
相位和硬半宽。逐个枚举整周分支，同时保留公共未知截距。返回有理
秒区间和中点见证。预算耗尽时不给不完整列表。五个合成真值在
等频率间隔下各有 10 或 11 支，加留出频率后均仅余一支。该仿射
延迟不能直接当作色散器件的局部群延迟。

### Transfer to hidden port drives / 转入未测端口约束

With python-flint and NumPy use
`os_photonics.delay_links.exclude(calibration=report, parent=0, child=1, port=port)`.
Pass the complete delay_alias report and the frequency-tagged Python
[port exclusion](port_measurements.md) arguments including hidden_input
caps, without hidden_links. This assumes an independently calibrated
common path. The hidden vector changes only by a unit phase factor
exp(2πi Δf τ) between the two drives, with a possible additional
absolute phase error extra_turns. Any amplitude change needs separate
modeling. Use fixed reference planes, channels and polarization basis.

For each alias the disk center uses the midpoint delay. The chord
distance is bounded by the angular change in radians. Multiply by
the parent amplitude cap, including center rounding and frequency
conversion differences. The Arb disk encloses that transfer. The
subsequent port test still uses floating point and a supplied margin.
Exclude only when all aliases exclude. An empty or unfinished
calibration leaves the port unresolved.

Run `python benchmarks/alias_links.py`. In this
[synthetic unit swap](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238147165)
at 0.23 THz spacing, choosing the alias nearest zero falsely excludes
3/5 forward cases before the held reading. Keeping every alias leaves
all forward cases unresolved and excludes all five reversed records,
both before and after the held reading. Independent caps alone exclude
none. The device matrix is assumed frequency independent here.

以独立标定得到的全部延迟分支逐支生成复倍率与误差半径，只有各支均
排除时才排除。此处未测输入只改变相位，器件矩阵固定。只取绝对值
最小的延迟会误排 3/5 正向合成记录。增加留出频率后该误排消失。
未计真实频率计误差或输入振幅变化。

### From film transmission to timing / 从复透射到时延

```sh
python -I -m os_photonics --python-example delay_alias | python -I -m os_photonics.delay_alias
python -I benchmarks/delay_glass.py
```

The installed example keeps the 1.7 ps branch after the extra frequency.
The second command uses Node and a checkout for a
[synthetic plate](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238176488).
Use s incidence at normal angle, 500 µm of index 1.5 between identical
media, and transmission referenced at its two faces. Let d=nL/c and
R be the single-interface power reflection. Differentiating the Airy
phase gives d(1−R²)/(1+R²−2R cos(4πfd)). At 193 THz center, use
offsets 0, ±0.5 and ±1 times each width and optionally +0.37 times
that width. Allow 1e−5 turn per phase. With matched media the projection
includes d at widths 1, 10 and 100 GHz. In air only the 1 GHz case
includes the derivative. At 10 and 100 GHz there is no compatible
affine law, even before adding the held frequency.

安装例加独立频点后保留 1.7 ps 分支。另以 500 µm 玻璃膜系生成
复透射，相同折射率外介质下三档均包含几何延迟，空气中仅最窄一档
包含中心解析导数。后两档排除给定误差下的仿射模型，未排除器件。

### Joint delay and dispersion / 联合时延与色散

`os_photonics.delay_curve.solve` adds center_Hz and slope_s_per_Hz
to the delay_alias inputs. With x=f−center_Hz, model phase in turns
as a + t x + g x²/2. Here t is the delay at center in seconds and
g is delay slope per Hz, equal to 2π times GDD in s². Give a closed
interval for each. For a chosen winding, overlap of every pair of
intercept intervals clips the (t,g) rectangle by linear inequalities.
The vertices are exact rational pairs. The phase intercept for the
first vertex is a witness. Keep branches separate. A radius of half
a turn or more supplies no information. Winding indices correspond
to used_Hz, with zero winding for the first retained frequency.
Fewer than two useful readings or an exhausted budget leaves unresolved.

Run `python -I tests/delay_curve.py` for independent three-variable
vertices and `python benchmarks/delay_curve_glass.py` for the
[Airy comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238194961).
The extra half-width is M|x|³/6 turns. The phase from multiple returns
is the imaginary part of the series Σ Rᵏ exp(4πikfd)/k divided by 2π.
Three derivatives give M=32π²d³R(1+R)/(1−R)³ using Σ k²Rᵏ.
This bound assumes the specified lossless, dispersion-free glass.
The benchmark evaluates constants and analytic derivatives in floating
point. It does not enclose all numerical rounding.

Without the extra term, 10/12 sets admit a quadratic but only 8/12
retain the actual derivative pair. In air at 10 GHz the quadratic
fits yet misses the pair both with and without the held frequency.
The extra term retains all 12. At 100 GHz in air the largest total
radius reaches 0.03877 turn, rounded up.

二次相位按中心群延迟和每 Hz 时延斜率联合裁剪。输出顶点成对使用，
两轴边界不能任意拼合。10 GHz 空气工况即使有相容二次曲线也会漏掉
解析导数对。利用规定玻璃模型的三阶余项后，12 项均保留解析对。
任意未知器件需要独立给出模型偏差，不能沿用此余项。

## Thickness gradients of GD and GDD / 群延迟与色散的逐层膜厚梯度

Run with standard Python. Use a copy of film_phase.py on a receiving
machine to recompute from the original stack. The test also needs Node.

~~~sh
python -I -m os_photonics --python-example film_phase | python -I -S os_photonics/film_phase.py
python -I tests/film_phase.py
~~~

film_phase.solve accepts the coherent film parameters wavelength_nm,
angle_deg, polarization, incident_n, substrate_n and layers. Use a
transparent incident medium. The same tangential fields and phase planes
as delay apply. Supply indices as positive n, [n,k], a sourced linear
wavelength table strictly between knots, or Sellmeier or Lorentz models
strictly inside valid_nm. Reject exact cutoff. Keep the input and source.

layer_gradients follows the stack order. Differentiate one physical
thickness in nm at fixed incidence, materials and all other thicknesses.
A scaled characteristic matrix for a layer has diagonal (1+p²)/2 and
off-diagonals (1−p²)/(2Y) and (1−p²)Y/2 where p is forward propagation
and Y is admittance. Carry two angular-frequency derivatives through
the exit-to-entrance product. Contract each differentiated layer with
the remaining entrance row and exit column, retaining both derivatives.
For complex amplitude a, the imaginary part of (∂a/∂d)/a and its first
two frequency derivatives supply phase, GD and GDD sensitivities in
linear work over layers. Reference planes move with the film faces.
Check per-port status. At or below amplitude_floor, default 1e−14,
phase and its derivatives are null. R and T gradients remain available.
Check conditioning near resonances, zeros and opaque stacks. These local
values do not bound finite process changes.

标准库程序可从原始配方独立复算，时间约定与首末界面参考同上。折射率表
须在相邻波长之间，色散模型限有效域内部。固定角度、材料与其余层厚，
每次改变一层，末参考面随膜移动。缩放特征矩阵前后各扫一次，同时传播
角频率的一阶与二阶导数。按输入层序给出每 nm 对复振幅、功率、相位、
群延迟和群延迟色散的影响。振幅过低保留功率梯度，相关相位量为空。
局部梯度不保证有限制造误差，强共振或近零点须独立核验。

Synthetic tests include a quarter-wave antireflection zero, a 50% splitter,
a high reflector and a narrow cavity at 600.5 nm (T 0.451268, transmission
GD 191.667 fs, GDD 79932.56 fs²). 与递归内核 delay 的 local 方法独立对照，
三层色散有损膜在 43°、s/p、反射和透射下用 ±0.001 nm 差分核验，
GD 和 GDD 膜厚梯度最大绝对差在相应单位均小于 1e−8。
