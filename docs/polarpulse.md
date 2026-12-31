# Polarized pulse propagation / 双偏振脉冲传播

Run `node tests/polarpulse.cjs` with Node 18+ from the checkout.
在仓库根目录用 Node 18+ 运行上述测试。下例为合成数据。
The example is synthetic.

```js
const solve = require('./os_photonics/polarpulse.cjs')
const input = {
  task:'polarpulse',solver:'anisotropic',
  stack:{substrate_n:1,layers:[{axis_deg:0,n_u:1,n_v:1.5,thickness_nm:600}]},
  omega0_rad_fs:2*Math.PI*299.792458/600,domega_rad_fs:0.001,
  amplitudes:Array.from({length:81},(_,j) => {
    const a = 1e-8*Math.exp(-((j-40)**2)/72)
    return [[a,0],[a,0]]
  })
}
const r = solve(input)
console.log(r.transmitted.centroid_fs,r.warnings)
console.log(r.time_fs[40],r.transmitted.stokes_W_m[40])
console.log(r.layer_J_m,r.balance_error_J_m)
```

## Inputs and units / 输入与单位

Choose the [anisotropic](anisotropic.md) normal-incidence kernel or
[oblique](oblique.md) tilted uniaxial kernel. stack contains up to 16
layers, fixed angle_deg and (for two propagating ports) positive real constant incident_n and
substrate_n (default 1). For the two-port case both exterior waves must propagate. Layer
principal indices accept [materials](materials.md) specifications.
Keep source and validity data with the spectral and geometry inputs.

选择 [anisotropic](anisotropic.md) 正入射或 [oblique](oblique.md)
倾斜单轴求解器。stack 含至多 16 层，固定入射角 angle_deg，双传播端口的 incident_n、substrate_n 为正实常数（默认 1）。有损半空间只提供反射端口。
层内主折射率可用 [materials](materials.md) 材料模型。应保存来源与
适用波段，配套记录频谱和几何输入。

Follow [pulse](pulse.md) with two coherent components per frequency.
For N = 3…1024, m = floor(N/2), each amplitudes[k] is
[[Re x,Im x],[Re y,Im y]] in √(J/m) per invariant width. Use
ωₖ = omega0_rad_fs + (k−m) domega_rad_fs > 0. For a spectral energy
density per rad/fs, multiply by bin spacing before taking the square
root. Both spectral phase and relative polarization phase are required.

沿用 [pulse](pulse.md) 的频谱归一化，每频点有两个相干分量。
N = 3…1024，m = floor(N/2)，amplitudes[k] 为
[[Re x,Im x],[Re y,Im y]]，单位为每单位不变宽度的 √(J/m)。
要求 ωₖ = omega0_rad_fs + (k−m) domega_rad_fs > 0。若给定每 rad/fs
的谱能量密度，先乘频点间隔再开方。需同时给出频谱相位和偏振相对相位。

Both output matrices use fixed tangential x,y power waves, including
reflection. Convert electric entries by √(Y_out/Y_in), using
Y = [n/cos θ,n cos θ] at each exterior. No reflected p sign flip
is applied. Compare plane waves at x=0, z=0 for incident and reflected
fields, and at x=0 on the final face for transmission. The delay at
oblique incidence follows the longitudinal phase at that reference.
There is no spatial pulse front or aperture model.

反射和透射矩阵都使用固定切向 x,y 功率波。电场矩阵元素乘
√(Y_out/Y_in)，外介质导纳取 Y = [n/cos θ,n cos θ]。反射 p 不翻转。
入射与反射参考 x=0、z=0，透射参考末界面 x=0。斜入射延迟按该参考点
的纵向相位计算。未建模空间脉冲前沿或有限孔径。

## Temporal response / 时域响应

Take T = 2π/Δω in fs and tⱼ = (j−m)T/N. For each spectrum a,
envelope is Σ aₖ exp(−i(ωₖ−ω₀)tⱼ) / √(T × 1e−15) in √(W/m).
With envelope components X,Y the instantaneous carrier-averaged
stokes_W_m uses I = |X|² + |Y|², Q = |X|² − |Y|² and
U+iV = 2 X conj(Y), as in [stokes](stokes.md). In particular
(1,−i) has positive V. centroid_fs gives intensity-weighted x and y
time centroids, null for an exactly dark component.

T = 2π/Δω（fs），tⱼ = (j−m)T/N。各路 envelope 为
Σ aₖ exp(−i(ωₖ−ω₀)tⱼ) / √(T × 1e−15)，单位 √(W/m)。
记包络两分量为 X,Y，每个时刻的载波平均 stokes_W_m 取
I = |X|² + |Y|²、Q = |X|² − |Y|²、U+iV = 2 X conj(Y)，与
[stokes](stokes.md) 一致。(1,−i) 对应正 V。centroid_fs 分别给出
x 和 y 强度加权时间质心，严格暗通道返回 null。

The example gives centroids 2.001385 and 3.252158 fs. Their separation
1.250774 fs agrees to 0.0001 fs with the [pmd](pmd.md) local DGD of
1.250865 fs for the resonant lossless plate. Broadband pulse peaks and
first arrivals generally differ from phase derivatives. A separate flat
spectrum regression uses dt = 1 fs and a plate of thickness 8c₀ fs.
Its x impulse arrives after 8 fs. The y impulse arrives after 12 fs
with amplitude factor 0.96 and its next echo after 36 fs with factor
0.96 × 0.04. A flat discrete spectrum intentionally triggers an edge
warning. These times test the discrete transform.

例中两质心为 2.001385 和 3.252158 fs，间隔 1.250774 fs，与该无损谐振片
[pmd](pmd.md) 局部差分群延迟 1.250865 fs 相差小于 0.0001 fs。宽带峰值
和首次到达时刻一般不同于相位导数。另以 1 fs 采样间隔和平坦频谱测试
厚度为光在真空 8 fs 内行程的晶片。x 脉冲在 8 fs 到达，y 脉冲在 12 fs
到达，振幅系数 0.96，下一回波在 36 fs 到达，系数 0.96 × 0.04。
平坦离散频谱会触发边缘警告，这些时刻用于检验离散变换。

## Energy and limits / 能量与限制

Parseval compares time-integrated power against summed bin energies.
For each layer boundary insert a zero-length reference port with the
incident medium and recover its forward wave by inverting the remaining
stack transmission into the known final field. The remaining reflection
then gives the backward wave. Net normal flux differences give layer_J_m
including coherent cross terms. recovery_error checks reconstructed
entrance amplitudes. Singular or strongly attenuating channels can make
this inversion unreliable and are rejected. Flux sums telescope, so a
small balance_error_J_m does not independently verify local absorption.
The tests compare both scalar polarizations with pulse on a dispersive
lossy stack. No time-resolved thermal response is inferred.

Parseval 检查时域功率积分与各频点能量之和。每层边界引入零长度入射
介质参考端口，通过末端场和剩余层组透射矩阵反解前向波，再由剩余层组
反射矩阵确定后向波。净法向通量差给出包含相干交叉项的 layer_J_m。
recovery_error 检查重建入口振幅。奇异或衰减极强的通道可能导致反解
不可靠，此时拒绝求解。通量差求和时内界面项相消，balance_error_J_m
小不能独立证明逐层吸收准确。测试用色散有损膜系逐偏振对照 pulse。
未推断热响应随时间的变化。

Each time_edge and frequency_edge is the combined energy fraction in
the first and last ceil(0.05N) bins. The default edge_fraction_limit
is 1e−4. An extra central offset Δω/√2 flags matrix changes above 0.7
in Frobenius norm. These probes can miss delayed replicas or resonances.
Increase bandwidth and reduce Δω separately to resolve time structure
and expand the periodic window. Recheck after any warning. Direct temporal
synthesis scales quadratically with N and suffix work quadratically with
layer count per bin.

time_edge 和 frequency_edge 分别为首尾各 ceil(0.05N) 个样点合计能量
占比。edge_fraction_limit 默认 1e−4。在中心频率加 Δω/√2 处额外检查
矩阵变化，Frobenius 范数超过 0.7 时警告。仍可能遗漏迟到副本或共振。
应分别扩展带宽并减小 Δω，改善时间分辨率和扩大周期窗口。警告需复查。
直接时域合成耗时随 N 平方增长，每个频点剩余层求解耗时随层数平方增长。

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

Use [gates_fs](pulse.md#rectangular-gates--矩形快门) for arbitrary rectangular
exposures inside a period. 输出 stokes_J_m 保留交叉偏振的相干拍频和 V 的符号。

### Reflecting pulses at an absorbing substrate

For solver oblique a sourced [material model](materials.md) may replace
the real substrate_n if it has positive extinction at every bin and
diagnostic frequency. The entrance index stays real and constant.
The output transmitted and rear_angle_deg are then null.
Each bin records the evaluated substrate_n and substrate_J_m. Use the
real parts of tangential admittances to integrate energy entering the
substrate over the period. Frequency-dependent weights do not define a
time-resolved power waveform inside the absorber. No transmitted complex
amplitudes are exported for this load. Reflected gates remain available.

Add incident-side reflected energy, absorbed_J_m (finite layers only)
and substrate_J_m once each. This does not give heat yield or an
absorption time history. The [tests](../tests/polarpulse.cjs) use the
[synthetic Lorentz resonance](pmd.md) at 600 nm with 81 bins spaced
0.0002 rad/fs and Gaussian amplitude width six bins. The reflected
centroid approaches 1.573049 fs. At 35° a rotated coating over a
3.5 µm backing checks the energy partition against a finite stack.

### Full-period depth allocation

Optional substrate_edges_nm starts at zero at the coating exit. Positive
depth is along the surface normal into the load. For each frequency use
α = 2ω Im(q)/c (nm⁻¹). Integrate the difference of exponential fluxes
over each interval and sum energies. Report substrate_depth.slices_J_m,
tail_J_m beyond the last edge and closure_J_m. This allocation is valid
over the whole represented pulse period. A partial gate retains cross
terms between frequencies and cannot be applied as a scalar multiplier.

```python
from math import exp, pi
from os_photonics import solve
load = dict(source="synthetic", model="lorentz", epsilon_inf=2,
            terms=[[.3,600,.2]], valid_nm=[400,1000])
q = dict(task="polarpulse", solver="oblique", stack=dict(substrate_n=load,layers=[]),
         omega0_rad_fs=2*pi*299.792458/600, domega_rad_fs=.025,
         amplitudes=[[[1e-8*exp(-j*j/72),0],[0,0]] for j in range(-40,41)],
         substrate_edges_nm=[0,50,150,300])
r = solve(q)["result"]
print(r["substrate_depth"]["tail_J_m"]/r["substrate_J_m"], exp(-pi))
```

Beyond 300 nm the synthetic spectrum deposits 5.958% of substrate
energy. Using only the center wavelength gives 4.321%. A stack of
50, 100, 150 and 3200 nm absorbing slabs reproduces the depth partition
within 1e−8 of total substrate energy for this pulse.

### Damping during a time gate

For normal incidence and a direct Lorentz substrate only, supply
substrate_edges_nm and substrate_gates_fs. Each pair [start,end] lies
in the same centered periodic time frame as the incident envelope.
Use up to 128 gates and N² × (edge count + oscillator count) ≤ 2,000,000.
The result in substrate_depth.gates is cycle-averaged irreversible
oscillator damping, integrated in time and depth. It excludes reversible
polarization energy, transport of heat and thermalization delay.

For each oscillator with strength f, resonance ω₀ and damping γ, form
the spectral velocity weighted by √(γ/(f ω₀² c)). Apart from a common
phase this gives ωχE times that weight, where E is the electric field
just inside the absorber. Integrate products of pairs i,j against
exp[i(kᵢ−conj(kⱼ))z] and exp[−i(ωᵢ−ωⱼ)t] analytically. Sum independent
oscillators and polarizations. Very small cancelling values are flagged.
Finite-period wrap and frequency coverage still require the pulse warnings.

For the preceding example add

```python
h = pi/q["domega_rad_fs"]
q["substrate_gates_fs"] = [[-h,0],[0,h]]
print(solve(q)["result"]["substrate_depth"]["gates"])
```

The first gate contains about 30.4% of the first 50 nm loss and 46.8%
of the tail. Equal gate durations do not imply equal energy. The
two-tone test independently evaluates E from incident plus reflected
fields, then integrates squared velocity on two time-depth grids.

For each gate, entered_J_m is net energy through the **coating exit**
into the absorber. initial_J_m and final_J_m include the electromagnetic
and oscillator energy throughout the half-space at the two endpoints.
The envelope energy density in the solver's flux units is

    [ε∞ |E|² + |H|² + Σ (|P′|² + ω₀² |P|²)/(f ω₀²)]/(2c)

with vacuum impedance scaled H and P = χE per oscillator in frequency
space. Integrating this positive quadratic over depth at both endpoints
checks entered = dissipated + final − initial, independently of net
flux Re(E·H*) in the aligned axes. Near-zero stored energies may have
roundoff of either sign. Inspect closure_J_m and status. No isolated
pulse assumption sets initial energy to zero.

In the bare example above the first half admits 5.01427e−16 J/m,
dissipates 3.35935e−16 J/m and stores a further 1.65492e−16 J/m.
Only for a bare boundary can one directly subtract same-window reflected
energy from incident energy here. A finite coating can also store energy.

### Signed energy across layer cuts

At normal incidence, set layer_gates_fs to the desired windows in the
centered period. For a nonempty stack with N² × (layers + 1) ≤ 2,000,000,
layer_gates gives flux_J_m at successive cuts from the entrance to
the substrate, positive toward +z. Each net_J_m entry subtracts the
outgoing cut from the incoming cut. It includes the change in stored
energy within the layer and can be negative. Do not convert it to heat.
Full-period net energies recover layer_J_m. Inspect recovery_error
and flux_unresolved for poorly conditioned transmission.

At each internal cut the code resolves forward and backward power waves
in a zero-length copy of the lossless entrance medium. Their difference
in gated energies equals integrated Poynting flux. At an absorbing load
these waves come from the continuous tangential E,H pair. The test
compares this exit to the independently integrated substrate flux.
Adding 800 and 1000 nm of vacuum in front of the broadband example stores
about 4.29e−16 J/m in the first half-period and releases it in the second,
with zero full-period loss.

### Is damping below 5 × 10⁻¹⁷ J/m in the first shutter?

Run `python examples/pulse_storage.py` after installation. This synthetic
test fixes the vacuum spacers, frequency band and [−40,0] fs shutter
before refining from 81 to 161 bins. In units of 10⁻¹⁷ J/m, net energy
through the entrance is 53.1482, of which 42.8961 remains in the spacers,
5.5270 increases electromagnetic and oscillator storage in the load and
4.7251 is dissipated there. Only the last term answers the question.
It falls below 5 for this specified model. Check the adjacent [0,40] fs
window and their union separately. This is a discretization comparison
at fixed bandwidth. It gives no bound on omitted frequencies, model
errors, unknown shutter timing or material thermalization.

### Bounded common trigger shift

The same example calls `os_photonics.damping_clock.bounds` (also
`python -m os_photonics.damping_clock` on a JSON object). Supply pulse,
windows_fs, offset_fs, clock_source and panels. The requested windows
are disjoint and translate together. In each offset panel [u,v], every
shifted [a,b] contains [a+v,b+u] if nonempty and lies inside [a+u,b+v].
Sum inner and outer integrals of nonnegative damping across windows
**before** taking extrema over panels. The overlapping outer windows
can overestimate the sum. Also return attainable samples at panel knots.
Warnings and severe cancellation suppress conclusions. The reported
numerical pad of 10⁻¹² times incident energy per window is a roundoff
allowance, not a certified floating-point error estimate.

With ±0.1 fs common trigger error the upper estimate for the first
shutter remains below 5 × 10⁻¹⁷ J/m (about 4.935 × 10⁻¹⁷).
With ±0.2 fs the nominal and +0.2 fs samples instead straddle the
limit. This conclusion depends on the synthetic spectrum, time origin
and clock bounds. It does not assume independent per-window jitter.

## A fixed input polarization and a throughput floor / 共用偏振与通量下限

Run `python examples/pulse_gate.py` or pipe the example's case(121)
dictionary as JSON to `python -m os_photonics.pulse_gate`. Supply
a scalar complex spectrum in √(J/m) with the polarpulse frequency grid
(3 to 256 bins). One unit Jones pair multiplies every bin. Select
port "transmitted" or "reflected", gate_fs and minimum_throughput
(1e−7 to 1). Both full-period and gated energies are computed relative
to full incident energy. The reported fraction divides gated output
energy by full-period energy **of the selected port**.

The normalized Stokes vector s of the common input has unit length.
Integrate four input states (+Q, −Q, +U, +V) to get affine functions
T=a+t·s and G=b+g·s. At trial fraction f optimize G−f T on the
spherical cap T≥minimum_throughput. The optimum is in the direction
of the signed objective or on the rim in its projected direction.
Bisect f and replay both extremizing Jones states. The computation
retains the spectral grid, edge warnings and finite period conventions.
Check basis_checks, minimum and maximum for wrap or cancellation flags.
A computed status indicates numerical replay, without certification
against bandwidth, period or material errors.

In the rotated synthetic plate a 12–28 fs gate collects roughly
46.76%–82.54% of transmitted energy if transmission must reach 90%.
The slower axis alone would give only 2.04% but transmits only 80%.
The example checks a 241-bin grid at half frequency spacing and an
independent Airy sum with 1024 time midpoints.

固定同一输入偏振，不能逐频点重新挑选。快慢轴在总透射能量与门内能量
中的贡献不同。合成例同时检查通量下限和曝光占比。输出保留各端点的
琼斯向量及边缘警告。仅限给定周期和谱宽，不把窄带群延迟当作门内能量。

### Trigger tolerance at a fixed setting

Optional positive `trigger_fs` shifts both gate edges together by any
offset in ±trigger_fs. Positive offsets open later. Each nominal endpoint
keeps its own input Jones vector throughout. Inspect its trigger.status
separately. The returned fractions are evaluated at the listed offsets
(1 to 254 equal intervals, default 32). Keep every gate inside the period.
Cancellation-limited samples leave the trigger calculation unresolved.

For gate duration divided by period w and spectral lag d, let C_d be
the complex correlation of the two output components summed over bins,
divided by full output energy. A bound on the second derivative in fs⁻² is
K = 2 Σ_{d>0} |C_d sin(πdw)/(πd)| (d Δω)². On an interval of length h
the fraction differs from linear interpolation by at most K h²/8.
The outer range includes this allowance and a 1e−11 numerical guard.
This finite-series estimate ignores material uncertainty and floating
point certification. It does not optimize the worst case over new states.

合成例中标称最优偏振在 ±1 fs 内仍满足 80% 收集要求，±4 fs 内已有
反例。保持谱强度不变，谱相位增加 100 fs² × (ω−ω₀)²/2 后，最佳占比
约 56.13%。两条等幅谱线另验网格漏掉的峰值和曲率。

### Unpolarized spectrum with polarization-dependent timing

Use `orthogonal_pair` from os_photonics.pulse_gate or pass
`"delays_fs":[10,-10]` in place of minimum_throughput and clock
options to the same module CLI. Positive delay adds phase +Δω τ.
The two mutually incoherent pulses have equal incident energies,
orthogonal fixed polarizations and a common spectrum before delay.
Component energies use each pulse's own incident energy as denominator.
In every frequency bin the ensemble coherency matrix is proportional to
the identity. Changing the polarization assigned to the later pulse
leaves spectral Stokes data, integrated incident intensity vs time and
full-period throughput unchanged.

The two unit Stokes vectors are s and −s, hence the averaged gate
energy has form b+g·s. Four probes determine it, and ±g/|g| give the
extrema. The solver replays both states of each pair. The midpoint
independent_fraction describes an unpolarized mixture at **each** delay.
Only the stated pair family is bounded. General spectral correlations,
other delay distributions and phase-locked pulses are outside this model.

合成例用 22–38 fs 窗，晚到的快轴与早到的慢轴能同时落入窗内。
交换轴后，透射能量收集率由约 82.09% 降至 2.07%。逐频非偏振、
总透射率约 90% 并不能证明满足 80% 的收集要求。例中另以两轴
独立多次反射和时间积分复算，两个延迟相等时范围应收缩到一点。

### A measured delay histogram alone

`delay_marginals` adds positive incident energy `weights` summing to
one, with up to 64 delays. Both arrays select this mode on the CLI.
A pulse at delay τ uses the common envelope and gate shifted by −τ.
Keep this and the original gate in the centered period. Inspect
basis_checks and slot_status for periodic wrap or cancellation.
The input conditional polarization s_j can now be mixed, |s_j|≤1.
An unpolarized spectrum imposes Σ w_j s_j = 0, so throughput is fixed.

Four probe states recover the gated energy fractions b_j+g_j·s_j.
For any vector z the unknown contribution is at most Σ w_j |g_j−z|,
by balance. Minimize that expression approximately with a geometric
median iteration. At coincident points, assign the residual balance to
their combined mass when feasible. Otherwise subtract the mean from
the unit directions and scale all by one plus the mean's norm.
These upper_stokes vectors achieve the upper end of attained. Negate
them for its lower end. The dual outer range includes a 1e−10 guard.
A remaining gap is visible even if the iteration stalls. This is a
floating point calculation conditional on the supplied histogram.

延迟与偏振的联合分布未知。三个时刻 +10、−10、0 fs 的入射能量
权重为 40%、40%、20% 时，即使选最有利的偏振关联也无法收集 80%。
若只有前两个时刻且各占一半，程序与独立的两脉冲相位平移算法对照。
这些范围只覆盖给定的互不相干脉冲集合。

### An incident timing measurement / 入射时间门偏振读数

For orthogonal_pair only, supply e.g.

```json
{"monitor":{"axis":[0.5877852522924731,0.8090169943749475,0],
            "power":[0.95,0.05],"gate_fs":[2,18],"reading":0.3926,"error":0.005}}
```

This synchronous calibrated input tap is normalized to full incident
pair energy, after dark subtraction and tap scaling. The unit analyzer
axis uses input Q,U,V. Its pass and stop power factors are constant
across the band. Let a,b denote the incident gate fractions of the
first and second pulse and P,L the pass and stop factors. The reading
is (a+b)(P+L)/4 + (a−b)(P−L) axis·s/4 for the first pulse's Stokes
direction s. An absolute error bound restricts that projection to a
slab (1e−11 guard). Optimize over the unit sphere between both planes.
The independent_fraction reference remains unconditional and may be
excluded. Inspect the projection and the predicted endpoint readings.
A symmetric gate with a=b provides no discrimination.

合成监测支路在入射面取样，偏振方向与板快轴对齐，门宽 16 fs。
读数 0.3926 是扣暗及校正取样比例后相对整对入射能量的占比。
绝对误差 ±0.005 能支持 80% 判断，±0.02 不能。提前开门时增益变号。
假定同步、分析器响应与归一化已标定，未涵盖饱和或频率相关消光。

## Synchronous ensemble calibration / 同步跨频退偏标定

Install NumPy and import fit and propagate from os_photonics.pulse_ensemble.
Run python -I tests/pulse_ensemble.py for a complete synthetic calibration
against the polarpulse kernel. Use the same grid, basis, phase sign,
power normalization and periodic window as above.

~~~python
model = fit(source=source,clock=clock,planes=planes,trials=trials,
            omega0_rad_fs=3.,domega_rad_fs=.01,fit_bins=list(range(0,17,2)))
signal = propagate(model,amplitudes=amplitudes,omega0_rad_fs=3.,domega_rad_fs=.01)
~~~

Name a common phase clock, incident side and port reference planes.
Each trial identifies one frozen realization by id with positive weight.
Provide incident and outgoing arrays indexed by bin, calibration probe,
x/y and real/imaginary in √(J/m). Use at least two independent known
polarizations per bin. Least squares fits a Jones matrix to each selected
bin. Check status for unresolved rank, condition per fitted bin, maximum
singular value (no passivity correction) and absolute residual norm over
probes per bin. Omitting fit_bins uses all bins. Otherwise include both
ends and interpolate complex entries linearly in angular frequency.
Interior omitted observations only score the fit. They do not constitute
independent realizations or bound unsampled resonances. Save the raw
records separately from the JSON model.

Propagate a new coherent input on the identical grid. Within a trial,
retain spectral phase through the Fourier sum, then average Stokes
signals with normalized trial weights. This captures correlated spectral
fluctuations without materializing a dense two-frequency covariance.
Assume no frequency conversion, a stable ensemble and calibrated complex
fields. Power spectra or separate single-frequency Mueller data do not
supply this information. Check window aliasing and sample variation
independently.

使用上述功率波、频率网格和相位约定，注明共同相位时钟、入射侧及端口
参考面。每个 trial 为一个冻结状态，给唯一 id、正权重 weight，incident
和 outgoing 按频点、探测输入、x/y、实虚排列。每频点至少两个线性独立
偏振，单位 √(J/m)。按选定频点最小二乘恢复 Jones 矩阵，检查秩、条件数、
最大奇异值和逐频残差，不强制无源。默认全频拟合，指定 fit_bins 时须含
首尾，按角频率对复元素线性插值，其他频点只作留出检验。原始记录另存。
对同网格新脉冲先逐状态相干合成再加权平均 Stokes。要求无变频且统计稳定，
单频 Mueller 或功率测量不足。合成双膜隔点拟合的时域 Stokes 相对差
约 0.000233，不能代替独立批次实测或排除频间窄峰及时间混叠。

### Independent states / 独立状态留出

Call pulse_ensemble.validate with the fitted model, propagate keywords,
matching clock and planes, a holdout source, observations and four absolute
limits_W_m in Stokes order. For each new frozen state supply a distinct id,
positive weight, outgoing spectrum for that same known input [bin,xy,pair]
and error_sqrt_J_m [bin] bounding its complex vector error norm.
Measure independence separately. IDs only guard against accidental reuse.
The predicted ensemble stays fixed. Compare weighted mean Stokes traces.
Summing field error radii over bins and dividing by the square root of
the period in seconds gives d. Each Stokes error is bounded by
d(2‖field‖+d). Inspect peak_abs_error_W_m per component over time samples.
Only observation error is included. Sampling uncertainty, clock drift,
model uncertainty and intersample peaks require separate checks.

固定训练模型，对同一已知输入另给互异状态的实测或合成输出谱及逐频复矢量
误差半径，注明来源、共同相位时钟和端面。编号防重复，不能证明统计独立。
逐状态相干合成后比较加权平均 Stokes，任一分量峰值绝对误差下界越限失败，
全部上界满足才通过。未计训练和统计误差。python -BI tests/pulse_holdout.py
合成留出总能量同为 1.8 fJ/m，改变跨频相位后强度最大误差约 0.017 W/m。
