# Focused vector illumination / 三维矢量聚焦照明

```python
from os_photonics import solve
case = solve(dict(task="examples"))["voxfocus"]
for basis in ("x", "radial", "azimuthal"):
    out = solve(dict(case, basis=basis, radial=10))["result"]
    print(out["status"], out.get("absorbed_W"), out.get("reflected_W"))
```

device is an undriven [voxeliter](voxeliter.md) request. Omit direction
and polarization. Choose power_W, provenance source, forward cone na in
the host (0 < na ≤ background_n) and focus_nm in the same Cartesian frame
as the object. Use a uniform amplitude per solid angle, with optional
integer winding charge about +z. This specifies an angular spectrum on
a reference sphere. A uniform planar pupil generally requires a different
apodization. Basis x or y is rotated toward each ray about the local
azimuthal axis. radial and azimuthal use the local eθ and eφ directions.

Write λ for the **host** wavelength. With exp(−iωt), the incident field
is the integral of A(u) exp(ik u·r) over solid angle. A contains
exp(i charge φ−ik u·focus) and is normalized to unit integrated squared
norm. Parseval in transverse momentum gives effective area λ², since
the normal flux cosine cancels the Jacobian from dΩ to dkx dky.
reference_W_m2 is power_W divided by this area, not on-axis irradiance.
The voxel solve uses this coherent field at every dipole. Per-cell watts
refer to the occupied volumes. They do not resolve subvoxel hot spots.

With scattered electric far field F(u) exp(ikr)/r, the outgoing angular
amplitude is A+iF/λ. Integrating its squared norm includes interference.
collected_W covers the illumination cone, transmitted_W the forward
hemisphere and reflected_W the reverse hemisphere. scattered_W uses
the original whole-sphere voxel quadrature without incident light.
source_balance_error_W uses the optical theorem. balance_error_W uses
the outgoing angular integral. scattering_grid_change_W compares the
two scattered integrals. fields=true retains incident and outgoing
angular vectors and exciting fields in dimensionless units.

Vary radial (Gauss nodes in θ per zone), azimuth, voxel pitch and original
voxel polar_nodes and azimuth_nodes separately. incident_norm_error
precedes discrete power normalization. Converged refers to the source
solve and its power check. Widely displaced objects, vortices and narrow
lobes may require finer angular sampling.

Run `node tests/voxfocus.cjs`. For c=cos θmax and Ω=2π(1−c), the centered
x amplitude is √Ω (3+c)/4. Radial illumination yields only longitudinal
field −π(θmax−sin θmax c)/√Ω. Azimuthal illumination cancels on axis.
A single isotropic dipole scatters half its power backward. The synthetic
1 mW example gives 68.56 nW absorbed for x and 26.46 nW for radial.
The dark point limit does not hold throughout a finite particle.

输入为参考球面上的均匀角谱，功率单位 W，焦点坐标与体素坐标一致。
积分叠加所有入射方向的矢量场后一次求解。向前收集功率包含入射和
散射的相干项。径向偏振具有轴向焦场，方位偏振的轴心场相消。应分别
加密角谱、体素和散射积分，不能用线性残差代替焦场采样检查。

## Coherent collection / 相干模式接收

```python
from os_photonics import solve
q = solve({"task":"examples"})["voxfocus"]
for charge in (0,1):
    r = solve(dict(q,basis="radial",charge=charge,matched=True))["result"]
    print(r["reflected_W"],r["matched"]["reverse"])
```

The forward mode is the normalized incident angular amplitude A(u).
The reverse mode is its time reverse, with field conj(A(u)) at −u.
Amplitudes refer to the input phase and origin of the angular spectrum.
Multiply squared magnitude by power_W for watts. The incident beam adds
one in the forward mode. Use scattered_amplitude to inspect weak fields.
The free-space projection assumes an ideal matched receiver without loading.

For each electric moment pⱼ use the incident focal field Eⱼ evaluated
at its center. Projection of the far field gives i k²/λ times the sum
of conj(Eⱼ)·pⱼ for forward scattering and Eⱼ·pⱼ for reverse reception.
The missing conjugation in the latter follows from reversing the receive
basis. Report the forward extinction identity as a consistency check.
The incident field quadrature enters both observables.

At 1 mW radial illumination a single synthetic 30 nm cell returns
0.8144 nW across the rear hemisphere but only 0.1528 nW in this mode.
At charge one the centered electric field is circular, so E·E vanishes
for the isotropic point model. Rear scattering still exceeds 0.8 nW.
The cancellation is specific to this input and geometry.

For a centered equal-volume [Mie sphere](miefocus.md), n=1.5+0.02i
and λ=532 nm, the complex radial reverse amplitude differs by about
0.64% at 30 nm pitch and 0.025% at 6 nm. This checks the electric
dipole limit. It does not establish accuracy at larger sizes.

反向匹配模式取入射角谱的时间反演，单点圆偏振偶极子可以有明显后向
散射却不耦入该模式。半球功率不能代替相干单模读数。等体积球对照
检查小粒子极限，未模拟接收器对散射体的反作用。

### Exchange source and receiver / 交换照明与接收

```python
import json
from os_photonics import solve
q,a,b = json.loads('[{"task":"voxfocus","device":{"wavelength_nm":532,"pitch_nm":30,"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[1,0,1],"n":[1.2,0.01]}]},"source":"synthetic","power_W":0.001,"na":0.8,"radial":10,"fields":true},{"source":"synthetic illumination","basis":"x","charge":1,"na":0.71,"focus_nm":[20,-30,70]},{"source":"synthetic receive","basis":"radial","charge":-1,"na":1,"focus_nm":[-11,50,-80]}]')
for x,y in [(a,b),(b,a)]:
    r = solve(dict(q,**x,receiver=y))["result"]
    print(r["receiver"]["amplitude"],r["receiver"]["power_W"],r["reflected_W"])
```

Specify receiver as a second forward pupil B with its own source,
basis, na, optional charge (default 0) and focus_nm (default origin).
Use the same radial and azimuthal sampling orders. The actual receiving
mode is conj(B(u)) at −u. Only the illumination drives the scatterer.
Replace Eⱼ by the second pupil's incident field in the reverse projection.
A single scalar output port is assumed. Refine both angular orders,
object discretization and solve tolerance.

Exchanging the two labeled pupils gives the same complex amplitude
−0.0000361153 − 0.000158428i and 26.404 pW, even though the rear
hemisphere power changes by a factor over seven. The installed test
also projects the outgoing angular field explicitly for the full-NA
radial probe. The test assumes a reciprocal dielectric in a transparent
host. It does not include detector backaction.

接收模式为第二个入射瞳的时间反演。交换照明和接收后，单模复振幅应
保持一致，但后半球总功率可明显改变。示例还独立积分远场矢量复核相位。

### Continuous receiver alignment

Add `"scan":{"half_span_nm":[300,0,0],"atol_W":1e-15,"max_intervals":256}`
inside receiver. Only its focus moves by t times the signed vector for
−1 ≤ t ≤ 1. The sample, driving beam and induced moments stay fixed.
Each pupil contribution c acquires exp(iβt), β = −k u·half_span.
Expanding the squared modulus gives a power second derivative bounded by
2 P Σ|c| Σ|c|(β−mean)² with magnitude-weighted mean β.
Each chord over length h therefore encloses the curve within M h²/8
for that curvature bound M. Bisect the largest outstanding gap.
The two extrema return watt brackets with complex witnesses.
`bounded_grid` means both gaps meet tolerance for this angular grid.
`unresolved` keeps the brackets at exhaustion (default 256 intervals,
at most 2048 and two million node-interval pairs). No roundoff,
angular or voxel discretization error is included.

合成双单元对照见 tests/smoke.py 的 reciprocity_controls。
接收焦点沿 x 平移 ±300 nm，10×20 和 16×32 角网格都在
t≈0.576 得到约 74.995 pW 的内部峰值。中心只有 26.404 pW。
另在峰值处重新构建接收光瞳对照复振幅。此界仅约束离散角谱的位置搜索，
不包含镜头误差、波前标定或真实仪器性能。

### Continuous receive cone for fixed moments

`receiver.scan.continuous_pupil` widens both watt brackets for receive
quadrature using a uniform absolute complex-amplitude bound. With
`fields=true`, cells include the solved complex vector `moment_nm3`
for independent integration. The excitation, dipole solution and voxel
geometry stay discrete. This is an exact-arithmetic estimate, with no
floating-point guarantee even when the analytic remainder is tiny.

Let L be the cone half angle, Ω the cone solid angle, D the largest
cell-to-focus distance over both scan ends and Dxy its lateral counterpart.
Convexity covers all intermediate positions. Factor out
k² sqrt(Ω) Σ||moment|| / λmedium. First integrate azimuth exactly.
For an ellipse of radius exp(h) on the mapped polar interval,
|Im θ| ≤ y = L sinh(h)/2. The sine weight and rotated unit polarization
each grow at most exp(y), and the plane phase grows at most
exp(k D sinh(y)). Truncating the Chebyshev series after degree 2N−1
gives sup error ≤ 2 exp(2y+k D sinh(y)−(2N−1)h)/(exp(h)−1).
Both integration and positive N-point Gauss weights have mass L,
so multiply by 2L and by 2π/Ω.

At the real polar nodes, shift azimuth by ±ih. Two rotations and
the vortex increase the norm by at most exp((2+|charge|)h).
The phase factor is bounded by exp(k Dxy sinh(h)). Only nonzero
multiples of the azimuth count alias into the mean. Sum their
geometric bound in both directions and multiply by the discrete
solid angle ratio B. Renormalization adds |B−sqrt(B)|.
Minimize each analytic bound over trial h, retaining trivial mass
bounds when smaller. Apply triangle inequalities to amplitude
before converting back to watts.

此处只对固定离散偶极矩的连续接收锥积分给界。入射积分、材料模型、
体素离散、求解残差与浮点误差仍须另查。独立对照使用偏移方位网格
和极角复合 Simpson 积分重算复振幅。

### Incident field and iteration error

For explicit pair interactions with ≤512 cells, `scan.coupled` includes
incident cone integration and the recomputed GMRES residual. Take
the maximum Euclidean three-field norm over cells. At separation r
and t=kr the Green block has transverse and longitudinal singular
values |t²−1+it|/r³ and 2|1−it|/r³. Sum the larger times each source
polarizability magnitude in each row. For maximum row sum q < 1,
the inverse norm is at most 1/(1−q). Otherwise report
`no_contraction` without inferring divergence. Sphere corrections,
FFT interactions and larger systems return `unsupported`.

Use the incident cone bound at zero translation and the relative
residual times sqrt(cell count × discrete incident solid angle).
Multiply their sum by the inverse bound, summed polarizability
magnitudes and k² sqrt(Ωreceive)/λmedium. Add to the fixed-moment
amplitude error before squaring. This leaves the top-level power
balance status unchanged. All bounds concern exact arithmetic on
the specified dipole model. No spatial continuum limit is assumed.

放宽 GMRES 容差至 0.02 后，合成对照出现功率不闭合，单算接收锥
所得峰值区间漏掉精求解结果。加入激励及残差传播后得到约
73.82–76.04 pW，覆盖约 74.995 pW。强耦合对照即使迭代收敛也不给出
未经证明的收缩界。未计入体素化误差及浮点舍入。

### Finite exposure of a translating receiver

Continue the two-cell exchange example with

```python
gate = dict(clock="common", source="synthetic stage", times_s=[0,1],
            window_s=[.25,.625], interpolation="linear")
scan = dict(half_span_nm=[300,0,0], atol_W=1e-15, exposure=gate)
r = solve(dict(q, **a, fields=False, azimuth=20,
               receiver=dict(b, scan=scan)))["result"]
print(r["status"], r["receiver"]["scan"]["exposure"])
```

Under prescribed slow motion on a shared clock, the focus travels
from minus to plus half-span relative to its nominal position over
times_s. Only the receiver moves. No Doppler transport, path-dependent
instrument phase or clock drift is modeled. A rectangular shutter
selects window_s. For dimensionless midpoint m and half-duration h
in scan coordinates, average each amplitude term with
exp(iβm) sinc(βh) and each power cross term with the same expression
at the difference frequency. Here sinc(x)=sin(x)/x. The coupled
amplitude bound also bounds the change in RMS amplitude by the
triangle inequality. Keep the underlying balance and scan statuses.
At most 1536 directions are supported for pair integration.

The full second gives 46.643 pW mean power versus 9.324 pW in the
coherent mean field. The shorter shutter above receives 14.932 pJ.
An independent time integral of the projected backward hemisphere
is in the installed CLI controls. This is a synthetic linear stage,
distinct from a [moving phase mirror](modeexposure.md).

接收焦点按已知直线轨迹运动，散射体和入射场固定。矩形快门内先求瞬时
模式功率再作时间积分。采样间运动未知、时间覆盖不足或超出方向对预算
时不返回能量。仅用于准静态合成算例，未包含硬件标定与时钟偏差。

## Vacuum momentum / 真空动量

Set `momentum=True` in Python. Up to 256 candidate cells, counting the
bounding cube for a sphere. The Cartesian vector force_N in momentum
uses the incident interference first moment minus the scattered first
moment, each in watts, divided by c. Positive force is momentum retained
by the object. This is a total force, with no assignment to local cells.

The interference term uses the discrete incident pupil. Integrate
the dipole recoil over the entire sphere analytically. For a pair of
moment_nm3 vectors p,q write n along rₚ−r_q and t=k|rₚ−r_q|. Put
D=p·q*, X=n·p, Y=n·q*, A=j₂(t)/t with spherical Bessel functions.
Add the imaginary part of

    8π k⁴ { [(j₁−A)D + j₃ X Y] n − A(p Y + q* X) }

once per pair. This follows by integrating the transverse projector
times direction and exp(−it n·u) over outgoing u. Only first and third
angular harmonics survive. Single dipoles give zero. Multiply by
power_W/λ². Compare angular_first_W from the sampled output, and check
recoil_grid_change_N. That difference cannot test incident sampling,
the dipole approximation or surface geometry.

Run `python benchmarks/focused_sphere.py`. To reproduce a sphere at
+700 nm relative to focus set focus_nm to [0,0,−700] for a sphere at
zero. At diameter 5, radial illumination gives −1.890 fN versus
−1.900 fN by [multipoles](miefocus.md). At −700 nm, azimuthal
illumination gives +0.3543 versus +0.3671 fN. The latter discrepancy
is about 3.5% despite close agreement of the two recoil integrations.

焦点坐标和相对球心位移符号相反。连续远场反冲积分与离散角积分
吻合，只能检查给定偶极矩的辐射积分。与独立多极解的差异还包括
入射投影、体素极化和空间边界误差。


## Annular incident and receive modes / 环形照明与接收

Set inner_na separately for the source and optional receiver. Each
defaults to zero and must be below its own outer na. Use the power
delivered after obscuration. The solid angle is 2π times the difference
of the inner and outer polar cosines. The illuminated annulus defines
collected_W and the matched port. The forward central disk receives
central_W, part of transmitted_W. The separate receiver projects the
backward field. Its scan error estimate keeps the outer polar angle
as an upper bound on integration width and uses the actual annular
solid angle. A narrow ring can give a loose error estimate.

For the synthetic radial [sphere control](miefocus.md), set na=0.8,
inner_na=0.4, radial=14, momentum=true and focus_nm=[0,0,−500] for
a fixed sphere at the origin. Translating the focus this way matches
the sphere offset +500 nm. At 1 mW the 3 and 5 cell diameter models
give +0.721 and +0.717 fN compared with +0.712 fN from multipoles.
Run `node tests/voxfocus.cjs` for this comparison and a single axial
dipole control. The two spacings provide no general discretization bound.

光源与接收端各自设置内数值孔径，匹配端口沿用光源的环形范围。
固定球时，焦点移动方向与球相对焦点的位移相反。


### Independent angular detector / 独立角域探测器

Use the same detector object as in [miefocus](miefocus.md). For
example add `detector=dict(side="backward",inner_na=.4,na=.8)` to
the request. The detector has its own quadrature split at source
edges. Moving an edge leaves the incident field, induced moments and
source normalization unchanged. The angular work limit includes the
extra directions. Refine radial and azimuth separately.

The integrated intensity power_W has two decompositions. One sums
direct_W, scattered_W and signed interference_W. The other sums
meridional_W and azimuthal_W in the local spherical tangent basis at
each outgoing direction. These local analyzers vary across the pupil.
They do not model a single fixed laboratory polarizer. For the +500 nm
radial example, 5 cells across give 119.398 nW in the backward annulus
and 86.985 nW matched. The sphere calculation gives 119.043 and
86.721 nW. Tiny cross-polarized power on the voxel grid can reflect
broken rotational symmetry and discretization.

独立角域积分不改变照明采样。沿出射方向选取局部子午和方位基，
分别积分后求和等于总功率。固定方向的实验室检偏器另需光路映射。


### Polarization after ideal collimation / 理想准直后的偏振

```python
from os_photonics import solve
q = solve({"task":"examples"})["voxfocus"]
for charge in (0, 2, -2):
    d = solve(dict(q, basis="x", charge=charge, radial=14,
                   detector=dict(side="backward", na=1)))["result"]["detector"]
    print(charge, d["local_stokes_W"], d["collimated_stokes_W"])
```

Both arrays use I,Q,U,V with V=2 Im(A B*) and exp(−iωt). Integrate
Stokes vectors with ray power weights. For local_stokes_W take A,B
along eθ,eφ. For collimated_stokes_W rotate each ray about eφ onto
σz, σ=+1 forward or −1 backward. Express fields on x,σy to preserve
handedness. Thus the transported pair is

    (σ cosφ A − sinφ B, sinφ A + σ cosφ B).

A uniform ideal x analyzer after collimation reads (I+Q)/2 using
the transported array. This assumes lossless meridional rotation,
no retardance, and integration over the complete accepted pupil.
It does not describe coherent recombination into one spatial mode.

Check an isolated isotropic site at the origin, full backward hemisphere.
For x illumination without winding, let t=|cosθ|. The local dipole
components are proportional to (−t cosφ,−sinφ). Azimuthal averages
give I=(1+t²)/2, local Q=(t²−1)/2 and transported Q=(1+t)²/4.
Integrate t from 0 to 1 to obtain Q/I=−1/2 locally and +7/8 after
collimation. Winding ±2 instead drives an on-axis dipole proportional
to (1,±i,0). Local fields are proportional to (−t,±i) up to phase.
Integrating V=±2t against I=1+t² gives V/I=±3/4 in both bases.
The transported Q and U then vanish by rotational symmetry.

反向准直后用 x 和 −y 保持右手系。两种坐标下圆偏振分量相同，
线偏振分量须在逐方向旋转后再积分。此处没有引入镜片相位差。


### Complex pupil states / 复振幅入瞳偏振

For source or receiver, basis may also be a unit Jones pair
[[Re X, Im X],[Re Y, Im Y]] on the incident x,y axes (norm tolerance
1e−12). Rotate both components to each ray before applying the winding
and focus phase. Preserve common phase. For a receiver specify the
**forward** test state. Its time reverse is the accepted outgoing mode.
Reciprocity uses a bilinear pairing between that forward test field and
the induced moments, without an additional conjugation.

Run `python benchmarks/focused_sphere.py` for a four-state experiment
on the default isolated voxel. Prepare x, y, (x+y)/√2 and (x−iy)/√2.
The last has positive incident V. Use the average of x and y output
Stokes vectors for the intensity column and half their difference for
Q. Subtract the average from the other two responses for U,V. The
backward full hemisphere after collimation gives a Mueller matrix
normalized to its first element of diag(1,7/8,−7/8,−3/4). The negative
U and V signs follow from the signed exit axes. A circular dipole has
zero overlap with its own time-reversed input in this control although
the angular detector still receives power. The reduced polarization
after angular integration is compatible with deterministic scattering
in every direction.

可用归一化复数对设置照明或接收测试场。接收模式由正向测试场
时间反演得到。四种入射态在同一几何、曝光和功率下重建归一化
穆勒矩阵。此处偏振度降低来自角度积分，未假定样品随机变化。


### Detector coating before collimation / 准直前的探测膜系

Attach coating to detector with source, layers in encounter order
([film](film.md) n and thickness_nm), and a real constant substrate_n
at least as large as the host index. Up to 256 layers. The planar
normal into the substrate is +z forward or −z backward. The angular
stop is specified on the incident side. Assume a remote planar filter
accepting every ray in this stop, a semi-infinite exit, no multiple
returns to the device, and an ideal collimator in the exit medium.
The incident geometry and wavelength come from the device. Optical
constants must cover this wavelength. Refine radial quadrature across
coating resonances. Unsupported cutoff or unresolved films may fail.

Unfiltered detector readings remain available. detector.filtered
reports reflected_W, absorbed_W, transmitted_W, balance_error_W and
the local and collimated transmitted Stokes arrays. Use the complex
film transmission phase and magnitude √T for flux-normalized ray
amplitudes. Local meridional and azimuthal components multiply p and s
respectively. The tangential p projections on both sides have the same
sign. Weight by incident solid angle throughout. No additional exit
Jacobian applies to the transported ray powers. Filter heat is separate
from absorption in device cells.

The installed focused_sphere benchmark uses a radial drive at a single
site. The resulting axial dipole emits p polarization with sin²θ intensity,
so its backward 40–50° annulus weights T_p by sin³θ dθ. Use eight
(2.15,1.45) pairs quarter-wave along z at 45° and 500 nm on n=1.52.
At 532 and 600 nm the transmitted fractions of the intercepted power
are 0.044944 and 0.908290. Evaluating just 45° gives 0.038034 and
0.934195. These are synthetic two-line controls. Node tests separately
check signed U and V against a one-layer characteristic matrix.

按实际接收角和偏振逐方向计算复透射，透射功率归一到光阑内滤光前
功率。探测膜的吸收与散射样品的吸收分列。未模拟基底背面或反馈。


### Power-only detector table / 缺少相对相位的透射率表

```python
from os_photonics import solve
site = solve({"task":"examples"})["voxfocus"]
table = dict(source="synthetic", kind="synthetic", incident_n=1, wavelength_nm=532,
             interpolation="linear", rows=[[0,1,1],[90,1,1]], analyzer=[0,0,1])
d = solve(dict(site, basis="x", charge=2, radial=12,
               detector=dict(side="backward", na=1, power_table=table)))["result"]["detector"]
print(d["power_only"])
```

Choose either coating or power_table. Enter 2–64 strictly ordered rows
[angle_deg, Tp, Ts] for the same wavelength and incident index. Angles
from the surface normal must span the entire annulus. Explicitly assume
linear interpolation in degrees between adjacent power fractions.
Use kind measured or synthetic with source attribution. No extrapolation,
spectral averaging, inferred absorption or calibration error model.
Require isotropic diagonal transfer and ideal collimation as above.
Specify a unit Q,U,V analyzer vector in the signed exit basis. Read
transmitted_W before the analyzer and analyzed_W as a range after it.

Split at table knots. At each polar quadrature node all azimuths share
one unknown p minus s phase δ. Rotate the analyzer back to the local
basis (q,u,v). With a,b the outgoing local fields scaled by √Tp and
√Ts, each ray contributes its weight times

    ((1+q)|a|² + (1−q)|b|²)/2 + Re[(u−iv) a b* exp(iδ)].

Sum complex cross terms over azimuth **before** taking their magnitude.
Sum those magnitudes over rings to obtain the radius. This is exact
for independent phases per discrete ring. A physical stack may correlate
angles, narrowing the range. Refine sampling separately.

The example gives [1/8,7/8] of the intercepted power for a circular
analyzer. Winding zero with the same x basis gives exactly 1/2 because
the azimuthal cross terms cancel. Allowing an unrelated phase for every
ray would lose that cancellation. The tests also use an axial dipole
with Tp linear from 0 to 1 on the hemisphere, giving 7/(3π) transmission.

仅有功率表时，同一入射角各方位共享相对相位。先在环内相加再取模，
保留方位抵消。区间针对离散角度与给定插值模型，不含仪器误差。


### Bounded transmission knots / 有误差范围的共享端点

Replace any Tp or Ts by a hard [low,high] interval inside [0,1].
Document the bounds_source in power_table. Keep the same knot values
across all rings. For uncertain powers the result gives
transmitted_range_W and an outer analyzed_W range. Replay candidate_rows
as a point table to recover minimum_candidate_W at the low analyzer
endpoint. gap_W is its distance from the best computed lower bound.
The upper endpoint and both total transmission endpoints use monotonicity.
The interval box allows independent choices at different knots.
It need not be tight for correlated calibration errors.

After azimuth summation each ring contributes A x + B y ± C √(xy),
where x,y are linearly interpolated powers and A,B,C are nonnegative.
The minus branch is convex. For any r>0 use
√(xy) ≤ (r x + y/r)/2. Each iteration chooses r near √(y/x),
with a positive floor on both powers, then accumulates the resulting
linear coefficients back to the shared knots. Minimize this linear
function on the knot box by choosing endpoints. Move toward this corner
with step 2/(iteration+2) starting at iteration zero. Keep the largest
nonnegative lower bound and the smallest feasible value for up to
64 steps. This gap is for the sampled model in real arithmetic. No
roundoff, angular or interpolation error is included.

In the preceding charge-two example, set rows to
`[[0,1,[0,1]],[90,1,[0,1]]]` with bounds_source="synthetic passive range".
At 16 radial nodes the minimum is between 0.0032345 and 0.0032981 of
intercepted power. Treating Ts as independent on each ring would allow
Ts=cos²θ and zero. For an independent continuum check set t=cosθ,
u=2 asin(t)/π and Ts=a u+b(1−u). The destructive analyzer fraction is
3/8 times the integral of (t−√Ts)² on [0,1]. For b=0 the stationary
a is (∫t√u/∫u)² near 0.89355. The derivative in b is positive there.
Midpoint integration gives about 0.003238. This is a refinement check,
not a continuum guarantee for the discrete bounds.

每次更新一组共享的表格端点，利用凸函数的线性下界与可行候选值
夹住最小读数。差距只描述给定角度采样的优化误差。


### Pump leakage

Can the 532 nm leakage be below 4%?

Run `python benchmarks/focused_sphere.py` from the checkout after
installation. Read the lines beginning Dipole dichroic, Dichroic counts
and Dipole matrix control. All quantities below are synthetic. The
decision applies to 532 nm power transmitted through the coating
divided by pump power intercepted in the same 40–50° pupil.

The isolated voxel control represents one electric dipole. Under
radial illumination its moment lies on z. An independent characteristic
matrix calculation uses p admittance n²/√(n²−sin²θ), includes the exit
flux factor and integrates with 1000 midpoint samples, weighted by
sin³θ. It agrees with the angular field result within 10⁻⁸ absolute
transmission. The central ray alone would pass the illustrative
threshold at 3.8034%. The full pupil fails at 4.4944%.

For an ideal equal splitter upstream of the filter and quantum
efficiency 0.5 in both channels, the reference mean above dark is
0.25 P Δt λ/(hc). Here P is the full intercepted 75.66575 pW.
Use the transmitted 3.40071 pW instead for the science channel.
Assume a unit-throughput response ratio in [0.99,1.01]. The example
rounds expected counts at nominal ratio one. It adds stable Poisson
backgrounds of 5000 and 2000 counts/s respectively. The two dark
acquisitions per setting last 100 times its light exposure.

| Exposure | Science on | Reference on | Science dark | Reference dark | Transmission range |
|---|---:|---:|---:|---:|---:|
| 100 µs | 228 | 5066 | 50 | 20 | 3.350–5.919% |
| 20 ms | 45638 | 1013261 | 10000 | 4000 | 4.364–4.628% |

Use both rows as one fixed [count family](growthcover.md) at alpha
0.05. The short result remains inconclusive. The long result excludes
4% and the central-ray estimate. This is a conditional confidence
procedure illustrated with rounded means. It estimates neither test
power nor actual failure probability. A moving spectrum, unmatched
apertures, gain drift, saturation or an unknown return path invalidates
the comparison. No claim is made about the full signal band.

统计区间针对同一角域的泵浦透射比例，分母是分光前截获的泵浦功率。
短曝光无法判定，长曝光排除示例阈值。未测量仪器性能，也没有用两个
波长代表整个通带。


### Unknown radial vignetting / 未知径向渐晕

For detector.coating add a sibling
`vignetting={"source":"synthetic","max_lost_fraction":0.2}`.
Assume a scalar pupil attenuation before the splitter common to
both paths, constant around each polar ring. The loss allowance
applies to intercepted optical power before filtering. It specifies
neither an area nor the fraction of angular nodes removed. No diffraction
from the stop, polarization dependence or spatially coherent mixing
is included.

Read detector.filtered.vignetting. The rows record full-ring
incident_W and transmitted_W. The low and high objects each contain
a keep array in the same order. Multiply both columns by these weights
and sum separately, then divide transmitted by incident. status dark
means the denominator vanished before attenuation. Existing unmasked
readings are unchanged.

For fixed retained incident power, exchanging equal watts from a
higher-transmission band to a lower one decreases the ratio. Thus fill
in ascending order for the minimum, descending for the maximum. Retain
the minimum required watts, partially filling one boundary band as
needed. Uniform rescaling can always reduce a larger accepted power to
that floor without changing the ratio. A separate five-ring test
enumerates every vertex. The extrema apply only to the stated discrete
rings and independent radial weights.

At 32 polar nodes the 532 nm example gives 4.1350–4.7473% with at most
10% lost and 3.8087–5.0213% with at most 20% lost. The first interval
still excludes the 4% limit. The second permits both outcomes. At 48
nodes the 20% interval is 3.8079–5.0218%. These ranges describe
different possible measurements before observing any counts. Do not
reuse the unmasked synthetic counts to infer which mask was present.

两通道共用光阑仍可能改变谱线透射比例。若仅知道总损失，按各环透射率
排序求两端并返回可复算的保留系数。不能据此推断实际遮挡位置。


### One pilot line constraining a common mask / 辅助谱线约束共用光阑

```sh
python -m os_photonics --python-example pupil_limits | python -m os_photonics.pupil_limits
```

Use `from os_photonics.pupil_limits import bounds`. Pass target and
pilot rows from detector.filtered.vignetting.rows. Require the same
angular grid (up to 1024 distinct angles, identical values), pupil
orientation and axis, one fixed scalar attenuation profile at both
wavelengths, and no masked-out bins in the inputs. Declare source,
shared_radial_mask=true, max_lost_fraction on the **target** input and
pilot_interval for the pilot transmitted-to-intercepted power ratio
after masking. Both incident distributions may differ. Supply positive
incident watts in every row. Do not reuse the model for chromatic
vignetting, polarization selection or clipped pilot data.

Let w,u be the two normalized incident power arrays and x,y the
per-ring target and pilot transmissions. Set m to the retained
fractions. By uniform rescaling take w·m equal to the minimum permitted
retained fraction. The lower pilot constraint becomes
Σ uᵢ(yᵢ−lo)mᵢ ≥ 0. The upper constraint uses hi−yᵢ. If unconstrained
sorting violates either side, the optimum can be taken on that side's
boundary by convex interpolation. For signed objective ±x and violated
constraint g·m ≥ 0, sort by ±xᵢ−λgᵢ/wᵢ and fill as above. Increase
λ≥0 and bisect to bracket the switch. Mix the two masks at equality.
The penalized minimum bounds the signed objective below, allowing a
gap check and outward padding. This is floating point optimization on
a finite grid. A failed bracket or numerical check gives unresolved.
An unreachable pilot edge gives incompatible. Each endpoint includes
a witness keep in angles_deg order.

The installed two-bin example tests unequal illumination. For fraction
q of retained target watts at 50°, target transmission is 0.1+0.8q
and pilot transmission is (0.2+1.4q)/(1+q). In the 32-ring dichroic
control, keep the same 20% loss allowance. A synthetic 600 nm pilot
interval [0.907,0.909] constrains 532 nm transmission to about
[0.04315,0.04697]. An 800 nm interval [0.991,0.993] instead yields
[0.03809,0.04909]. These are separate hypothetical measurements.
The 600 nm result excludes 4% within this model. No unique mask or
true calibration follows from one pilot.

约束按同一角度共享保留系数，允许两条谱线入射功率分布不同。
若光阑随波长变化，不能转用辅助谱线的限制。上下界各有可复算
的遮挡系数，不表示已确定真实光阑。


### Uncertain pilot illumination / 辅助谱线角分布误差

Set pilot_weight_error=δ in [0,1) and give weight_source for a
nonzero allowance. Each nominal pilot bin may have a separate positive
power multiplier in [1−δ,1+δ], applied to both reported watts. Local
transmission, target illumination, angular alignment and common mask
remain fixed. This models angular redistribution in the pilot, with
no constraint on its absolute scale. It does not allow a blocked
target ray to bypass the stop. Correlated errors may give a smaller
range. Replay each returned pilot_weight_factors array together with
its keep array in target angle order.

For any mask, the pilot ratio varies continuously over the multiplier
box. To test reachability from below, multiply positive coefficients
of uᵢ(yᵢ−lo) by 1+δ and negative ones by 1−δ. This maximizes the
signed pilot residual. Use the same rule for uᵢ(hi−yᵢ) from above.
Either the unconstrained optimum can now satisfy the interval by
moving its multipliers toward that corner, or the active boundary
uses those extreme multipliers. The same one-dimensional penalty
search applies. This argument assumes a single pilot interval.

The synthetic 600 nm control retains the 20% target loss budget.
At 5% relative uncertainty the sampled 532 nm interval widens to
4.2501–4.7708%. At 30% it reaches 3.9469–5.0213%, crossing 4%.
This sensitivity example assigns no measured calibration accuracy.

两路继续共用同一光阑。辅助谱线每环的入射与透射功率同乘一个有界
系数。记录两端的系数与光阑以便独立核算。误差范围为合成假设。


### Two sectors at one radius / 同一半径的两个扇区

Run `python benchmarks/focused_sphere.py` and read Sector pilot and
Sector contrast. Two incoherent sectors each carry half the original
pump power. Local coating transmissions are 0.005 and 0.085 in that
order. These are prescribed synthetic responses, for example from
different local polarizations. An achromatic scalar intensity mask
acts on both pump and pilot upstream of the coating.

| Mask (low, high) | Integrated pilot | Leakage / original pump | Leakage / surviving pump |
|---|---:|---:|---:|
| (1, 0.7) | 85% | 3.225% | 3.794117647% |
| (0.7, 1) | 85% | 4.425% | 5.205882353% |

Both masks have identical radial averages. For mask weights l,h,
divide (0.005 l + 0.085 h)/2 by (l+h)/2 to get the last column.
Its two values straddle 4%. The radial bounds above assume constant
attenuation around each ring. They cannot distinguish these masks.
Do not encode two sectors as separate polar angles.

A spatially resolved pilot monitors the surviving pre-coating power
at the high and low positions. Under equal calibrated input, common
positive gain and zero offsets, C=(high−low)/(high+low) and the last
column is L=0.045+0.04 C. In a separate synthetic observation
C=−0.15±0.02 gives L≤3.98%. Widening to ±0.03 gives [3.78%,4.02%],
leaving the 4% decision open. Require nonzero total pilot signal.
Independent gains, offsets, uncertain registration or chromatic
attenuation need their own constraints.

总参考读数只保留两扇区的平均值。以遮挡后、膜前幸存泵浦为分母时，
两种遮挡使泄漏分居 4% 两侧。分位置参考只有在照明、增益、零点、
方位配准和消色差假设成立时才可用于上述判定。

For ring-dependent sectors and a shared continuous rotation, see
[azimuthal calibration](sector_pupil.md). 多环方位分区可加入共用转角、
逐区增益、零偏和跨波长遮挡误差，参见[光阑监测](sector_pupil.md)。
