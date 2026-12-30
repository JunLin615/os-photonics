# Focused spherical multipoles / 聚焦照明下的球谐对照

Run `python benchmarks/focused_sphere.py` after installation. Use
`solve({"task":"examples"})["miefocus"]` for an editable request.
Use [Mie](mie.md) material conventions, vacuum wavelengths and radii in nm,
and [voxfocus](voxfocus.md) power_W, na and uniform amplitude per steradian.
The homogeneous sphere is centered at the focus. Only radial or azimuthal
polarization, no vortex, are supported. Both material and illumination
are synthetic in the examples.

For axisymmetric illumination the unit-normalized tangential basis is

```
f_l(θ) = sqrt((2l+1)/(4πl(l+1))) sin θ P'_l(cos θ)
```

along eθ for electric modes and eφ for magnetic modes. Project the incident
angular amplitude onto f_l by integration with 2π sin θ dθ over the cone.
The scattered angular coefficient is −2 a_l times the projection for
radial polarization and −2 b_l for azimuthal. Each mode scatters four
times its projected power times the squared modulus of the Mie coefficient.
Use the separate Wronskian loss terms for absorption. Retain the incident
top hat exactly when integrating outgoing power, including its interference
with the scattered field. collected_W refers to the illuminated part of the cone.
Compare modal_error_W to the independently integrated balance_error_W.
Increase nodes and max_order separately. Too few modes can satisfy both
power checks. The first-mode projection and hemisphere split have closed
form checks in `node tests/miefocus.cjs`.

At 532 nm, NA 0.8 in air, a 60 nm radius sphere of n=1.5+0.01i with
1 mW incident absorbs 522.81 nW radial and 49.85 nW azimuthal. The latter
has zero incident electric field at the origin. The finite particle still
samples nonzero field. [Partial-volume dipoles](voxeliter.md) give 43.12
and 46.89 nW azimuthal for 3 and 5 cells across the diameter. These errors
persist despite a power residual below 1 pW.

轴对称径向偏振只激励电多极，方位偏振只激励磁多极。用归一化的切向
球谐基投影入射角谱，吸收和散射分模式计算，再独立积分整个出射角谱。
球体必须放在焦点。算例中方位偏振的轴心电场相消，但有限球仍吸收约
49.85 nW。对照体素网格的差异反映空间近似，功率闭合不足以验证精度。

## Interior Joule heating / 内部焦耳热

Set interior_nodes (2–64 Gauss points each in radius and cos θ) when both
external and internal size parameter magnitudes are ≤ 8. With ψ=z j_l,
ξ=x h_l^(1), z=mx and relative index m, the regular electric and magnetic
coefficients are respectively i m/(m ψ ξ′−ψ′ ξ) and i m/(ψ ξ′−m ψ′ ξ).
The incident electric multipoles carry 4π i^(l−1), magnetic 4π i^l.
Sum their complex fields before squaring. With λ in the background medium,
multiply by (P/λ²)(2π/λ) Im(m²) for local heat density. No normalization
to the independently obtained far-field loss is applied.

inside.rings 每项是绕 +z 的积分环，rho_nm、z_nm 为圆柱坐标，volume_nm3 为积分权重，
density_W_m3 为采样密度，watts 为加权功率。积分环并非有限体积单元。
error_W 为体积分减远场吸收。centroid_z_nm 和 rms_rho_nm 为吸收加权轴向质心与横向均方根半径，
无吸收时返回 null。应分别加密内部积分、入瞳角度和多极阶数。
[热学对照](../examples/focused_volume.py) 将均温偏差分解为总功率、源质心、网格映射和导热残差。

## Matched return / 匹配接收

Use `matched=True` as in [voxfocus](voxfocus.md). The normalized
pupil overlaps the forward scattered multipoles with the same real
coefficients used for illumination. For reverse collection at −u,
the polar basis vector is unchanged and the azimuthal vector flips.
The derivative of the Legendre polynomial contributes (−1)^(l+1).
Thus radial modes take (−1)^(l+1) and azimuthal modes (−1)^l.
Amplitudes use the outgoing angular normalization. The forward
amplitude includes the unit direct wave. Check angular quadrature
and multipole truncation before interpreting a dark mode.

反向接收时，径向和方位偏振的符号因子相反。将各阶复振幅投影后再取
模平方换算功率。前向结果含单位入射项，另列纯散射振幅。

## Axial momentum scan / 轴向动量扫描

Use vacuum and set `axial_scan_nm=[-700,0,700]` in the installed example.
Read the axial array in input order. The sphere center is at z relative
to a fixed focus, positive downstream. The top-level outputs, interior
fields and matched receivers still refer to z=0. Maximum 64 positions
within ±20 wavelengths. Results are sampled. Refine nodes and max_order,
especially for large phase excursions. No stability claim is inferred.

At each position multiply the normalized incoming top hat by exp(ikzμ),
where μ=cos θ. Let C be its complex harmonic projections and S the
scattered coefficients. Multiplication by μ has only adjacent entries
J(l,l+1)=√[l(l+2)/((2l+1)(2l+3))]. To evaluate the incident interference
term for l=L retain one extra incident order L+1. No additional
scattered order is assumed. In units of incident power the extinction
first moment is −2 Re⟨JC,S⟩ and the scattered one is Re⟨S,JS⟩.
Subtract and divide the corresponding watts by c for force_N.
Independently integrate the outgoing minus incoming angular intensity
times −μ/c for angular_force_N. These checks share the illumination
projection. At the centered electric or magnetic dipole truncation
the scattered first moment vanishes and the extinction moment divided
by extinction is 2 sin³θ₀ / [3(θ₀−sin θ₀ cos θ₀)].

Run `python benchmarks/focused_sphere.py`. With radial polarization
at z=−700 and +700 nm, absorbed power is 232.493 nW at either point.
Forces are +6.874 and −1.900 fN. Absorption depends on |C|², even
in z, while interference depends on relative phases. Use only the
net axial force of this centered, axisymmetric synthetic model.

球心沿光轴偏移时保留入射角谱的复相位。总吸收相同不能确定力的方向。
扫描与焦点处的内部场、接收结果分开。角积分与相邻阶递推相互核对，
仍需检查角谱采样和多极截断。没有横向稳定性或真实设备性能结论。

### Shifted heat and receiver phase / 偏移后的吸收与接收相位

For each axial row, matched=True also returns matched, and interior_nodes
requests inside. The scan budget is 8192 rings summed across positions.
Inside ring positions and centroid are **relative to the sphere center**.
To place them in the fixed focal frame add the row's z_nm once. Use the
complex C coefficients in the internal multipoles. Do not renormalize
heat to the far-field answer.

The fixed illumination optics define the matched reference. The forward
scattered projection uses conjugate(Cₗ) Sₗ. The reverse projection uses
Cₗ Sₗ times the parity sign above, since reception is time reversed.
Replacing both factors by conjugates would eliminate the double-pass
phase in a one-mode truncation.

In the radial ±700 nm example, in order of increasing position, the
absorbed power centroid relative to the sphere is +2.29815 and −0.84484 nm.
The reverse amplitudes are −0.00079430+0.00533923i and
−0.00021602+0.00537574i. Equal absorbed power allows different centroid
and coherent readout. The benchmark compares with [focused voxels](voxfocus.md)
and refines internal quadrature, pupil and mode count. Five cells across
give centroid discrepancies below 0.05 nm and relative complex amplitude
differences below 3% for both prescribed polarizations. Those are sample
differences only.

球心坐标和内部吸收环坐标不能相加两次。接收相位参考固定在照明光学系，
反向接收投影保留往返相位。两位置吸收相同，但质心和复振幅均不同。

### Cartesian heat transfer / 吸收环映射

Use `from os_photonics.ringgrid import map_rings` or pass its keyword
object on stdin to `python -m os_photonics.ringgrid`. See the rotated
circle in `benchmarks/focused_sphere.py` and the two-package example
`python examples/focused_volume.py` with [Physics at c02eef5](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2).

Give source, absorbed_W (independent optical reference), inside.rings,
center_m (sphere center in bench coordinates), axes_bench (local x,y,z
as right-handed orthonormal vectors in bench coordinates) and grid.
The bench origin_m is the lower corner. Supply shape and spacing_m in
xyz order. Each ring has rho_nm, z_nm relative to the sphere, and
integrated watts, uniform in azimuth. Transform its circle to the grid.
For each coordinate solve c+a cos φ+b sin φ equal to each grid plane.
Classify the open arcs by midpoint and deposit by angular length.
Internal seams belong to the higher bin and the last face is included.
A missing arc returns its index, lost fraction and watts, with null grid.
No renormalization. Output generation_W_m3 is x fastest. The mapped
centroid uses thermal cell centers. The optical error compares total ring
watts with absorption. The balance error also accounts for lost watts.
Arc integration does not remove radial or polar quadrature error.

Keep the material at bench zero and move the focus. Use a synthetic
120 nm homogeneous cube with k=1 W/(m K), fixed 300 K at z−, other
faces insulated. There is no spherical thermal interface. For top-face
mean rise the one-dimensional integrated heat equation gives
P(60 nm + z_centroid)/(area k). Compare this independently with the
optical and mapped centroids. At sphere offsets −700 and +700 nm
the predicted rises are 1.00582 and 0.95508 K. A 1 K illustrative
threshold separates them despite equal watts. This is a mathematical
continuum control at nanometre scale, without a transport validity claim.

球心固定，移动焦点。以同一组三维热网格分别检查吸收功率、缺失弧段、
源质心和热面均温。此例采用均匀导热方块，未描述真实纳米界面。
倾斜圆环恰有三分之一落在分界面上方，裁去对应网格后拒绝输出热源场。

## Continuous axial interval in a discrete pupil / 离散光瞳的连续轴向区间

Optionally set axial_bracket_nm to [0,500] for the vacuum example.
The same scan position limits apply. Use at most one million
nodes² × orders. Inspect axial_bracket.status before reading root_nm.
This test is separate from axial_scan_nm and uses no fitted force curve.

Expand C and S as finite sums over directions with phases k z μᵢ.
Compute the incident first moment directly with μᵢ, and use the
adjacent-order relation for scattered recoil. Collect diagonal terms
and combine conjugate pairs. The axial force is then

    F(z) = dc + Σ Re[bᵢⱼ exp(i wᵢⱼ z)],  wᵢⱼ = k(μⱼ−μᵢ).

The triangle inequality bounds |F″| by Σ |bᵢⱼ| wᵢⱼ² everywhere.
On each equal panel extend the midpoint slope by this bound times
half the panel width. Double up to 64 panels. Require opposite endpoint
signs and a strict common derivative sign, then bisect. A decreasing
crossing is labeled restoring along z alone. N/nm is used for slopes.
The floating-point guard uses 10⁻¹¹ times the summed magnitudes for force
and that value times k for slope. It is not directed rounding.

Run `python benchmarks/focused_sphere.py`. The finite sums have unique
decreasing crossings near 439.2575 nm radial and 175.7252 nm azimuthal
over [0,500] nm. Increasing nodes from 32 to 48 and adding four orders
retains both rounded values. The azimuthal check on [0,700] nm remains
unresolved because its derivative enclosure includes zero. A failure
to prove monotonicity need not indicate multiple roots.

区间只控制给定离散模型中采样点之间的变化。根区间宽度不包含光瞳
离散、多极截断、材料或几何误差。轴向负斜率不能推出横向稳定性、
动态稳定性或实际位置精度。

### Continuous pupil at fixed multipole order / 固定多极阶数的连续光瞳

Inspect axial_bracket.continuous_pupil separately. The interval
argument above controls position. To extend it to the exact uniform
pupil integral, bound the L+1 projection errors and their derivatives.
For a Bernstein ellipse of parameter ρ in the mapped integration
variable, |Im θ|≤a=θ₀(ρ−ρ⁻¹)/4. Then sin and cos have magnitude
at most h=cosh a. Bound the harmonic derivative polynomials by the
absolute-value Legendre recurrence at h. Include sin²θ from basis
and measure and exp(k max|z| sinh a) for the phase. If M bounds the
norm of the vector integrand, the Chebyshev tail beyond degree 2N−1
is at most 2Mρ^(1−2N)/(ρ−1). The exact integral and positive Gauss
rule agree through that degree, giving error e at most twice the span
times the tail. A derivative in z adds at most kh, so put d=he for
the derivative error divided by k.

Exact normalized projections and their derivatives divided by k have
norm at most one. Multiplication by μ is contractive. Write m for
twice the largest retained absolute scattering coefficient, and
B=(2m+m²)P/c. The quadratic force error is at most B e(2+e).
Differentiating both factors gives 2Bk(e+d+ed) for the slope error.
Require both endpoint signs and the slope margin to survive the errors
and numerical guard. Enlarge the root bracket by force uncertainty
divided by the surviving minimum slope magnitude.

At 8 nodes both discrete crossings pass while the pupil check remains
unresolved. At 12 nodes the continuous radial root lies in
439.253–439.262 nm and the azimuthal one in 175.718–175.732 nm
at the same retained orders. See `node tests/miefocus.cjs` for the
48-node comparison. The quadrature formula assumes real arithmetic.
A very small analytic tail does not estimate floating-point errors,
errors in Mie coefficients, or omitted multipoles.

附加区间只处理连续角积分。若返回 unresolved，不应将离散光瞳区间
直接当作连续结果。假设实数运算，数值保护量并非严格舍入证明。

### Omitted multipoles / 多极截断余项

For x=2πR/λ≤1 in vacuum inspect axial_bracket.full_series. A missing
tail means the estimate is unavailable. A unique_series result includes
the continuous pupil uncertainty and a bound on every omitted order,
assuming exact retained coefficients and real arithmetic. This still
excludes uncertain inputs, model discrepancy and rigorous rounding.

Let l=L+1 be the first omitted order, m the index, w=m² for radial
illumination or 1 for azimuthal. For any order j≥l, normalize the
regular Riccati function by x^(j+1)/(2j+1)!!, the irregular one by
(2j−1)!!/x^j, and each derivative by the derivative of that leading
power. Call the four normalized factors P,R,Q,S respectively.
The regular series has successive ratios
−x²/[2p(2j+2p+1)] for p≥1. The irregular series ratios are
x²/[2p(2j−2p+1)]. The last odd factor has magnitude at least 1.
Thus with t=x²/[2(2l+3)], s=x²/2, the corrections to unity for
P and R are bounded by exp(t)−1 and exp(s)−1. Derivatives multiply
terms by 1+2p/(j+1) or 1−2p/j. Use z=|m|²t for the internal regular
functions at mx.

After canceling common factors, the irregular denominator combination
up to sign is w P(mx) S(x)+(1+1/j)Q(mx) R(x). With b=1+1/l, bound
its magnitude below by

    D = Re w + 1 − |w| [exp(z+s)(1+2s/l)−1]
                 − b [exp(z+s)(1+2z/(l+1))−1].

The regular numerator magnitude is bounded above by

    N = x^(2l+1) b exp(t+z) [ |w|(1+2t/(l+1)) + 1+2z/(l+1) ]
        / ((2l+1)!! (2l−1)!!).

The leading ratio decreases with order. Require D>N>0. The coefficient
bound N/(D−N) follows by reverse triangle inequality. Let g be twice
that bound and M twice the largest retained coefficient magnitude.
Orthogonality bounds the omitted scattered norm by g, including
its z derivative divided by k. Force error is at most
(Power/c) g (2+2M+g), slope error at most 2k times this. Add these
errors before checking endpoint signs, slope and root displacement.

With four retained orders and 32 pupil nodes the radial interval is
inside 439.237–439.278 nm and the azimuthal one inside 175.334–176.116 nm.
The 11-order roots lie inside both. One retained order leaves the
series test unresolved. The upper limits here are conditional on
the example sphere and incident field.

逐阶系数上界配合正交投影限制全部余项，不能把某两阶的差值当作
截断上界。仅当剩余分母下界为正、端点和斜率留有余量时给出区间。


### Central stop / 环形光瞳

Set inner_na between zero (default) and na, excluding na. Use uniform
angular amplitude over [a,b] with a=asin(inner_na/background_n) and
b=asin(na/background_n). Specify power_W **after** the stop. The solid
angle is 2π(cos a−cos b). Both matched modes use the annulus. At focus
central_W counts scattered power entering the forward disk below a.
It is included in transmitted_W and excluded from collected_W. The
unilluminated disk also contributes to the angular momentum-flux integral
for axial force. Use b−a for the integration span in the pupil error.
There is no mask interaction with the sphere or returning light.

In the installed benchmark the radial pupil at 1 mW, NA 0.8, 532 nm,
radius 60 nm and index 1.5+0.01i gives −0.605 fN at z=500 nm. An inner
NA of 0.4 at the same delivered power gives +0.712 fN. Over [0,800] nm
the four-order full-series axial root bounds are inside [439.05,439.46]
and [586.22,586.75] nm respectively. The second case sends about
11.37 nW into the central disk at focus. For a single dipole the
disk fraction of all scattering is (2−3 cos a+cos³ a)/4, independently
of the annulus normalization. This checks the separate forward disk.
No transverse stability or physical instrument performance is inferred.

固定遮挡后的功率，环形光瞳改变不同入射角的相对权重。中心暗区仍可
接收散射，必须计入前向总功率和轴向动量。这里没有模拟光阑反射。


### Angular power detector / 有限角积分探测器

```python
from os_photonics import solve
q = solve({"task":"examples"})["miefocus"]
d = dict(side="backward", inner_na=.4, na=.8)
r = solve(dict(q, inner_na=.4, matched=True, axial_scan_nm=[500], detector=d))["result"]
row = r["axial"][0]
print(row["detector"], row["matched"]["reverse"])
```

The optional detector integrates outgoing intensity over all azimuths
within an independent NA range measured about +z (forward) or −z
(backward). The inner NA defaults to zero. Results at focus and each
axial offset include direct_W, scattered_W, signed interference_W
and their sum power_W evaluated from the total field. Split the angular
quadrature at the illumination edges. In the backward hemisphere and
outside the illuminated annulus the direct and interference terms vanish.
Refine nodes and multipole order independently. There is no detector
response weighting, polarization selection, aberration or feedback.

Here +500 nm gives 119.043 nW returned inside the annulus and 86.721 nW
in its one matched reverse mode. In a forward detector spanning the
illumination, the integrated interference equals minus extinction.
Replacing that term with scattered power alone can predict a net gain
for a passive sphere.

同一角域内的总功率包含与指定接收模式正交的分量。前向探测还须
保留入射和散射的干涉。示例为理想角域积分，未加入仪器响应。
