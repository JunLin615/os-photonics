# ReS₂ reflected Mueller data

Data credit: Tomasz J. Antosiewicz, University of Warsaw,
[Zenodo 6205431](https://doi.org/10.5281/zenodo.6205431),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Scientific context: B. Munkhbat, P. Wróbel, T. J. Antosiewicz and T. O. Shegai,
[ACS Photonics 9, 2398–2407 (2022)](https://doi.org/10.1021/acsphotonics.2c00433),
[SI](https://doi.org/10.1021/acsphotonics.2c00433.s001), Fig. S7, Table S2.
[Source inspection and SI entries](https://github.com/JunLin615/os-photonics/actions/runs/52697903615).
The raw export includes model columns. The separate f3_dataset files are
fitted dielectric functions. Replaying those tensors on the same spectra
would be an in-sample reproduction.

The [RC2 instrument description](https://www.jawoollam.com/wp-content/uploads/rc2-brochure.pdf)
shows a normalized matrix with a leading 1. For diagonal p,s Jones
reflection, p,s intensities mix only I,Q. The complex p,s correlation
transforms by a single complex scale and mixes only U,V. Thus even with
complex lossy reflection coefficients both cross blocks vanish.
Their combined Frobenius norm is dimensionless and invariant to handedness
sign changes, transpose and permutations within each pair. It is sensitive
to rotations of the reference axes mixing Q and U.

## Offline replay

```sh
python examples/res2.py
# Optional byte comparison, local copy of the public ZIP outside the checkout
python examples/res2.py /path/to/zenodo-dataset.zip
```

The included [small extract](../examples/res2_s5.txt) changes only selection,
column names and whitespace. Use the archive README filename convention:
`zenodo-dataset/ReS2/ReS2-data/1-s5-o1-mm.txt` is CompleteEASE order 1,
sample 5, rotation **index** 1. Table S2 gives profilometry 196 nm,
reference rotations −1.6° and −16.2°, fitted orientations 35.8° and
21.8° and fitted thicknesses 203 and 208 nm respectively in table order.
The text header gives no absolute sample azimuth. Do not turn o1 into 1°
or identify a fitted axis with the stage reading. Fig. S7 describes a
selected flake on Si without identifying it as this exact spot. No oxide
thickness is assumed. No forward fit with a real-index stand-in for Si.

The header lists incidence 30° through 60° in steps of 5°. Keep 30°,
600–604 nm only, columns 2,4,6,8,10,12 (one-based with wavelength first).
These are dimensionless M12,M21,M33,M44,M34,M43. The archive's plot_mm_v1.m
uses even columns for observations and odd columns from 3 for fits.
[All six ReS₂ text headers](https://github.com/JunLin615/os-photonics/actions/runs/52698450603)
have the same six element names. The proprietary SEsnap was not decoded. M11 is absent, so normalization follows the instrument convention
and cannot be independently checked from these six entries.

In the usual I,Q (p−s),U,V basis a diagonal Jones matrix also requires
M12−M21, M33−M44 and M34+M43 all zero. At 600 nm the measured combinations
are +0.001039, +0.000740 and −0.000415. These signed differences are
descriptive. Without instrument uncertainty, calibration and alignment
controls they cannot establish statistical significance or uniquely
identify crystal anisotropy. The six entries cannot supply the eight
cross terms in S7. Never fill them with zeros or infer them from fitted
permittivities. For any future refit, reserve 60° before tuning geometry,
offsets or material parameters.

## A check that needs only the six entries

Write a Jones reflection matrix in the p,s power basis as [[A,B],[C,D]],
and T as the sum of its four squared moduli. Use Q = p intensity minus s
intensity, U and V twice the real and imaginary parts of p times conjugate s.
For a nonzero return normalized by M11 = T/2, call the six entries a,b,c,d,e,f
in file order. The two Euclidean lengths

    co    = norm(a+b, c+d, e−f)/2
    cross = norm(a−b, c−d, e+f)/2

equal (|A|²+|D|²)/T and (|B|²+|C|²)/T for one Jones matrix. Indeed the
first vector after division by two has components (|A|²−|D|², 2 Re(AD*),
−2 Im(AD*))/T. The other uses (|C|²−|B|², 2 Re(BC*), 2 Im(BC*))/T.
Reversing V changes the last signs without changing lengths. For incoherent
mixtures, use return-intensity weights and the triangle inequality to get
**co + cross ≤ 1**. This necessary condition does not need the unreported
cross blocks. Neither length is the cross-block norm.

At 600 nm the excess is 0.000847098. All five reported rows exceed 1.
The map to the two vectors is orthogonal up to a 1/√2 scale, so the sum of
lengths changes by at most the Euclidean norm of a six-entry correction.
At least one entry must therefore change by at least excess/√6, about
0.000346 at 600 nm, larger than nearest rounding to six decimal places.
This lower bound concerns the exported numbers under the stated convention.
It gives no instrument error distribution or attribution. In particular
do **not** read the printed cross value as converted power for these rows.

## Which conversion fractions are compatible?

After installation run

```sh
echo '{"source":"synthetic identity, joint L2 bound","elements":[0,0,1,1,0,0],"radius":0.01}' | python -m os_photonics.partial_mueller
```

Supply the six normalized entries in the exact order above. The radius is
an absolute Euclidean bound across all six entries together, after
normalization. It is neither a per-entry limit nor a standard deviation.
Omitting it returns only the required minimum correction. The identity
example allows a crossed fraction of the unpolarized return from 0 to
0.00707107. This is relative to returned power, not incident power.

For any candidate fraction x, the two three-vectors must lie inside
balls of radii 1−x and x. This condition is sufficient for *some*
incoherent Jones mixture. A diagonal Jones pair A,D can generate any
unit direction by choosing their squared magnitudes (1±first coordinate)/2
and relative phase for the other two coordinates. Likewise use C,B for
the crossed sector. Mix opposite directions to shorten either vector,
then weight the sectors by 1−x and x. Overall attenuation can always
reduce the absolute response without affecting these six ratios.

Radial projection in each ball gives the squared minimum correction

    2 (max(0, co−1+x)² + max(0, cross−x)²).

It is convex with a minimizer at (1+cross−co)/2 clipped to [0,1].
Bisect either side to get the feasible interval. Values within 1e−13
of tangency for positive budgets are unresolved. Exact zero budget uses
the closed interval [cross,1−co] when ordered. This is a numerical test,
without directed rounding. Keep a margin when comparing thresholds.

Even exact conversion does not recover the cross blocks. A coherent
symmetric Jones matrix with real diagonal √3/2 and imaginary off-diagonal
i/2 gives the same six entries (0,0,1,0.5,0,0) as a 75:25 mixture of
identity and a p,s exchange. Both have x = 0.25. The first mixes Q,V with
magnitude √3/2, while the second has zero cross blocks.

### Can the reported elements distinguish diagonal reflection?

`thresholds_l2` gives the *minimum* joint correction for each hypothesis,
even if no error budget is available. For a single Jones map replace
both positive parts in the squared distance above by signed residuals.
This forces both lengths to equal their respective power fractions.
The same clipped minimizer applies. For diagonal maps evaluate at x=0.
These are distances to any normalized Jones responses of the specified
type, without restricting material, thickness or spectral dispersion.

```sh
echo '{"source":"Zenodo 6205431 s5 o1 30 deg 600 nm","elements":[-0.118507,-0.119546,-0.991623,-0.992363,0.046003,-0.046418]}' | python -m os_photonics.partial_mueller
```

At 600 nm the unrestricted minimum is 0.000847098 for either one
Jones map or a mixture. Both diagonal hypotheses need 0.000980768.
Below the first threshold even a mixture fails. Between the two, a
diagonal explanation fails under the stated basis. Above the second,
it remains possible. At 604 nm a diagonal mixture needs 0.001010432,
while a single diagonal map needs 0.001344658. No calibrated error bound
is supplied here, so these comparisons **do not select a model**.
They are pointwise tests, with no shared fit across wavelengths.

## Bounds on the unreported cross-block norm

For compatible inputs `cross_block_norm` is the interval for the
dimensionless combined Frobenius norm, distinct from crossed power.
No interval is issued for unknown error or failed physical consistency.

For exact entries put c = co, d = cross, and fix x in [d,1−c].
Group a normalized statistical Jones coherency matrix (trace one)
in the order (A,D | B,C). The diagonal blocks P,Q have eigenvalues
(1−x ± c)/2 and (x ± d)/2 by the two vector formulas above.
The unreported Mueller blocks have combined squared norm 8 times the
squared Frobenius norm of the coherency off-block X. Indeed the Pauli
change of basis scales squared norms by four, and flipping B,C in
sign flips just these cross terms in both representations.

Positive semidefinite completion allows X = √P K √Q for any contraction
K (use the Schur complement on the supports). In the eigenbases, the
squared magnitudes of K have row and column sums at most one. Pairing
the larger eigenvalues maximizes the weighted sum, achieved by an
isometry between ordered bases. Thus the maximum norm is

    2 sqrt(x(1−x) + c d).

Scale K down to realize all smaller values. Choose x closest to 1/2
in its interval. With a nonzero error budget r the numerical
outer range now optimizes both lengths under one shared budget.
For observed S=c+d, D=|c−d| write s,y for their corrected values.
The least six-entry squared correction is (s−S)²+(y−D)² by radial
projection and preserving length order. Feasibility requires 0≤y≤s≤1.
After optimizing x the squared norm is

    1 + s² − y² − max(0,s+y−1)².

It increases with s and decreases with y. Thus y≤D suffices and
s=min(1,S+sqrt(r²−(D−y)²)). Start y at
max(0,D−sqrt(r²−max(0,S−1)²)) and stop at min(1,D).
On s+y≤1 the objective is concave since the uncapped s² expands
to a constant plus a concave square root minus (D−y)².
On s+y≥1 it becomes 2(s+y)(1−y), also concave since s is
nondecreasing and concave. Slopes agree at the join and drop at the cap.
Bisect the derivative, taking s from the upper endpoint and y from the
lower for a numerical outer estimate. Floating point, no directed rounding.
For six zeros and r=0.1, s=0.1, y=0 gives √1.01, excluding the larger
√1.02 that would use the full adjustment twice.

六项共用一个绝对二范数误差预算。全零合成观测在半径 0.1 下的范数
上限约 1.004988。不能把这个假设半径套用到缺少仪器误差的公开样品。

This completion assumes unrestricted
Jones mixtures with unknown overall intensity, without a sample model.

For the 25% conversion example the exact norm range is [0,√1.5].
Even six zeros permit [0,1]: measure the input p,s intensities and
return them incoherently in opposite diagonal polarizations. This maps
Q into U with unit gain. Averaging with the swapped outputs erases it.

### What if each reported entry has its own bounded error?

uniform_error_brackets gives the smallest **common per-entry** tolerance
for some physical mixture, then for some diagonal mixture. Entry errors
can have arbitrary signs. This differs from sharing one Euclidean budget.
At 600 nm both thresholds are approximately 0.0005313904. At 604 nm they
are 0.0000384019 and 0.000642. These values describe requirements, without
asserting any instrument accuracy.

For the three pairs (a,b), (c,d), (e,−f), let p,q be the absolute half-sum
and half-difference. A per-entry allowance h permits a combined change
of at most h in each transformed pair's L1 norm. To minimize the sum of
the two sector lengths, retain nonnegative magnitudes u,v with
u+v = max(0,p+q−h), u≤p and v≤q. For diagonal mixtures require v=0,
hence h≥max q. Otherwise minimize the sum of the two lengths via the
equivalent squared objective

    min over 0≤x≤1 of ||u||²/(1−x) + ||v||²/x.

Use endpoint limits. For fixed x split each remaining pair in proportions
1−x and x, clipped to the available magnitudes. This convex problem
gives feasible upper bounds by substitution. For a lower bound, choose
any nonnegative test vectors w,z with each length at most one. Physical
consistency implies w·p + z·q ≤ 1 + h Σ max(wᵢ,zᵢ). The code uses the
scaled quadratic gradients and reports a numerical bracket, not an
instrument confidence interval. At zero required correction the upper
endpoint can retain a small numerical allowance.

### Distinct calibration intervals / 逐项校准区间

```sh
python -m os_photonics.partial_mueller <<'JSON'
{"source":"synthetic independent bounds","elements":[0.8,0.4,0.5,0.5,0,0],
 "entry_box":[[0.8,0.8],[0,0.8],[0.5,0.5],[0.5,0.5],[0,0],[0,0]]}
JSON
```

Use six absolute intervals for the true normalized entries in elements
order, instead of radius. The supplied observations still determine
the minimum correction diagnostics. The box determines compatibility
and converted power only. It can include calibration offsets. Retain
all combinations within it, so an omitted correlation may widen the
range. No statistical coverage is inferred.

In each pair take signed half-sum u and half-difference v, reversing
the last input's sign. Project onto the allowed pairs by minimizing
t U²+(1−t)V² for U=||u||, V=||v||. At fixed first coordinate a in
the original pair, clamp (1−2t)a to the second interval. Check all
four edges and the origin. As t rises, U decreases and V increases.
The balance tU=(1−t)V minimizes U+V by convex support. Search each
side of that balance for feasible projections U+V≤1. Each gives
attainable fractions [V,1−U]. Mixtures fill the interval between the
resulting endpoints (feasible_fraction).

For an independent outer bound minimize the projection gradient's
linear form t u·u′+(1−t)v·v′ over the entry box. Its minimum cannot
exceed t U(1−x)+(1−t)V x for any physical fraction x. The resulting
cross_power_fraction includes a numerical allowance. Near degeneracies
the outer interval can be loose or a boundary unresolved.

合成示例仅第二项 b 未知。物理条件为
sqrt((0.4+b/2)²+0.25)≤0.6+b/2，故 b≥0.25。
可行转换功率占比从 0 到 27.5%。将 b 限在 [0,0.2] 则不相容。
这些是假定校准边界，公开 ReS₂ 观测没有提供此类资料。

### Held-out analyzer ratio / 独立检偏读数

Run `python examples/mueller_holdout.py`. The example's example() returns
a JSON-compatible request for `python -m os_photonics.mueller_holdout`.
Use a fixed fit box, then independent dark-corrected watt intervals.
matched requires a common linear instrument response, pure p and s inputs
on the same sample area, incidence, wavelength, return aperture and p/s
axes as the six entries, stable within each pair of complementary readings.
Use the same leakage / parallel transmission ratio for both states.
A scalar leakage model does not cover analyzer phase mixing or axis errors.

Divide each co and crossed reading by its own incident power before
summing over p,s inputs. For h the crossed portion of this normalized
sum and l the leakage ratio, x=(h−l(1−h))/(1−l) and M22=1−2x. The common
parallel gain cancels. Use the same two incident references for both
sums. Endpoint enumeration follows by linear fractionality in each
variable. ratio_overlap tests only this statistic. It discards absolute
return and differences between the two incident states. Do not use it
as evidence for a unique Mueller matrix or a measured cross-block norm.

合成返回强度按 A,B,C,D 顺序为 0.7,0,0.2,0.1。可通过 C 的正负号
等权混合消去其相干项，另使 AD* 的实部均值为 0.25。独立检偏采用
1 和 0.25 mW 入射，平行透过率 0.9，串光比 0.05。正确转换占比
20%，对应 M22=0.6，错误按等入射处理得到 21.62%。把转换占比换为
40% 会被先前六项的 27.5% 上界排除。公开样品没有这些独立读数。

### Additional component checks / 分量一致性

Inspect **both** status (held-out ratio only) and power_screen.status.
A failure of either check excludes the combination under the model.
not_excluded is a necessary test only. It does not certify a joint fit.

In the same replay, power_screen.normalized_ABCD lists outer ranges of
the four intensity fractions |A|²/T,...,|D|²/T, using return-weighted
averages for mixtures. The two complementary measurements per incidence
are mixed by the symmetric analyzer matrix with diagonal 1 and off-diagonal
l, up to common scale. Invert each pair and normalize by total reconstructed
return. Each component and each signed intensity contrast is separately
linear fractional in each uncertain input with the others fixed. Evaluate
all corners before bounding. Check nonnegativity, M12 and M21. Then the
squared length of the correlation terms in each sector cannot exceed
four times the product of its two intensity fractions by Cauchy–Schwarz.
These checks discard correlations among intervals, and missing absolute
calibration still precludes an absolute reflectance claim.

第二组强度为 [0.8,0.1,0.1,0]。同为 20% 转换，M12=0.8 与 M21=0.8
也分别落在先前区间。但 D 为零，2〈AD*〉必为零，而第三、四项要求
其平方模至少为 0.25。此时比例项仍重叠，power_screen 单独报 AD
不相容。两项结果应一起读取。

### Shared correlation entries / 共享相关项

The same M33,M44,M34,M43 must meet both capacity limits. Reuse the
weighted projection above with just two signed pairs. If the two
lengths U,V fit the outer capacities C,D, the test cannot exclude the
model. Otherwise move the weight toward the violated sector. Exclude
only when a linear form has minimum over the box exceeding
t U C+(1−t)V D. The reported weight and support values record the
separation. This still allows independent intensity extrema.

第三组 [0.75,0.05,0.15,0.05] 保留转换占比 20%。M33 固定为 0.58，
M44 在 [−0.58,0.58] 时两个相关项的单独最小值均为零。但 M33 至多为
2√(0.75×0.05)+2√(0.05×0.15)≈0.560503，无法同时满足。
仅六项和 20% 占比可取 M21=0.48、M44=0.35，故排除来自分量读数。

### A forward control with all 16 entries / 十六项正向对照

Run `python examples/reflected_mueller.py`. Use
`os_photonics.reflected_mueller.average` or
`python -m os_photonics.reflected_mueller` with JSON input like

```json
{"source":"synthetic","reflected_p":"tangential","minimum_return":1e-12,
 "samples":[{"weight":1,"stack":{"source":"synthetic","substrate_n":[3.7,0.12],
 "wavelength_nm":600,"angle_deg":30,"layers":[{"axis":[1,1,0],
 "n_o":1.5,"n_e":2,"thickness_nm":120}]}}]}
```

Supply incoherent positive incident power weights with the same
registered input and output p,s frames, analyzer response and input
polarization across the ensemble. For each sample compute reflected
Stokes watts under unit unpolarized, +Q, +U and +V inputs. Subtract
the unpolarized column from each of the last three. With exp(−iωt),
V=2 Im(p conj(s)), use positive tangential x for reflected p or
"reversed" to change only that output axis (negate U,V output rows).
Form the weighted matrix before dividing by M11. If M11 is at or below
the chosen return floor, omit the normalized response. For equal
incident watts at normal and Brewster incidence on n=1.5, the reflected
M12/M11 is about −0.649, whereas averaging normalized values gives −0.5.

Synthetic opposite optic axes [1,±1,0] over a lossy half-space have
identical six exported entries. Combining equal areas cancels both
cross blocks while preserving a converted fraction near 0.5684.
The code reports both quantities from the complete forward response.
These are not recovered observations of ReS₂.

两个取向的合成区域共有六个相同的归一化元素。等权混合后交叉块
相消，转换功率比例依然约 56.84%。程序先按入射权重累计反射功率，
再归一化。输出 p 轴反号会改变 U、V 两行符号。示例没有给公开数据
补齐缺失项，也没有使用实测样片的膜厚、张量或氧化层假设。

### Common reference-frame error / 公共轴偏差

For **complete** M11-normalized matrices in the tangential convention,
`registered_norm` in os_photonics.reflected_mueller accepts matrix,
matrix_error (absolute Frobenius radius), reference_qu (M12,M13 of a
separate isotropic reference), reference_error (absolute L2 radius)
and source. Use the same module CLI with those keys. See the preceding
example for a 7° offset. A common passive rotation at both ports acts
by R M Rᵀ where (Q,U) maps to (cQ+sU,−sQ+cU), c=cos 2θ, s=sin 2θ.
The reference pair has direction (c,−s) up to sign. The reference disk
bounds the angle by half its tangent angle. A reference compatible
with zero diattenuation leaves the alignment unresolved. The unknown
sign gives a 90° ambiguity preserving the norm, not individual entries.

Derotate over that interval. On each segment project the origin onto
the chord between the two eight-entry vectors for a lower norm estimate.
The upper estimate uses the larger endpoint. Their interpolation error
is at most 2 ||M||F Δθ² for a segment width in radians: each rotation
generator has norm two, so the second derivative of R M Rᵀ has norm
at most 16 ||M||F. Add the matrix error by orthogonal invariance.
This is a numerical enclosure, not a test of statistical significance.

两端共用 7° 轴偏差时，布儒斯特角的合成各向同性参考也会有明显交叉块。
示例用另给的参考方向区间复核合成读数，校准后对角模型下界为零，
旋转晶体仍有非零下界。两端轴偏差不同、偏振串扰或未归一化误差需
独立标定。公开六项缺 M13 和其他元素，不能应用这个完整矩阵检验。

### Separate generator and analyzer frames / 独立入射和反射偏振轴

For a complete normalized matrix in the tangential convention,
`rotate(matrix,input_deg,output_deg)` (second argument positional)
applies R_out M R_inᵀ. Supply both output_qu=[M21,M31] and output_error
to registered_norm or its JSON CLI in addition to the input reference
pair [M12,M13]. Use a separate calibrated isotropic reference with
nonzero diattenuation. Both errors are absolute disk radii. A disk
including zero gives unresolved. Treat the two angle intervals as a
rectangle with at most 256 subdivisions per side.

On each rectangle bilinear interpolation stays in the convex hull
of the four corner cross-block vectors. Their largest norm bounds it
above. Projecting onto the normalized sum of corners gives a lower
bound from the smallest signed projection, floored at zero. Each pure
second derivative is at most 4 ||M||F. Interpolating one axis at a time
adds at most ||M||F (Δin²+Δout²)/2 for radian cell widths. Expand by
this and the matrix radius. Independent 90° ambiguities preserve the
norm. Retardance and instrumental polarization require other controls.

运行 python examples/reflected_mueller.py。合成布儒斯特角参考的入射轴
偏 7°、反射轴偏 −11°。若误设两端偏差相同会得到大于 0.5 的假下界。
分别标定后零值仍相容。旋转晶体在两端校正后仍给出正下界。公开导出
缺 M13、M31 以及其他项，不能对其直接应用这个检验。

### Test possible axis offsets with incomplete data / 缺项下的轴偏差检验

After installation run `python examples/res2_axes.py`. Or supply
`{"source":"synthetic","spectra":[[1,0,0,0,1,0]]}` to
`python -m os_photonics.partial_mueller` in the usual six-entry order.
The latter is a deliberately inconsistent arithmetic test.

A diagonal p,s Jones response (or incoherent mixture in the same
basis) has M12=M21=D and M34=−M43=F before axis offsets.
Under separate passive input and output rotations α,β the two rows
(M12,M21) and (−M43,M34) are D and F times (cos 2α,cos 2β).
Therefore M12 M34 + M21 M43 vanishes. A common pair of frame offsets
over all wavelengths requires the stacked two-column array to have
rank at most one. Its smaller singular value gives the least L2 change
to that rank. For max-entry error e, a row (x,y) can reach direction
(1−t,σt) exactly when |(1−t)y−σtx|≤e, with 0≤t≤1 and σ=±1.
Intersect these intervals and bisect e. rank_entry brackets the
rank-only threshold numerically. direction is a line witness, not an
axis estimate. This relaxes the other constraints, including M33,M44
and physicality. Passing does not demonstrate a diagonal specimen.

The attributed measured extract above gives a 600 nm determinant
0.000097408707. Independent axes at each wavelength require at least
0.000599764 maximum correction across the five rows. Common axes
require at least 0.000766673, with joint L2 threshold 0.00200932.
These are dimensionless distances to the rank constraint alone.
Unknown instrument errors, non-rotational crosstalk, varying frames or
inconsistent sign conventions can change the interpretation.

这项检验只用四个已公开的归一化元素。若固定两端轴偏差，五个波长
组成的两列数组必须共线。求得的是满足这一必要条件最少需改变多少，
没有把联合阈值当作仪器误差或显著性。它不能恢复交叉块、确定厚度
或判定各向异性。原始数据与署名见本页开头。

### Common-angle diagonal witnesses / 双轴偏差下的对角模型见证

Add axis_limit_deg to axis_test or its CLI input. Assume each
mechanical offset has magnitude at most this angle (<45°, avoid the
singular endpoint). Write x=cos 2α, y=cos 2β and h=sin 2α sin 2β.
A physical mixture of diagonal Jones reflectors has intrinsic
coordinates D,F,R with D²+F²+R²≤1. This follows from the positive
two-channel coherency matrix with diagonal (1+D,1−D) and off-diagonal
R+iF, up to conjugation. A normalized response omits the absolute
power scale. The six predictions in file order are

    D x, D y, h + R x y, R, F y, −F x.

The cosine limit bounds y/x, tightening the rank lower bound. At
fixed angles, intersect the intervals for each of D,F,R and test
the closest point of the box to zero. The upper bound uses actual
replayed models. Search both sine-product signs along the rank
direction and include zero offsets. Search gaps can remain. Only
use diagonal_entry as a bracket, including its numerical guard.
There is no spectral regularity assumption on D,F,R.

On the measured extract with hypothetical limits 0°, 1° and 5° the
maximum per-element correction thresholds are approximately
0.000812000, 0.000797931 and 0.000766673. The example applies the
two full Stokes rotations to every witness independently.
These are distances under specified models, with no measured
calibration limit or likelihood assigned.

给定两端各自的偏差上限，所有波长共用同一对角度。见证按每个波长
单独允许对角琼斯矩阵的非相干混合。示例中上下界接近，其他输入
可能留有间隙。假设的 ±1°、±5° 不是仪器规格。不能从见证反推
真实仪器偏差或晶轴，也不表示实测样品就是对角混合物。

### Can a single Jones pair also fit? / 每个波长只用一对复振幅

With axis_limit_deg the same invocation gives jones_entry and
jones_witness for independent diagonal complex amplitudes at each
wavelength and one common frame pair. A single nondepolarizing
diagonal response needs D²+F²+R²=1. At fixed angles the box must
reach the unit sphere. Take the closest and farthest points and
interpolate their squared coordinates to unit sum. Use the signs of
the farthest coordinates, which agree with every nonzero closest
coordinate. In jones_ps the larger amplitude is fixed at unity by
choice of scale and global phase. With V=2 Im(Ep Es*), the normalized
product p s* divided by unpolarized reflectance is R−iF.

The six-zero synthetic row with aligned axes is compatible with a
mixture. Its minimum max-entry correction for a single Jones pair is
1/√3 by the unit-sphere condition. On the five attributed rows above,
single-pair witnesses attain the same three thresholds to numerical
precision. Missing absolute reflectance and cross blocks remain unknown.

独立用 p、s 复振幅回算归一化矩阵并分别旋转两端。这里没有给定
五个波长间的色散模型，构造出的幅值、相位只是可行解。不能据此
认定样品无退偏、测得了相位，或预测新波长和新入射角。

### Frozen 45° evaluation / 固定 45° 结构留出

See the [prior specification](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8216437342)
and [30° installed replay](https://github.com/JunLin615/os-photonics/actions/runs/52721161664).
Run `python examples/res2_holdout.py`, optionally with the original
ZIP path as its sole argument for byte checks of both extracts.
The second extract is also credited to Tomasz J. Antosiewicz under
CC BY 4.0 as above. Only the angle, column selection, header and
whitespace differ in presentation. Same archive and raw file hashes.
No model columns enter. The held incidence tests the fixed angle
relationship, without predicting the material response at 45°.

Freeze the 30° single-pair witness from the ±5° hypothesis:
α=4.6699329212°, β=−5°, training max error 0.0007666734541.
The other 30° limits are not compared to the holdout. For a fixed
x=cos 2α and y=cos 2β, use the measured 45° M12 and M34 to predict
M21=M12 y/x and M43=−M34 x/y. Residual is measured minus predicted.
Divide each absolute residual by one plus its absolute multiplier to
get the minimum common entry change affecting both predictor and
target. A separate fixed-angle six-entry calculation allows fresh
Jones amplitudes per row and tests physical compatibility. Use
axis_holdout with source, spectra, frozen_deg and training_error or
send these fields as JSON to python -m os_photonics.partial_mueller.

[Archive check](https://github.com/JunLin615/os-photonics/actions/runs/52721358039)
selected one-based columns 38,40,42,44,46,48 counting wavelength first.

| nm | M12,M21 required | M34,M43 required | six-entry Jones required |
|---:|---:|---:|---:|
| 600 | 0.001189928 | 0.000058105 | 0.001189928 |
| 601 | 0.000851342 | 0.000196524 | 0.001297208 |
| 602 | 0.000521105 | 0.000028811 | 0.000674642 |
| 603 | 0.000822666 | 0.000597140 | 0.000876544 |
| 604 | 0.001040543 | 0.000443039 | 0.001113479 |

Four of five M21 pairs and none of the M43 pairs exceed the training
benchmark. The six-entry test exceeds it except at 602 nm.
These are descriptive comparisons to one frozen witness, without
calibrated instrument uncertainties. Other offsets compatible with
training may exist. Spectral rows need not be statistically independent.

预先指定同一样片、转角编号和波段，只换入射角到 45°。由当行 M12、
M34 预测 M21、M43，比较时允许预测输入及被预测读数同时有误差。
冻结的轴偏差未能让五行都维持 30° 训练误差水平。联合六项检查
另允许每行重新选择复振幅，不属于材料谱预测。不能由此排除所有
可能标定、认定晶体各向异性或声称统计显著。

### Sensitivity to nonunique training offsets / 训练轴偏差不唯一时的外界

This follow-up uses the same data after inspecting the holdout.
It is a sensitivity analysis. Supply training (six entries per row),
predictors ([M12,M34] only), axis_limit_deg, training_error and source
to axis_bands or the module CLI. No held M21 or M43 enters the API.
Use the same assumed absolute tolerance e on all entries. The positive
ratio r=cos 2β / cos 2α must obey |y−rx|≤e(1+r) for every training pair
(x,y)=(M12,M21) or (−M43,M34). Intersect these linear inequalities with
the angle limit. A 1e−13 numerical guard expands e. Multiply held M12±e
by this ratio interval, and −M34±e by its reciprocal, then expand
each result by ±e to cover the observed targets. The bounds omit
physicality and two measured elements. Falling inside is inconclusive.

At the frozen training benchmark the ratio lies between 0.9980387171
and 0.9980387173. Four held M21 observations remain outside even these
outer bands. At a hypothetical 0.0008 two remain outside, at 0.00085
none. M43 stays inside throughout. These exploratory tolerances do
not estimate measurement error or establish a physical model.

只给留出行的两个预测输入，不给目标读数。对所有满足训练约束的
轴偏差取外界，原训练基准下仍有四个 M21 超界。这一结果依赖两端
轴偏差跨波长、跨入射角保持不变。放宽容差后的变化是事后敏感性
分析，不能把不再超界当作通过完整六项物理校验。

### What if zero offsets are shared? / 共享零点误差

This is a post-hoc sensitivity check at the same frozen angles.
It uses both incidence sets together. Call axis_bias with spectra,
source, frozen_deg, entry_error and bias_limit, or submit those fields
to the partial_mueller CLI. Suppose each of M12,M21,M34,M43 has its
own constant additive offset bounded by B after normalization. Each
reading can also change independently by at most e. With t=y/(x+y)
the signed residuals are (1−t)M21−t M12 and (1−t)M34+t M43.

For either pair with residual extrema l,h, the shared offset can shift
the entire interval by at most B. The least remaining entry error is
max((h−l)/2,max(|h|,|l|)−B). A shift u in the first pair can be
realized by offsets (−u,u), and v in the second by (v,v). Subtract
the returned biases from the measurements to replay. If the half
spread exceeds e, no constant offset suffices. Even a successful
pair test leaves M33, M44 and joint physicality to check separately.

两组入射角共十行，固定 30° 所选轴偏差。维持原训练逐项容差时，
第一对关系至少需要约 0.000423255 的公共偏差额度。即使不限偏差，
该对读数仍需至少 0.000507326 的逐项误差。程序回放假设额度 0.0004
和 0.0005，后者使两对关系均不再排斥此误差模型。偏差用两组数据
共同求得，不能当作独立校准、实际仪器规格或新留出验证。

### Six shared offsets with physicality / 六项共同偏差的物理约束

Use physical_bias with the same parameters, or add steps=768 to
the axis_bias JSON request. Keep both frame angles frozen. Write a
row after subtracting the fixed M33 term h as yᵢ. Its model is
P zᵢ+b with |zᵢ|₂≤1, zᵢ=(D,F,R), and one common vector |b|∞≤B.
The three columns of P are the linear coefficients given above.
A witness supplies the offsets and all intrinsic coordinates.
Its maximum entry residual bounds the minimum from above. For any
dual rows pᵢ whose total absolute entry sum is one, a lower bound is

    Σ (pᵢ·yᵢ − |Pᵀpᵢ|₂) − B |Σ pᵢ|₁.

The sign follows by bounding the contribution of each diagonal ball
and then the one common bias box. To search, minimize squared distance
of residuals to the box with half width 0.995 times the requested error.
Use the excess residuals for dual candidates and projected gradient
updates. Scaling b by √N for N rows gives a squared operator norm at
most three, hence a step of 1/3. Only the replay bounds with a 1e−11
guard determine the status. Inspect the interval if unresolved.
This is a normalized additive-bias model, without gain, cross-talk,
phase offset or common material dispersion constraints.

固定轴角及原训练容差，十行读数各用一个可实现的对角混合模型。
即使前述成对关系在 0.0005 偏差额度下不排斥，联合六项仍排斥。
放宽至 0.0008 可以直接回放一组共同偏差和十个模型。示例用完整
矩阵旋转重算上界和对偶下界。此处只说明假设改变如何影响解释，
没有估计仪器实际偏差。

### A pure input and analyzer with missing elements / 缺项下的检偏功率

Run `python examples/partial_analyzer.py` or supply incident and analyzer
to `python -m os_photonics.partial_mueller`. Give each unit Jones state
in p,s order as two [real,imaginary] pairs. For incident field E and
analyzer H the observable is the ensemble mean of |H† J E|² divided
by M11. This ratio can exceed one. M11 is the return for unpolarized
unit incident power. Absolute return and incident watts remain unknown.

At fixed crossed fraction x, split the amplitude into diagonal and
off-diagonal parts. The six elements above determine both mean squared
amplitudes normalized by M11, U=A(1−x)+u and V=B x+v. Here A and B are
sums of squared analyzer-input products in the two sectors. The
constant terms follow by contracting their known three-vectors.
With the missing correlation free, the attainable endpoints are
(√U ± √V)². Cauchy bounds the correlation. Couple the two scalar
projections with equal or opposite phase and leave orthogonal residuals
independent to attain either endpoint. This allows arbitrary incoherent
Jones mixtures up to an unknown common scale.

Across compatible x, the lower endpoint is zero when U and V cross,
otherwise it is at the closer end. For the upper endpoint also test
A²V=B²U. A six-entry L2 radius r permits changes in u,v up to
Ar/√2 and Br/√2. Relax these separately over the compatible x interval
to obtain an outer range, without claiming jointly attainable limits.
Missing error information or physical incompatibility gives no range.

Jones maps with first column (1,±1) and zero second column, up to
overall scale, have identical six entries. For p input and a +45°
linear analyzer they yield 2 or 0. In the 600 nm s5 o1 public row,
30° incidence, the exact values fail physicality. Assuming a joint
L2 radius 0.001 gives an outer range about 0.40163–0.48060 for that
same analyzer. The radius is illustrative, with data attribution
and normalization assumptions as above.

两种合成反射振幅可给出完全相同的六项读数，检偏结果却分别为
零和未偏振返回强度的两倍。公开样品在假设误差下只能给出相对
检偏功率外界，不是该通道的实测值，不能据此补齐缺失矩阵。

### Collecting both polarizations / 总返回功率

Use `total_return` or substitute `"stokes_quv":[0,1,0]` for the two
Jones vectors in the CLI. Use normalized input Q,U,V with degree at
most one. The total collector shares one optical map across both
output states. Adding independent orthogonal analyzer extrema could
use incompatible completions.

For the six entries a through f in the order above, put h=|U+iV|.
The exact interval for total return divided by M11 has center 1+aQ
and squared half-width

    h²(1−a²) − (Ud−Vf)² − (Vc−Ue)².

To see this, scale the Jones covariance by 2/T, in (A,D | B,C)
order. Its diagonal blocks P and L have half traces 1−x and x
and determinants (1−x)²−co² and x²−cross². The off-block X may
be any P½ K L½ with K a contraction. With Z=diag(U+iV,U−iV),
maximize Re tr(Z X) by aligning singular vectors. The squared
trace norm is tr(Z P Z† L) + 2h²√(det P det L). On expansion this
equals the displayed expression minus
h²(√det P−√det L)². Equality is attainable at
x=(1+cross²−co²)/2, inside the compatible interval. Negating K
attains the other endpoint. This permits arbitrary Jones mixtures
without additional constraints on x or absolute throughput.

For a joint L2 radius r relax the error on a to r and on the last
two-component vector to hr, by orthogonality of its coefficient
rows. Intersect the outer interval with 1 ± input polarization degree.
At 600 nm with the same assumed r=0.001, +45° input gives a conditional
outer range 0.96426–1.03574. The example directly checks opposite
relative phases of a Jones family and both input V signs.

输入允许部分偏振。对精确且相容的六项，两个端点均可由某种
琼斯矩阵混合实现。非零误差时分别放宽相关量，结果是保守外界。
这里没有补出原样品的其他矩阵元，也没有测得绝对反射率。

### Calibrated absolute return / 绝对返回功率标定

Optional unpolarized_return is a separately known M11=R in (0,1],
the exact fraction collected for unpolarized incidence under the same
conditions. Include the calibration source. No such value is asserted
for the ReS₂ extract. Read power_fraction for the incident state.
Assume a passive linear map into unresolved orthogonal output modes,
with summed Jones powers. No additional symmetry or material model
is imposed.

The preceding support function shows that the attainable (M13,M14)
normalized by M11 fill a centered ellipse. This follows from convexity
of covariance completions and their projection. Its shape matrix is

    [[1−a²−d²−e², df+ec], [df+ec, 1−a²−f²−c²]].

No input may return more than its incident power, so intersect with a
disk of squared radius (1/R−1)²−a². Negative radius squared excludes
the calibration. This enforces the summed Jones contraction condition.
For exact elements test the ellipse support point, the disk support
point and the intersections in principal coordinates. Nonzero L2
error retains an outer bound using the disk and the previous interval.

Synthetic control with c=0.8 alone and R=5/9 has semiaxes 1 and
0.6, disk radius 0.8. For U=V=1/√2 the extreme point is at
(√0.4375,0.45), where both constraints are active. Another case has
a=0.3 and R=0.8. Unpolarized illumination alone looks passive, but
p incidence would return 1.04, so the pair is rejected.

绝对标定必须与六项归一化读数同一条件。即使当前入射态的返回功率
小于入射功率，其他偏振态仍可能违反无源性。相容只说明存在满足
总功率限制的线性输出模式组合，不保证特定薄膜可以实现。


### Partially polarized input and analyzer / 部分偏振与非理想检偏

Use `mixed_analyzer` in os_photonics.partial_mueller or supply both
stokes_quv and analyzer_quv to the module CLI. Both triples lie in the
normalized Stokes ball. The analyzer has unit trace, principal power
transmissions (1±degree)/2. Zero analyzer vector passes half of all
power. Use total_return for collection of both polarizations. As for
analyzer_power the answer is relative to M11, without an absolute
passivity calibration.

```python
from os_photonics.partial_mueller import mixed_analyzer
r = mixed_analyzer(elements=[0]*6, source="synthetic", radius=0,
                   stokes_quv=[0,.6,0], analyzer_quv=[0,.8,0])
print(r["power_over_M11"])  # [0.1,0.9] within numerical precision
```

Form trace-one coherency matrices ρ,H for the input and analyzer.
Their upper right entries are (U+iV)/2. In Jones-entry order pp,ss,ps,sp
the observable is the trace pairing with G=H⊗ρᵀ permuted into this
order. At fixed crossed fraction x the diagonal covariance blocks
P,S are known. A positive semidefinite completion has off-diagonal
block √P K √S for a contraction K. For C the off-diagonal block of
G, varying K gives a half-width twice the nuclear norm of √P C √S.
Compute the squared norm as tr(P C S C†)+2|det C|√(det P det S).
This uses a common completion across all incident and analyzed
components. For the example P=(1−x)I and S=xI. C has singular values
0.35 and 0.05. The largest width occurs at x=1/2.

Each signed support is concave in x by convexity of the completion
set. Search the compatible interval and bound the final bracket
using its largest P and S separately. Exact ranges refer to the model
in real arithmetic. At L2 radius r each block can grow by at most
r/√2 in operator norm. Enlarge both by that times identity for the
nuclear norm and allow the center to move by that amount, since G
has unit trace. This is an outer range. No radius leaves error unknown.
The published 600 nm example in `python examples/partial_analyzer.py`
uses assumed Q=0.7 at input and U=0.8 at the analyzer. These states
and the 0.001 radius are illustrative, with no measured analyzer value.

对部分偏振入射和有限消光比检偏器，各分量必须共用同一组缺失矩阵
元素。检偏器两主轴功率透射率之和约定为一。结果仍需乘以同条件下
已知的 M11 才能换算绝对功率。公开数据的归属和适用限制见本页开头。

### Fraction of the same reflected beam / 同次反射的检偏占比

Call `reflected_share` with the mixed_analyzer arguments. For analyzer
H and reflected coherency J the desired fraction is tr(HJ)/tr(J).
It is independent of an unknown common positive scale. It assumes
the same specimen, illumination, exposure and calibration for both
readings. The denominator is the total for the actual input state.
Require a strictly positive normalized lower bound above 1e−11.
Otherwise leave the fraction unresolved.

For a proposed fraction t, use the preceding support calculation with
H−tI. This matrix can be indefinite. Its trace norm is at most one
for 0≤t≤1 since H has trace one and is positive. Subtract the block
inflation times (1−2t) from the center, retaining the earlier error
allowance. Bisect both signed tests 36 times inside the analyzer
eigenvalue interval. Report outer endpoints, excluding roundoff.

In `python examples/partial_analyzer.py` the synthetic zero six-vector,
incident U=0.6 and analyzer Q=0.8 give total return [0.4,1.6] times M11.
Writing h=0.5−t, the two signed supports are ±h plus
0.6 max(|h|,0.4), attained at crossed fraction 1/2. The ratio is
therefore in [0.26,0.74]. An unpolarizing half-power analyzer gives
exactly 0.5 whenever the denominator is resolved. The ReS₂ example
uses the same assumed error radius and states as above.

分子和分母共用同一反射响应。总反射归一化下界不足时不返回比值。
该比值只能消去共同正比例因子。不能据此推断未知的绝对反射功率，
也未对公开样品增加检偏实测或仪器误差数据。

### Calibrated denominator / 有绝对标定的分母

For the same passive port supply unpolarized_return R in (0,1].
The complementary orthogonal input also returns at most unit power.
Their returns sum to 2R, so at R=0.8 each must return at least 0.6,
or 0.75 in units of M11. Intersect with the total_return constraints.
For analyzed A and total B in the same units, also bound A−tB as
(A−hB)+(h−t)B for h=0, 1/2 and 1. Use the upper or lower B endpoint
according to the coefficient sign. This is an outer calculation
conditional on a consistent calibration.

```sh
echo '{"reflected_share":true,"elements":[0,0,0,0,0,0],"source":"synthetic","stokes_quv":[0,1,0],"analyzer_quv":[0.8,0,0],"radius":0,"unpolarized_return":0.8}' | python -m os_photonics.partial_mueller
```

For this synthetic pure U input the uncalibrated denominator may
vanish. With the stated R the share spans [0.1,0.9]. Both extrema
are possible by mapping the two orthogonal U inputs to opposite
p,s outputs with equal efficiency and discarding their coherence.
This illustrative R is independent of the ReS₂ measurement.

同一无源端口的两个正交输入反射率之和为 2R。R 已知且大于一半时
可排除全暗分母。结果以共同曝光、标定有效为条件，不能把示例中的
绝对反射率套用到未测 M11 的材料数据上。

### Complementary analyzer counts / 互补检偏双路计数

Use `os_photonics.analyzer_counts.compare` or send its keyword arguments
as JSON to `python -m os_photonics.analyzer_counts`. Run
`python examples/partial_analyzer.py` for synthetic controls. For an
optional independent numerical comparison run `python benchmarks/analyzer_counts.py`
with SciPy (checked with 1.17.0). The main calculation uses the standard library.

Take simultaneous counts T and C for the analyzer H and its lossless
complement I−H on the same reflected beam. The gains absorb fixed
downstream efficiencies. Assume linear response, fixed exposure and
a single calibration across rows at the same wavelength. The total
flux can vary freely. Supply a nonempty source describing the standards,
geometry, polarization convention, count provenance and error budgets.
Give closed intervals for gain_ratio (positive T gain divided by C gain),
dark_T and dark_C (additive counts). Each of 2–32 readings has T and C
count intervals, a dimensionless share interval, split "fit" or "holdout"
(both required), and saturated false. Clipping, unknown saturation or a
channel possibly at dark under the prior leaves the comparison unresolved.

With r the gain ratio, a the T dark and b equal to r times the C dark,
the implied T share is (T−a)/(T−a+rC−b). Over the independent count box
its minimum uses low T and high C, its maximum the opposite corners.
For each fit row require this interval to overlap the specified share.
The two inequalities and prior bounds define a bounded polytope in
(r,a,b). The fraction on any segment is between its endpoint values,
since its denominator stays positive. Enumerate triples of planes to
test every vertex, including fixed calibrations. Calculations use the
decimal spelling of parsed inputs as rationals, with rounded float output.

Each holdout reports its inferred_share and endpoint calibrations using
only fit constraints. Then intersect all constraints for a joint test.
fit_mismatch and holdout_mismatch distinguish the two failures.
not_excluded gives one common calibration under the interval assumptions.
With outer share bounds from reflected_share this does not prove a
common Mueller completion exists. It also ignores correlations between
rows beyond gain and dark. Unresolved model shares must stay unresolved.

For synthetic half-share counts, a fit allows r in [0.8,1.2]. Two held
pairs (80,100) and (120,100) give [0.4,0.5] and [0.5,0.6] with zero
darks. Each allows half, but no gain works for both. A separate synthetic
test with uncertain darks and three standards gives [0.49254,0.50784]
for the held reading. This overlaps the conditional 600 nm, 30° ReS₂
outer range [0.47122,0.52878] above. **All detector counts are synthetic.**
The original frozen 45° check still meets its criterion only at 602 nm
out of five wavelengths.

检偏口 T 与互补口 C 同时接收同一反射束。假定无损分束、固定曝光、
两路各有恒定增益和暗偏差。不同帧的总通量可变。用 fit 行校准，
逐行报告留出计数对应的占比区间及端点处标定，再检查是否存在一组
可供所有行共用的标定。未知饱和状态、削顶或扣暗后信号可能非正时
不作判断。输入占比可用 reflected_share 的条件外界，重叠仅表示尚未
排除，不能证明多行用了同一物理响应。本例探测器计数均为合成，
30° 公开样品的误差额度仍是假设，45° 原留出仍仅五行中一行达标。

### One stationary reflected state / 稳定反射态的联合校准

Call `os_photonics.analyzer_state.compare` or send its keyword arguments
as JSON to `python -m os_photonics.analyzer_state`. Run
`python examples/partial_analyzer.py` for the installed controls or
`python benchmarks/analyzer_state.py` for an optional SciPy comparison.

Here the reflected beam has **constant power and normalized polarization**
during the analyzer scan. Keep the specimen, illumination, wavelength,
aperture, axes, detector response and exposure fixed. Supply source,
positive full_T and full_C intervals (each channel's signal counts if it
received the entire beam, excluding dark) and dark_T and dark_C count
intervals. Give 2–8 readings with T and C count intervals, saturated false,
split "fit" or "holdout" and analyzer_quv (a calibrated trace-one analyzer
vector of norm at most one, checked as decimals). Both splits are required.
As above, T and C are complementary, with shares (1±a·S)/2 for analyzer
vector a and normalized reflected Stokes vector S. The V sign follows
the upper-right coherency (U+iV)/2. Either port can be dark because the
full-beam signal is positive by assumption.

Each channel has reciprocal full signal p and scaled dark z. A count
interval [L,H] and share f require Lp−f ≤ z ≤ Hp−f. Include the dark
prior as a row with f=0. Compare all lower and upper limits to eliminate
z. This gives linear bounds on p, plus direct linear cuts on S for equal
count endpoints. If at some S the largest lower p exceeds the smallest
upper p, their comparison adds a separating plane. These cuts come from
a finite list. Minimize the squared degree subject to the accumulated
cuts, rejecting any minimum above one. When a new plane excludes that
minimum the next minimum must lie on its boundary. Recurse on this
affine section with earlier constraints. Dimension drops at each step.

For each held analyzer, bisect each share endpoint 32 times using only
fit rows, adding a trial linear cut. The returned outer share and its
inner endpoint witnesses differ by at most 2⁻³² before output rounding.
As for analyzer_counts the calculation uses rational decimal inputs.
The individual and joint checks then include the actual held counts
while allowing any calibration consistent with the fit. A mismatch
can arise from flux changes, polarization changes, calibration drift or
the assumed error boxes. It does not isolate the cause.

In a synthetic fit, ±Q settings read (150,50) and (50,150). Full signals
are in [180,240] with darks in [0,10]. Thus Q≥0.5 and a +U analyzer
can receive 0.5±√3/4. Counts (100,100) are compatible but (120,120)
are excluded despite the same raw ratio. In another control the three
settings require S=(0.8,0.5,0.5). Each held row alone works with the
fit, but the squared degree 1.14 rules out a common physical state.
These tests do not recover a Mueller matrix or absolute watts.

扫描检偏器时另假定反射总功率与归一化偏振态恒定。full_T、full_C
为各路接收整束光时扣暗后的计数范围，须为正。两路共用同一反射态，
各自增益和暗偏差跨行不变。仅由拟合行预测新检偏设置的占比范围，
再用留出计数做单行及联合检验。示例两路读数同时由 100 升到 120，
原始比例不变却不再相容。另一例各行单独相容，合起来偏振度超过一。
均为合成对照，不能据此判定真实失配原因或更改原材料留出结论。

### Synchronous total-flux monitor / 同步通量监视器

For a reflected beam with varying brightness but fixed normalized Stokes
vector, call `os_photonics.analyzer_state.monitored`. The module CLI selects
this model when monitor_per_T is present. Use the same source, split and
analyzer conventions as above. Each T and C interval now gives nonnegative
dark-corrected signal counts. Specify an independently known positive
gain_ratio (T/C), and a positive interval monitor_per_T for the single
unknown monitor scale k, in monitor units per T signal count. Each row
also supplies a positive dark-corrected monitor interval, synchronous
true and saturated false for all three channels. The monitor must track
the whole beam before the analyzer without polarization dependence.
Timing mismatch or unknown clipping leaves the test unresolved.

Multiply C counts by gain_ratio. Write [a,b] and [c,d] for T and scaled
C, [L,H] for the monitor and f for the T share. One true monitor level
M must satisfy

    L ≤ M ≤ H,   ka ≤ Mf ≤ kb,   kc ≤ M(1−f) ≤ kd.

The three intervals in M must intersect pairwise. Compare each port
with the monitor by ka ≤ Hf, Lf ≤ kb and the two complementary
inequalities. Comparing the ports gives a(1−f) ≤ df and cf ≤ b(1−f).
All are linear in k and the Stokes vector, including f=0 or 1.
Eliminate k by comparing lower and upper bounds as in the fixed-flux
solver. Each witness returns one k and per-frame monitor intervals
conditional on that k and polarization. They are not marginal bounds.

In `python examples/partial_analyzer.py` the same synthetic change to
(120,120) is compatible for a monitor interval [230,250], requiring
M=240, and fails for [199,201]. At a forced half split, (120,80)
would need two different monitor levels 240 and 160. Although each
fits [160,240], no common level works. The optional SciPy comparison
in `python benchmarks/analyzer_state.py` retains individual monitor
levels as variables in the original detector equations. Neither
test adds measured evidence or supplies calibration for the public
ReS₂ sample.

此模型允许亮度逐帧变化，要求偏振态不变，已知双路相对增益，
三路给出扣暗后的信号区间。监视器需同步采集检偏前的总通量，
标度跨帧共用。每帧两个检偏口必须对应同一真实监视读数。合成例中，
固定占比一半时，双路分别需要 240 和 160，虽都落在监视区间内，
联合仍然失败。这里未估计真实仪器增益或时间误差。

### Optical reference for analyzer zero / 独立光学参考与检偏零位

Use `os_photonics.analyzer_axis.compare` or its JSON CLI
`python -m os_photonics.analyzer_axis`. See `python examples/partial_analyzer.py`
and the independent Cartesian replay `python benchmarks/analyzer_axis.py`.

Send a separate reference beam directly to a trace-one linear analyzer.
Record source, a common contrast interval in [0,1], and 2–16 readings.
Each reading gives analyzer_deg and reference_deg (commanded azimuths
within ±360°, increasing from +x toward +y), a calibrated T share
interval and split "fit" or "holdout". Both splits are required.
Use one spectral band, aperture, propagation direction and polarization
basis. Correct gain and darks independently. If starting from correlated
count bounds, separate share intervals relax those correlations. Do not
interpret compatibility as a joint calibration of the raw counts.

Let analyzer and reference have constant additive angle errors δ and γ.
Only d=δ−γ enters the T share at commands A and B,

    f = (1 + k cos(2(A−B+d))) / 2.

Here k is the product of the reference's linear polarization degree
and the analyzer's linear diattenuation. These factors cannot be
separated from these measurements. A common rotation leaves every
reading unchanged. Without independent information about γ the full
half turn remains possible for δ, even with exact relative angles.
Supply reference_roll_deg as a separately calibrated γ interval in
[−90°,90°] to translate relative_deg into absolute_deg. Both are lists
of closed arcs modulo 180° with the two endpoints of the domain
representing the same angle. The same reference zero applies to fit
and holdout.

For k>0 and a share interval [l,h], the cosine lies between (2l−1)/k
and (2h−1)/k. Compare every lower bound on 1/k to every upper bound,
including the contrast prior. The resulting linear inequalities in
cos(2d), sin(2d) give angular arcs by inverse cosine. If k=0 is allowed
and all shares include half, every relative angle works. Find the
fit-only contrast_hull and held share_hull by 34 bisections per end.
These numerical envelopes exclude roundoff. Membership of a held
interval is tested separately on all branches, then jointly for all
held rows. No point estimate is chosen from disconnected arcs.

With synthetic k=0.8 and f=0.7 at equal commands, d can be ±30°.
At A−B=45° the only predictions are about 0.15359 and 0.84641.
A held 0.5 is rejected despite falling between them. A second synthetic
example gives k=1 and d=26.56505°. With γ independently known to ±2°,
δ spans 24.56505–28.56505°. These references supply no laboratory
calibration of the public ReS₂ spectra.

固定光谱、孔径与偏振基，令独立参考光直接进入检偏器。输入两端
指令方位及已校正的检偏占比区间，调制度为参考光线偏振度与检偏器
线性二向衰减量之积。只能约束二者乘积和相对零位。若没有独立的
实验室参考方位标定，两端同时旋转不改变读数，绝对零位仍可遍及
半圈。已知参考零位区间时再按 180° 周期相加。单行预测包络内部
可能存在空隙，必须检查实际角弧及所有留出行的共同解。合成例未
提供公开样片的角度标定，也未更改 45° 原留出判据。

### Excluding a relative frame calibration / 仅用相对零位排查模型

This is a **post-hoc** test on the same published six-entry rows.
Run `python examples/res2_holdout.py` and the independent synthetic
`python benchmarks/relative_frames.py`. Call `os_photonics.relative_frames.compare`
or its module CLI with source, spectra (1–128 six-entry rows in the
order above), entry_error (uniform absolute bound) and optionally
relative_deg (closed relative calibration arcs in [−90°,90°]).

The model is the diagonal mixture above with one pair of passive
frame rotations α,β over the supplied spectrum. An independent optical
reference may supply the **difference** β−α in relative_deg if both
port conventions and the optical path through the instrument are
registered. The incident reference must track the generator's zero.
An extra unknown reference rotation relative to that generator would
invalidate this transfer. No absolute mechanical angle limit is imposed.

Write a,b,c,d,e,f for the six entries. The pairs (a,b) and (−f,e)
constrain a common ratio r=y/x, where x=cos 2α and y=cos 2β. Intersect
the linear inequalities for every pair of intervals to bound r.
Require at least one pair strictly of the same sign to establish
positive r. Otherwise report unresolved. Let t=sin²(β−α) and
s=sin²(α+β). Direct substitution into the six predictions gives

    xy = 1−t−s,   c−d = (1−d)s − (1+d)t,
    K xy = s t,   K = (r−1)²/(4r).

Eliminating s gives the necessary condition

    K(1−c−2t) = t[c−d+(1+d)t].

Here 1−c−2t=(1−d)xy≥0. Taking the smallest K, largest c and
smallest d bounds t from below by the larger quadratic root in
[0,1]. Reverse those choices for an upper bound. When K=0,
nonnegative s excludes the smaller zero root if c<d. If c=d=−1
and K=0 the identity imposes no restriction. Also require

    ab−ef = (D²+F²)xy ≤ (1+d)(1−c−2t).

Use the smallest nonnegative pair products and relax c down and d up
to bound t. Intersect across rows. Decimal rational arithmetic and 64
bisections precede the floating angle conversion. A 1e−10 degree guard
is used only when checking calibration overlap. The resulting signed
arcs are necessary outer ranges. The calculation relaxes correlations
between limits, so overlap does not establish a physical solution.

Reusing the original 30° training benchmark 0.0007666734540647964
as a hypothetical entry bound and allowing each incidence its **own**
pair of frame rotations gives the following outer ranges for the
magnitude of the relative offset modulo 180°.

| Incidence | Lower limit | Upper limit | Rows setting limits |
|---|---:|---:|---|
| 30° | 2.58709° | 11.71727° | 603 and 600 nm |
| 45° | 1.48655° | 7.95549° | 600 and 601 nm |

The example's **synthetic** relative reference constrains the difference
to ±1° while leaving the absolute zero free. It excludes both combinations
under these assumptions. The original 30° witness has a relative offset
of about 9.67°. If instead both incidence sets must share the same two
angles, the ratio intervals already disagree. The archive supplies no
such calibration or error budget. This does not identify an instrument
fault or a material mechanism. The frozen 45° result remains one row
in five within the original six-entry threshold.

这里重用已经看过的 30°、45° 公开读数和原训练基准，分别允许每种
入射角自选一对跨波长恒定的坐标偏差。消去绝对角后，相对偏差幅值
须分别落在上表外界内。假设有与入射零位对齐的独立参考，仅把两端
相对偏差限制在 ±1°，即使完全不知道绝对零位，也会与这两组假设
分别矛盾。真实档案没有此标定或误差保证，不能据此诊断仪器故障或
材料特性。此项为事后敏感性检验，原 45° 留出仍为五行中一行达标。

### Common physical mixtures across wavelengths / 跨波长共用标定的物理解

Use `os_photonics.relative_frames.compatible` or the module CLI with
source, spectra, entry_error and crossed_reference. The last interval
is for t=sin²(β−α), the crossed power share of a separate ideal linear
reference aligned with the generator and read by an ideal analyzer.
It must use the same two zero offsets. Imperfect extinction, ellipticity
or an unknown reference mounting error would require a separate model.
Use [0,1] for unconstrained t. The examples here are post-hoc hypothetical
references. No such measurement is in the archive.

For positive ratio r and t>0 the preceding equations give

    p = xy = (1−t)t/(t+K),    h = 1−2t−p.
    x²=p/r,    y²=pr,    h²=(1−x²)(1−y²).

Choose positive cosines x,y. Flipping both signs and reversing D,F
preserves the readings. The sign of h selects the relative sine sign.
For each wavelength let A=Dx, B=Fx. The six predictions are

    A, rA, h+pR, R, rB, −B.

Intersect the two intervals for each coordinate A,B,R separately and
take its value nearest zero. A physical diagonal mixture exists at these
angles exactly when these boxes are nonempty and r(A²+B²) ≤ p(1−R²)
on every row. A witness stores r,t,p as ratio,crossed,product and
A,B,R as projected. These are rational strings for exact replay using
the decimal representations of inputs. angles_deg and diagonal are
rounded for convenience. No wavelength dependence is imposed on the
intrinsic coordinates and multiple solutions can exist.

For t=0 one needs r=1, h=1−p and c=1−p(1−R). Try the largest p≤1
allowed by each lower c and upper R limit together. If any smaller p
works, the R boxes still intersect at that largest p. The maximum
of p(1−R²) over each box cannot decrease as p increases. Its active
value is p at R=0, p times a constant at an endpoint from d, or
2w−w²/p at a fixed endpoint w=1−c.

For t>0 bisect rectangles in r,t. Bound p by enclosing 1−t and
t/(t+K) separately. Intersect R with the bounds implied by c.
For each pair of measurements bounding A and rA, bound rA² below
by the larger of r_min min A² and min(rA)²/r_max, using each interval
separately. Do the same for B. Prune rectangles only with a contradiction.
Test each remaining center for a witness. Exhaustion gives excluded,
an unfinished search gives unresolved (boxes defaults to 512, up to 8192).
As above, failure to establish a positive frame ratio is unresolved.

Run `python examples/res2_holdout.py`. At the unchanged training benchmark,
t in [0.005,0.01] admits a common angle pair within each incidence set.
The witnesses differ between incidences. At 30° the hypothetical interval
[0.035,0.040] lies within the preceding angular outer range but is
excluded. Likewise at 45° for [0.018,0.019]. In both cases 603 nm caps
r from the last pair. Thus y² ≤ r_max(1−t_min), and (b²+e²)/y²+d²
must be at most one. Even minimizing the three magnitudes separately
gives 1.00003695 at 600 nm for 30° and 1.00004157 at 601 nm for 45°.
The separate `python benchmarks/relative_frames.py` decomposes every
witness into two incoherent Jones responses and propagates their fields.

以理想同轴参考的交叉功率占比约束两端相对角。每组五个波长共用
一对角度，各行可独立选择对角混合物。输出有理数见证，可逐项检查
原误差预算。耗尽搜索额度时保留未决。两组数据在假设的 0.5%–1%
区间分别有解，但角度不同。30° 的 3.5%–4% 与 45° 的 1.8%–1.9%
虽均在此前必要外界内，却分别违反跨波长功率约束。以上反例是事后
诊断，未引入新实测、材料色散预测或修改冻结的 45° 留出结果。

### Minimum error for transferring one calibration / 同一标定迁移的最小误差

This is a **post-hoc** cost calculation. It uses the targets when selecting
a shared model. The frozen one-of-five result above remains unchanged.
Run `python examples/res2_holdout.py` and `python benchmarks/relative_frames.py`.
Call `os_photonics.frame_transfer.transfer` or its module CLI with source,
training and targets (arrays of six-entry rows), training_error and
crossed_reference as above. The optional boxes limits the training search.

Keep a hard entry budget on the training rows. Require the same two frame
angles on the target rows but allow fresh diagonal mixtures at every row.
Bound the least uniform absolute correction across all target entries.
The training ratio interval [L,H] supplies two lower bounds.

* For every target pair (x,y) in (M12,M21) or (−M43,M34), the required
  correction at r is |y−rx|/(1+r). The signed expression is monotone.
  Minimize its absolute value over the interval separately for each
  pair and take the largest of these lower bounds.
* Let a',...,f' be the magnitudes of the six entries reduced by a trial
  error and floored at zero. Let P bound p from above. The intrinsic
  squared norm must be at least

      [max(L a'²,b'²/H) + max(L f'²,e'²/H)] / P + d'².

  Bisect the correction needed to bring this lower bound to at most
  one on every row. Use the minimum K over [L,H] to bound p. If
  K(1−2t)−t² ≤ 0 at positive t_min, p decreases throughout the
  reference interval and its value at t_min bounds the product.
  Otherwise bound the two factors separately as above.

The upper bound replays a complete common physical witness. Try the
training witness and combinations of its ratio and crossed fraction
with the respective interval endpoints. Failure of this finite search
at a trial error never increases the lower bound. Read target_entry
and its rational strings target_entry_exact together. A large gap
leaves the minimum uncertain. The witness lists training models first.
If no training witness was established there is no transfer bound.

With the original 30° entry benchmark fixed at 0.0007666734540647964,
the five 45° rows require the following corrections. All reference
constraints in this table are hypothetical.

| Crossed reference | Minimum 45° correction, rounded | Limiting condition |
|---|---:|---|
| Unconstrained | 0.001189928064 | 600 nm M12,M21 |
| 0.5%–1% | 0.001189928064 | 600 nm M12,M21 |
| 2.6%–3% | 0.0012192507 | 601 nm intrinsic power |
| 2.8214622768%, derived from frozen relative roll | 0.00129720847 | 601 nm intrinsic power |

For the first two cases the rational endpoints coincide. At 603 nm the
training M34 and M43 cap r at about 0.998038717219. Combining this cap
with the target 600 nm pair gives the lower bound attained by a joint
ten-row witness. In the last two cases the gap is below 3e−12. Although
the algorithm assumes no absolute angle limits, these example witnesses
also stay within ±5° at each port. No case admits the original training
budget on all five targets. No physical material dispersion or measured
instrument accuracy is inferred.

保留 30° 原训练误差，允许看过 45° 后再选一组跨角度共用的坐标。
无独立参考时，即使重新选角，600 nm 的 M12、M21 仍迫使目标逐项
误差至少达到约 0.001189928。若假定交叉占比介于 2.6% 和 3%，
601 nm 的内禀功率约束更强。表中最后一行只保留原冻结双轴的相对角
信息，未固定两个绝对角。这是事后诊断，未更改原 45° 留出仅五行
中一行达标的结论，也没有将所需修正当成仪器误差实测值。

For an offline count audit and end-to-end synthetic replay see
[complementary acquisition records](analyzer_records.md). 该入口保留
原始双路记录、校准摘要及采集分组，不为公开样片补充任何实测数据。

## Incoherent current from partial scans / 实测归一化谱与条件电流

Run `python -BI examples/res2_current.py` after installation. This reuses
the two credited extracts above. Both angles now enter an illustration
of a receiver. The frozen transfer test in res2_holdout.py stays separate.
Use mueller_scan.solve directly or as a workflow step. Register one
whitespace text scan per incidence in degrees with header
`nm M12 M21 M33 M44 M34 M43`, source, kind and permission, in the same
frame and wavelength convention as the beam. Only exact recorded points
are used. The caller supplies independent calibration provenance.
Each incoherent bin has incident W, responsivity bounds A/W, normalized
Stokes Q,U,V and optionally a trace-one analyzer in the same convention.
Lobes give angle, wavelength, normalized weight, absolute six-entry L2
error radius and absolute unpolarized return M11 (null if unknown).
Compute the polarized power before summing detected currents. A missing
sample, unknown error, incompatible completion or missing scale leaves
the passive range [0,1] for that contribution. Inspect individual states
even when the aggregate limits hold. Weight total variation multiplies
the response span. Up to wing of the total weight can be unrecorded.
No interpolation, phase, correlation or blind qualification is implied.

沿用上述署名的 30° 和 45° 数据，600–604 nm 共十个实测点等权。
假设 p 入射 1 mW、响应度 0.5 A/W、六元误差半径 0.003、权重总变差
0.01、翼部上限 0.002。原数据缺绝对 M11，电流仅能保留 0–500 µA。
**另假设**各点 M11 为 0.3，才得到 118.867–121.287 µA，
直接按 1+M12 求和的标称值为 119.817 µA。该标定与电流均非实测。
请保留完整原文及摘要，勿把本例当作新批次验收，原留出失败仍保留。
