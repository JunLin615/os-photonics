# Spatial top readings / 顶面空间读数

Install both repositories with [Physics e56c8ce](https://github.com/JunLin615/os-physics/tree/e56c8ce5cee9358d5b5127a432731490cf533161)
and NumPy, SciPy, mpmath. Run `python -I tests/top_moment.py` and
`python -I benchmarks/top_moment.py`. The test needs only NumPy and
Photonics. See [registration](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236818730)
and [reference temperature correction](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236836356).

Use os_photonics.top_moment.response with the cooling_points example's
points_m, power_W, length_m and conductivity_W_mK, plus mode=(a,b)
of nonnegative integers. Here the same point powers act steadily.
The cube spans [0,L]³ in right-handed bench coordinates. Its base z=0
is isothermal, other faces insulated. The output in K is the top area
mean rise weighted by cos(aπx/L)cos(bπy/L), with no mode multiplicity.
For a point power P, multiply these cosines by

    P/(k L) sinh(q z/L)/(q cosh(q)),    q = π hypot(a,b).

This follows by testing the steady heat equation with the harmonic
function vanishing at the bath and having the requested cosine product
as top normal derivative after rescaling by L. At zero mode use z/L.

For cells=N supply cell-center positions and integrated watts. With
s = hypot(sin(aπ/(2N)),sin(bπ/(2N))) the lateral difference operator
has eigenvalue 4s². The depth recurrence uses an odd image below and
a prescribed difference at the top. Replace q inside both hyperbolic
functions by 2N asinh(s), and the factor q outside by 2Ns. This predicts
the weighted mean of the last cell layer, with x fastest in Physics.
It does not correct a finite-volume model into a continuum model.

The synthetic benchmark uses the original and held interior points,
8, 12 and 16 cells per axis, and positive linear or cubic deposits.
The Physics solver requires a positive bath. Use 300 K and scale loads
by 10⁸ before solving, dividing rises and bath watts back by 10⁸.
This relies on constant conductivity and linearity. The largest power
imbalance is below 1.3e−25 W. All 72 discrete differences are below
1e−16 K. Only 24/72 agree with the continuous point result to 1e−12 K,
including 12 means and 12 symmetry zeros. No nonzero spatial contrast
passes this target. These results concern steady synthetic data only.

使用相同瓦数的稳态点源，底面恒温，其余绝热。按余弦乘积加权取顶面
平均温升。连续解和独立差分互易式分列。Physics 要求正浴温，采用
300 K，在线性模型内先放大源再还原温升与功率。离散互验 72/72，
对连续点源仅 24/72 达标，其中 12 项均值，12 项由对称性为零。没有
非零空间对比项达标。不能据此推断脉冲、温变材料或实测精度。

## Stencil bias / 差分偏差

Run `python benchmarks/top_bias.py` with both packages for
[the registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236855317).
Use os_photonics.top_bias.split on cell loads with the same arguments
as response, including cells=N. Subtract leading_K from the numerical
top reading. This changes neither source powers nor the solved field.

Let A=aπ, B=bπ, u=z/L. The discrete denominator 2Ns equals
q+d/N²+O(N⁻⁴) where d=−(A⁴+B⁴)/(24q). The depth argument coefficient
2N asinh(s) instead has correction c=d−q³/24. The relative leading
change for each center is [c(u coth(qu)−tanh(q))−d/q]/N².
The zero mode needs no correction. A uniform box gives an additional
factor sinc(a/(2N)) sinc(b/(2N)) sinh(r)/r over its center response,
where r=q/(2N) and sinc uses π. Equal axis variances in cubic deposition
cancel the second-order source term because the test function is
harmonic. Linear deposition generally lacks that cancellation.

Counts out of 12 per rule include two means and two symmetry zeros.
Only N up to 16 uses the installed Physics solve. Larger grids use
the analytic discrete formula. The comparison uses point truth throughout.

| N | Raw cubic | Corrected cubic | Continuous cubic boxes | Corrected linear |
|---|---|---|---|---|
|8|4|4|4|4|
|12|4|4|8|4|
|16|4|11|11|4|
|24, 32|4|12|12|4|
|64|4|12|12|6|
|128|4|12|12|8|

三次分配各轴方差相同，调和测试函数的二阶源项相消。另从离散互易
公式推导二阶差分偏差，只校正读数。16 格时 Physics 解经校正从
4/12 提升到 11/12。24 格以上仅用独立差分公式，未运行对应大网格
求解。保留线性对照。以上是数值误差研究，不含严格高阶余项。

## Position-uniform remainder / 连续位置余项

After installation with python-flint, call
`os_photonics.top_remainder.bounds(length_m=1e-6, conductivity_W_mK=1.,
total_W=3e-12, cells=64, mode=(1,1))`. For positive point loads inside
[1.5/N,1−1.5/N]³ in unit coordinates, these are absolute K bounds
for the exact cubic deposition rule and mixed cube above. The center
result evaluates the continuous test function at deposited centers.
It also equals the ideal network reading after subtracting the full
discrete-minus-continuous response on the deposited loads. No original
point locations enter this correction. This differs from subtracting
only the leading bias. Solver residuals, floating load construction,
uncertain parameters and cell volume averaging are outside the bounds.

Write a=πm, b=πn, q=hypot(a,b). In cell units each cubic axis has
mean displacement zero, variance 1/3, third moment zero and fourth
moment 1/3−t²(1−t)² for fractional index t. The product rule cancels
degrees one to three in Taylor expansion about the source since the
kernel is harmonic. For displacements X,Y,Z in cells, decompose the
cosines and sinh into exponentials. Their absolute coefficients
including exponentials along the segment sum to at most 1/q after
division by q cosh q. For either sign, U=aX±bY has fourth moment at
most q⁴/3. Independence gives E[(U²+q²Z²)²] ≤ 8q⁴/9. Thus the
fourth order remainder is at most q³/(27N⁴) before scaling by
total_W/(kL).

For the stencil, let s=hypot(sin(a/2N),sin(b/2N)), g=2N asinh s.
The factor sinh(gz)/cosh g lies in [0,1] and its g derivative is
a difference of two terms in [0,1]. Changing the denominator scale
and then g gives the bound 1/(2Ns)−1/q+(q−g)/q, applied to
nonnegative deposited weights. Add both bounds for the raw network.
The mean mode preserves the first depth moment exactly.

Run `python -I benchmarks/top_remainder.py` with NumPy for the
[held geometry](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237812389).
At 12, 16, 24, 32 and 64 cells per axis the analytic network passes
1/8 at each size against 1 pK. Center substitution passes 7,8,8,8,8.
The uniform bounds suffice for only 1,1,1,1,4 center modes and just
the mean on every raw grid. Numerical comparisons allow 1e−20 K
roundoff separately. No new Physics solve was used.

正三次沉积在离边界至少 1.5 格的区域保持各轴相同方差，调和核的
三阶以内非恒定项均抵消。按总瓦数给出沉积、差分和两者合计的绝对
温度误差界。格心值等于扣除完整差分偏差，仍需计入沉积余项。
独立三点留出在 16 格时格心替换达 8/8，整个允许位置域仅能保证
均值，64 格也只保证 4/8。未覆盖实际求解和沉积舍入、脉冲或体平均。

## Positive six-point deposition / 非负六点分配

Use method="gaussian5" in cooling_cells.deposit and top_remainder.bounds
for N≥6, with every coordinate between 2.5 and N−2.5 cell widths.
In each axis take the six neighboring centers −2 through 3 relative
to the left center. At fractional index t the weights are expectations
of the degree-five Lagrange basis under a normal variable of mean t
and variance 1/2. Store them as degree-five Bernstein polynomials
over [0,1]. The nonnegative integer coefficients divided by 2400
in cooling_cells ensure positivity (zeros allowed). The product has
at most 216 recipients per point. It preserves total watts and centroid.

In cell units the central moments through five are 1,0,1/2,0,3/4,0.
The harmonic test kernel cancels all terms through degree five beyond
the constant: Gaussian averaging multiplies the degree-two and
degree-four contractions by the Laplacian and its square. The sixth
central moment has Bernstein coefficients 7/4,15/8,119/60,83/40 and
their reflection. For U=aX±bY as above the sixth moment is bounded
by (83/40)q⁶, since the Gaussian coefficient 15/8 is smaller.
Thus E[(U²+q²Z²)³] ≤ (2×83/40+6×3/4×1/2)q⁶. The sixth derivative
remainder including 1/q and 1/6! costs at most 2q⁵/(225N⁶)
times total_W/(kL). This replaces only the deposition term. Neither
the raw network nor uniform volume averages inherit sixth order.

Run `python -I tests/gaussian_cells.py` for exact polynomial checks,
then `python -I benchmarks/gaussian_cells.py` with python-flint, NumPy
and Physics e56c8ce5 for the
[three-source replay](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238350419).
At N=16,24,32,64 all eight center substitutions pass 1 pK on the
held geometry. The uniform deposition bounds suffice for 3,4,5,8
modes. At 16 the Physics comparison differs from the discrete
prediction by less than 7.16e−20 K, with bath imbalance below
1.27e−25 W. Subtracting the full stencil bias leaves at most
1.65e−14 K discrepancy on the eight readings. No larger Physics
network was run.

每轴六格，以五次 Bernstein 非负系数匹配方差半格平方的高斯分布前
五阶矩。只适用于离边界至少 2.5 格的点。总瓦数与质心保持，调和核
的四阶项也抵消。16 格跨仓复核八项扣除完整差分偏差后均过 1 pK，
整个内区只保证三项；64 格可保证八项沉积余项。此结论不适用于未经
校正的原始网络读数、体平均或瞬态热核，仍未计程序浮点误差。
