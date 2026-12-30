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
