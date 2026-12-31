# Open vector junction / 开放矢量端面

```sh
python -I -m os_photonics --python-example hybrid_facet | python -I -m os_photonics.hybrid_facet
python -I tests/hybrid_facet.py
```

NumPy required for computation. Two centered rectangular cores meet at
z=0, infinite cladding, positive real indices, μᵣ=1, full [x,y] widths
and vacuum wavelength in nm. Equal indices give a homogeneous half-space.
Use Ex or Ey reflection symmetry. No metal walls. No other symmetry
sectors, offsets, loss or incident radiation. Treat results as finite
projections and compare independent mode estimates before design use.

For exp(iβz−iωt), b=β/k₀, H transverse and U=(−Ey,Ex)/Z₀, project
derivatives in units of k₀ on whole-line Hermite functions. Retain
terms functions per parity and axis starting at order 0 or 1. Ex uses
odd-odd Hx and even-even Hy. Ey interchanges them. D is projected
transverse curl and G projected divergence. Integrate ε and 1/ε separately
over the core with 80-point quadrature per axis. Maxwell elimination gives

    b U = P H, P = I − Dᵀ [1/ε] D
    b H = Q U, Q = [ε] − Gᵀ G.

Use eigenvectors of QP, choosing b positive for forward propagation and
Im b positive for decay. Construct U=ZH. Check Z symmetry, ZQZ=P and
nonnegative real power. Normalize coefficients to absorb √(Z₀/2) and
the area scale so Re(H†U) is in watts. A forward guided candidate has
b above cladding and its largest magnetic coefficient positive. Reverse
waves preserve transverse E. For left incidence Hᵢ solve
(Z_left+Z_right)H=2Z_left Hᵢ and reverse the sign for a right drive.
S maps incoming to outgoing guided amplitudes in √W, complex pairs,
in listed port order. Radiation is outgoing flux minus all guided
projections for each unit drive. Roundoff can leave tiny signed residuals.
The projected continuum does not supply angularly resolved far fields.

Compare terms−2, terms and 25% wider scales. Neither flux balance nor
a stable count guarantees correct ports. At 1550 nm the synthetic
six-term Ex left trial gives 2.37344 versus 2.23642 for the independent
degree-eight rectbound variational estimate. Right guided power changes
from 0.94926 to 0.94343 W from four to six terms. For a homogeneous exit
right radiation changes from 0.67940 to 0.86095 W. Do not substitute
rectbound coefficients in S. Check convergence of the observable itself.

两侧为居中实折射率矩形芯与无限均匀包层，宽高、真空波长和尺度均用 nm。
无金属壁。全实轴 Hermite 函数分别投影旋度、散度和介电系数，选正向传播
与向外衰减的根，在零面匹配切向电磁场。仅含一个镜面对称扇区。导模候选
按侧别和降序排列，复功率波矩阵行出列入，反向保持横向电场，单位入射瓦
下净通量扣除全部导模得到辐射近似。无角分布。端口数量变化时不宜直接
比较矩阵。合成均匀出口辐射随加阶改变约 0.18 W，未收敛，不能用于定量
设计。与独立变分试探值的差异保留，不混用两套基底。
