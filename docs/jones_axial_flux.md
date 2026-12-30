# Analytic axial flux / 解析轴向通量

Use `green_jones.axial_flux(radiation=out["radiation"])` on an
unmodified result of green_jones.illuminate. The two vacuum plane waves
travel along +z and −z, with both complex xy Jones vectors specified
in the lab frame at the sphere center, exp(−iωt). Irradiance in W/m²
refers to a unit Jones vector. Outputs are force along +z in N, torque
about +z in Nm, net inward power and outgoing power outside m=±1 in W.
The additional extinction_W pair follows the incident wave order.
recoil_W is scattered power weighted by the outgoing direction cosine.
An individual coherent extinction contribution can be negative.

For electric far amplitudes U,V in nm and sign σ of the incident
direction, only m=±1 contributes at the pole. The xy vector there is

    −m sqrt((2l+1)/(16π)) σ^(l+1) (1, i m) (U − i m σ V).

Sum the imaginary projection onto the conjugated incident field
times 4π/k for extinction. For angular momentum multiply by m before
summing. Weight every cross section by irradiance and 1e−18.
For recoil the same-family cosine integral links l to l+1 at fixed m
with coefficient

    sqrt((h²−1)(h²−m²)/(h²(4h²−1))), h=l+1.

The mixed contribution is 2m Im(U* V)/(l(l+1)) at fixed degree,
where U* denotes conjugation. Divide the signed removed power minus
recoil by c, and the corresponding angular order balance by ω.

Run `python -I tests/jones_axial_flux.py` and
`python benchmarks/jones_axial_flux.py`. The
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234606440)
meets all four absolute limits for 56 surface checks. Peaks are below
2.92e−33 N, 8.92e−41 Nm, 2.33e−24 W and 7.71e−34 W respectively.
Sideband power uses a separate sum of the same amplitudes. This tests
flux conventions at fixed truncation, leaving field accuracy open.

沿 ±z 的两个入射琼斯矢量均使用球心实验室 xy 基，单位矢量对应
输入辐照度。解析计算南北极消光和相邻阶反冲，输出轴力、轴向
转矩、净入射功率、非 ±1 角模功率及分束消光和反冲。相干情形
单束消光可为负。56 次对照全部满足绝对阈值。侧带对照复用同一组
远场系数，只检验截断场的通量约定，不证明内部场准确。
